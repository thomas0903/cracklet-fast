/* Results with teams of 24 to 100 OpenMP threads, bitwise against one thread.
 *
 * The production runs of the maintainers use 16, 32 or 64 threads on a node
 * with two 36-core sockets; the other tests stop at 16 threads. These tests
 * cover the parts of the library that split work by the team size, with
 * teams larger than the 16 cores of the machines the fork was tuned on and,
 * on purpose, teams larger than the number of items to share:
 *  - the convolution engines of both half-spaces pushed together (the
 *    balanced split of ModalConvolutionEngine::forEachMode and the even split
 *    between block starts), with 200 modes per side and with 20, fewer than
 *    the threads;
 *  - the blocked FFT of CrackProfile on grids with fewer blocks of rows, or
 *    fewer blocks of columns, than threads;
 *  - the kernel table filled on many threads.
 * A thread count larger than OMP_THREAD_LIMIT is left out with a message.
 * More threads than cores is fine here: only the results are compared. */
#include <gtest/gtest.h>
#include "crack_profile.hh"
#include "modal_convolution_engine.hh"
#include "preintegrated_kernels.hh"
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstring>
#include <iostream>
#include <limits>
#include <memory>
#include <random>
#include <vector>
#if defined(_OPENMP)
#include <omp.h>
#endif

namespace {

using Engine = ModalConvolutionEngine;
constexpr UInt B = Engine::block_length;

const std::vector<int> large_teams = {24, 32, 36, 64, 72, 100};

bool sameBits(const std::vector<Real> & a, const std::vector<Real> & b) {
  return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(Real)) == 0;
}

#if defined(_OPENMP)
// Sets the number of threads of the next parallel regions and returns the
// number a parallel region really gets (OMP_THREAD_LIMIT may cap it)
int setTeam(int nb_threads) {
  omp_set_dynamic(0);
  omp_set_num_threads(nb_threads);
  int team = 0;
#pragma omp parallel
  {
#pragma omp single
    team = omp_get_num_threads();
  }
  return team;
}

// Restores the number of threads at the end of a test
struct SavedThreads {
  SavedThreads() : threads(omp_get_max_threads()), dynamic(omp_get_dynamic()) {}
  ~SavedThreads() {
    omp_set_num_threads(threads);
    omp_set_dynamic(dynamic);
  }
  int threads, dynamic;
};
#endif

/* -------------------------------------------------------------------------- */
// A smooth kernel for each kernel id (a user functor: the table fills serially)
struct TestKernel : public ConvolutionManager::KernelFunctor {
  TestKernel(Real a, Real b) : a(a), b(b) {}
  Real operator()(Real tau) override { return std::cos(a * tau) * std::exp(-b * tau) + 0.1 * a; }
  Real a, b;
};

// Modes of one side: history length, direction of the wavevector
struct Side {
  Real dx = 0.01, time_cut = 1.0;
  std::vector<Real> modal_numbers, c, s;
  std::vector<UInt> lengths;
  Side(UInt nb_modes, UInt seed) {
    for (UInt i = 0; i < nb_modes; ++i) {
      // lengths from 1 to 700 in no particular order, some sharing a kernel row
      const UInt N = 1 + (i * 37 + seed * 11) % 700;
      modal_numbers.push_back(time_cut / (dx * (N + 1.5)));
      c.push_back(std::cos(0.1 * i + seed));
      s.push_back(std::sin(0.1 * i + seed));
    }
    lengths = Engine::historyLengths(time_cut, 0, dx, modal_numbers);
  }
  std::shared_ptr<PreintegratedKernels> kernels() const {
    auto table = std::make_shared<PreintegratedKernels>(dx, modal_numbers, lengths,
                                                        Engine::nb_kernels, 0);
    const Real a[4] = {1.3, 0.7, 2.1, 0.4}, b[4] = {0.05, 0.2, 0.1, 0.01};
    for (UInt k = 0; k < Engine::nb_kernels; ++k)
      table->setFunctor(k, std::make_unique<TestKernel>(a[k], b[k]));
    return table;
  }
};

// Outputs of both engines after each push, [push][side][mode][convolution][re|im]
std::vector<std::vector<Real>> runEngines(const Side & top, const Side & bot, UInt nb_pushes) {
  Engine top_engine(top.kernels(), top.lengths, top.c, top.s);
  Engine bot_engine(bot.kernels(), bot.lengths, bot.c, bot.s);
  std::mt19937_64 generator(5);
  std::uniform_real_distribution<Real> uniform(-1., 1.);
  std::vector<std::vector<Real>> outputs;
  for (UInt p = 0; p < nb_pushes; ++p) {
    std::vector<Real> spectrum_top(6 * top.lengths.size()), spectrum_bot(6 * bot.lengths.size());
    for (Real & value : spectrum_top)
      value = uniform(generator);
    for (Real & value : spectrum_bot)
      value = uniform(generator);
    Engine::push({&top_engine, &bot_engine}, {spectrum_top.data(), spectrum_bot.data()});
    std::vector<Real> out;
    for (const Engine * engine : {&top_engine, &bot_engine})
      for (UInt mode = 0; mode < engine->getNbModes(); ++mode)
        for (UInt conv = 0; conv < Engine::nb_convolutions; ++conv) {
          const std::complex<Real> value = engine->convolution(mode, Engine::Convolution(conv));
          out.push_back(value.real());
          out.push_back(value.imag());
        }
    outputs.push_back(out);
  }
  return outputs;
}

} // namespace

/* -------------------------------------------------------------------------- */
TEST(LargeTeams, ConvolutionEnginesOfBothSides) {
#if defined(_OPENMP)
  SavedThreads saved;
  const Idx saved_threshold = Engine::parallel_work_threshold;
  const UInt saved_min_modes = Engine::min_modes_for_block_buffer;
  Engine::parallel_work_threshold = 0; // always on threads
  for (UInt nb_modes : {200u, 20u}) {
    for (bool block_buffer : {true, false}) {
      SCOPED_TRACE(::testing::Message() << nb_modes << " modes per side, "
                                        << (block_buffer ? "with" : "without") << " block buffer");
      Engine::min_modes_for_block_buffer = block_buffer ? 0 : std::numeric_limits<UInt>::max();
      const Side top(nb_modes, 1), bot(nb_modes, 2);
      const UInt nb_pushes = 3 * B + 5;
      setTeam(1);
      const auto reference = runEngines(top, bot, nb_pushes);
      for (int threads : large_teams) {
        const int team = setTeam(threads);
        if (team != threads) {
          std::cout << "skipped " << threads << " threads: a team gets only " << team << std::endl;
          continue;
        }
        const auto outputs = runEngines(top, bot, nb_pushes);
        for (UInt p = 0; p < nb_pushes; ++p)
          ASSERT_TRUE(sameBits(outputs[p], reference[p])) << threads << " threads, push " << p + 1;
      }
    }
  }
  Engine::parallel_work_threshold = saved_threshold;
  Engine::min_modes_for_block_buffer = saved_min_modes;
#else
  GTEST_SKIP() << "built without OpenMP";
#endif
}

/* -------------------------------------------------------------------------- */
// Grids above the size from which the FFTs run as blocks of rows and columns
// on threads, with fewer row blocks than threads (8192x40: 10 blocks of 4
// rows), fewer column blocks than threads (64x8192: 5 blocks of 8 columns
// per component) and more of both (1024x512)
TEST(LargeTeams, BlockedFFT) {
#if defined(_OPENMP)
  SavedThreads saved;
  const UInt dim = 3;
  struct Grid { UInt nex, nez; };
  for (Grid g : {Grid{8192, 40}, Grid{64, 8192}, Grid{1024, 512}}) {
    SCOPED_TRACE(::testing::Message() << g.nex << "x" << g.nez);
    const UInt n_points = g.nex * g.nez;
    const UInt n_modes = g.nez * (g.nex / 2 + 1);
    std::mt19937_64 generator(9);
    std::uniform_real_distribution<Real> uniform(-1., 1.);
    std::vector<Real> input(n_points * dim);
    for (Real & value : input)
      value = uniform(generator);

    std::vector<Real> reference_spectrum, reference_output;
    for (int threads : {1, 24, 32, 36, 64, 72, 100}) {
      const int team = setTeam(threads);
      if (team != threads) {
        std::cout << "skipped " << threads << " threads: a team gets only " << team << std::endl;
        continue;
      }
      CrackProfile displacements, tractions;
      displacements.SetGridSize({g.nex, g.nez}, dim);
      tractions.SetGridSize({g.nex, g.nez}, dim);
      displacements.initFFT(true, dim);
      tractions.initFFT(false, dim);
      if (threads > 1)
        EXPECT_GT(displacements.getFFTThreads(), 1u) << "the transforms should run on threads";

      displacements.getValues() = input;
      std::vector<Real> spectrum(2 * dim * (n_modes - 1));
      displacements.stridedFFT(spectrum.data(), dim);
      // backward transform of that spectrum, mode 0 of each component set to zero
      Real * full = tractions.getSpectrum();
      for (UInt d = 0; d < dim; ++d) {
        full[2 * d * n_modes] = 0.;
        full[2 * d * n_modes + 1] = 0.;
        std::memcpy(full + 2 * (d * n_modes + 1), spectrum.data() + 2 * d * (n_modes - 1),
                    sizeof(Real) * 2 * (n_modes - 1));
      }
      tractions.backwardFFT();
      const std::vector<Real> output = tractions.getValues();
      displacements.finalizeFFT();
      tractions.finalizeFFT();

      if (threads == 1) {
        reference_spectrum = spectrum;
        reference_output = output;
      } else {
        EXPECT_TRUE(sameBits(spectrum, reference_spectrum)) << "forward, " << threads << " threads";
        EXPECT_TRUE(sameBits(output, reference_output)) << "backward, " << threads << " threads";
      }
    }
  }
#else
  GTEST_SKIP() << "built without OpenMP";
#endif
}

/* -------------------------------------------------------------------------- */
// The table filled in steps, as the engines extend it, by the built-in kernel
// H_33 (built-in kernels are evaluated on threads)
TEST(LargeTeams, KernelTable) {
#if defined(_OPENMP)
  SavedThreads saved;
  const Side side(3000, 3);
  const UInt longest = *std::max_element(side.lengths.begin(), side.lengths.end());
  auto fill = [&]() {
    PreintegratedKernels table(side.dx, side.modal_numbers, side.lengths, Engine::nb_kernels, 0);
    for (UInt k = 0; k < Engine::nb_kernels; ++k)
      table.setFunctor(k, std::make_unique<ConvolutionManager::H_33>());
    EXPECT_TRUE(table.canFillInParallel());
    for (UInt n = 0; n <= longest; n += B)
      table.extendTo(n + B);
    std::vector<Real> rows;
    for (UInt mode = 0; mode < side.lengths.size(); ++mode)
      for (UInt k = 0; k < Engine::nb_kernels; ++k)
        rows.insert(rows.end(), table.row(k, mode), table.row(k, mode) + side.lengths[mode]);
    return rows;
  };
  setTeam(1);
  const std::vector<Real> reference = fill();
  for (int threads : large_teams) {
    const int team = setTeam(threads);
    if (team != threads) {
      std::cout << "skipped " << threads << " threads: a team gets only " << team << std::endl;
      continue;
    }
    EXPECT_TRUE(sameBits(fill(), reference)) << threads << " threads";
  }
#else
  GTEST_SKIP() << "built without OpenMP";
#endif
}
