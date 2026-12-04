/* Unit tests of ModalConvolutionEngine against the manager SpectralConvolutionManager,
 * which stays the reference implementation of the history convolutions. */
#include <gtest/gtest.h>
#include "modal_convolution_engine.hh"
#include "spectral_convolution_manager.hh"
#include "data_register.hh"
#include <array>
#include <cmath>
#include <cstring>
#include <iterator>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <random>
#include <vector>
#if defined(CRACKLET_USE_OPENMP)
#include <omp.h>
#endif

namespace {

using Engine = ModalConvolutionEngine;
constexpr UInt B = Engine::block_length;

// A smooth kernel, different for each kernel id
struct TestKernel : public ConvolutionManager::KernelFunctor {
  TestKernel(Real a, Real b) : a(a), b(b) {}
  Real operator()(Real tau) override { return std::cos(a * tau) * std::exp(-b * tau) + 0.1 * a; }
  Real a, b;
};
const Real kernel_a[4] = {1.3, 0.7, 2.1, 0.4};
const Real kernel_b[4] = {0.05, 0.2, 0.1, 0.01};

// Modes with chosen history lengths and wavevector directions
struct ModeSet {
  Real dx = 0.01;
  Real time_cut = 1.0;
  UInt nb_time_steps = 0;
  std::vector<Real> modal_numbers;
  std::vector<Real> c, s;
  std::vector<UInt> lengths;

  // A mode whose history length is N: (UInt)(time_cut/(dx*alpha)) - 1 = N
  void add(UInt N, Real angle) {
    modal_numbers.push_back(time_cut / (dx * (N + 1.5)));
    c.push_back(std::cos(angle));
    s.push_back(std::sin(angle));
  }
  void addExact(UInt N, Real cos_angle, Real sin_angle) {
    modal_numbers.push_back(time_cut / (dx * (N + 1.5)));
    c.push_back(cos_angle);
    s.push_back(sin_angle);
  }
  void finish() {
    lengths = Engine::historyLengths(time_cut, nb_time_steps, dx, modal_numbers);
  }
  UInt size() const { return modal_numbers.size(); }
  UInt maxLength() const { return *std::max_element(lengths.begin(), lengths.end()); }
};

ModeSet standardModes() {
  ModeSet modes;
  std::vector<UInt> targets = {1, 2, B - 1, B, B + 1, 2 * B + 3, 37, 300,
                               2 * Engine::lag_tile + 37};
  Real angle = 0.3;
  for (UInt N : targets) {
    modes.add(N, angle);
    angle += 1.1;
  }
  modes.addExact(B + 1, 1., 0.);   // 2D or m = 0
  modes.addExact(37, 0., 1.);      // k = 0, m > 0
  modes.addExact(37, 0., -1.);     // k = 0, m < 0
  modes.add(37, 2.0);              // same modal number as above: shared kernel row
  modes.finish();
  return modes;
}

std::shared_ptr<PreintegratedKernels> makeKernels(const ModeSet & modes) {
  auto kernels = std::make_shared<PreintegratedKernels>(modes.dx, modes.modal_numbers,
                                                        modes.lengths, Engine::nb_kernels);
  for (UInt k = 0; k < Engine::nb_kernels; ++k)
    kernels->setFunctor(k, std::make_unique<TestKernel>(kernel_a[k], kernel_b[k]));
  return kernels;
}

std::unique_ptr<SpectralConvolutionManager> makeManager(ModeSet & modes) {
  auto manager = std::make_unique<SpectralConvolutionManager>(modes.dx, modes.modal_numbers, 3,
                                                             Engine::nb_kernels);
  manager->init(modes.time_cut, modes.nb_time_steps, false);
  for (UInt k = 0; k < Engine::nb_kernels; ++k)
    *manager->getKernelFunctor(k) = new TestKernel(kernel_a[k], kernel_b[k]);
  return manager;
}

// Random spectrum laid out as [component][mode][re|im]
std::vector<Real> randomSpectrum(std::mt19937_64 & generator, UInt nb_modes) {
  std::uniform_real_distribution<Real> uniform(-1., 1.);
  std::vector<Real> spectrum(6 * nb_modes);
  for (Real & value : spectrum)
    value = uniform(generator);
  return spectrum;
}

// All outputs of an engine after a push, [mode][convolution][re|im]
std::vector<Real> allOutputs(const Engine & engine) {
  std::vector<Real> out;
  for (UInt mode = 0; mode < engine.getNbModes(); ++mode) {
    for (UInt conv = 0; conv < Engine::nb_convolutions; ++conv) {
      std::complex<Real> value = engine.convolution(mode, Engine::Convolution(conv));
      out.push_back(value.real());
      out.push_back(value.imag());
    }
  }
  return out;
}

// Push the next sample of every mode of one engine
void push(Engine & engine, const std::vector<Real> & spectrum) {
  Engine::push({&engine}, {spectrum.data()});
}

bool bitwiseEqual(const std::vector<Real> & a, const std::vector<Real> & b) {
  return a.size() == b.size() &&
         std::memcmp(a.data(), b.data(), a.size() * sizeof(Real)) == 0;
}

// Compare the engine with the rotated combination of the manager Cartesian
// convolutions, within relative_tolerance times the largest possible sum
void expectMatchesManager(const Engine & engine, SpectralConvolutionManager & manager,
                         const ModeSet & modes, const PreintegratedKernels & kernels,
                         UInt nb_pushes, const std::string & where,
                         Real relative_tolerance = 1e-13) {
  const UInt M = modes.size();
  // manager[field][kernel] = [mode][re|im]
  std::vector<Real> conv[3][4];
  for (UInt f = 0; f < 3; ++f) {
    for (UInt k = 0; k < 4; ++k) {
      conv[f][k].resize(2 * M);
      manager.computeConvolution(conv[f][k].data(), f, k);
    }
  }
  for (UInt mode = 0; mode < M; ++mode) {
    const Real c = modes.c[mode], s = modes.s[mode];
    // Sum of |K| over the lags in use: the scale of the result for |u| <= 2
    Real scale = 0;
    const UInt nb_lags = std::min(nb_pushes, modes.lengths[mode]);
    for (UInt k = 0; k < 4; ++k)
      for (UInt i = 0; i < nb_lags; ++i)
        scale = std::max(scale, std::abs(kernels.row(k, mode)[i]));
    scale *= 2. * nb_lags;
    const Real tolerance = relative_tolerance * scale + 1e-300;
    for (UInt part = 0; part < 2; ++part) {
      auto L = [&](UInt f, UInt k) { return conv[f][k][2 * mode + part]; };
      auto part_of = [&](Engine::Convolution which) {
        std::complex<Real> value = engine.convolution(mode, which);
        return part == 0 ? value.real() : value.imag();
      };
      EXPECT_NEAR(part_of(Engine::_h11_uL), c * L(0, Engine::_h11) + s * L(2, Engine::_h11), tolerance)
        << where << " mode " << mode << " part " << part;
      EXPECT_NEAR(part_of(Engine::_h12_uL), c * L(0, Engine::_h12) + s * L(2, Engine::_h12), tolerance)
        << where << " mode " << mode << " part " << part;
      EXPECT_NEAR(part_of(Engine::_h12_u2), L(1, Engine::_h12), tolerance)
        << where << " mode " << mode << " part " << part;
      EXPECT_NEAR(part_of(Engine::_h22_u2), L(1, Engine::_h22), tolerance)
        << where << " mode " << mode << " part " << part;
      EXPECT_NEAR(part_of(Engine::_h33_uT), -s * L(0, Engine::_h33) + c * L(2, Engine::_h33), tolerance)
        << where << " mode " << mode << " part " << part;
    }
  }
}

} // namespace

/* -------------------------------------------------------------------------- */
TEST(ModalConvolutionEngine, HistoryLengthsStopOnInvalidInput) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  const Real nan = std::numeric_limits<Real>::quiet_NaN();
  EXPECT_DEATH(Engine::historyLengths(nan, 10, 1., {1.}), "must be a finite non-negative number");
  EXPECT_DEATH(Engine::historyLengths(1., 10, 0.1, {1., -1.}), "must be a finite non-negative number");
  // No history, and an unbounded one (an unknown number of time steps)
  EXPECT_DEATH(Engine::historyLengths(1.5, 10, 1., {1.}), "keeps no history");
  EXPECT_DEATH(Engine::historyLengths(0.5, 0, 1., {1.}), "keeps an unbounded history");
}

/* -------------------------------------------------------------------------- */
TEST(ModalConvolutionEngine, MatchesSpectralConvolutionManager) {
  ModeSet modes = standardModes();
  auto kernels = makeKernels(modes);
  Engine engine(kernels, modes.lengths, modes.c, modes.s);
  auto manager = makeManager(modes);
  std::mt19937_64 generator(42);

  // No push yet: every convolution is zero
  for (UInt mode = 0; mode < modes.size(); ++mode)
    for (UInt conv = 0; conv < Engine::nb_convolutions; ++conv)
      EXPECT_EQ(engine.convolution(mode, Engine::Convolution(conv)), std::complex<Real>(0., 0.));

  // Long enough to wrap the longest ring, and every block phase many times
  const UInt nb_pushes = modes.maxLength() + 3 * B + 5;
  for (UInt p = 1; p <= nb_pushes; ++p) {
    std::vector<Real> spectrum = randomSpectrum(generator, modes.size());
    push(engine, spectrum);
    manager->storeFields(spectrum.data());
    ASSERT_EQ(engine.getNbPushes(), p);
    // Checking every step of the long run would be slow: check densely at the
    // start, around the ring wraps of the short modes and near the end
    if (p <= 4 * B + 3 || p % 7 == 0 || p + 2 * B >= nb_pushes)
      expectMatchesManager(engine, *manager, modes, *kernels, p, "push " + std::to_string(p));
    if (::testing::Test::HasFailure())
      return;
  }
}

/* -------------------------------------------------------------------------- */
TEST(ModalConvolutionEngine, ThreadCountInvariance) {
  #if defined(CRACKLET_USE_OPENMP)
  ModeSet modes;
  // Enough modes for every thread to get some, with all kinds of lengths
  for (UInt i = 0; i < 200; ++i)
    modes.add(1 + (i * 37) % 700, 0.1 * i);
  modes.finish();
  const Idx saved_threshold = Engine::parallel_work_threshold;
  Engine::parallel_work_threshold = 0; // always parallel
  const int saved_threads = omp_get_max_threads();

  const UInt nb_pushes = 3 * B + 5;
  std::vector<std::vector<Real>> reference;
  for (int threads : {1, 2, 3, 4, 7}) {
    omp_set_num_threads(threads);
    Engine engine(makeKernels(modes), modes.lengths, modes.c, modes.s);
    std::mt19937_64 generator(3);
    for (UInt p = 0; p < nb_pushes; ++p) {
      std::vector<Real> spectrum = randomSpectrum(generator, modes.size());
      push(engine, spectrum);
      std::vector<Real> outputs = allOutputs(engine);
      if (threads == 1)
        reference.push_back(outputs);
      else
        EXPECT_TRUE(bitwiseEqual(outputs, reference[p])) << threads << " threads, push " << p + 1;
    }
  }
  omp_set_num_threads(saved_threads);
  Engine::parallel_work_threshold = saved_threshold;
  #else
  GTEST_SKIP() << "built without OpenMP";
  #endif
}
