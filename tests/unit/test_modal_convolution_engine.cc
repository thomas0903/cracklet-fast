/* Unit tests of ModalConvolutionEngine against the manager SpectralConvolutionManager,
 * which stays the reference implementation of the history convolutions. */
#include <gtest/gtest.h>
#include "modal_convolution_engine.hh"
#include "spectral_convolution_manager.hh"
#include "data_register.hh"
#include <array>
#include <cmath>
#include <cstdio>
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

// A spectrum as the engine stores it: every value rounded to
// Engine::HistoryValue, which leaves it unchanged in the default build. Given
// these values, SpectralConvolutionManager (which stores doubles) holds exactly the
// engine's history.
std::vector<Real> asStored(std::vector<Real> spectrum) {
  for (Real & value : spectrum)
    value = Engine::HistoryValue(value);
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
    manager->storeFields(asStored(spectrum).data());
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

/* -------------------------------------------------------------------------- */
namespace {
// Restart file content: the doubles and the step
struct RestartFile {
  std::vector<Real> values;
  UInt step;
};
RestartFile readFile(const std::string & name) {
  std::ifstream file(name, std::ios::binary);
  file.seekg(0, std::ios::end);
  const Idx bytes = file.tellg();
  file.seekg(0);
  RestartFile content;
  content.values.resize((bytes - sizeof(UInt)) / sizeof(Real));
  file.read(reinterpret_cast<char *>(content.values.data()), content.values.size() * sizeof(Real));
  file.read(reinterpret_cast<char *>(&content.step), sizeof(UInt));
  return content;
}
void writeFile(const std::string & name, const RestartFile & content) {
  std::ofstream file(name, std::ios::binary);
  file.write(reinterpret_cast<const char *>(content.values.data()), content.values.size() * sizeof(Real));
  file.write(reinterpret_cast<const char *>(&content.step), sizeof(UInt));
}
std::vector<char> fileBytes(const std::string & name) {
  std::ifstream file(name, std::ios::binary);
  return std::vector<char>(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>());
}

// Directory for restart files, and the manager file name convention
// (one directory per test: ctest runs tests in parallel)
struct RestartDirectory {
  explicit RestartDirectory(const std::string & name) : name(name) {
    saved_output = DataRegister::output_dir;
    saved_restart = DataRegister::restart_dir;
    std::filesystem::create_directories(name);
    DataRegister::output_dir = "./";
    DataRegister::restart_dir = name + "/";
  }
  ~RestartDirectory() {
    DataRegister::output_dir = saved_output;
    DataRegister::restart_dir = saved_restart;
  }
  std::string managerFile(UInt side) const {
    return "./" + name + "/restart_U_" + std::to_string(side) + ".cra";
  }
  std::string name, saved_output, saved_restart;
};

// Pause after each of the given numbers of pushes, restart a fresh engine from
// the file and continue: bitwise identical to the run that was not interrupted.
// Unused slots of the file are poisoned with NaN to check that they are never read.
// file: name of the restart file, distinct per test (ctest runs tests in parallel)
void expectRestartContinuesBitwise(const ModeSet & modes, const std::vector<UInt> & pauses,
                                   const std::string & file) {
  const UInt nb_continued = 2 * B + 1;
  const UInt last_pause = *std::max_element(pauses.begin(), pauses.end());

  // The uninterrupted run, recording every spectrum and every output
  std::mt19937_64 generator(11);
  std::vector<std::vector<Real>> spectra, outputs;
  Engine reference(makeKernels(modes), modes.lengths, modes.c, modes.s);
  for (UInt p = 0; p < last_pause + nb_continued; ++p) {
    spectra.push_back(randomSpectrum(generator, modes.size()));
    push(reference, spectra.back());
    outputs.push_back(allOutputs(reference));
  }

  for (UInt pause : pauses) {
    Engine paused(makeKernels(modes), modes.lengths, modes.c, modes.s);
    for (UInt p = 0; p < pause; ++p)
      push(paused, spectra[p]);
    paused.writeRestart(file);

    // Poison the slots that were never written (sample j is in slot (j-1) mod N)
    RestartFile content = readFile(file);
    ASSERT_EQ(content.step, pause);
    Idx position = 0;
    for (UInt component = 0; component < 3; ++component)
      for (UInt mode = 0; mode < modes.size(); ++mode)
        for (UInt part = 0; part < 2; ++part)
          for (UInt slot = 0; slot < modes.lengths[mode]; ++slot, ++position)
            if (slot >= pause)
              content.values[position] = std::numeric_limits<Real>::quiet_NaN();
    ASSERT_EQ(position, content.values.size());
    writeFile(file, content);

    Engine restarted(makeKernels(modes), modes.lengths, modes.c, modes.s);
    EXPECT_EQ(restarted.readRestart(file), pause);
    if (pause > 0) // computeStress right after a restart reads the output of push `pause`
      EXPECT_TRUE(bitwiseEqual(allOutputs(restarted), outputs[pause - 1])) << "pause " << pause;
    for (UInt p = pause; p < pause + nb_continued; ++p) {
      push(restarted, spectra[p]);
      ASSERT_TRUE(bitwiseEqual(allOutputs(restarted), outputs[p]))
        << "pause " << pause << ", push " << p + 1;
    }
  }
  std::remove(file.c_str());
}
} // namespace

/* -------------------------------------------------------------------------- */
// Every number of pushes from 0 to past the longest ring
/* -------------------------------------------------------------------------- */
TEST(ModalConvolutionEngine, RestartContinuesBitwise) {
  ModeSet modes;
  for (UInt N = 1; N <= B + 1; ++N)
    modes.add(N, 0.37 * N);
  for (UInt N : {3 * B + 5, 40u})
    modes.add(N, 0.37 * N);
  modes.finish();
  // Before the first push, inside and at the ends of a block, after the rings wrap
  const std::vector<UInt> pauses = {0, 1, B - 1, B, B + 1, 2 * B + 5, modes.maxLength(),
                                    modes.maxLength() + B + 3};
  expectRestartContinuesBitwise(modes, pauses, "engine_restart_bitwise.cra");
}

// The engine writes the same bytes as the manager, each reads the
// other's file, and both continue with the same results.
/* -------------------------------------------------------------------------- */
TEST(ModalConvolutionEngine, RestartFilesCompatibleWithManager) {
  RestartDirectory directory("engine_restart_manager");
  ModeSet modes = standardModes();
  std::mt19937_64 generator(5);

  for (UInt pause : {0u, 1u, B - 1, B + 3, 2 * B, modes.maxLength() + 5}) {
    auto kernels = makeKernels(modes);
    Engine engine(kernels, modes.lengths, modes.c, modes.s);
    auto manager = makeManager(modes);
    std::vector<std::vector<Real>> continuation;
    for (UInt p = 0; p < pause; ++p) {
      std::vector<Real> spectrum = randomSpectrum(generator, modes.size());
      push(engine, spectrum);
      manager->storeFields(asStored(spectrum).data());
    }
    for (UInt p = 0; p < 2 * B + 1; ++p)
      continuation.push_back(randomSpectrum(generator, modes.size()));

    // Same file, byte for byte
    manager->restart(0, true);
    engine.writeRestart(directory.managerFile(1));
    ASSERT_EQ(fileBytes(directory.managerFile(0)), fileBytes(directory.managerFile(1)))
      << "pause " << pause;

    // Engine continues from the manager file, manager from the engine's file
    auto engine_kernels = makeKernels(modes);
    Engine engine_from_manager(engine_kernels, modes.lengths, modes.c, modes.s);
    EXPECT_EQ(engine_from_manager.readRestart(directory.managerFile(0)), pause);
    auto manager_from_engine = makeManager(modes);
    EXPECT_EQ(manager_from_engine->restart(1, false), pause);

    if (pause > 0)
      expectMatchesManager(engine_from_manager, *manager_from_engine, modes, *engine_kernels, pause,
                          "restart at " + std::to_string(pause));
    for (UInt p = 0; p < continuation.size(); ++p) {
      push(engine_from_manager, continuation[p]);
      manager_from_engine->storeFields(asStored(continuation[p]).data());
      expectMatchesManager(engine_from_manager, *manager_from_engine, modes, *engine_kernels,
                          pause + p + 1, "restart at " + std::to_string(pause) + ", push " + std::to_string(p));
    }
    if (::testing::Test::HasFailure())
      return;
  }
}

// A file of a 2D model loads into a 3D model as in SpectralConvolutionManager::restart:
// the 2D modes are the first modes of the 3D model, scaled by nz.
/* -------------------------------------------------------------------------- */
TEST(ModalConvolutionEngine, RestartFrom2dInto3d) {
  RestartDirectory directory("engine_restart_2d_into_3d");
  const UInt nz = 4;
  // 2D modes, then the other 3D modes
  ModeSet modes_2d;
  for (UInt N : {B + 5, 3u, 30u, 1u, B})
    modes_2d.addExact(N, 1., 0.);
  modes_2d.finish();
  ModeSet modes_3d = modes_2d;
  for (UInt N : {7u, 2u, 25u, B + 1, 19u, 40u})
    modes_3d.add(N, 0.5 * N);
  modes_3d.finish();
  for (UInt mode = 0; mode < modes_2d.size(); ++mode)
    ASSERT_EQ(modes_3d.lengths[mode], modes_2d.lengths[mode]);

  std::mt19937_64 generator(9);
  const UInt pause = 23; // not a block boundary, past several ring lengths
  auto manager_2d = makeManager(modes_2d);
  for (UInt p = 0; p < pause; ++p) {
    std::vector<Real> spectrum = randomSpectrum(generator, modes_2d.size());
    manager_2d->storeFields(asStored(spectrum).data());
  }
  manager_2d->restart(0, true);

  auto kernels = makeKernels(modes_3d);
  Engine engine(kernels, modes_3d.lengths, modes_3d.c, modes_3d.s);
  EXPECT_EQ(engine.readRestart(directory.managerFile(0), modes_2d.size(), nz), pause);
  auto manager_3d = makeManager(modes_3d);
  EXPECT_EQ(manager_3d->restart(0, false, {modes_2d.size() + 1, nz}), pause);

  // Same history: writing both gives the same bytes
  manager_3d->restart(2, true);
  engine.writeRestart(directory.managerFile(3));
  EXPECT_EQ(fileBytes(directory.managerFile(2)), fileBytes(directory.managerFile(3)));

  expectMatchesManager(engine, *manager_3d, modes_3d, *kernels, pause, "after 2D restart");
  for (UInt p = 0; p < 2 * B + 1; ++p) {
    std::vector<Real> spectrum = randomSpectrum(generator, modes_3d.size());
    push(engine, spectrum);
    manager_3d->storeFields(asStored(spectrum).data());
    expectMatchesManager(engine, *manager_3d, modes_3d, *kernels, pause + p + 1,
                        "2D restart, push " + std::to_string(p));
  }
}

/* -------------------------------------------------------------------------- */
// Inputs that have been exactly zero so far are skipped by the sweep, with the
// same bits as when they are summed.
namespace {
// Spectra in which the components in `zeroed` are exactly zero (alternately
// +0 and -0) for the pushes before `turn_on`
struct ZeroedSpectra {
  std::vector<UInt> zeroed;
  UInt turn_on;
  std::vector<Real> operator()(std::mt19937_64 & generator, UInt nb_modes, UInt push) const {
    std::vector<Real> spectrum = randomSpectrum(generator, nb_modes);
    if (push < turn_on)
      for (UInt component : zeroed)
        for (UInt i = 0; i < 2 * nb_modes; ++i)
          spectrum[2 * component * nb_modes + i] = (i % 3 == 0) ? -0. : 0.;
    return spectrum;
  }
};

struct SkipMode {
  explicit SkipMode(bool on) : saved(Engine::skip_zero_inputs) { Engine::skip_zero_inputs = on; }
  ~SkipMode() { Engine::skip_zero_inputs = saved; }
  bool saved;
};

ModeSet modesOfAPlane(bool rotation_free) {
  ModeSet modes;
  std::vector<UInt> targets = {1, 2, B - 1, B, B + 1, 37, 300};
  Real angle = 0.3;
  for (UInt N : targets) {
    if (rotation_free)
      modes.addExact(N, 1., 0.);
    else
      modes.add(N, angle);
    angle += 1.1;
  }
  modes.finish();
  return modes;
}

// Outputs of every push with or without skipping
std::vector<std::vector<Real>> runZeroed(const ModeSet & modes, const ZeroedSpectra & data,
                                          UInt nb_pushes, bool skip) {
  SkipMode mode(skip);
  Engine engine(makeKernels(modes), modes.lengths, modes.c, modes.s);
  std::mt19937_64 generator(21);
  std::vector<std::vector<Real>> outputs;
  for (UInt p = 0; p < nb_pushes; ++p) {
    push(engine, data(generator, modes.size(), p));
    outputs.push_back(allOutputs(engine));
  }
  return outputs;
}
} // namespace

/* -------------------------------------------------------------------------- */
TEST(ModalConvolutionEngine, ZeroInputsSkippedBitwise) {
  struct Scenario {
    bool rotation_free;
    std::vector<UInt> zeroed;
  };
  const std::vector<Scenario> scenarios = {
      {true, {2}},     // 2D in-plane: u3 = 0, uT skipped
      {true, {0, 1}},  // 2D anti-plane: u1 = u2 = 0, uL and u2 skipped
      {false, {1}},    // u2 = 0 in 3D
      {false, {2}},    // u3 = 0 in 3D: rotated inputs mix u1 in, nothing skipped
      {false, {0, 2}}}; // u1 = u3 = 0 in 3D: uL and uT skipped
  for (const Scenario & scenario : scenarios) {
    const ModeSet modes = modesOfAPlane(scenario.rotation_free);
    // the input becomes nonzero at every phase of the first blocks, or never
    std::vector<UInt> turn_ons;
    for (UInt k = 0; k <= 3 * B + 1; ++k)
      turn_ons.push_back(k);
    turn_ons.push_back(modes.maxLength() + B / 2);
    turn_ons.push_back(std::numeric_limits<UInt>::max());
    for (UInt turn_on : turn_ons) {
      const ZeroedSpectra data{scenario.zeroed, turn_on};
      const UInt nb_pushes = std::min<UInt>(turn_on, modes.maxLength()) + 2 * B + 3;
      const auto skipped = runZeroed(modes, data, nb_pushes, true);
      const auto computed = runZeroed(modes, data, nb_pushes, false);
      for (UInt p = 0; p < nb_pushes; ++p) {
        ASSERT_TRUE(bitwiseEqual(skipped[p], computed[p]))
            << "zeroed " << scenario.zeroed[0] << ", turn on "
            << turn_on << ", push " << p + 1;
      }
    }
  }
}

/* -------------------------------------------------------------------------- */
TEST(ModalConvolutionEngine, ZeroInputsRestartBitwise) {
  // u3 = 0 in a 2D-like engine until push turn_on; pause at every push count
  // around it: the restarted engine finds the flags again from the history
  const ModeSet modes = modesOfAPlane(true);
  const UInt turn_on = 2 * B + 5;
  const ZeroedSpectra data{{2}, turn_on};
  const UInt nb_continued = 2 * B + 1;
  const UInt last_pause = modes.maxLength() + turn_on + B;
  std::mt19937_64 generator(21);
  std::vector<std::vector<Real>> spectra, outputs;
  {
    Engine reference(makeKernels(modes), modes.lengths, modes.c, modes.s);
    for (UInt p = 0; p < last_pause + nb_continued; ++p) {
      spectra.push_back(data(generator, modes.size(), p));
      push(reference, spectra.back());
      outputs.push_back(allOutputs(reference));
    }
  }
  const std::string file = "engine_restart_zero_inputs.cra";
  std::vector<UInt> pauses;
  for (UInt pause = 0; pause <= turn_on + 2 * B; ++pause)
    pauses.push_back(pause);
  for (UInt pause = modes.maxLength(); pause <= last_pause; ++pause)
    pauses.push_back(pause);
  for (UInt pause : pauses) {
    Engine paused(makeKernels(modes), modes.lengths, modes.c, modes.s);
    for (UInt p = 0; p < pause; ++p)
      push(paused, spectra[p]);
    paused.writeRestart(file);
    Engine restarted(makeKernels(modes), modes.lengths, modes.c, modes.s);
    restarted.readRestart(file);
    if (pause > 0)
      EXPECT_TRUE(bitwiseEqual(allOutputs(restarted), outputs[pause - 1])) << "pause " << pause;
    for (UInt p = pause; p < pause + nb_continued; ++p) {
      push(restarted, spectra[p]);
      ASSERT_TRUE(bitwiseEqual(allOutputs(restarted), outputs[p]))
          << "pause " << pause << ", push " << p + 1;
    }
  }
  std::remove(file.c_str());
}

/* -------------------------------------------------------------------------- */
namespace {
// The mirror image of a spectrum laid out [component][mode][re|im]: u1 and u3
// with the opposite sign or the same zero, u2 the same
std::vector<Real> mirrorImage(const std::vector<Real> & spectrum) {
  std::vector<Real> mirrored(spectrum);
  const Idx n = spectrum.size() / 3;
  for (Idx i = 0; i < n; ++i) {
    mirrored[i] = Engine::mirroredAlongInterface(spectrum[i]);
    mirrored[2 * n + i] = Engine::mirroredAlongInterface(spectrum[2 * n + i]);
  }
  return mirrored;
}

// The mirror image of the outputs of allOutputs: the convolutions of uL and
// uT mirrored, those of u2 the same
std::vector<Real> mirrorImageOfOutputs(const std::vector<Real> & outputs) {
  std::vector<Real> mirrored(outputs);
  for (Idx i = 0; i < (Idx)outputs.size(); ++i) {
    const UInt conv = (i / 2) % Engine::nb_convolutions;
    if (conv != Engine::_h12_u2 && conv != Engine::_h22_u2)
      mirrored[i] = Engine::mirroredAlongInterface(outputs[i]);
  }
  return mirrored;
}

// Random spectra with exact zeros of both signs in every component, and u2
// exactly zero for the first pushes, as with the rate and state law
std::vector<Real> spectrumWithZeros(std::mt19937_64 & generator, UInt nb_modes, UInt push) {
  std::vector<Real> spectrum = randomSpectrum(generator, nb_modes);
  for (Idx i = 0; i < (Idx)spectrum.size(); ++i)
    if (i % 7 == push % 7)
      spectrum[i] = (i % 2) ? -0. : 0.;
  if (push < 3 * B)
    for (UInt i = 0; i < 2 * nb_modes; ++i)
      spectrum[2 * nb_modes + i] = 0.;
  return spectrum;
}

// The mirror image of a spectrum in which, every third push, one zero of
// each component has the other sign, as the FFT sometimes gives
std::vector<Real> mirrorImageWithZerosOfOtherSign(const std::vector<Real> & spectrum, UInt push) {
  std::vector<Real> mirrored = mirrorImage(spectrum);
  if (push % 3 != 1)
    return mirrored;
  const Idx n = spectrum.size() / 3;
  for (UInt component = 0; component < 3; ++component)
    for (Idx i = 0; i < n; ++i)
      if (mirrored[component * n + i] == 0) {
        mirrored[component * n + i] = -mirrored[component * n + i];
        break;
      }
  return mirrored;
}

// The same restart file up to the signs of exact zeros: every other value
// bit for bit, and the same number of pushes
bool sameUpToSignsOfZeros(const std::string & a, const std::string & b) {
  const RestartFile x = readFile(a), y = readFile(b);
  if (x.step != y.step || x.values.size() != y.values.size())
    return false;
  for (Idx i = 0; i < (Idx)x.values.size(); ++i) {
    const bool both_zero = (x.values[i] == 0) && (y.values[i] == 0);
    if (!both_zero && std::memcmp(&x.values[i], &y.values[i], sizeof(Real)) != 0)
      return false;
  }
  return true;
}
} // namespace

/* -------------------------------------------------------------------------- */
// An engine fed with the mirror image of every sample of another, some zeros
// with the other sign, computes the mirror image of its outputs, bit for bit;
// setToMirrorImageOf at any push gives an engine that continues as the one
// fed from the start, whose restart file differs only in signs of zeros
/* -------------------------------------------------------------------------- */
TEST(ModalConvolutionEngine, MirrorImageBitwise) {
  const ModeSet modes = standardModes();
  auto kernels = makeKernels(modes);
  Engine top(kernels, modes.lengths, modes.c, modes.s);
  Engine bottom(kernels, modes.lengths, modes.c, modes.s);
  std::mt19937_64 generator(5);
  std::vector<std::vector<Real>> spectra;
  const UInt nb_pushes = modes.maxLength() + 3 * B;
  for (UInt p = 0; p < nb_pushes; ++p)
    spectra.push_back(spectrumWithZeros(generator, modes.size(), p));

  const UInt nb_continued = B + 3;
  for (UInt p = 0; p < nb_pushes; ++p) {
    // An engine created now as the mirror image of the top one
    Engine copy(kernels, modes.lengths, modes.c, modes.s);
    copy.setToMirrorImageOf(top);
    ASSERT_EQ(copy.getNbPushes(), bottom.getNbPushes());
    if (p % 5 == 0 || p < 2 * B) {
      copy.writeRestart("engine_mirror_copy.cra");
      bottom.writeRestart("engine_mirror_bottom.cra");
      ASSERT_TRUE(sameUpToSignsOfZeros("engine_mirror_copy.cra", "engine_mirror_bottom.cra"))
        << "copy made after push " << p;
      // continue the copy and a scratch replay of the bottom engine side by side
      Engine replay(kernels, modes.lengths, modes.c, modes.s);
      for (UInt q = 0; q < p; ++q)
        push(replay, mirrorImageWithZerosOfOtherSign(spectra[q], q));
      for (UInt q = p; q < std::min(nb_pushes, p + nb_continued); ++q) {
        const std::vector<Real> mirrored = mirrorImageWithZerosOfOtherSign(spectra[q], q);
        push(copy, mirrored);
        push(replay, mirrored);
        ASSERT_TRUE(bitwiseEqual(allOutputs(copy), allOutputs(replay)))
          << "copy made after push " << p << ", push " << q + 1;
      }
    }

    push(top, spectra[p]);
    push(bottom, mirrorImageWithZerosOfOtherSign(spectra[p], p));
    ASSERT_TRUE(bitwiseEqual(allOutputs(bottom), mirrorImageOfOutputs(allOutputs(top))))
      << "push " << p + 1;
  }
  std::remove("engine_mirror_copy.cra");
  std::remove("engine_mirror_bottom.cra");
}
/* -------------------------------------------------------------------------- */
// The history in single precision (CRACKLET_SINGLE_PRECISION_HISTORY)
TEST(ModalConvolutionEngine, StorageRoundingWithinItsBound) {
  const Real storage_roundoff = std::numeric_limits<Engine::HistoryValue>::epsilon() / 2;
  ModeSet modes = standardModes();
  auto kernels = makeKernels(modes);
  Engine engine(kernels, modes.lengths, modes.c, modes.s);
  auto manager = makeManager(modes);
  std::mt19937_64 generator(43);
  const UInt nb_pushes = modes.maxLength() + 3 * B + 5;
  for (UInt p = 1; p <= nb_pushes; ++p) {
    std::vector<Real> spectrum = randomSpectrum(generator, modes.size());
    push(engine, spectrum);
    manager->storeFields(spectrum.data());
    if (p <= 2 * B + 3 || p % 11 == 0 || p == nb_pushes)
      expectMatchesManager(engine, *manager, modes, *kernels, p, "push " + std::to_string(p),
                          1e-13 + storage_roundoff);
    if (::testing::Test::HasFailure())
      return;
  }
}

TEST(ModalConvolutionEngine, PushRoundsEachSampleOnce) {
  RestartDirectory directory("engine_push_rounding");
  ModeSet modes = standardModes();
  Engine from_raw(makeKernels(modes), modes.lengths, modes.c, modes.s);
  Engine from_rounded(makeKernels(modes), modes.lengths, modes.c, modes.s);
  std::mt19937_64 generator(21);
  // Ends inside a block, so that the file also takes samples from the block buffer
  const UInt nb_pushes = modes.maxLength() + B + 3;
  for (UInt p = 1; p <= nb_pushes; ++p) {
    std::vector<Real> spectrum = randomSpectrum(generator, modes.size());
    push(from_raw, spectrum);
    push(from_rounded, asStored(spectrum));
    ASSERT_TRUE(bitwiseEqual(allOutputs(from_raw), allOutputs(from_rounded))) << "push " << p;
  }
  from_raw.writeRestart(directory.managerFile(0));
  from_rounded.writeRestart(directory.managerFile(1));
  EXPECT_EQ(fileBytes(directory.managerFile(0)), fileBytes(directory.managerFile(1)));
  const RestartFile content = readFile(directory.managerFile(0));
  for (Real value : content.values)
    ASSERT_EQ(Real(Engine::HistoryValue(value)), value);
}

TEST(ModalConvolutionEngine, RestartFromDoubleFileRoundsOnRead) {
  RestartDirectory directory("engine_restart_double_file");
  ModeSet modes = standardModes();
  for (UInt pause : {B + 3, 2 * B, modes.maxLength() + 5}) {
    std::mt19937_64 generator(31);
    auto manager = makeManager(modes);
    Engine reference(makeKernels(modes), modes.lengths, modes.c, modes.s);
    for (UInt p = 0; p < pause; ++p) {
      std::vector<Real> spectrum = randomSpectrum(generator, modes.size());
      manager->storeFields(spectrum.data());
      push(reference, asStored(spectrum));
    }
    manager->restart(0, true);
    Engine restarted(makeKernels(modes), modes.lengths, modes.c, modes.s);
    EXPECT_EQ(restarted.readRestart(directory.managerFile(0)), pause);
    ASSERT_TRUE(bitwiseEqual(allOutputs(restarted), allOutputs(reference))) << "pause " << pause;
    for (UInt p = 0; p < 2 * B + 1; ++p) {
      std::vector<Real> spectrum = randomSpectrum(generator, modes.size());
      push(restarted, spectrum);
      push(reference, spectrum);
      ASSERT_TRUE(bitwiseEqual(allOutputs(restarted), allOutputs(reference)))
        << "pause " << pause << ", push " << p;
    }
  }
}
