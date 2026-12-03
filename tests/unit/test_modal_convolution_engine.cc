/* Unit tests of ModalConvolutionEngine against the legacy SpectralConvolutionManager,
 * which stays the reference implementation of the history convolutions. */
#include <gtest/gtest.h>
#include "modal_convolution_engine.hh"
#include "preintegrated_kernels.hh"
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

// A smooth kernel, different for each kernel id, that remembers the largest
// argument it was evaluated at
struct TestKernel : public ConvolutionManager::KernelFunctor {
  TestKernel(Real a, Real b, Real * max_tau = nullptr) : a(a), b(b), max_tau(max_tau) {}
  Real operator()(Real tau) override {
    if (max_tau)
      *max_tau = std::max(*max_tau, tau);
    return std::cos(a * tau) * std::exp(-b * tau) + 0.1 * a;
  }
  Real a, b;
  Real * max_tau;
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

std::shared_ptr<PreintegratedKernels> makeKernels(const ModeSet & modes, Real * max_tau = nullptr) {
  auto kernels = std::make_shared<PreintegratedKernels>(modes.dx, modes.modal_numbers,
                                                        modes.lengths, Engine::nb_kernels, 0);
  for (UInt k = 0; k < Engine::nb_kernels; ++k)
    kernels->setFunctor(k, std::make_unique<TestKernel>(kernel_a[k], kernel_b[k], max_tau));
  return kernels;
}

std::unique_ptr<SpectralConvolutionManager> makeLegacy(ModeSet & modes) {
  auto legacy = std::make_unique<SpectralConvolutionManager>(modes.dx, modes.modal_numbers, 3,
                                                             Engine::nb_kernels);
  legacy->init(modes.time_cut, modes.nb_time_steps, false);
  for (UInt k = 0; k < Engine::nb_kernels; ++k)
    *legacy->getKernelFunctor(k) = new TestKernel(kernel_a[k], kernel_b[k]);
  return legacy;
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
// these values, the legacy manager (which stores doubles) holds exactly the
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

bool bitwiseEqual(const std::vector<Real> & a, const std::vector<Real> & b) {
  return a.size() == b.size() &&
         std::memcmp(a.data(), b.data(), a.size() * sizeof(Real)) == 0;
}

// Compare the engine with the rotated combination of the legacy Cartesian
// convolutions, within relative_tolerance times the largest possible sum
void expectMatchesLegacy(const Engine & engine, SpectralConvolutionManager & legacy,
                         const ModeSet & modes, const PreintegratedKernels & kernels,
                         UInt nb_pushes, const std::string & where,
                         Real relative_tolerance = 1e-13) {
  const UInt M = modes.size();
  // legacy[field][kernel] = [mode][re|im]
  std::vector<Real> conv[3][4];
  for (UInt f = 0; f < 3; ++f) {
    for (UInt k = 0; k < 4; ++k) {
      conv[f][k].resize(2 * M);
      legacy.computeConvolution(conv[f][k].data(), f, k);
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

// Directory for restart files, and the legacy file name convention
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
  std::string legacyFile(UInt side) const {
    return "./" + name + "/restart_U_" + std::to_string(side) + ".cra";
  }
  std::string name, saved_output, saved_restart;
};

// Run a test with the block buffer used by every mode longer than a block, and
// with no block buffer at all: the engines of these tests have few modes, so
// without forcing it they would only test the second path
struct BlockBufferMode {
  explicit BlockBufferMode(bool on) : saved(Engine::min_modes_for_block_buffer) {
    Engine::min_modes_for_block_buffer = on ? 0 : std::numeric_limits<UInt>::max();
  }
  ~BlockBufferMode() { Engine::min_modes_for_block_buffer = saved; }
  UInt saved;
};

} // namespace

/* -------------------------------------------------------------------------- */
TEST(ModalConvolutionEngine, HistoryLengthsAsLegacy) {
  ModeSet modes = standardModes();
  std::vector<UInt> expected = {1, 2, B - 1, B, B + 1, 2 * B + 3, 37, 300,
                                2 * Engine::lag_tile + 37, B + 1, 37, 37, 37};
  EXPECT_EQ(modes.lengths, expected);
  // nb_time_steps caps the length
  std::vector<UInt> capped = Engine::historyLengths(modes.time_cut, 20, modes.dx, modes.modal_numbers);
  for (UInt mode = 0; mode < modes.size(); ++mode)
    EXPECT_EQ(capped[mode], std::min(20u, expected[mode]));
}

/* -------------------------------------------------------------------------- */
// historyLengths gives upstream's lengths for every input on which upstream's
// expression is defined, and stops with a message on the others.
namespace {
// Upstream's expression (SpectralConvolutionManager::init). Returns false where
// its conversion to UInt is undefined: quotients outside (-1, 2^32), NaN
bool upstreamHistoryLength(Real time_cut, UInt nb_time_steps, Real dx, Real modal_number,
                           UInt & length) {
  if (nb_time_steps == 0)
    nb_time_steps = std::numeric_limits<UInt>::max();
  const Real steps_in_cut = time_cut / (dx * modal_number);
  if (!((steps_in_cut > -1.) && (steps_in_cut < 4294967296.)))
    return false;
  length = std::min(nb_time_steps, (UInt)steps_in_cut - 1);
  return true;
}

// Quotients time_cut/(dx*modal_number) to aim at: every integer up to 300 and
// powers of two up to 2^32 with their floating-point neighbours, values just
// below 2^32, and log-uniform random values between 1e-3 and 2^32
std::vector<Real> quotientTargets() {
  std::vector<Real> targets = {0., -0., 0.25, 0.5, 0.999};
  auto addWithNeighbours = [&targets](Real q) {
    targets.push_back(q);
    targets.push_back(std::nextafter(q, 0.));
    targets.push_back(std::nextafter(q, 1e300));
  };
  for (UInt k = 1; k <= 300; ++k)
    addWithNeighbours(k);
  for (int e = 1; e <= 32; ++e) {
    addWithNeighbours(std::ldexp(1., e));
    addWithNeighbours(std::ldexp(1., e) + 1);
    addWithNeighbours(std::ldexp(1., e) - 1);
  }
  for (Real q : {4294967295.5, 4294967294.9, 3.3e5})
    addWithNeighbours(q);
  std::mt19937_64 generator(2024);
  std::uniform_real_distribution<Real> exponent(std::log(1e-3), std::log(4294967296.));
  for (UInt i = 0; i < 20000; ++i)
    targets.push_back(std::exp(exponent(generator)));
  return targets;
}
} // namespace

TEST(ModalConvolutionEngine, HistoryLengthsEqualToUpstreamWhereDefined) {
  const std::vector<UInt> nb_time_steps = {0, 1, 2, 3, 10, 1000, 65535, 1u << 31,
                                           std::numeric_limits<UInt>::max() - 1,
                                           std::numeric_limits<UInt>::max()};
  std::mt19937_64 generator(7);
  std::uniform_real_distribution<Real> scale(-30., 30.);
  UInt nb_compared = 0, nb_below_one_step = 0, nb_above_2_31 = 0;
  for (Real target : quotientTargets()) {
    // The same quotient from inputs of different sizes: exact (dx = modal number = 1),
    // a power-of-two step, and random cut-off and step
    const Real dx_random = std::exp2(scale(generator));
    const Real cut_random = std::exp2(scale(generator));
    const std::array<std::array<Real, 3>, 3> inputs = {{
        {target, 1., 1.},
        {target, 0.0078125, 128.},
        {cut_random, dx_random, cut_random / (dx_random * target)},
    }};
    for (const auto & input : inputs) {
      const Real time_cut = input[0], dx = input[1], modal_number = input[2];
      for (UInt nb : nb_time_steps) {
        UInt expected;
        if (!upstreamHistoryLength(time_cut, nb, dx, modal_number, expected))
          continue;
        // Upstream lengths of 0 and UINT_MAX stop (see HistoryLengthsStopOnInvalidInput)
        if ((expected == 0) || (expected == std::numeric_limits<UInt>::max()))
          continue;
        // Negative quotients above -1 were defined upstream and acted as a cut
        // shorter than one step; a negative cut-off, step or modal number now stops
        if (time_cut / (dx * modal_number) < 0)
          continue;
        const std::vector<UInt> lengths = Engine::historyLengths(time_cut, nb, dx, {modal_number});
        ASSERT_EQ(lengths.size(), 1u);
        ASSERT_EQ(lengths[0], expected) << "time_cut " << time_cut << " dx " << dx
                                        << " modal number " << modal_number << " nb_time_steps " << nb;
        ++nb_compared;
        const Real quotient = time_cut / (dx * modal_number);
        nb_below_one_step += (quotient < 1);
        nb_above_2_31 += (quotient >= 2147483648.);
      }
    }
  }
  EXPECT_GT(nb_compared, 400000u);
  EXPECT_GT(nb_below_one_step, 50u);
  EXPECT_GT(nb_above_2_31, 1000u);
}

TEST(ModalConvolutionEngine, HistoryLengthsCappedForVeryLongCuts) {
  // Clang's float-cast-overflow sanitizer flagged upstream's expression here
  EXPECT_EQ(Engine::historyLengths(4294967296., 10, 1., {1.}), std::vector<UInt>{10});
  EXPECT_EQ(Engine::historyLengths(1e300, 7, 1., {1e-5, 1., 1e5}), (std::vector<UInt>{7, 7, 7}));
  // The quotient is above 2^32 for the first mode only
  EXPECT_EQ(Engine::historyLengths(1e10, 1u << 31, 1., {1., 10., 1e7}),
            (std::vector<UInt>{1u << 31, 999999999, 999}));
}

TEST(ModalConvolutionEngine, HistoryLengthsStopOnInvalidInput) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  const Real nan = std::numeric_limits<Real>::quiet_NaN();
  const Real inf = std::numeric_limits<Real>::infinity();
  EXPECT_DEATH(Engine::historyLengths(0., 10, 1., {0.}), "must be a finite non-negative number");
  EXPECT_DEATH(Engine::historyLengths(1., 10, 0., {1.}), "must be a finite non-negative number");
  EXPECT_DEATH(Engine::historyLengths(nan, 10, 1., {1.}), "must be a finite non-negative number");
  EXPECT_DEATH(Engine::historyLengths(inf, 10, 1., {1.}), "must be a finite non-negative number");
  EXPECT_DEATH(Engine::historyLengths(-1e10, 10, 1., {1.}), "must be a finite non-negative number");
  EXPECT_DEATH(Engine::historyLengths(-0.5, 10, 1., {1.}), "must be a finite non-negative number");
  EXPECT_DEATH(Engine::historyLengths(1., 10, -0.1, {1.}), "must be a finite non-negative number");
  EXPECT_DEATH(Engine::historyLengths(1., 10, 0.1, {1., -1.}), "must be a finite non-negative number");
  // Unknown number of time steps and a cut too long to count in a UInt
  EXPECT_DEATH(Engine::historyLengths(8589934592., 0, 1., {1.}), "keeps more time steps of history");
  // Upstream's own failure cases, unchanged: no history, and an unbounded one
  EXPECT_DEATH(Engine::historyLengths(1.5, 10, 1., {1.}), "it keeps no history");
  EXPECT_DEATH(Engine::historyLengths(0.5, 0, 1., {1.}), "it keeps an unbounded history");
}

/* -------------------------------------------------------------------------- */
TEST(ModalConvolutionEngine, KernelRowsBitwiseEqualToUpstreamExpression) {
  ModeSet modes = standardModes();
  Real max_tau = 0;
  auto kernels = makeKernels(modes, &max_tau);
  kernels->extendTo(modes.maxLength() + 3 * B);
  for (UInt mode = 0; mode < modes.size(); ++mode) {
    const Real alpha = modes.modal_numbers[mode];
    for (UInt k = 0; k < 4; ++k) {
      TestKernel f(kernel_a[k], kernel_b[k]);
      for (UInt i = 0; i < modes.lengths[mode]; ++i) {
        // ConvolutionManager::preintegrateKernel
        Real tau = (Real)i * modes.dx * alpha;
        Real k_tau = f(tau);
        Real next = ((Real)i + 1) * modes.dx * alpha;
        Real k_next = f(next);
        Real expected = 0.5 * (k_tau + k_next) * modes.dx * alpha;
        ASSERT_EQ(kernels->row(k, mode)[i], expected) << "mode " << mode << " kernel " << k << " entry " << i;
      }
    }
  }
  // The functor is never evaluated past the end point of the last entry of a row
  Real largest_end = 0;
  for (UInt mode = 0; mode < modes.size(); ++mode)
    largest_end = std::max(largest_end, (Real)modes.lengths[mode] * modes.dx * modes.modal_numbers[mode]);
  EXPECT_LE(max_tau, largest_end * (1 + 1e-15));
}

/* -------------------------------------------------------------------------- */
TEST(ModalConvolutionEngine, MatchesLegacyManager) {
  for (bool block_buffer : {true, false}) {
    BlockBufferMode mode(block_buffer);
    SCOPED_TRACE(block_buffer ? "with block buffer" : "without block buffer");
    ModeSet modes = standardModes();
    auto kernels = makeKernels(modes);
    Engine engine(kernels, modes.lengths, modes.c, modes.s);
    auto legacy = makeLegacy(modes);
    std::mt19937_64 generator(42);

    // No push yet: every convolution is zero
    for (UInt mode = 0; mode < modes.size(); ++mode)
      for (UInt conv = 0; conv < Engine::nb_convolutions; ++conv)
        EXPECT_EQ(engine.convolution(mode, Engine::Convolution(conv)), std::complex<Real>(0., 0.));

    // Long enough to wrap the longest ring, and every block phase many times
    const UInt nb_pushes = modes.maxLength() + 3 * B + 5;
    for (UInt p = 1; p <= nb_pushes; ++p) {
      std::vector<Real> spectrum = randomSpectrum(generator, modes.size());
      engine.push(spectrum.data());
      legacy->storeFields(asStored(spectrum).data());
      ASSERT_EQ(engine.getNbPushes(), p);
      // Checking every step of the long run would be slow: check densely at the
      // start, around the ring wraps of the short modes and near the end
      if (p <= 4 * B + 3 || p % 7 == 0 || p + 2 * B >= nb_pushes)
        expectMatchesLegacy(engine, *legacy, modes, *kernels, p, "push " + std::to_string(p));
      if (::testing::Test::HasFailure())
        return;
    }
  }
}

/* -------------------------------------------------------------------------- */
// Against the legacy manager given the unrounded samples, the engine differs
// only by the rounding of the stored samples: at most the unit roundoff of
// HistoryValue (2^-24 for float, 2^-53 for double) times the largest possible
// sum, plus the roundoff of the sums. Both builds pass with that bound; in the
// single-precision build, a bound of 1e-13 alone fails.
TEST(ModalConvolutionEngine, StorageRoundingWithinItsBound) {
  const Real storage_roundoff = std::numeric_limits<Engine::HistoryValue>::epsilon() / 2;
  for (bool block_buffer : {true, false}) {
    BlockBufferMode mode(block_buffer);
    SCOPED_TRACE(block_buffer ? "with block buffer" : "without block buffer");
    ModeSet modes = standardModes();
    auto kernels = makeKernels(modes);
    Engine engine(kernels, modes.lengths, modes.c, modes.s);
    auto legacy = makeLegacy(modes);
    std::mt19937_64 generator(43);
    const UInt nb_pushes = modes.maxLength() + 3 * B + 5;
    for (UInt p = 1; p <= nb_pushes; ++p) {
      std::vector<Real> spectrum = randomSpectrum(generator, modes.size());
      engine.push(spectrum.data());
      legacy->storeFields(spectrum.data());
      if (p <= 2 * B + 3 || p % 11 == 0 || p == nb_pushes)
        expectMatchesLegacy(engine, *legacy, modes, *kernels, p, "push " + std::to_string(p),
                            1e-13 + storage_roundoff);
      if (::testing::Test::HasFailure())
        return;
    }
  }
}

/* -------------------------------------------------------------------------- */
// Each sample is rounded to HistoryValue once, when it is pushed: an engine
// given samples that are already rounded gives the same bits and writes the
// same restart file, and every value of that file is a HistoryValue. In the
// default build the rounding is the identity.
TEST(ModalConvolutionEngine, PushRoundsEachSampleOnce) {
  for (bool block_buffer : {true, false}) {
    BlockBufferMode mode(block_buffer);
    SCOPED_TRACE(block_buffer ? "with block buffer" : "without block buffer");
    RestartDirectory directory("engine_push_rounding");
    ModeSet modes = standardModes();
    Engine from_raw(makeKernels(modes), modes.lengths, modes.c, modes.s);
    Engine from_rounded(makeKernels(modes), modes.lengths, modes.c, modes.s);
    std::mt19937_64 generator(21);
    // Ends inside a block, so that the file also takes samples from the block buffer
    const UInt nb_pushes = modes.maxLength() + B + 3;
    for (UInt p = 1; p <= nb_pushes; ++p) {
      std::vector<Real> spectrum = randomSpectrum(generator, modes.size());
      from_raw.push(spectrum.data());
      from_rounded.push(asStored(spectrum).data());
      ASSERT_TRUE(bitwiseEqual(allOutputs(from_raw), allOutputs(from_rounded))) << "push " << p;
    }
    from_raw.writeRestart(directory.legacyFile(0));
    from_rounded.writeRestart(directory.legacyFile(1));
    EXPECT_EQ(fileBytes(directory.legacyFile(0)), fileBytes(directory.legacyFile(1)));
    const RestartFile content = readFile(directory.legacyFile(0));
    for (Real value : content.values)
      ASSERT_EQ(Real(Engine::HistoryValue(value)), value);
  }
}

/* -------------------------------------------------------------------------- */
// A restart file of unrounded doubles (written here by the legacy manager, as
// upstream or a default build would) is rounded as it is read: the engine
// continues bit for bit like one that received the rounded samples from the
// start. In the default build this is the restart compatibility with the
// legacy manager.
TEST(ModalConvolutionEngine, RestartFromDoubleFileRoundsOnRead) {
  for (bool block_buffer : {true, false}) {
    BlockBufferMode mode(block_buffer);
    SCOPED_TRACE(block_buffer ? "with block buffer" : "without block buffer");
    RestartDirectory directory("engine_restart_double_file");
    ModeSet modes = standardModes();
    for (UInt pause : {B + 3, 2 * B, modes.maxLength() + 5}) {
      std::mt19937_64 generator(31);
      auto legacy = makeLegacy(modes);
      Engine reference(makeKernels(modes), modes.lengths, modes.c, modes.s);
      for (UInt p = 0; p < pause; ++p) {
        std::vector<Real> spectrum = randomSpectrum(generator, modes.size());
        legacy->storeFields(spectrum.data());
        reference.push(asStored(spectrum).data());
      }
      legacy->restart(0, true);
      Engine restarted(makeKernels(modes), modes.lengths, modes.c, modes.s);
      EXPECT_EQ(restarted.readRestart(directory.legacyFile(0)), pause);
      ASSERT_TRUE(bitwiseEqual(allOutputs(restarted), allOutputs(reference))) << "pause " << pause;
      for (UInt p = 0; p < 2 * B + 1; ++p) {
        std::vector<Real> spectrum = randomSpectrum(generator, modes.size());
        restarted.push(spectrum.data());
        reference.push(spectrum.data());
        ASSERT_TRUE(bitwiseEqual(allOutputs(restarted), allOutputs(reference)))
          << "pause " << pause << ", push " << p;
      }
    }
  }
}

/* -------------------------------------------------------------------------- */
TEST(ModalConvolutionEngine, ReadingDoesNotChangeResults) {
  for (bool block_buffer : {true, false}) {
    BlockBufferMode mode(block_buffer);
    SCOPED_TRACE(block_buffer ? "with block buffer" : "without block buffer");
    ModeSet modes = standardModes();
    Engine engine(makeKernels(modes), modes.lengths, modes.c, modes.s);
    std::mt19937_64 generator(7);
    for (UInt p = 0; p < 2 * B + 3; ++p) {
      std::vector<Real> spectrum = randomSpectrum(generator, modes.size());
      engine.push(spectrum.data());
      std::vector<Real> first = allOutputs(engine);
      std::vector<Real> second = allOutputs(engine);
      EXPECT_TRUE(bitwiseEqual(first, second));
    }
  }
}

/* -------------------------------------------------------------------------- */
TEST(ModalConvolutionEngine, ThreadCountInvariance) {
  for (bool block_buffer : {true, false}) {
    BlockBufferMode mode(block_buffer);
    SCOPED_TRACE(block_buffer ? "with block buffer" : "without block buffer");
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
        engine.push(spectrum.data());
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
}

/* -------------------------------------------------------------------------- */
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
    reference.push(spectra.back().data());
    outputs.push_back(allOutputs(reference));
  }

  for (UInt pause : pauses) {
    Engine paused(makeKernels(modes), modes.lengths, modes.c, modes.s);
    for (UInt p = 0; p < pause; ++p)
      paused.push(spectra[p].data());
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
      restarted.push(spectra[p].data());
      ASSERT_TRUE(bitwiseEqual(allOutputs(restarted), outputs[p]))
        << "pause " << pause << ", push " << p + 1;
    }
  }
  std::remove(file.c_str());
}

// Every number of pushes from 0 to past the longest ring
TEST(ModalConvolutionEngine, RestartContinuesBitwise) {
  for (bool block_buffer : {true, false}) {
    BlockBufferMode mode(block_buffer);
    SCOPED_TRACE(block_buffer ? "with block buffer" : "without block buffer");
    ModeSet modes;
    for (UInt N : {1u, 2u, B - 1, B, B + 1, 3 * B + 5, 40u})
      modes.add(N, 0.37 * N);
    modes.finish();
    std::vector<UInt> pauses;
    for (UInt pause = 0; pause <= modes.maxLength() + 2 * B; ++pause)
      pauses.push_back(pause);
    expectRestartContinuesBitwise(modes, pauses, "engine_restart_bitwise.cra");
  }
}

// Rings longer than one sweep tile: every block phase around the first and
// the second wrap of the rings
TEST(ModalConvolutionEngine, RestartContinuesBitwiseMultiTileRings) {
  for (bool block_buffer : {true, false}) {
    BlockBufferMode mode(block_buffer);
    SCOPED_TRACE(block_buffer ? "with block buffer" : "without block buffer");
    ModeSet modes;
    for (UInt N : {Engine::lag_tile + 1, 2 * Engine::lag_tile + 37})
      modes.add(N, 0.37 * N);
    modes.finish();
    std::vector<UInt> pauses;
    for (UInt N : modes.lengths)
      for (UInt wrap : {N, 2 * N})
        for (UInt pause = wrap - B; pause <= wrap + B; ++pause)
          pauses.push_back(pause);
    expectRestartContinuesBitwise(modes, pauses, "engine_restart_bitwise_multi_tile.cra");
  }
}

/* -------------------------------------------------------------------------- */
// The kernel entries needed by a block are requested in 64 bits: a restart near
// the largest push count a restart file can store must still fill K[0].
TEST(ModalConvolutionEngine, KernelFillNearTheLargestPushCount) {
  for (bool block_buffer : {true, false}) {
    BlockBufferMode mode(block_buffer);
    SCOPED_TRACE(block_buffer ? "with block buffer" : "without block buffer");
    ModeSet modes;
    modes.addExact(1, 1., 0.);
    modes.finish();
    ASSERT_EQ(modes.lengths[0], 1u);
    // One slot, a non-zero displacement, and the first count whose block start
    // plus B wraps around in 32 bits
    const UInt step = 4294967281u;
    ASSERT_LT((UInt)(step - 1 + B), step); // block start + B wraps in 32 bits
    RestartFile content;
    content.values = {0.75, -0.25, 0.5, 0.125, -1.5, 2.0};
    content.step = step;
    const std::string file = "engine_restart_large_count.cra";
    writeFile(file, content);

    auto kernels = makeKernels(modes);
    Engine engine(kernels, modes.lengths, modes.c, modes.s);
    EXPECT_EQ(engine.readRestart(file), step);
    // Lag 0 only: K[0] times the sample (c = 1, s = 0, so uL = u1, uT = u3)
    TestKernel f(kernel_a[Engine::_h11], kernel_b[Engine::_h11]);
    const Real alpha = modes.modal_numbers[0];
    const Real K0 = 0.5 * (f((Real)0 * modes.dx * alpha) + f(((Real)0 + 1) * modes.dx * alpha)) * modes.dx * alpha;
    ASSERT_EQ(kernels->row(Engine::_h11, 0)[0], K0);
    EXPECT_EQ(engine.convolution(0, Engine::_h11_uL), std::complex<Real>(K0 * 0.75, K0 * -0.25));
    std::remove(file.c_str());
  }
}

/* -------------------------------------------------------------------------- */
// The engine writes the same bytes as the legacy manager, each reads the
// other's file, and both continue with the same results.
TEST(ModalConvolutionEngine, RestartFilesCompatibleWithLegacy) {
  for (bool block_buffer : {true, false}) {
    BlockBufferMode mode(block_buffer);
    SCOPED_TRACE(block_buffer ? "with block buffer" : "without block buffer");
    RestartDirectory directory("engine_restart_legacy");
    ModeSet modes = standardModes();
    std::mt19937_64 generator(5);

    for (UInt pause : {0u, 1u, B - 1, B + 3, 2 * B, modes.maxLength() + 5}) {
      auto kernels = makeKernels(modes);
      Engine engine(kernels, modes.lengths, modes.c, modes.s);
      auto legacy = makeLegacy(modes);
      std::vector<std::vector<Real>> continuation;
      for (UInt p = 0; p < pause; ++p) {
        std::vector<Real> spectrum = randomSpectrum(generator, modes.size());
        engine.push(spectrum.data());
        legacy->storeFields(asStored(spectrum).data());
      }
      for (UInt p = 0; p < 2 * B + 1; ++p)
        continuation.push_back(randomSpectrum(generator, modes.size()));

      // Same file, byte for byte
      legacy->restart(0, true);
      engine.writeRestart(directory.legacyFile(1));
      ASSERT_EQ(fileBytes(directory.legacyFile(0)), fileBytes(directory.legacyFile(1)))
        << "pause " << pause;

      // Engine continues from the legacy file, legacy from the engine's file
      auto engine_kernels = makeKernels(modes);
      Engine engine_from_legacy(engine_kernels, modes.lengths, modes.c, modes.s);
      EXPECT_EQ(engine_from_legacy.readRestart(directory.legacyFile(0)), pause);
      auto legacy_from_engine = makeLegacy(modes);
      EXPECT_EQ(legacy_from_engine->restart(1, false), pause);

      if (pause > 0)
        expectMatchesLegacy(engine_from_legacy, *legacy_from_engine, modes, *engine_kernels, pause,
                            "restart at " + std::to_string(pause));
      for (UInt p = 0; p < continuation.size(); ++p) {
        engine_from_legacy.push(continuation[p].data());
        legacy_from_engine->storeFields(asStored(continuation[p]).data());
        expectMatchesLegacy(engine_from_legacy, *legacy_from_engine, modes, *engine_kernels,
                            pause + p + 1, "restart at " + std::to_string(pause) + ", push " + std::to_string(p));
      }
      if (::testing::Test::HasFailure())
        return;
    }
  }
}

/* -------------------------------------------------------------------------- */
// Restart files are written and read in batches of rings: with rings that
// fill several batches per component, and one ring longer than a batch, the
// file is still the legacy manager's, byte for byte, a restart from it
// continues bitwise, and a file one value short is rejected.
TEST(ModalConvolutionEngine, RestartFilesInSeveralBatches) {
  RestartDirectory directory("engine_restart_batches");
  ModeSet modes;
  for (UInt i = 0; i < 300; ++i)
    modes.add(250 + i, 0.01 * i);
  modes.add(70000, 0.3); // 140000 values per component, more than one batch
  modes.add(B + 1, 1.2);
  modes.finish();
  const UInt pause = 2 * B + 5;
  std::mt19937_64 generator(13);
  std::vector<std::vector<Real>> spectra;
  for (UInt p = 0; p < pause + 2 * B + 1; ++p)
    spectra.push_back(randomSpectrum(generator, modes.size()));

  Engine reference(makeKernels(modes), modes.lengths, modes.c, modes.s);
  auto legacy = makeLegacy(modes);
  for (UInt p = 0; p < pause; ++p) {
    reference.push(spectra[p].data());
    legacy->storeFields(asStored(spectra[p]).data());
  }
  legacy->restart(0, true);
  reference.writeRestart(directory.legacyFile(1));
  ASSERT_EQ(fileBytes(directory.legacyFile(0)), fileBytes(directory.legacyFile(1)));

  Engine restarted(makeKernels(modes), modes.lengths, modes.c, modes.s);
  EXPECT_EQ(restarted.readRestart(directory.legacyFile(0)), pause);
  EXPECT_TRUE(bitwiseEqual(allOutputs(restarted), allOutputs(reference)));
  for (UInt p = pause; p < spectra.size(); ++p) {
    reference.push(spectra[p].data());
    restarted.push(spectra[p].data());
    ASSERT_TRUE(bitwiseEqual(allOutputs(restarted), allOutputs(reference))) << "push " << p + 1;
  }

  // The same file without its last value and the step count
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  std::vector<char> bytes = fileBytes(directory.legacyFile(0));
  bytes.resize(bytes.size() - sizeof(UInt) - sizeof(Real));
  const std::string short_file = directory.legacyFile(2);
  std::ofstream(short_file, std::ios::binary).write(bytes.data(), bytes.size());
  Engine from_short_file(makeKernels(modes), modes.lengths, modes.c, modes.s);
  EXPECT_DEATH(from_short_file.readRestart(short_file), "shorter than this model expects");
}

/* -------------------------------------------------------------------------- */
// A file of a 2D model loads into a 3D model as in SpectralConvolutionManager::restart:
// the 2D modes are the first modes of the 3D model, scaled by nz.
TEST(ModalConvolutionEngine, RestartFrom2dInto3d) {
  for (bool block_buffer : {true, false}) {
    BlockBufferMode mode(block_buffer);
    SCOPED_TRACE(block_buffer ? "with block buffer" : "without block buffer");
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
    auto legacy_2d = makeLegacy(modes_2d);
    for (UInt p = 0; p < pause; ++p) {
      std::vector<Real> spectrum = randomSpectrum(generator, modes_2d.size());
      legacy_2d->storeFields(asStored(spectrum).data());
    }
    legacy_2d->restart(0, true);

    auto kernels = makeKernels(modes_3d);
    Engine engine(kernels, modes_3d.lengths, modes_3d.c, modes_3d.s);
    EXPECT_EQ(engine.readRestart(directory.legacyFile(0), modes_2d.size(), nz), pause);
    auto legacy_3d = makeLegacy(modes_3d);
    EXPECT_EQ(legacy_3d->restart(0, false, {modes_2d.size() + 1, nz}), pause);

    // Same history: writing both gives the same bytes
    legacy_3d->restart(2, true);
    engine.writeRestart(directory.legacyFile(3));
    EXPECT_EQ(fileBytes(directory.legacyFile(2)), fileBytes(directory.legacyFile(3)));

    expectMatchesLegacy(engine, *legacy_3d, modes_3d, *kernels, pause, "after 2D restart");
    for (UInt p = 0; p < 2 * B + 1; ++p) {
      std::vector<Real> spectrum = randomSpectrum(generator, modes_3d.size());
      engine.push(spectrum.data());
      legacy_3d->storeFields(asStored(spectrum).data());
      expectMatchesLegacy(engine, *legacy_3d, modes_3d, *kernels, pause + p + 1,
                          "2D restart, push " + std::to_string(p));
    }
  }
}

/* -------------------------------------------------------------------------- */
// A restart file of a 3D model given to the 2D-into-3D import is longer than
// the import consumes: it is rejected instead of being read with the step
// count taken from the wrong bytes (a compatibility driver did exactly that).
TEST(ModalConvolutionEngine, RestartFileOf3dModelRejectedAs2dImport) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  ModeSet modes_3d;
  for (UInt N : {B + 5, 3u, 30u, 1u, B, 7u, 25u})
    modes_3d.add(N, 0.5 * N);
  modes_3d.finish();
  const std::string file = "engine_restart_3d_as_2d.cra";
  {
    Engine engine(makeKernels(modes_3d), modes_3d.lengths, modes_3d.c, modes_3d.s);
    std::mt19937_64 generator(13);
    for (UInt p = 0; p < 9; ++p)
      engine.push(randomSpectrum(generator, modes_3d.size()).data());
    engine.writeRestart(file);
  }
  EXPECT_DEATH(
      {
        Engine engine(makeKernels(modes_3d), modes_3d.lengths, modes_3d.c, modes_3d.s);
        engine.readRestart(file, 3, 4.);
      },
      "longer than this model expects");
  std::remove(file.c_str());
}

/* -------------------------------------------------------------------------- */
// Inputs that are exactly zero (as u3 in an in-plane 2D run): their
// convolutions are skipped, with results bitwise those of computing them,
// including when the input becomes nonzero at any phase of a block, after a
// restart, and at any thread count.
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

// Outputs of every push with and without skipping, and the flags seen
std::vector<std::vector<Real>> runZeroed(const ModeSet & modes, const ZeroedSpectra & data,
                                          UInt nb_pushes, bool skip,
                                          std::vector<std::array<bool, 3>> * flags = nullptr) {
  SkipMode mode(skip);
  Engine engine(makeKernels(modes), modes.lengths, modes.c, modes.s);
  std::mt19937_64 generator(21);
  std::vector<std::vector<Real>> outputs;
  for (UInt p = 0; p < nb_pushes; ++p) {
    engine.push(data(generator, modes.size(), p).data());
    outputs.push_back(allOutputs(engine));
    if (flags)
      flags->push_back({engine.inputIsZero(Engine::_uL), engine.inputIsZero(Engine::_u2),
                        engine.inputIsZero(Engine::_uT)});
  }
  return outputs;
}
} // namespace

TEST(ModalConvolutionEngine, ZeroInputsSkippedBitwise) {
  struct Scenario {
    bool rotation_free;
    std::vector<UInt> zeroed;
    std::array<bool, 3> skipped; // uL, u2, uT
  };
  const std::vector<Scenario> scenarios = {
      {true, {2}, {false, false, true}},     // 2D in-plane: u3 = 0, uT skipped
      {true, {0, 1}, {true, true, false}},   // 2D anti-plane: u1 = u2 = 0
      {false, {1}, {false, true, false}},    // u2 = 0 in 3D
      {false, {2}, {false, false, false}},   // u3 = 0 in 3D: rotated inputs mix u1 in
      {false, {0, 2}, {true, false, true}}}; // u1 = u3 = 0 in 3D
  for (bool block_buffer : {true, false}) {
    BlockBufferMode buffer_mode(block_buffer);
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
        std::vector<std::array<bool, 3>> flags;
        const auto skipped = runZeroed(modes, data, nb_pushes, true, &flags);
        const auto computed = runZeroed(modes, data, nb_pushes, false);
        for (UInt p = 0; p < nb_pushes; ++p) {
          ASSERT_TRUE(bitwiseEqual(skipped[p], computed[p]))
              << "buffer " << block_buffer << ", zeroed " << scenario.zeroed[0] << ", turn on "
              << turn_on << ", push " << p + 1;
          for (UInt k = 0; k < 3; ++k)
            ASSERT_EQ(flags[p][k], scenario.skipped[k] && (p < turn_on))
                << "input " << k << ", turn on " << turn_on << ", push " << p + 1;
        }
      }
    }
  }
}

TEST(ModalConvolutionEngine, ZeroInputsRestartBitwise) {
  // u3 = 0 in a 2D-like engine until push turn_on; pause at every push count
  // around it: the restarted engine finds the flags again from the history
  const ModeSet modes = modesOfAPlane(true);
  const UInt turn_on = 2 * B + 5;
  const ZeroedSpectra data{{2}, turn_on};
  const UInt nb_continued = 2 * B + 1;
  const UInt last_pause = modes.maxLength() + turn_on + B;
  for (bool block_buffer : {true, false}) {
    BlockBufferMode buffer_mode(block_buffer);
    std::mt19937_64 generator(21);
    std::vector<std::vector<Real>> spectra, outputs;
    {
      Engine reference(makeKernels(modes), modes.lengths, modes.c, modes.s);
      for (UInt p = 0; p < last_pause + nb_continued; ++p) {
        spectra.push_back(data(generator, modes.size(), p));
        reference.push(spectra.back().data());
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
        paused.push(spectra[p].data());
      paused.writeRestart(file);
      Engine restarted(makeKernels(modes), modes.lengths, modes.c, modes.s);
      restarted.readRestart(file);
      // u3 is zero in the history until a nonzero sample has been pushed
      EXPECT_EQ(restarted.inputIsZero(Engine::_uT), pause <= turn_on) << "pause " << pause;
      if (pause > 0)
        EXPECT_TRUE(bitwiseEqual(allOutputs(restarted), outputs[pause - 1])) << "pause " << pause;
      for (UInt p = pause; p < pause + nb_continued; ++p) {
        restarted.push(spectra[p].data());
        ASSERT_TRUE(bitwiseEqual(allOutputs(restarted), outputs[p]))
            << "buffer " << block_buffer << ", pause " << pause << ", push " << p + 1;
      }
    }
    std::remove(file.c_str());
  }
}

TEST(ModalConvolutionEngine, ZeroInputsRestartScan) {
  // After a restart the flags come from a scan of the rings on the threads:
  // u3 zero in the whole history, nonzero from some push on, nonzero only in
  // a burst that has left every ring (flagged again), and nonzero in one mode
  // only. Flags and continued outputs must not depend on the thread count,
  // and the outputs are those of the uninterrupted run.
  ModeSet modes;
  for (UInt i = 0; i < 120; ++i)
    modes.addExact(1 + (i * 37) % 70, 1., 0.);
  modes.finish();
  const UInt L = modes.maxLength();
  struct History {
    const char * name;
    UInt from, to;    // u3 nonzero for the pushes in [from, to)
    long only_mode;   // in this mode only, or in all modes if negative
    bool zero_after;  // expected flag of u3 after the restart
  };
  const UInt pause = 3 * L + 5;
  const std::vector<History> histories = {
      {"zero", 0, 0, -1, true},
      {"nonzero from a push on", 2 * L, pause + 100, -1, false},
      {"burst that has left the rings", 3, L, -1, true},
      {"burst still in the rings", 3, 2 * L + 40, -1, false},
      {"nonzero in the last mode only", pause - 3, pause - 2, long(modes.size()) - 1, false}};
  const UInt nb_continued = 2 * B + 1;
  const Idx saved_threshold = Engine::parallel_work_threshold;
  Engine::parallel_work_threshold = 0;
#if defined(CRACKLET_USE_OPENMP)
  const int saved_threads = omp_get_max_threads();
  const std::vector<int> thread_counts = {1, 2, 3, 4};
#else
  const std::vector<int> thread_counts = {1};
#endif
  const std::string file = "engine_restart_zero_scan.cra";
  for (const History & history : histories) {
    std::mt19937_64 generator(31);
    std::vector<std::vector<Real>> spectra;
    for (UInt p = 0; p < pause + nb_continued; ++p) {
      std::vector<Real> spectrum = randomSpectrum(generator, modes.size());
      for (UInt mode = 0; mode < modes.size(); ++mode) {
        const bool nonzero = (p >= history.from) && (p < history.to) &&
                             (history.only_mode < 0 || long(mode) == history.only_mode);
        if (!nonzero) {
          spectrum[2 * (2 * modes.size() + mode)] = 0.;
          spectrum[2 * (2 * modes.size() + mode) + 1] = -0.;
        }
      }
      spectra.push_back(spectrum);
    }
    std::vector<std::vector<Real>> outputs;
    {
      Engine reference(makeKernels(modes), modes.lengths, modes.c, modes.s);
      for (UInt p = 0; p < pause + nb_continued; ++p) {
        reference.push(spectra[p].data());
        outputs.push_back(allOutputs(reference));
      }
    }
    for (int threads : thread_counts) {
#if defined(CRACKLET_USE_OPENMP)
      omp_set_num_threads(threads);
#endif
      {
        Engine paused(makeKernels(modes), modes.lengths, modes.c, modes.s);
        for (UInt p = 0; p < pause; ++p)
          paused.push(spectra[p].data());
        paused.writeRestart(file);
      }
      Engine restarted(makeKernels(modes), modes.lengths, modes.c, modes.s);
      restarted.readRestart(file);
      EXPECT_EQ(restarted.inputIsZero(Engine::_uT), history.zero_after)
          << history.name << ", " << threads << " threads";
      EXPECT_FALSE(restarted.inputIsZero(Engine::_uL)) << history.name;
      EXPECT_FALSE(restarted.inputIsZero(Engine::_u2)) << history.name;
      for (UInt p = pause; p < pause + nb_continued; ++p) {
        restarted.push(spectra[p].data());
        ASSERT_TRUE(bitwiseEqual(allOutputs(restarted), outputs[p]))
            << history.name << ", " << threads << " threads, push " << p + 1;
      }
    }
  }
  std::remove(file.c_str());
#if defined(CRACKLET_USE_OPENMP)
  omp_set_num_threads(saved_threads);
#endif
  Engine::parallel_work_threshold = saved_threshold;
}

TEST(ModalConvolutionEngine, ZeroInputsThreadCountInvariance) {
#if defined(CRACKLET_USE_OPENMP)
  ModeSet modes;
  for (UInt i = 0; i < 200; ++i)
    modes.addExact(1 + (i * 37) % 700, 1., 0.);
  modes.finish();
  const Idx saved_threshold = Engine::parallel_work_threshold;
  Engine::parallel_work_threshold = 0;
  const int saved_threads = omp_get_max_threads();
  const ZeroedSpectra data{{2}, 2 * B + 3};
  std::vector<std::vector<Real>> reference;
  for (int threads : {1, 3, 4}) {
    omp_set_num_threads(threads);
    const auto outputs = runZeroed(modes, data, 4 * B + 1, true);
    if (threads == 1)
      reference = outputs;
    else
      for (UInt p = 0; p < outputs.size(); ++p)
        EXPECT_TRUE(bitwiseEqual(outputs[p], reference[p])) << threads << " threads, push " << p + 1;
  }
  omp_set_num_threads(saved_threads);
  Engine::parallel_work_threshold = saved_threshold;
#else
  GTEST_SKIP() << "built without OpenMP";
#endif
}

/* -------------------------------------------------------------------------- */
TEST(ModalConvolutionEngine, MemoryEstimateMatchesAllocation) {
  for (bool block_buffer : {true, false}) {
    BlockBufferMode mode(block_buffer);
    SCOPED_TRACE(block_buffer ? "with block buffer" : "without block buffer");
    ModeSet modes = standardModes();
    // History, plus a block buffer of B entries for each mode longer than a block
    Idx nb_entries = 0;
    for (UInt N : modes.lengths)
      nb_entries += N + ((block_buffer && N > B) ? B : 0);
    const Idx history_bytes = sizeof(Engine::HistoryValue) * Engine::entry_size * nb_entries;
    const Idx pending_bytes = sizeof(Real) * 2 * Engine::nb_convolutions * B * modes.size();
    EXPECT_GE(Engine::memoryInBytes(modes.lengths), history_bytes + pending_bytes);
    EXPECT_LE(Engine::memoryInBytes(modes.lengths), history_bytes + pending_bytes + 96 * modes.size());
  }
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
} // namespace

// An engine fed with the mirror image of every sample of another holds the
// mirror image of its outputs, bit for bit, and setToMirrorImageOf at any
// push gives an engine that continues as the one fed from the start
TEST(ModalConvolutionEngine, MirrorImageBitwise) {
  for (bool block_buffer : {true, false}) {
    BlockBufferMode mode(block_buffer);
    SCOPED_TRACE(block_buffer ? "with block buffer" : "without block buffer");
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
      for (UInt k = 0; k < Engine::nb_inputs; ++k)
        EXPECT_EQ(copy.inputIsZero(Engine::Input(k)), bottom.inputIsZero(Engine::Input(k)));
      if (p % 5 == 0 || p < 2 * B) {
        // The copy holds the samples the bottom engine holds, zeros of the
        // other sign included: same restart file
        copy.writeRestart("engine_mirror_copy.cra");
        bottom.writeRestart("engine_mirror_bottom.cra");
        ASSERT_EQ(fileBytes("engine_mirror_copy.cra"), fileBytes("engine_mirror_bottom.cra"))
          << "copy made after push " << p;
        // continue the copy and a scratch replay of the bottom engine side by side
        Engine replay(kernels, modes.lengths, modes.c, modes.s);
        for (UInt q = 0; q < p; ++q)
          replay.push(mirrorImageWithZerosOfOtherSign(spectra[q], q).data());
        for (UInt q = p; q < std::min(nb_pushes, p + nb_continued); ++q) {
          const std::vector<Real> mirrored = mirrorImageWithZerosOfOtherSign(spectra[q], q);
          copy.push(mirrored.data());
          replay.push(mirrored.data());
          ASSERT_TRUE(bitwiseEqual(allOutputs(copy), allOutputs(replay)))
            << "copy made after push " << p << ", push " << q + 1;
        }
      }

      const std::vector<Real> mirrored = mirrorImageWithZerosOfOtherSign(spectra[p], p);
      top.noteZerosOfOtherSignInMirrorImage(spectra[p].data(), mirrored.data());
      top.push(spectra[p].data());
      bottom.push(mirrored.data());
      ASSERT_TRUE(bitwiseEqual(allOutputs(bottom), mirrorImageOfOutputs(allOutputs(top))))
        << "push " << p + 1;
    }
  }
  std::remove("engine_mirror_copy.cra");
  std::remove("engine_mirror_bottom.cra");
}

// The mirror image of a restart file is the file of the engine fed with the
// mirrored samples, byte for byte, and restartFileIsMirrorImage recognises it
TEST(ModalConvolutionEngine, MirrorImageRestartFiles) {
  for (bool block_buffer : {true, false}) {
    BlockBufferMode mode(block_buffer);
    SCOPED_TRACE(block_buffer ? "with block buffer" : "without block buffer");
    RestartDirectory directory(block_buffer ? "engine_mirror_restart_bb" : "engine_mirror_restart");
    const ModeSet modes = standardModes();
    auto kernels = makeKernels(modes);
    Engine top(kernels, modes.lengths, modes.c, modes.s);
    Engine bottom(kernels, modes.lengths, modes.c, modes.s);
    std::mt19937_64 generator(9);
    const std::string top_file = directory.legacyFile(0), bottom_file = directory.legacyFile(1),
                      mirror_file = "./" + directory.name + "/mirror.cra";
    // Zeros of the other sign in the first 2B pushes only
    const UInt last_flip = 2 * B;
    for (UInt p = 0; p < modes.maxLength() + 4 * B; ++p) {
      const std::vector<Real> spectrum = spectrumWithZeros(generator, modes.size(), p);
      const std::vector<Real> mirrored =
        (p < last_flip) ? mirrorImageWithZerosOfOtherSign(spectrum, p) : mirrorImage(spectrum);
      top.noteZerosOfOtherSignInMirrorImage(spectrum.data(), mirrored.data());
      top.push(spectrum.data());
      bottom.push(mirrored.data());
      if (p % 7 != 3)
        continue;
      top.writeRestart(mirror_file, true);
      bottom.writeRestart(bottom_file);
      ASSERT_EQ(fileBytes(mirror_file), fileBytes(bottom_file)) << "push " << p + 1;
      // A file whose zeros all follow mirroredAlongInterface is recognised
      // once the zeros of the other sign have left the history; before, a
      // restart creates the bottom engine
      if (p >= modes.maxLength() + last_flip)
        EXPECT_TRUE(top.restartFileIsMirrorImage(bottom_file, 0, 1.)) << "push " << p + 1;
      else if (p > 0 && p < last_flip)
        EXPECT_FALSE(top.restartFileIsMirrorImage(bottom_file, 0, 1.)) << "push " << p + 1;
      // The top file itself is not a mirror image once u1 or u3 has a value other than zero
      top.writeRestart(top_file);
      EXPECT_FALSE(top.restartFileIsMirrorImage(top_file, 0, 1.)) << "push " << p + 1;
      // Neither is a file with one zero of the other sign
      RestartFile content = readFile(bottom_file);
      for (Real & value : content.values)
        if (value == 0) {
          value = std::signbit(value) ? 0. : -0.;
          break;
        }
      writeFile(mirror_file, content);
      EXPECT_FALSE(top.restartFileIsMirrorImage(mirror_file, 0, 1.)) << "push " << p + 1;
      // Nor one with another number of pushes
      content = readFile(bottom_file);
      ++content.step;
      writeFile(mirror_file, content);
      EXPECT_FALSE(top.restartFileIsMirrorImage(mirror_file, 0, 1.)) << "push " << p + 1;
    }
  }
}

/* -------------------------------------------------------------------------- */
// compareWithMirrorImage finds a single difference wherever it is, on any
// number of threads: one value with another number, a zero of the other
// sign, a NaN, a sample below smallest_mirrored_sample. (A version that
// wrote the reduction variables through a lambda lost the differences found
// on the threads.)
TEST(ModalConvolutionEngine, MirrorImageComparisonFindsEveryDifference) {
  using Mirror = Engine::MirrorImage;
  const UInt nb_modes = 1000;
  std::mt19937_64 generator(3);
  std::vector<Real> spectrum = randomSpectrum(generator, nb_modes);
  for (Idx i = 0; i < (Idx)spectrum.size(); i += 17)
    spectrum[i] = (i % 2) ? -0. : 0.;
  const std::vector<Real> mirrored = mirrorImage(spectrum);
  const Idx n = 2 * nb_modes;
  // first, middle and last value of each component, and a zero
  std::vector<Idx> positions;
  for (UInt component = 0; component < 3; ++component)
    for (Idx i : {Idx(0), n / 2 + 1, n - 1})
      positions.push_back(component * n + i);
  positions.push_back(17 * 5);

  const Idx saved_threshold = Engine::parallel_work_threshold;
  Engine::parallel_work_threshold = 0; // on the threads whatever the size
#if defined(CRACKLET_USE_OPENMP)
  const int saved_threads = omp_get_max_threads();
  for (int threads : {1, 2, 3, 4, 7}) {
    omp_set_num_threads(threads);
#else
  for (int threads : {1}) {
#endif
    SCOPED_TRACE(std::to_string(threads) + " threads");
    EXPECT_EQ(Engine::compareWithMirrorImage(spectrum.data(), mirrored.data(), nb_modes),
              Mirror::exact);
    for (Idx position : positions) {
      SCOPED_TRACE("value " + std::to_string(position));
      std::vector<Real> changed = mirrored;
      if (changed[position] == 0) {
        changed[position] = -changed[position];
        EXPECT_EQ(Engine::compareWithMirrorImage(spectrum.data(), changed.data(), nb_modes),
                  Mirror::zeros_of_other_sign);
        changed[position] = 1e-3;
      } else { // the next value of the stored type
        using Stored = Engine::HistoryValue;
        changed[position] = std::nextafter(Stored(changed[position]), Stored(2));
      }
      EXPECT_EQ(Engine::compareWithMirrorImage(spectrum.data(), changed.data(), nb_modes),
                Mirror::different);
      changed = mirrored;
      changed[position] = std::numeric_limits<Real>::quiet_NaN();
      EXPECT_EQ(Engine::compareWithMirrorImage(spectrum.data(), changed.data(), nb_modes),
                Mirror::different);
      // A sample too small to be mirrored, on both sides, and one just large
      // enough. Stored in single precision the small one is a zero, whose
      // mirror image has the other sign (and in u2 the same sign).
      std::vector<Real> tiny = spectrum;
      tiny[position] = Engine::smallest_mirrored_sample / 2;
      std::vector<Real> tiny_mirrored = mirrorImage(tiny);
#if defined(CRACKLET_SINGLE_PRECISION_HISTORY)
      const bool normal = (position / n) == 1;
      EXPECT_EQ(Engine::compareWithMirrorImage(tiny.data(), tiny_mirrored.data(), nb_modes),
                normal ? Mirror::exact : Mirror::zeros_of_other_sign);
      tiny[position] = std::numeric_limits<float>::denorm_min(); // the smallest float
#else
      EXPECT_EQ(Engine::compareWithMirrorImage(tiny.data(), tiny_mirrored.data(), nb_modes),
                Mirror::different);
      tiny[position] = Engine::smallest_mirrored_sample;
#endif
      tiny_mirrored = mirrorImage(tiny);
      EXPECT_EQ(Engine::compareWithMirrorImage(tiny.data(), tiny_mirrored.data(), nb_modes),
                Mirror::exact);
    }
  }
#if defined(CRACKLET_USE_OPENMP)
  omp_set_num_threads(saved_threads);
#endif
  Engine::parallel_work_threshold = saved_threshold;
}

// The list of zeros of the other sign keeps the samples still in the
// history and refuses to grow beyond the number of modes
TEST(ModalConvolutionEngine, ZerosOfOtherSignListIsBounded) {
  const ModeSet modes = standardModes();
  Engine engine(makeKernels(modes), modes.lengths, modes.c, modes.s);
  const UInt nb_modes = modes.size();
  std::vector<Real> zeros(6 * nb_modes, 0.);
  // One zero of the other sign: noted
  std::vector<Real> one_flipped = zeros;
  one_flipped[0] = -0.;
  EXPECT_TRUE(engine.noteZerosOfOtherSignInMirrorImage(zeros.data(), one_flipped.data()));
  // Every value a zero of the other sign: more values than modes, refused
  std::vector<Real> all_flipped(6 * nb_modes, -0.);
  EXPECT_FALSE(engine.noteZerosOfOtherSignInMirrorImage(zeros.data(), all_flipped.data()));
  // After as many pushes as the longest history the first sample has left
  // every ring, and the list takes as many new values as there are modes
  for (UInt p = 0; p < modes.maxLength() + 1; ++p)
    engine.push(zeros.data());
  std::vector<Real> modes_flipped = zeros;
  for (UInt i = 0; i < nb_modes; ++i)
    modes_flipped[2 * i] = -0.;
  EXPECT_TRUE(engine.noteZerosOfOtherSignInMirrorImage(zeros.data(), modes_flipped.data()));
}

// The argument for exact mirror images (see the class comment) needs every
// nonzero kernel entry to be at least 2^-300 in magnitude. The entries of the
// shipped kernels for a production-like line (tcut 100, beta 0.2, 1024
// points, every history up to the cut-off) are many orders above it.
TEST(ModalConvolutionEngine, ShippedKernelEntriesAreFarAboveTheMirrorBound) {
  const UInt nx = 1024;
  const Real X = 1., beta = 0.2, dx = beta * X / nx;
  std::vector<Real> modal_numbers;
  for (UInt k = 1; k <= nx / 2; ++k)
    modal_numbers.push_back(2 * M_PI * k / X);
  const std::vector<UInt> lengths = Engine::historyLengths(100., 0, dx, modal_numbers);
  const UInt longest = *std::max_element(lengths.begin(), lengths.end());
  for (const char * nu : {"33", "35"}) {
    SCOPED_TRACE(std::string("nu_.") + nu);
    PreintegratedKernels table(dx, modal_numbers, lengths, Engine::nb_kernels, 0);
    const char * names[3] = {"h11", "h22", "k12"};
    const Engine::Kernel ids[3] = {Engine::_h11, Engine::_h22, Engine::_h12};
    for (UInt k = 0; k < 3; ++k) {
      auto functor = std::make_unique<ConvolutionManager::KernelFunctor>();
      functor->loadKernelFromFile(std::string("nu_.") + nu + "_" + names[k] + ".dat");
      table.setFunctor(ids[k], std::move(functor));
    }
    table.setFunctor(Engine::_h33, std::make_unique<ConvolutionManager::H_33>());
    table.extendTo(longest);
    Real smallest = std::numeric_limits<Real>::infinity();
    for (UInt kernel = 0; kernel < Engine::nb_kernels; ++kernel)
      for (UInt mode = 0; mode < modal_numbers.size(); ++mode)
        for (UInt i = 0; i < lengths[mode]; ++i) {
          const Real entry = std::abs(table.row(kernel, mode)[i]);
          if (entry != 0)
            smallest = std::min(smallest, entry);
        }
    std::cout << "smallest nonzero kernel entry (nu_." << nu << "): " << smallest << std::endl;
    EXPECT_GT(smallest, 0x1p-300 * 1e50);
  }
}
