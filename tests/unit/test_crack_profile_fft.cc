// The FFTs of CrackProfile: forward (displacements to spectrum) and backward
// (spectrum to tractions), each on the three interleaved components of a
// profile. These tests check that a forward and a backward transform give
// back the input, that the result does not depend on the number of OpenMP
// threads, that finalizing the FFTs of one profile
// leaves the plans of the others usable, that setting up a profile twice and
// copying a profile are safe, that every FFT set-up is released exactly once,
// that two profiles can run their transforms at the same time from two
// threads, and that a transform without an FFT set-up stops with a message.
#include "crack_profile.hh"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <memory>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#if defined(_OPENMP)
#include <omp.h>
#endif

namespace {

const UInt dim = 3;

struct Grid {
  UInt nex, nez;
};

// From 2D (nez = 1) to 3D grids, on both sides of the size from which the
// plans are multi-threaded.
const std::vector<Grid> grids = {{128, 32}, {256, 64}, {512, 512}, {640, 160}, {1001, 333}, {512, 1}, {65536, 1}};

// For the thread-count test: the grids above, which guard against an FFTW
// version that plans differently, and large grids whose sides are not powers
// of two, where FFTW's multi-threaded plans give different bits.
const std::vector<Grid> grids_for_thread_counts = {
    // power-of-two grids, below and above the size where the transforms
    // switch to blocks of rows and columns
    {128, 32}, {256, 64}, {256, 128}, {512, 512}, {1024, 1024},
    // odd, prime and mixed sides
    {127, 31}, {300, 100}, {640, 160}, {1000, 1000}, {1023, 257}, {1021, 1031}, {999, 333},
    {2, 40000}, {40000, 2},
    // lines
    {512, 1}, {65536, 1}, {262144, 1}, {96000, 1}, {65537, 1}};


UInt nbPoints(const Grid &g) { return g.nex * g.nez; }
UInt nbModes(const Grid &g) { return g.nez * (g.nex / 2 + 1); }

std::vector<Real> randomValues(UInt size, unsigned seed) {
  std::mt19937_64 generator(seed);
  std::uniform_real_distribution<Real> uniform(-1., 1.);
  std::vector<Real> values(size);
  for (auto &v : values)
    v = uniform(generator);
  return values;
}

/* -------------------------------------------------------------------------- */
// A profile set up for forward (displacement) or backward (traction) FFTs
struct FFTProfile {
  CrackProfile profile;
  FFTProfile(const Grid &g, bool forward) {
    profile.SetGridSize({g.nex, g.nez}, dim);
    profile.initFFT(forward, dim);
  }
  ~FFTProfile() { profile.finalizeFFT(); }
  FFTProfile(const FFTProfile &) = delete;
  FFTProfile &operator=(const FFTProfile &) = delete;
};

// Spectrum of each component without its mode 0, as stridedFFT writes it
std::vector<Real> forward(CrackProfile &profile, const Grid &g, const std::vector<Real> &values) {
  profile.getValues() = values;
  std::vector<Real> spectrum(2 * dim * (nbModes(g) - 1));
  profile.stridedFFT(spectrum.data(), dim);
  return spectrum;
}

// Real profile from the spectrum of each component without its mode 0
std::vector<Real> backward(CrackProfile &profile, const Grid &g, const std::vector<Real> &spectrum) {
  const UInt n_modes = nbModes(g);
  Real *full_spectrum = profile.getSpectrum();
  for (UInt d = 0; d < dim; ++d) {
    full_spectrum[2 * d * n_modes] = 0.;
    full_spectrum[2 * d * n_modes + 1] = 0.;
    std::memcpy(full_spectrum + 2 * (d * n_modes + 1), spectrum.data() + 2 * d * (n_modes - 1),
                sizeof(Real) * 2 * (n_modes - 1));
  }
  profile.backwardFFT();
  return profile.getValues();
}

bool sameBits(const std::vector<Real> &a, const std::vector<Real> &b) {
  return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(Real)) == 0;
}

/* -------------------------------------------------------------------------- */
TEST(CrackProfileFFT, BackwardOfForwardGivesBackTheInputWithoutItsMean) {
  for (const Grid &g : grids) {
    SCOPED_TRACE(::testing::Message() << g.nex << "x" << g.nez);
    const UInt n_points = nbPoints(g);
    const std::vector<Real> input = randomValues(n_points * dim, 1);

    FFTProfile displacements(g, true);
    FFTProfile tractions(g, false);
    const std::vector<Real> output = backward(tractions.profile, g, forward(displacements.profile, g, input));

    // FFTW does not normalize: a forward and a backward transform multiply
    // by the number of points. The mode 0 (mean) was dropped on the way.
    for (UInt d = 0; d < dim; ++d) {
      Real mean = 0.;
      for (UInt p = 0; p < n_points; ++p)
        mean += input[p * dim + d];
      mean /= n_points;
      Real max_error = 0.;
      for (UInt p = 0; p < n_points; ++p)
        max_error = std::max(max_error, std::abs(output[p * dim + d] / n_points - (input[p * dim + d] - mean)));
      EXPECT_LT(max_error, 1e-13) << "component " << d;
    }
  }
}

/* -------------------------------------------------------------------------- */
TEST(CrackProfileFFT, ResultsDoNotDependOnTheNumberOfThreads) {
#if defined(_OPENMP)
  const int max_threads = omp_get_max_threads();
  for (const Grid &g : grids_for_thread_counts) {
    SCOPED_TRACE(::testing::Message() << g.nex << "x" << g.nez);
    const std::vector<Real> input = randomValues(nbPoints(g) * dim, 2);

    std::vector<Real> reference_spectrum, reference_output;
    for (int threads : {1, 2, 3, 4, 7, 16}) {
      FFTProfile displacements(g, true);
      FFTProfile tractions(g, false);
      omp_set_num_threads(threads);
      const std::vector<Real> spectrum = forward(displacements.profile, g, input);
      const std::vector<Real> output = backward(tractions.profile, g, spectrum);
      omp_set_num_threads(max_threads);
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
// On large grids the transforms are computed as 1D transforms over blocks of
// rows and of columns instead of with FFTW's plan for the whole grid (see
// crack_profile.cc). Both compute the same transform; the results may differ
// at roundoff level.
TEST(CrackProfileFFT, AgreesWithFFTWPlanForTheWholeGrid) {
  for (const Grid &g : grids_for_thread_counts) {
    SCOPED_TRACE(::testing::Message() << g.nex << "x" << g.nez);
    const UInt n_points = nbPoints(g), n_modes = nbModes(g);
    const std::vector<Real> input = randomValues(n_points * dim, 8);

    // reference: upstream's plan
    std::vector<Real> values = input;
    std::vector<Real> spectrum(2 * n_modes * dim);
    int N[2] = {int(g.nez), int(g.nex)};
    fftw_complex *modes = reinterpret_cast<fftw_complex *>(spectrum.data());
    fftw_plan plan = fftw_plan_many_dft_r2c(2, N, dim, values.data(), NULL, dim, 1, modes, NULL, 1,
                                            n_modes, FFTW_ESTIMATE);
    fftw_execute(plan);
    fftw_destroy_plan(plan);

    FFTProfile displacements(g, true);
    displacements.profile.getValues() = input;
    std::vector<Real> without_mean(2 * dim * (n_modes - 1));
    displacements.profile.stridedFFT(without_mean.data(), dim);
    const Real *computed = displacements.profile.getSpectrum();

    Real max_value = 0., max_difference = 0.;
    for (UInt i = 0; i < spectrum.size(); ++i) {
      max_value = std::max(max_value, std::abs(spectrum[i]));
      max_difference = std::max(max_difference, std::abs(computed[i] - spectrum[i]));
    }
    EXPECT_LE(max_difference, 1e-14 * max_value);

    // backward: from the reference spectrum, against upstream's backward plan
    std::vector<Real> reference_values(n_points * dim);
    std::vector<Real> reference_spectrum = spectrum;
    fftw_complex *reference_modes = reinterpret_cast<fftw_complex *>(reference_spectrum.data());
    plan = fftw_plan_many_dft_c2r(2, N, dim, reference_modes, NULL, 1, n_modes, reference_values.data(),
                                  NULL, dim, 1, FFTW_ESTIMATE);
    fftw_execute(plan);
    fftw_destroy_plan(plan);

    FFTProfile tractions(g, false);
    std::copy(spectrum.begin(), spectrum.end(), tractions.profile.getSpectrum());
    tractions.profile.backwardFFT();
    max_value = 0.;
    max_difference = 0.;
    for (UInt i = 0; i < reference_values.size(); ++i) {
      max_value = std::max(max_value, std::abs(reference_values[i]));
      max_difference = std::max(max_difference, std::abs(tractions.profile[i] - reference_values[i]));
    }
    EXPECT_LE(max_difference, 1e-14 * max_value);
  }
}

/* -------------------------------------------------------------------------- */
// Each SpectralModel finalizes the FFTs of its profiles in its destructor.
// That must not break the plans of another model alive in the same process,
// and FFTW must be usable again once every plan is gone.
TEST(CrackProfileFFT, FinalizingOneProfileKeepsTheOthersUsable) {
  const Grid g = {256, 64};
  const std::vector<Real> input = randomValues(nbPoints(g) * dim, 3);

  std::vector<Real> reference;
  {
    FFTProfile first(g, true);
    reference = forward(first.profile, g, input);
    {
      FFTProfile second(g, true);
      FFTProfile third(g, false);
      EXPECT_TRUE(sameBits(forward(second.profile, g, input), reference));
    }
    // second and third are finalized, first must still work
    EXPECT_TRUE(sameBits(forward(first.profile, g, input), reference));
    FFTProfile fourth(g, true);
    EXPECT_TRUE(sameBits(forward(fourth.profile, g, input), reference));
  }
  // every plan is gone, FFTW was cleaned up: start again
  FFTProfile fifth(g, true);
  EXPECT_TRUE(sameBits(forward(fifth.profile, g, input), reference));

  // finalizing twice is harmless
  fifth.profile.finalizeFFT();
  fifth.profile.finalizeFFT();
}

/* -------------------------------------------------------------------------- */
// initFFT on a profile that already has FFTs replaces them: the old plans
// pointed to a spectrum buffer that is freed.
TEST(CrackProfileFFT, InitFFTTwiceReplacesTheSetUp) {
  const Grid large = {128, 32};
  CrackProfile tractions;
  tractions.SetGridSize({large.nex, large.nez}, dim);
  tractions.initFFT(true, dim);
  tractions.initFFT(false, dim);

  FFTProfile displacements(large, true);
  const std::vector<Real> input = randomValues(nbPoints(large) * dim, 6);
  const std::vector<Real> output = backward(tractions, large, forward(displacements.profile, large, input));
  tractions.finalizeFFT();

  // compare with a profile set up once
  FFTProfile reference(large, false);
  EXPECT_TRUE(sameBits(output, backward(reference.profile, large, forward(displacements.profile, large, input))));
}

/* -------------------------------------------------------------------------- */
// SetGridSize releases the FFT set-up, made for the old grid: a transform
// stops with a message until initFFT is called again, and then gives what a
// profile set up once on the new grid gives.
TEST(CrackProfileFFT, SetGridSizeReleasesTheFFTSetUp) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  // the plan for the whole grid, and the plans for blocks of rows and columns
  for (const auto &grids : {std::make_pair(Grid{64, 16}, Grid{128, 32}),
                            std::make_pair(Grid{256, 256}, Grid{512, 512})}) {
    const Grid small = grids.first, large = grids.second;
    SCOPED_TRACE(::testing::Message() << large.nex << "x" << large.nez);
    CrackProfile profile;
    profile.SetGridSize({small.nex, small.nez}, dim);
    profile.initFFT(true, dim);
    profile.SetGridSize({large.nex, large.nez}, dim);
    EXPECT_EQ(profile.getSpectrum(), nullptr);
    std::vector<Real> spectrum(2 * dim * (nbModes(large) - 1));
    EXPECT_DEATH(profile.stridedFFT(spectrum.data(), dim), "stridedFFT called before initFFT");

    profile.initFFT(true, dim);
    FFTProfile reference(large, true);
    const std::vector<Real> input = randomValues(nbPoints(large) * dim, 10);
    EXPECT_TRUE(sameBits(forward(profile, large, input), forward(reference.profile, large, input)));
  }
}

/* -------------------------------------------------------------------------- */
// A copy has the values and the shape of the original and no FFT set-up of
// its own, so finalizing the original and the copy finalizes the FFTs once
// and the other profiles keep working. A moved profile keeps its FFTs.
TEST(CrackProfileFFT, CopiesDoNotShareTheFFTSetUp) {
  const Grid g = {256, 64};
  const std::vector<Real> input = randomValues(nbPoints(g) * dim, 7);

  FFTProfile other(g, true);
  const std::vector<Real> reference = forward(other.profile, g, input);
  {
    FFTProfile original(g, true);
    original.profile.getValues() = input;

    CrackProfile copy(original.profile);
    EXPECT_EQ(copy.getSpectrum(), nullptr);
    EXPECT_EQ(copy.shape(), original.profile.shape());
    EXPECT_TRUE(sameBits(copy.getValues(), input));

    CrackProfile assigned;
    assigned = original.profile;
    EXPECT_EQ(assigned.getSpectrum(), nullptr);
    EXPECT_TRUE(sameBits(assigned.getValues(), input));

    // assigning to a profile with FFTs finalizes them
    FFTProfile target(g, true);
    target.profile = copy;
    EXPECT_EQ(target.profile.getSpectrum(), nullptr);

    copy.finalizeFFT();
    assigned.finalizeFFT();
    original.profile.finalizeFFT();
  }
  EXPECT_TRUE(sameBits(forward(other.profile, g, input), reference));

  CrackProfile moved(std::move(other.profile));
  EXPECT_EQ(other.profile.getSpectrum(), nullptr);
  EXPECT_TRUE(sameBits(forward(moved, g, input), reference));
  moved.finalizeFFT();
}

/* -------------------------------------------------------------------------- */
// A moved-from profile has no FFT set-up any more, whichever method the
// original used: transforming it is an error, as before initFFT, and the
// profile it was moved to transforms as the original would have.
TEST(CrackProfileFFT, MovedFromProfileHasNoFFTs) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  for (const Grid &g : {Grid{256, 64}, Grid{512, 512}}) {
    SCOPED_TRACE(::testing::Message() << g.nex << "x" << g.nez);
    const std::vector<Real> input = randomValues(nbPoints(g) * dim, 9);
    FFTProfile reference(g, true);
    const std::vector<Real> expected = forward(reference.profile, g, input);

    FFTProfile original(g, true);
    CrackProfile moved(std::move(original.profile));
    EXPECT_EQ(original.profile.getSpectrum(), nullptr);
    std::vector<Real> spectrum(2 * dim * (nbModes(g) - 1));
    EXPECT_DEATH(original.profile.stridedFFT(spectrum.data(), dim), "stridedFFT called before initFFT");
    EXPECT_DEATH(original.profile.backwardFFT(), "backwardFFT called before initFFT");

    EXPECT_TRUE(sameBits(forward(moved, g, input), expected));
    moved.finalizeFFT();
  }
}

/* -------------------------------------------------------------------------- */
// Every transform of a profile without an FFT set-up stops with a message,
// before it touches the spectrum.
TEST(CrackProfileFFT, TransformsBeforeInitFFTStopWithAMessage) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  const Grid g = {64, 16};
  CrackProfile profile({g.nex, g.nez}, nbPoints(g) * dim);
  std::vector<Real> spectrum(2 * dim * nbModes(g));
  EXPECT_DEATH(profile.stridedFFT(spectrum.data(), dim), "stridedFFT called before initFFT");
  EXPECT_DEATH(profile.backwardFFT(), "backwardFFT called before initFFT");
  EXPECT_DEATH(profile.backwardFFT(spectrum.data(), dim), "backwardFFT called before initFFT");
}

/* -------------------------------------------------------------------------- */
// FFTW keeps wisdom from the plans made in the process until fftw_cleanup,
// which CrackProfile calls when the last profile with an FFT set-up releases
// it. Wisdom noted just before a profile is released therefore shows whether
// that release cleaned up FFTW: the noted entries are gone after a clean-up,
// even when new plans have added entries of their own since.
class FFTWCleanupProbe {
public:
  // makes a plan and notes every wisdom entry FFTW holds now
  void addWisdom() {
    fftw_complex *buffer = fftw_alloc_complex(8);
    fftw_destroy_plan(fftw_plan_dft_1d(8, buffer, buffer, FFTW_FORWARD, FFTW_MEASURE));
    fftw_free(buffer);
    noted = wisdomEntries();
  }
  // true when an entry noted by the last addWisdom is gone
  bool cleanedUp() const {
    const std::set<std::string> entries = wisdomEntries();
    return !std::includes(entries.begin(), entries.end(), noted.begin(), noted.end());
  }

private:
  // the lines of the exported wisdom between its header line and its
  // closing parenthesis, one entry per line
  static std::set<std::string> wisdomEntries() {
    char *wisdom = fftw_export_wisdom_to_string();
    std::istringstream text(wisdom);
    fftw_free(wisdom);
    std::set<std::string> entries;
    std::string line;
    std::getline(text, line);
    while (std::getline(text, line))
      if (line != ")")
        entries.insert(line);
    return entries;
  }
  std::set<std::string> noted;
};

// Destroys, finalizes, sets up again, copies, moves and assigns profiles with
// FFTs in every order that matters, and checks after each step whether FFTW
// has been cleaned up, which happens when the live set-ups drop to zero other
// than through initFFT. Returns the number of failed checks, after printing
// them to stderr.
int checkReleasesOfTheFFTSetUp(const Grid &g) {
  FFTWCleanupProbe fftw;
  int failures = 0;
  auto expectCleanedUp = [&](bool expected, const char *step) {
    if (fftw.cleanedUp() != expected) {
      std::cerr << g.nex << "x" << g.nez << ", " << step << ": FFTW "
                << (expected ? "not cleaned up" : "cleaned up too early") << std::endl;
      ++failures;
    }
  };
  auto withFFTs = [&](bool forward) {
    auto profile = std::make_unique<CrackProfile>();
    profile->SetGridSize({g.nex, g.nez}, dim);
    profile->initFFT(forward, dim);
    return profile;
  };

  {
    auto profile = withFFTs(true);
    fftw.addWisdom();
    profile.reset();
    expectCleanedUp(true, "destroyed without finalizeFFT");
  }
  {
    auto profile = withFFTs(false);
    fftw.addWisdom();
    profile->finalizeFFT();
    expectCleanedUp(true, "finalized");
    fftw.addWisdom();
    profile.reset();
    expectCleanedUp(false, "finalized, then destroyed");
  }
  {
    // a new set-up replaces the old one: FFTW stays as it is, since new
    // plans follow at once
    auto profile = withFFTs(true);
    fftw.addWisdom();
    profile->initFFT(false, dim);
    expectCleanedUp(false, "only profile set up again");
    profile->finalizeFFT();
    expectCleanedUp(true, "set up again, then finalized");
    profile->initFFT(true, dim);
    profile->initFFT(false, dim);
    fftw.addWisdom();
    profile.reset();
    expectCleanedUp(true, "finalized, set up twice, destroyed");
  }
  {
    auto original = withFFTs(true);
    auto copy = std::make_unique<CrackProfile>(*original);
    fftw.addWisdom();
    copy.reset();
    expectCleanedUp(false, "copy destroyed");
    original.reset();
    expectCleanedUp(true, "original of a copy destroyed");
  }
  {
    auto original = withFFTs(false);
    auto moved = std::make_unique<CrackProfile>(std::move(*original));
    fftw.addWisdom();
    original.reset();
    expectCleanedUp(false, "moved-from profile destroyed");
    moved.reset();
    expectCleanedUp(true, "moved-to profile destroyed");
  }
  {
    auto target = withFFTs(true);
    auto source = withFFTs(false);
    *target = *source;
    fftw.addWisdom();
    source.reset();
    expectCleanedUp(true, "copy assigned: source destroyed");
    fftw.addWisdom();
    target.reset();
    expectCleanedUp(false, "copy assigned: target destroyed");
  }
  {
    auto target = withFFTs(true);
    auto source = withFFTs(false);
    *target = std::move(*source);
    fftw.addWisdom();
    source.reset();
    expectCleanedUp(false, "move assigned: source destroyed");
    target.reset();
    expectCleanedUp(true, "move assigned: target destroyed");
  }
  {
    auto profile = withFFTs(true);
    CrackProfile &same = *profile;
    *profile = same;
    *profile = std::move(same);
    fftw.addWisdom();
    profile.reset();
    expectCleanedUp(true, "assigned to itself, then destroyed");
  }
  {
    // a vector that grows moves its profiles to new storage
    std::vector<CrackProfile> profiles(2);
    for (CrackProfile &profile : profiles) {
      profile.SetGridSize({g.nex, g.nez}, dim);
      profile.initFFT(true, dim);
    }
    profiles.reserve(profiles.capacity() + 1);
    fftw.addWisdom();
    profiles.clear();
    expectCleanedUp(true, "vector of profiles reallocated, then cleared");
  }
  return failures;
}

// Every FFT set-up is released exactly once, by finalizeFFT, by a new
// initFFT, by an assignment or by the destructor, and FFTW is cleaned up when
// the last one goes, except when initFFT replaces it. A set-up never released
// leaks its buffer and plans (LeakSanitizer reports it) and keeps FFTW from
// ever being cleaned up; one released twice frees its buffer twice. The
// checks run in a new process, where no profile of an earlier test can be
// alive.
TEST(CrackProfileFFT, EveryFFTSetUpIsReleasedOnce) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  // the plan for the whole grid, and the plans for blocks of rows and columns
  EXPECT_EXIT(std::exit(checkReleasesOfTheFFTSetUp({64, 16}) + checkReleasesOfTheFFTSetUp({256, 256})),
              ::testing::ExitedWithCode(0), "");
}

/* -------------------------------------------------------------------------- */
// The model transforms the top and the bottom fields. Running both at once,
// from two threads, must give what running them one after the other gives.
TEST(CrackProfileFFT, TwoProfilesCanTransformAtTheSameTime) {
  for (const Grid &g : grids) {
    SCOPED_TRACE(::testing::Message() << g.nex << "x" << g.nez);
    const std::vector<Real> input[2] = {randomValues(nbPoints(g) * dim, 4),
                                        randomValues(nbPoints(g) * dim, 5)};
    FFTProfile displacements[2] = {{g, true}, {g, true}};
    FFTProfile tractions[2] = {{g, false}, {g, false}};

    std::vector<Real> spectrum_sequential[2], output_sequential[2];
    for (UInt side = 0; side < 2; ++side) {
      spectrum_sequential[side] = forward(displacements[side].profile, g, input[side]);
      output_sequential[side] = backward(tractions[side].profile, g, spectrum_sequential[side]);
    }

    std::vector<Real> spectrum_concurrent[2], output_concurrent[2];
#pragma omp parallel for num_threads(2) schedule(static, 1)
    for (int side = 0; side < 2; ++side) {
      spectrum_concurrent[side] = forward(displacements[side].profile, g, input[side]);
      output_concurrent[side] = backward(tractions[side].profile, g, spectrum_concurrent[side]);
    }

    for (UInt side = 0; side < 2; ++side) {
      EXPECT_TRUE(sameBits(spectrum_concurrent[side], spectrum_sequential[side])) << "side " << side;
      EXPECT_TRUE(sameBits(output_concurrent[side], output_sequential[side])) << "side " << side;
    }
  }
}

} // namespace
