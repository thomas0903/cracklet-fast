// The FFT set-up of CrackProfile: its plans and spectrum buffer belong to the
// profile. Finalizing the FFTs of one profile leaves the plans of the others
// usable, setting up a profile twice and copying or moving a profile are
// safe, every set-up is released exactly once, and a transform without a
// set-up stops with a message.
#include "crack_profile.hh"

#include <gtest/gtest.h>

#include <algorithm>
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

namespace {

const UInt dim = 3;

struct Grid {
  UInt nex, nez;
};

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
  std::vector<Real> full_spectrum(2 * dim * n_modes, 0.);
  for (UInt d = 0; d < dim; ++d)
    std::memcpy(full_spectrum.data() + 2 * (d * n_modes + 1), spectrum.data() + 2 * d * (n_modes - 1),
                sizeof(Real) * 2 * (n_modes - 1));
  profile.backwardFFT(full_spectrum.data(), dim);
  return profile.getValues();
}

bool sameBits(const std::vector<Real> &a, const std::vector<Real> &b) {
  return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(Real)) == 0;
}

const Grid grid = {256, 64};

/* -------------------------------------------------------------------------- */
// Destroying a model called fftw_cleanup, which invalidates the plans of
// every profile still alive, such as those of another model.
TEST(CrackProfileFFT, FinalizingOneProfileKeepsTheOthersUsable) {
  const std::vector<Real> input = randomValues(nbPoints(grid) * dim, 3);

  std::vector<Real> reference;
  {
    FFTProfile first(grid, true);
    reference = forward(first.profile, grid, input);
    {
      FFTProfile second(grid, true);
      FFTProfile third(grid, false);
      EXPECT_TRUE(sameBits(forward(second.profile, grid, input), reference));
    }
    // second and third are finalized, first must still work
    EXPECT_TRUE(sameBits(forward(first.profile, grid, input), reference));
  }
  // every plan is gone, FFTW was cleaned up: start again
  FFTProfile fourth(grid, true);
  EXPECT_TRUE(sameBits(forward(fourth.profile, grid, input), reference));

  // finalizing twice is harmless
  fourth.profile.finalizeFFT();
  fourth.profile.finalizeFFT();
}

/* -------------------------------------------------------------------------- */
// initFFT on a profile that already has FFTs replaces them.
TEST(CrackProfileFFT, InitFFTTwiceReplacesTheSetUp) {
  CrackProfile tractions;
  tractions.SetGridSize({grid.nex, grid.nez}, dim);
  tractions.initFFT(true, dim);
  tractions.initFFT(false, dim);

  FFTProfile displacements(grid, true);
  const std::vector<Real> input = randomValues(nbPoints(grid) * dim, 6);
  const std::vector<Real> spectrum = forward(displacements.profile, grid, input);
  FFTProfile reference(grid, false);
  EXPECT_TRUE(sameBits(backward(tractions, grid, spectrum), backward(reference.profile, grid, spectrum)));
}

/* -------------------------------------------------------------------------- */
// A copy has the values and the shape of the original and no FFT set-up of
// its own; a move takes the set-up along. The copies shared the plan and the
// spectrum buffer, which were then freed twice.
TEST(CrackProfileFFT, CopiesDoNotShareTheFFTSetUp) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  const std::vector<Real> input = randomValues(nbPoints(grid) * dim, 7);
  std::vector<Real> spectrum(2 * dim * (nbModes(grid) - 1));

  FFTProfile original(grid, true);
  const std::vector<Real> reference = forward(original.profile, grid, input);

  CrackProfile copy(original.profile);
  EXPECT_EQ(copy.shape(), original.profile.shape());
  EXPECT_TRUE(sameBits(copy.getValues(), input));
  EXPECT_DEATH(copy.stridedFFT(spectrum.data(), dim), "stridedFFT called before initFFT");

  CrackProfile assigned;
  assigned = original.profile;
  EXPECT_TRUE(sameBits(assigned.getValues(), input));
  EXPECT_DEATH(assigned.stridedFFT(spectrum.data(), dim), "stridedFFT called before initFFT");

  copy.finalizeFFT();
  assigned.finalizeFFT();
  EXPECT_TRUE(sameBits(forward(original.profile, grid, input), reference));

  CrackProfile moved(std::move(original.profile));
  EXPECT_DEATH(original.profile.stridedFFT(spectrum.data(), dim), "stridedFFT called before initFFT");
  EXPECT_TRUE(sameBits(forward(moved, grid, input), reference));
}

/* -------------------------------------------------------------------------- */
TEST(CrackProfileFFT, TransformsBeforeInitFFTStopWithAMessage) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  CrackProfile profile({grid.nex, grid.nez}, nbPoints(grid) * dim);
  std::vector<Real> spectrum(2 * dim * nbModes(grid));
  EXPECT_DEATH(profile.stridedFFT(spectrum.data(), dim), "stridedFFT called before initFFT");
  EXPECT_DEATH(profile.backwardFFT(spectrum.data(), dim), "backwardFFT called before initFFT");
}

/* -------------------------------------------------------------------------- */
// FFTW keeps wisdom from the plans made in the process until it is cleaned
// up, which CrackProfile does when the last profile with an FFT set-up
// releases it. Wisdom noted just before a profile is released therefore
// shows whether that release cleaned up FFTW.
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

// Releases profiles with FFTs in the ways that matter and checks after each
// step whether FFTW has been cleaned up. Returns the number of failed checks,
// after printing them to stderr.
int checkReleasesOfTheFFTSetUp() {
  FFTWCleanupProbe fftw;
  int failures = 0;
  auto expectCleanedUp = [&](bool expected, const char *step) {
    if (fftw.cleanedUp() != expected) {
      std::cerr << step << ": FFTW " << (expected ? "not cleaned up" : "cleaned up too early") << std::endl;
      ++failures;
    }
  };
  auto withFFTs = [](bool forward) {
    auto profile = std::make_unique<CrackProfile>();
    profile->SetGridSize({64, 16}, dim);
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
    // a new set-up replaces the old one: FFTW stays as it is
    auto profile = withFFTs(true);
    fftw.addWisdom();
    profile->initFFT(false, dim);
    expectCleanedUp(false, "only profile set up again");
    profile->finalizeFFT();
    expectCleanedUp(true, "set up again, then finalized");
    fftw.addWisdom();
    profile.reset();
    expectCleanedUp(false, "finalized, then destroyed");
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
  return failures;
}

// Every FFT set-up is released exactly once, by finalizeFFT, by a new
// initFFT, by an assignment or by the destructor, and FFTW is cleaned up when
// the last one goes. The checks run in a new process, where no profile of an
// earlier test can be alive.
TEST(CrackProfileFFT, EveryFFTSetUpIsReleasedOnce) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(std::exit(checkReleasesOfTheFFTSetUp()), ::testing::ExitedWithCode(0), "");
}

} // namespace
