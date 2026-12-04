/**
 * @file   test_kernel_file_cut_off.cc
 *
 * @brief  A cut-off time longer than the kernel files stops at set-up
 *
 * KernelFunctor::operator() interpolates the samples of a kernel file between
 * the two samples around tau and does not check that tau lies inside the file.
 * The shipped files end at tau = 100. The pre-integrated kernel table
 * evaluates a row with cut N and modal number alpha up to tau = N*dx*alpha,
 * which is below the cut-off time when the cut comes from it. A longer
 * cut-off time would read past the end of the samples without a word.
 * PreintegratedKernels::setFunctor checks the largest tau of the rows
 * against the file once, at set-up.
 */
/* -------------------------------------------------------------------------- */
#include <gtest/gtest.h>
#include "modal_convolution_engine.hh"
#include "spectral_model.hh"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>
#include <memory>
#include <string>
#include <vector>
/* -------------------------------------------------------------------------- */
namespace {

using KernelFunctor = ConvolutionManager::KernelFunctor;

// 2001 samples, 0.05 apart: the last one is at tau = 100
const char * kernel_file = "nu_.33_h11.dat";
const Real file_end = 100.;

std::unique_ptr<KernelFunctor> fileKernel() {
  auto functor = std::make_unique<KernelFunctor>();
  functor->loadKernelFromFile(kernel_file);
  return functor;
}

// Largest tau that the interpolation of the file can evaluate: below the last
// sample, and close enough to it that the quotient tau/0.05 does not round up
// to the index of the last sample
Real lastCoveredTau() {
  Real tau = file_end;
  while (tau / 0.05 >= 2000.)
    tau = std::nextafter(tau, 0.);
  return tau;
}

// Modal numbers and history lengths of the 2D model used by SpectralModel:
// 256 points on a unit length, beta = 0.2, one material
struct Rows {
  Real dx;
  std::vector<Real> modal_numbers;
  std::vector<UInt> cuts;
};

Rows modelRows(UInt time_cut, UInt nb_time_steps) {
  const UInt nx = 256;
  Rows rows;
  rows.dx = 0.2 / nx;
  for (UInt k = 1; k < nx / 2 + 1; ++k)
    rows.modal_numbers.push_back(k * 2 * M_PI);
  // the history lengths of SpectralConvolutionManager::init
  for (Real alpha : rows.modal_numbers)
    rows.cuts.push_back(std::min(nb_time_steps == 0 ? std::numeric_limits<UInt>::max() : nb_time_steps,
                                 (UInt)(time_cut / (rows.dx * alpha)) - 1));
  return rows;
}

} // namespace

/* -------------------------------------------------------------------------- */
TEST(KernelFileCutOff, CoversTauMatchesTheInterpolation) {
  auto kernel = fileKernel();
  const Real last = lastCoveredTau();
  EXPECT_LT(last, file_end);
  EXPECT_TRUE(kernel->coversTau(0.));
  EXPECT_TRUE(kernel->coversTau(last));
  EXPECT_FALSE(kernel->coversTau(std::nextafter(last, file_end)));
  EXPECT_FALSE(kernel->coversTau(file_end));
  // The interpolation at the last covered tau reads the last two samples
  EXPECT_TRUE(std::isfinite((*kernel)(last)));

  KernelFunctor without_file;
  EXPECT_FALSE(without_file.coversTau(0.));
}

TEST(KernelFileCutOff, ProductionCutOffIsAccepted) {
  // tcut = 100 with no limit on the number of steps: the longest history ends
  // one step before tau = 100
  Rows rows = modelRows(100, 0);
  PreintegratedKernels table(rows.dx, rows.modal_numbers, rows.cuts, 1);
  table.setFunctor(0, fileKernel());
  table.extendTo(*std::max_element(rows.cuts.begin(), rows.cuts.end()));
}

/* -------------------------------------------------------------------------- */
TEST(KernelFileCutOffDeathTest, CutOffOneBeyondTheFileIsRejected) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  Rows rows = modelRows(101, 0);
  PreintegratedKernels table(rows.dx, rows.modal_numbers, rows.cuts, 1);
  EXPECT_DEATH(table.setFunctor(0, fileKernel()),
               "needs the kernel up to tau = 10.*Use a shorter cut-off time");
}

TEST(KernelFileCutOffDeathTest, SpectralModelStopsAtSetUp) {
  // A 2D model with tcut = 150, beyond the end of the kernel files
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  const std::string dir = "kernel_file_cut_off/";
  std::filesystem::create_directories(dir);
  const Real nu = 0.33, E = 5.3e9, cs = 1263;
  EXPECT_DEATH(
      {
        SpectralModel model(64, 400, 1., nu, E, cs, 150, "Kernel file cut-off test", dir);
        model.initModel();
      },
      "kernel cut-off time is longer than the kernel file covers");
}
