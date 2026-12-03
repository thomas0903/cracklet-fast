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
 * cut-off time used to read past the end of the samples without a word.
 * PreintegratedKernels::setFunctor now checks the largest tau of the rows
 * against the file once, at set-up.
 */
/* -------------------------------------------------------------------------- */
#include <gtest/gtest.h>
#include "modal_convolution_engine.hh"
#include "preintegrated_kernels.hh"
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
  rows.cuts = ModalConvolutionEngine::historyLengths(time_cut, nb_time_steps, rows.dx,
                                                     rows.modal_numbers);
  return rows;
}

// A user kernel that reads a file through the built-in interpolation but
// returns zero beyond its end
struct ZeroBeyondFile : public KernelFunctor {
  Real operator()(Real tau) override {
    return coversTau(tau) ? KernelFunctor::operator()(tau) : 0.;
  }
};

} // namespace

/* -------------------------------------------------------------------------- */
TEST(KernelFileCutOff, CoversTauMatchesTheInterpolation) {
  auto kernel = fileKernel();
  EXPECT_EQ(kernel->getFileName(), kernel_file);
  EXPECT_EQ(kernel->getLastSampleTau(), file_end);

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
  EXPECT_EQ(without_file.getLastSampleTau(), 0.);
  EXPECT_TRUE(without_file.getFileName().empty());
}

TEST(KernelFileCutOff, RowEndingAtTheLastCoveredTauIsFilled) {
  // One entry with dx = 1 evaluates the kernel at 0 and at alpha
  const Real alpha = lastCoveredTau();
  PreintegratedKernels table(1., {alpha}, {1}, 1, 0);
  table.setFunctor(0, fileKernel());
  table.extendTo(1);
  EXPECT_TRUE(std::isfinite(table.row(0, 0)[0]));
}

TEST(KernelFileCutOff, ProductionCutOffIsAccepted) {
  // tcut = 100 with no limit on the number of steps: the longest history ends
  // one step before tau = 100
  Rows rows = modelRows(100, 0);
  PreintegratedKernels table(rows.dx, rows.modal_numbers, rows.cuts, 1, 0);
  table.setFunctor(0, fileKernel());
  table.extendTo(*std::max_element(rows.cuts.begin(), rows.cuts.end()));
}

TEST(KernelFileCutOff, LongerCutOffWithFewStepsIsAccepted) {
  // tcut = 150, but 100 steps keep every history below tau = 63 (the highest
  // mode, alpha = 128*2*pi, reaches 100*dx*alpha)
  Rows rows = modelRows(150, 100);
  PreintegratedKernels table(rows.dx, rows.modal_numbers, rows.cuts, 1, 0);
  table.setFunctor(0, fileKernel());
  table.extendTo(100);
}

TEST(KernelFileCutOff, UserKernelIsNotChecked) {
  Rows rows = modelRows(150, 0);
  PreintegratedKernels table(rows.dx, rows.modal_numbers, rows.cuts, 1, 0);
  auto kernel = std::make_unique<ZeroBeyondFile>();
  kernel->loadKernelFromFile(kernel_file);
  table.setFunctor(0, std::move(kernel));
  table.extendTo(*std::max_element(rows.cuts.begin(), rows.cuts.end()));
}

/* -------------------------------------------------------------------------- */
TEST(KernelFileCutOffDeathTest, RowOneDoubleBeyondTheLastCoveredTauIsRejected) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  const Real alpha = std::nextafter(lastCoveredTau(), file_end);
  PreintegratedKernels table(1., {alpha}, {1}, 1, 0);
  EXPECT_DEATH(table.setFunctor(0, fileKernel()),
               "kernel cut-off time is longer than the kernel file nu_.33_h11.dat covers");
}

TEST(KernelFileCutOffDeathTest, CutOffOneBeyondTheFileIsRejected) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  Rows rows = modelRows(101, 0);
  PreintegratedKernels table(rows.dx, rows.modal_numbers, rows.cuts, 1, 0);
  EXPECT_DEATH(table.setFunctor(0, fileKernel()),
               "the file ends at tau = 100\\. Use a cut-off time of at most 100, or give the model "
               "a number of time steps small enough");
}

TEST(KernelFileCutOffDeathTest, SpectralModelStopsAtSetUp) {
  // The case of the audit: a 2D model with tcut = 150
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  const std::string dir = "kernel_file_cut_off/";
  std::filesystem::create_directories(dir);
  const Real nu = 0.33, E = 5.3e9, cs = 1263;
  EXPECT_DEATH(
      {
        SpectralModel model(64, 400, 1., nu, E, cs, 150, "Kernel file cut-off test", dir);
        model.initModel();
      },
      "kernel cut-off time is longer than the kernel file nu_.33_h11.dat covers");
}
