/**
 * @file   test_preintegrated_kernels.cc
 *
 * @brief  Tests of the PreintegratedKernels table against the
 *         pre-integration of SpectralConvolutionManager
 */
/* -------------------------------------------------------------------------- */
#include <gtest/gtest.h>
#include "modal_convolution_engine.hh"
#include "spectral_convolution_manager.hh"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>
/* -------------------------------------------------------------------------- */
// The library is compiled with OpenMP, but this directory is not, so omp.h
// may not be on the include path. Declare the two functions we need.
#if defined(CRACKLET_USE_OPENMP)
extern "C" {
void omp_set_num_threads(int nb_threads);
int omp_get_max_threads(void);
}
#endif

namespace {

using KernelFunctor = ConvolutionManager::KernelFunctor;

const UInt nb_kernels = 4;
const char * kernel_files[3] = {"nu_.33_h11.dat", "nu_.33_h22.dat", "nu_.33_k12.dat"};
// Wave speed ratio cs_top/cs_bot of tests/asperity_3d: the bottom side divides
// the wavenumbers by it
const Real wave_speed_ratio = 3100. / 1263.;

/* -------------------------------------------------------------------------- */
// Grid of modes, built with the expressions of SpectralModel::initModel and
// SpectralModel::initFrequency
struct Modes {
  // Step of the numerical integration, beta * dxmin
  Real dx;
  // Wavenumber q of each mode (q00 in SpectralModel)
  std::vector<Real> q;
  UInt nele_fft_x;
};

Modes buildModes(UInt nex, UInt nez, Real X, Real Z) {

  Modes modes;
  Real dx0 = X / (Real)nex;
  Real q0x = 2 * M_PI / (dx0 * (Real)nex);
  Real q0z = 0.;
  Real dxmin = dx0;
  if (nez > 1) {
    Real dx1 = Z / (Real)nez;
    q0z = 2 * M_PI / (dx1 * (Real)nez);
    dxmin = std::min(dx0, dx1);
  }
  modes.dx = CS_DT_OVER_DX * dxmin;

  UInt nfft_x = nex / 2 + 1;
  UInt nfft_z = nez;
  modes.nele_fft_x = nfft_x;
  modes.q.resize(nfft_x * nfft_z - 1);

  if (nez == 1) {
    for (UInt k = 0; k < nfft_x - 1; ++k)
      modes.q[k] = (Real)(k + 1) * q0x;
  } else {
    for (UInt m = 0; m < nfft_z; ++m) {
      for (UInt k = 0; k < nfft_x; ++k) {
        if (k == 0 && m == 0) continue;
        if (m <= nfft_z / 2)
          modes.q[k + nfft_x * m - 1] =
              sqrt((Real)k * q0x * (Real)k * q0x + (Real)m * q0z * (Real)m * q0z);
        else
          modes.q[k + nfft_x * m - 1] =
              sqrt((Real)k * q0x * (Real)k * q0x
                   + (Real)(nfft_z - m) * q0z * (Real)(nfft_z - m) * q0z);
      }
    }
  }
  return modes;
}

// Modal numbers of one side, as in SpectralModel::initConvolutionEngines
std::vector<Real> modalNumbers(const Modes & modes, Real side_ratio) {
  std::vector<Real> modal_numbers(modes.q.size());
  for (UInt m = 0; m < modes.q.size(); ++m)
    modal_numbers[m] = modes.q[m] / side_ratio;
  return modal_numbers;
}

// Cuts as in SpectralConvolutionManager::init
std::vector<UInt> managerCuts(Real dx, const std::vector<Real> & modal_numbers,
                             Real cut, UInt nb_time) {
  if (nb_time == 0) nb_time = std::numeric_limits<UInt>::max();
  std::vector<UInt> cuts(modal_numbers.size());
  for (UInt i = 0; i < modal_numbers.size(); ++i)
    cuts[i] = std::min(nb_time, (UInt)(cut / (dx * modal_numbers[i])) - 1);
  return cuts;
}

/* -------------------------------------------------------------------------- */
// Gives access to the pre-integrated kernel array K of the manager
class ManagerKernels : public SpectralConvolutionManager {
public:
  ManagerKernels(Real dx, std::vector<Real> & modal_numbers)
      : SpectralConvolutionManager(dx, modal_numbers, 1, ::nb_kernels) {}
  const Real * preintegratedKernels() const { return K; }
};

// Functors of SpectralModel: three kernel files and H_33
void setModelFunctors(PreintegratedKernels & table) {
  for (UInt k = 0; k < 3; ++k) {
    auto functor = std::make_unique<KernelFunctor>();
    functor->loadKernelFromFile(kernel_files[k]);
    table.setFunctor(k, std::move(functor));
  }
  table.setFunctor(3, std::make_unique<ConvolutionManager::H_33>());
}

std::uint64_t bitsOf(Real value) {
  std::uint64_t bits;
  std::memcpy(&bits, &value, sizeof(bits));
  return bits;
}

// Every row of every mode, up to its cut
std::vector<Real> dumpRows(const PreintegratedKernels & table, const std::vector<UInt> & cuts,
                           UInt nb_kernels_in_table) {
  std::vector<Real> dump;
  for (UInt mode = 0; mode < cuts.size(); ++mode)
    for (UInt k = 0; k < nb_kernels_in_table; ++k) {
      const Real * row = table.row(k, mode);
      dump.insert(dump.end(), row, row + cuts[mode]);
    }
  return dump;
}

// Number of distinct rows the modes read
UInt nbDistinctRows(const PreintegratedKernels & table, UInt nb_modes) {
  std::set<const Real *> rows;
  for (UInt mode = 0; mode < nb_modes; ++mode)
    rows.insert(table.row(0, mode));
  return rows.size();
}

bool sameBytes(const std::vector<Real> & a, const std::vector<Real> & b) {
  return a.size() == b.size()
         && std::memcmp(a.data(), b.data(), a.size() * sizeof(Real)) == 0;
}

/* -------------------------------------------------------------------------- */
// Fill the manager and the table for every entry and compare bit for bit
void compareWithManager(UInt nex, UInt nez, Real side_ratio, Real cut, UInt nb_time,
                       UInt block) {
  Modes modes = buildModes(nex, nez, 1.0, 0.25);
  std::vector<Real> modal_numbers = modalNumbers(modes, side_ratio);
  std::vector<UInt> cuts = managerCuts(modes.dx, modal_numbers, cut, nb_time);
  UInt nb_modes = modal_numbers.size();
  UInt nb_steps = *std::max_element(cuts.begin(), cuts.end());
  ASSERT_LT(nb_steps, 100000u) << "test setup: cuts too long for the manager run";

  ManagerKernels manager(modes.dx, modal_numbers);
  Idx manager_size = manager.init(cut, nb_time, false);
  for (UInt k = 0; k < 3; ++k)
    manager.loadKernel(kernel_files[k], k);
  *manager.getKernelFunctor(3) = new ConvolutionManager::H_33();

  // Layout of the manager K array: kernel k of mode i starts at
  // k*size_per_field + k_start[i], with k_start the running sum of the cuts
  std::vector<Idx> k_start(nb_modes);
  Idx size_per_field = 0;
  for (UInt i = 0; i < nb_modes; ++i) {
    k_start[i] = size_per_field;
    size_per_field += cuts[i];
  }
  ASSERT_EQ(manager_size, (2 + nb_kernels) * size_per_field);

  std::vector<Real> zeros(2 * nb_modes, 0.);
  for (UInt step = 0; step < nb_steps; ++step)
    manager.storeFields(zeros.data());

  PreintegratedKernels table(modes.dx, modal_numbers, cuts, nb_kernels);
  setModelFunctors(table);
  for (UInt n = 0; n < nb_steps; n += block)
    table.extendTo(std::min(n + block, nb_steps));

  const Real * K = manager.preintegratedKernels();
  Idx nb_compared = 0;
  Idx nb_different = 0;
  for (UInt i = 0; i < nb_modes; ++i) {
    for (UInt k = 0; k < nb_kernels; ++k) {
      const Real * row = table.row(k, i);
      const Real * manager_row = K + k * size_per_field + k_start[i];
      for (UInt n = 0; n < cuts[i]; ++n) {
        ++nb_compared;
        if (bitsOf(row[n]) != bitsOf(manager_row[n])) {
          if (nb_different == 0)
            ADD_FAILURE() << "first difference: mode " << i << " kernel " << k
                          << " entry " << n << ": " << row[n] << " vs manager "
                          << manager_row[n];
          ++nb_different;
        }
      }
    }
  }
  EXPECT_EQ(nb_different, 0u) << "of " << nb_compared << " entries";
  EXPECT_EQ(nb_compared, nb_kernels * size_per_field);
}

} // namespace

TEST(PreintegratedKernels, BitwiseEqualToManager2D) {
  for (Real side_ratio : {1.0, wave_speed_ratio}) {
    SCOPED_TRACE("side ratio " + std::to_string(side_ratio));
    compareWithManager(256, 1, side_ratio, 25., 0, 1);
    compareWithManager(256, 1, side_ratio, 25., 3000, 8);
  }
}

TEST(PreintegratedKernels, BitwiseEqualToManager3D) {
  for (Real side_ratio : {1.0, wave_speed_ratio}) {
    SCOPED_TRACE("side ratio " + std::to_string(side_ratio));
    compareWithManager(64, 16, side_ratio, 25., 0, 8);
    compareWithManager(64, 16, side_ratio, 25., 400, 7);
  }
}

TEST(PreintegratedKernels, SharesRowsOfEqualModalNumbers3D) {
  Modes modes = buildModes(64, 16, 1.0, 0.25);
  for (Real side_ratio : {1.0, wave_speed_ratio}) {
    std::vector<Real> modal_numbers = modalNumbers(modes, side_ratio);
    std::vector<UInt> cuts = managerCuts(modes.dx, modal_numbers, 25., 400);
    PreintegratedKernels table(modes.dx, modal_numbers, cuts, nb_kernels);

    std::set<std::pair<std::uint64_t, UInt>> distinct;
    for (UInt m = 0; m < cuts.size(); ++m)
      distinct.insert({bitsOf(modal_numbers[m]), cuts[m]});
    EXPECT_EQ(nbDistinctRows(table, cuts.size()), distinct.size());
    EXPECT_LT(nbDistinctRows(table, cuts.size()), modal_numbers.size());

    // Modes (k, m) and (k, nz - m) have the same wavenumber
    UInt nfft_x = modes.nele_fft_x;
    UInt nz = 16;
    for (UInt m = 1; m < nz / 2; ++m) {
      for (UInt k = 0; k < nfft_x; ++k) {
        UInt mode_a = k + nfft_x * m - 1;
        UInt mode_b = k + nfft_x * (nz - m) - 1;
        for (UInt kernel = 0; kernel < nb_kernels; ++kernel)
          EXPECT_EQ(table.row(kernel, mode_a), table.row(kernel, mode_b));
      }
    }

  }
}

TEST(PreintegratedKernels, IndependentOfThreadCount) {
#if defined(CRACKLET_USE_OPENMP)
  Modes modes = buildModes(64, 16, 1.0, 0.25);
  std::vector<Real> modal_numbers = modalNumbers(modes, wave_speed_ratio);
  std::vector<UInt> cuts = managerCuts(modes.dx, modal_numbers, 25., 0);
  UInt max_cut = *std::max_element(cuts.begin(), cuts.end());

  int initial_threads = omp_get_max_threads();
  std::vector<Real> reference;
  for (int nb_threads : {1, 2, 4, 16}) {
    omp_set_num_threads(nb_threads);
    PreintegratedKernels table(modes.dx, modal_numbers, cuts, nb_kernels);
    setModelFunctors(table);
    for (UInt n = 0; n < max_cut; n += 8)
      table.extendTo(n + 8);
    if (reference.empty())
      reference = dumpRows(table, cuts, nb_kernels);
    else
      EXPECT_TRUE(sameBytes(reference, dumpRows(table, cuts, nb_kernels))) << nb_threads << " threads";
  }
  omp_set_num_threads(initial_threads);
#else
  GTEST_SKIP() << "built without OpenMP";
#endif
}
