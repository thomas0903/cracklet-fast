/**
 * @file   test_preintegrated_kernels.cc
 *
 * @brief  Tests of the PreintegratedKernels table against the legacy
 *         pre-integration of SpectralConvolutionManager
 */
/* -------------------------------------------------------------------------- */
#include <gtest/gtest.h>
#include "preintegrated_kernels.hh"
#include "spectral_convolution_manager.hh"
#include <gsl/gsl_sf_bessel.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <memory>
#include <set>
#include <string>
#include <typeinfo>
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

// Modal numbers of one side, as in SpectralModel::initConvolutionManagers
std::vector<Real> modalNumbers(const Modes & modes, Real side_ratio) {
  std::vector<Real> modal_numbers(modes.q.size());
  for (UInt m = 0; m < modes.q.size(); ++m)
    modal_numbers[m] = modes.q[m] / side_ratio;
  return modal_numbers;
}

// Cuts as in SpectralConvolutionManager::init
std::vector<UInt> legacyCuts(Real dx, const std::vector<Real> & modal_numbers,
                             Real cut, UInt nb_time) {
  if (nb_time == 0) nb_time = std::numeric_limits<UInt>::max();
  std::vector<UInt> cuts(modal_numbers.size());
  for (UInt i = 0; i < modal_numbers.size(); ++i)
    cuts[i] = std::min(nb_time, (UInt)(cut / (dx * modal_numbers[i])) - 1);
  return cuts;
}

/* -------------------------------------------------------------------------- */
// Gives access to the pre-integrated kernel array K of the legacy manager
class LegacyKernels : public SpectralConvolutionManager {
public:
  LegacyKernels(Real dx, std::vector<Real> & modal_numbers)
      : SpectralConvolutionManager(dx, modal_numbers, 1, ::nb_kernels) {}
  const Real * preintegratedKernels() const { return K; }
};

// Same as ConvolutionManager::H_33, but a user type, and it counts its calls
struct CountingH33 : public KernelFunctor {
  explicit CountingH33(Idx * counter) : counter(counter) {}
  Real operator()(Real tau) override {
    ++(*counter);
    if (tau != 0)
      return gsl_sf_bessel_J1(tau) / tau;
    else
      return 0.5;
  }
  Idx * counter;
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

// Every row of every mode, whole stride, as raw bytes
std::vector<Real> dumpRows(const PreintegratedKernels & table) {
  std::vector<Real> dump;
  for (UInt mode = 0; mode < table.getNbModes(); ++mode)
    for (UInt k = 0; k < table.getNbKernels(); ++k) {
      const Real * row = table.row(k, mode);
      dump.insert(dump.end(), row, row + table.rowStride(mode));
    }
  return dump;
}

bool sameBytes(const std::vector<Real> & a, const std::vector<Real> & b) {
  return a.size() == b.size()
         && std::memcmp(a.data(), b.data(), a.size() * sizeof(Real)) == 0;
}

// Kernel evaluations needed to fill every distinct row up to nb_entries
// when each sample point is evaluated once
Idx expectedEvaluations(const std::vector<Real> & modal_numbers,
                        const std::vector<UInt> & cuts, UInt nb_entries) {
  std::set<std::pair<std::uint64_t, UInt>> rows;
  Idx count = 0;
  for (UInt m = 0; m < cuts.size(); ++m) {
    if (!rows.insert({bitsOf(modal_numbers[m]), cuts[m]}).second) continue;
    UInt filled = std::min(cuts[m], nb_entries);
    if (filled > 0) count += filled + 1;
  }
  return count;
}

/* -------------------------------------------------------------------------- */
// Fill the legacy manager and the table for every entry and compare bit for bit
void compareWithLegacy(UInt nex, UInt nez, Real side_ratio, Real cut, UInt nb_time,
                       UInt block) {
  Modes modes = buildModes(nex, nez, 1.0, 0.25);
  std::vector<Real> modal_numbers = modalNumbers(modes, side_ratio);
  std::vector<UInt> cuts = legacyCuts(modes.dx, modal_numbers, cut, nb_time);
  UInt nb_modes = modal_numbers.size();
  UInt nb_steps = *std::max_element(cuts.begin(), cuts.end());
  ASSERT_LT(nb_steps, 100000u) << "test setup: cuts too long for the legacy run";

  LegacyKernels legacy(modes.dx, modal_numbers);
  Idx legacy_size = legacy.init(cut, nb_time, false);
  for (UInt k = 0; k < 3; ++k)
    legacy.loadKernel(kernel_files[k], k);
  *legacy.getKernelFunctor(3) = new ConvolutionManager::H_33();

  // Layout of the legacy K array: kernel k of mode i starts at
  // k*size_per_field + k_start[i], with k_start the running sum of the cuts
  std::vector<Idx> k_start(nb_modes);
  Idx size_per_field = 0;
  for (UInt i = 0; i < nb_modes; ++i) {
    k_start[i] = size_per_field;
    size_per_field += cuts[i];
  }
  ASSERT_EQ(legacy_size, (2 + nb_kernels) * size_per_field);

  std::vector<Real> zeros(2 * nb_modes, 0.);
  for (UInt step = 0; step < nb_steps; ++step)
    legacy.storeFields(zeros.data());

  PreintegratedKernels table(modes.dx, modal_numbers, cuts, nb_kernels, 8);
  setModelFunctors(table);
  for (UInt n = 0; n < nb_steps; n += block)
    table.extendTo(std::min(n + block, nb_steps));

  const Real * K = legacy.preintegratedKernels();
  Idx nb_compared = 0;
  Idx nb_different = 0;
  for (UInt i = 0; i < nb_modes; ++i) {
    for (UInt k = 0; k < nb_kernels; ++k) {
      const Real * row = table.row(k, i);
      const Real * legacy_row = K + k * size_per_field + k_start[i];
      for (UInt n = 0; n < cuts[i]; ++n) {
        ++nb_compared;
        if (bitsOf(row[n]) != bitsOf(legacy_row[n])) {
          if (nb_different == 0)
            ADD_FAILURE() << "first difference: mode " << i << " kernel " << k
                          << " entry " << n << ": " << row[n] << " vs legacy "
                          << legacy_row[n];
          ++nb_different;
        }
      }
    }
  }
  EXPECT_EQ(nb_different, 0u) << "of " << nb_compared << " entries";
  EXPECT_EQ(nb_compared, nb_kernels * size_per_field);
}

} // namespace

/* -------------------------------------------------------------------------- */
TEST(PreintegratedKernels, BitwiseEqualToLegacy2D) {
  for (Real side_ratio : {1.0, wave_speed_ratio}) {
    SCOPED_TRACE("side ratio " + std::to_string(side_ratio));
    compareWithLegacy(256, 1, side_ratio, 25., 0, 1);
    compareWithLegacy(256, 1, side_ratio, 25., 3000, 8);
  }
}

TEST(PreintegratedKernels, BitwiseEqualToLegacy3D) {
  for (Real side_ratio : {1.0, wave_speed_ratio}) {
    SCOPED_TRACE("side ratio " + std::to_string(side_ratio));
    compareWithLegacy(64, 16, side_ratio, 25., 0, 8);
    compareWithLegacy(64, 16, side_ratio, 25., 400, 7);
  }
}

/* -------------------------------------------------------------------------- */
TEST(PreintegratedKernels, SharesRowsOfEqualModalNumbers3D) {
  Modes modes = buildModes(64, 16, 1.0, 0.25);
  for (Real side_ratio : {1.0, wave_speed_ratio}) {
    std::vector<Real> modal_numbers = modalNumbers(modes, side_ratio);
    std::vector<UInt> cuts = legacyCuts(modes.dx, modal_numbers, 25., 400);
    PreintegratedKernels table(modes.dx, modal_numbers, cuts, nb_kernels, 8);

    std::set<std::pair<std::uint64_t, UInt>> distinct;
    for (UInt m = 0; m < cuts.size(); ++m)
      distinct.insert({bitsOf(modal_numbers[m]), cuts[m]});
    EXPECT_EQ(table.nbDistinctRows(), distinct.size());
    EXPECT_LT(table.nbDistinctRows(), modal_numbers.size());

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

    // Different modal numbers never share a row, and the kernels of a mode are adjacent
    for (UInt a = 0; a < cuts.size(); ++a) {
      for (UInt kernel = 0; kernel + 1 < nb_kernels; ++kernel)
        EXPECT_EQ(table.row(kernel + 1, a), table.row(kernel, a) + table.rowStride(a));
      for (UInt b = a + 1; b < cuts.size(); ++b) {
        bool same_key = modal_numbers[a] == modal_numbers[b] && cuts[a] == cuts[b];
        EXPECT_EQ(table.row(0, a) == table.row(0, b), same_key);
      }
    }
  }
}

TEST(PreintegratedKernels, DistinctRowsOfTheBenchmarkGrid) {
  // 256x64 asperity case: 8255 modes. The pairs (k, m) and (k, nz - m) always
  // share a row, which leaves 129*33 - 1 = 4256 rows at most. Other modes whose
  // modal numbers happen to be the same double, such as (3, 4) and (5, 0) when
  // the roundings agree, merge further. How many do depends on the platform
  // (FMA contraction of the sum of squares in initFrequency) and on the side
  // (dividing by the wave speed ratio can map two neighbouring doubles to one).
  Modes modes = buildModes(256, 64, 1.0, 0.25);
  ASSERT_EQ(modes.q.size(), 8255u);
  for (Real side_ratio : {1.0, wave_speed_ratio}) {
    std::vector<Real> modal_numbers = modalNumbers(modes, side_ratio);
    std::vector<UInt> cuts = legacyCuts(modes.dx, modal_numbers, 100., 600);
    PreintegratedKernels table(modes.dx, modal_numbers, cuts, nb_kernels, 8);

    std::set<std::pair<std::uint64_t, UInt>> distinct;
    for (UInt m = 0; m < cuts.size(); ++m)
      distinct.insert({bitsOf(modal_numbers[m]), cuts[m]});
    EXPECT_EQ(table.nbDistinctRows(), distinct.size());
    EXPECT_LE(table.nbDistinctRows(), 4256u);
    std::cout << "256x64, side ratio " << side_ratio << ": " << table.nbDistinctRows()
              << " distinct rows of " << modes.q.size() << " modes" << std::endl;
  }
}

TEST(PreintegratedKernels, AllDistinctAndAllEqual) {
  Modes modes = buildModes(256, 1, 1.0, 0.25);
  std::vector<Real> modal_numbers = modalNumbers(modes, 1.0);
  std::vector<UInt> cuts = legacyCuts(modes.dx, modal_numbers, 25., 0);
  PreintegratedKernels all_distinct(modes.dx, modal_numbers, cuts, nb_kernels, 8);
  EXPECT_EQ(all_distinct.nbDistinctRows(), modal_numbers.size());

  std::vector<Real> same(100, 0.37);
  std::vector<UInt> same_cuts(100, 50);
  PreintegratedKernels all_equal(0.01, same, same_cuts, nb_kernels, 8);
  EXPECT_EQ(all_equal.nbDistinctRows(), 1u);
  for (UInt m = 1; m < same.size(); ++m)
    EXPECT_EQ(all_equal.row(2, m), all_equal.row(2, 0));
}

TEST(PreintegratedKernels, NoSharingForDifferentCuts) {
  std::vector<Real> modal_numbers = {1.5, 1.5, 1.5, 2.5};
  std::vector<UInt> cuts = {5, 6, 5, 5};
  PreintegratedKernels table(0.01, modal_numbers, cuts, 1, 4);
  EXPECT_EQ(table.nbDistinctRows(), 3u);
  EXPECT_EQ(table.row(0, 0), table.row(0, 2));
  EXPECT_NE(table.row(0, 0), table.row(0, 1));
  EXPECT_NE(table.row(0, 0), table.row(0, 3));
}

/* -------------------------------------------------------------------------- */
TEST(PreintegratedKernels, BatchingDoesNotChangeTheBytes) {
  // Real 2D modes plus edge cases: cuts 0 and 1, and repeated modal numbers
  Modes modes = buildModes(64, 1, 1.0, 0.25);
  std::vector<Real> modal_numbers = modalNumbers(modes, wave_speed_ratio);
  std::vector<UInt> cuts = legacyCuts(modes.dx, modal_numbers, 25., 0);
  modal_numbers.insert(modal_numbers.end(), {3.0, 3.5, 3.0, 4.0});
  cuts.insert(cuts.end(), {0, 1, 0, 2});
  UInt max_cut = *std::max_element(cuts.begin(), cuts.end());
  UInt last = max_cut + 13;

  auto fill = [&](const std::vector<UInt> & sequence) {
    auto table = std::make_unique<PreintegratedKernels>(modes.dx, modal_numbers, cuts,
                                                        nb_kernels, 8);
    setModelFunctors(*table);
    for (UInt n : sequence) table->extendTo(n);
    EXPECT_EQ(table->nbFilledEntries(), last);
    return dumpRows(*table);
  };

  std::vector<Real> one_call = fill({last});

  std::vector<UInt> steps_of_one;
  for (UInt n = 0; n <= last; ++n) steps_of_one.push_back(n);
  EXPECT_TRUE(sameBytes(one_call, fill(steps_of_one)));

  // Uneven steps with repeats and a decreasing call, which must do nothing
  std::vector<UInt> uneven = {0, 0, 1, 1, 2, 9, 4, 17, 17, 64, 65, 200};
  for (UInt n = 300; n < last; n += 97) uneven.push_back(n);
  uneven.push_back(last);
  EXPECT_TRUE(sameBytes(one_call, fill(uneven)));
}

TEST(PreintegratedKernels, EachSampleEvaluatedOnceAndSerialForUserFunctors) {
  Modes modes = buildModes(64, 16, 1.0, 0.25);
  std::vector<Real> modal_numbers = modalNumbers(modes, 1.0);
  std::vector<UInt> cuts = legacyCuts(modes.dx, modal_numbers, 10., 0);
  modal_numbers.insert(modal_numbers.end(), {3.0, 3.5});
  cuts.insert(cuts.end(), {0, 1});
  UInt max_cut = *std::max_element(cuts.begin(), cuts.end());

  Idx counter = 0;
  PreintegratedKernels counted(modes.dx, modal_numbers, cuts, 1, 8);
  counted.setFunctor(0, std::make_unique<CountingH33>(&counter));
  EXPECT_FALSE(counted.canFillInParallel());

  counted.extendTo(0);
  EXPECT_EQ(counter, 0u);
  EXPECT_EQ(counted.nbFilledEntries(), 0u);

  for (UInt n : {3u, 3u, 10u, 11u, 50u, max_cut, max_cut + 100}) {
    counted.extendTo(n);
    EXPECT_EQ(counter, expectedEvaluations(modal_numbers, cuts, n)) << "after extendTo(" << n << ")";
  }

  // Same values as the built-in H_33, filled in parallel when OpenMP is on
  PreintegratedKernels builtin(modes.dx, modal_numbers, cuts, 1, 8);
  builtin.setFunctor(0, std::make_unique<ConvolutionManager::H_33>());
  EXPECT_TRUE(builtin.canFillInParallel());
  const KernelFunctor & functor = builtin.getFunctor(0);
  EXPECT_TRUE(typeid(functor) == typeid(ConvolutionManager::H_33));
  builtin.extendTo(max_cut + 100);
  EXPECT_TRUE(sameBytes(dumpRows(counted), dumpRows(builtin)));

  // One user functor among built-in ones is enough to fill serially
  PreintegratedKernels mixed(modes.dx, modal_numbers, cuts, nb_kernels, 8);
  setModelFunctors(mixed);
  EXPECT_TRUE(mixed.canFillInParallel());
  Idx mixed_counter = 0;
  mixed.setFunctor(2, std::make_unique<CountingH33>(&mixed_counter));
  EXPECT_FALSE(mixed.canFillInParallel());
}

TEST(PreintegratedKernels, IndependentOfThreadCount) {
#if defined(CRACKLET_USE_OPENMP)
  Modes modes = buildModes(64, 16, 1.0, 0.25);
  std::vector<Real> modal_numbers = modalNumbers(modes, wave_speed_ratio);
  std::vector<UInt> cuts = legacyCuts(modes.dx, modal_numbers, 25., 0);
  UInt max_cut = *std::max_element(cuts.begin(), cuts.end());

  int initial_threads = omp_get_max_threads();
  std::vector<Real> reference;
  for (int nb_threads : {1, 2, 4, 16}) {
    omp_set_num_threads(nb_threads);
    PreintegratedKernels table(modes.dx, modal_numbers, cuts, nb_kernels, 8);
    setModelFunctors(table);
    ASSERT_TRUE(table.canFillInParallel());
    for (UInt n = 0; n < max_cut; n += 8)
      table.extendTo(n + 8);
    if (reference.empty())
      reference = dumpRows(table);
    else
      EXPECT_TRUE(sameBytes(reference, dumpRows(table))) << nb_threads << " threads";
  }
  omp_set_num_threads(initial_threads);
#else
  GTEST_SKIP() << "built without OpenMP";
#endif
}

/* -------------------------------------------------------------------------- */
TEST(PreintegratedKernels, PaddingIsZeroAndRowsAreAligned) {
  std::vector<Real> modal_numbers = {0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.7};
  std::vector<UInt> cuts = {0, 1, 2, 7, 8, 9, 30};
  for (UInt padding : {0u, 1u, 8u, 13u}) {
    PreintegratedKernels table(0.05, modal_numbers, cuts, nb_kernels, padding);
    setModelFunctors(table);
    auto check = [&](UInt filled) {
      for (UInt m = 0; m < cuts.size(); ++m) {
        EXPECT_EQ(table.getCut(m), cuts[m]);
        EXPECT_GE(table.rowStride(m), (Idx)cuts[m] + padding);
        for (UInt k = 0; k < nb_kernels; ++k) {
          const Real * row = table.row(k, m);
          EXPECT_EQ(reinterpret_cast<std::uintptr_t>(row) % 64, 0u);
          // Valid entries are non-zero for these kernels; everything from the cut on is +0.
          // Entries between the filled part and the cut are unspecified.
          for (UInt n = 0; n < std::min(cuts[m], filled); ++n)
            EXPECT_NE(row[n], 0.);
          for (UInt n = cuts[m]; n < table.rowStride(m); ++n)
            EXPECT_EQ(bitsOf(row[n]), 0u) << "mode " << m << " kernel " << k << " entry " << n;
        }
      }
    };
    check(0);
    table.extendTo(1);
    check(1);
    table.extendTo(5);
    check(5);
    table.extendTo(1000);
    check(1000);
  }
}

TEST(PreintegratedKernels, MemoryEstimateMatches) {
  struct Case { UInt nex, nez; Real side_ratio; Real cut; UInt nb_time; UInt padding; };
  for (const Case & c : {Case{256, 1, 1.0, 25., 0, 8}, Case{64, 16, wave_speed_ratio, 25., 400, 8},
                         Case{64, 16, 1.0, 25., 0, 0}, Case{256, 64, wave_speed_ratio, 100., 600, 8}}) {
    Modes modes = buildModes(c.nex, c.nez, 1.0, 0.25);
    std::vector<Real> modal_numbers = modalNumbers(modes, c.side_ratio);
    std::vector<UInt> cuts = legacyCuts(modes.dx, modal_numbers, c.cut, c.nb_time);
    PreintegratedKernels table(modes.dx, modal_numbers, cuts, nb_kernels, c.padding);
    Idx estimate = PreintegratedKernels::memoryInBytes(modal_numbers, cuts, nb_kernels, c.padding);
    EXPECT_EQ(table.memoryInBytes(), estimate);

    // At least the rows themselves, and no more than one alignment block of slack per row
    Idx entries = 0;
    std::set<std::pair<std::uint64_t, UInt>> distinct;
    for (UInt m = 0; m < cuts.size(); ++m)
      if (distinct.insert({bitsOf(modal_numbers[m]), cuts[m]}).second)
        entries += (Idx)cuts[m] + c.padding;
    Idx rows_bytes = entries * nb_kernels * sizeof(Real);
    EXPECT_GE(estimate, rows_bytes);
    EXPECT_LE(estimate, rows_bytes + distinct.size() * nb_kernels * 64 + 64 * cuts.size());
  }
}

TEST(PreintegratedKernels, RowsNumberedInOrderOfFirstMode) {
  // The layout does not depend on how the grouping sorts the modes
  std::vector<Real> modal_numbers = {3.0, 1.0, 3.0, 2.0, 1.0, 0.5};
  std::vector<UInt> cuts = {4, 4, 4, 4, 4, 9};
  PreintegratedKernels table(0.01, modal_numbers, cuts, 2, 8);
  EXPECT_EQ(table.nbDistinctRows(), 4u);
  EXPECT_EQ(table.row(0, 0), table.row(0, 2));
  EXPECT_EQ(table.row(0, 1), table.row(0, 4));
  EXPECT_LT(table.row(0, 0), table.row(0, 1));
  EXPECT_LT(table.row(0, 1), table.row(0, 3));
  EXPECT_LT(table.row(0, 3), table.row(0, 5));
  EXPECT_EQ(table.row(0, 0), table.row(1, 0) - table.rowStride(0));
}

TEST(PreintegratedKernels, MemoryEstimateBeyondFourGigaEntries) {
  // Computed without allocating: 2 rows of 3e9 + 8 entries (a multiple of 8) for 4 kernels
  std::vector<Real> modal_numbers = {1., 2.};
  std::vector<UInt> cuts = {3000000000u, 3000000000u};
  Idx estimate = PreintegratedKernels::memoryInBytes(modal_numbers, cuts, nb_kernels, 8);
  Idx rows_bytes = (Idx)2 * nb_kernels * 3000000008ull * sizeof(Real);
  EXPECT_GE(estimate, rows_bytes);
  EXPECT_LT(estimate, rows_bytes + 1024);
}

TEST(PreintegratedKernels, WrappedAroundCutIsRejected) {
  // SpectralConvolutionManager::init gives a cut of UINT_MAX when cut/(dx*alpha) < 1
  // and the number of time steps is unknown
  std::vector<Real> modal_numbers = {1., 2.};
  std::vector<UInt> cuts = {5, std::numeric_limits<UInt>::max()};
  // The estimate is still computed, without allocating
  EXPECT_GT(PreintegratedKernels::memoryInBytes(modal_numbers, cuts, nb_kernels, 8),
            (Idx)nb_kernels * std::numeric_limits<UInt>::max() * sizeof(Real));
  // Building the table stops with an error before allocating anything
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_DEATH(PreintegratedKernels(0.01, modal_numbers, cuts, nb_kernels, 8),
               "cut of UINT_MAX");
}
