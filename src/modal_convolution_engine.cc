/**
 * @file   modal_convolution_engine.cc
 *
 * @brief  Pre-integrated kernels, and the history convolutions of one half-space
 *         computed block-wise in time
 *
 * @section LICENSE
 *
 * cRacklet - A spectral boundary integral method for interface fracture simulation
 * Copyright (©) 2012 - 2013 Fabian Barras
 *               2014 EPFL (Ecole Polytechnique Fédérale de Lausanne)
 *               Laboratory (LSMS - Laboratoire de Simulation en Mécanique des Solides)
 *
 * cRacklet is the result of a collaboration between the Computational Solid Mechanics
 * Laboratory (LSMS) of Ecole Polytechnique Fédérale de Lausanne (EPFL), Switzerland
 * and the Department of Aerospace Engineering of the University of Illinois at
 * Urbana-Champaign, United States of America.
 *
 * cRacklet is free software: you can redistribute it and/or modify it under the terms
 * of the GNU General Public License as published by the Free Software Foundation,
 * either version 3 of the License, or (at your option) any later version.
 *
 * cRacklet is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
 * without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 * See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along with this program.
 * If not, see <http://www.gnu.org/licenses/>.
 */
/* -------------------------------------------------------------------------- */
#include "modal_convolution_engine.hh"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <new>
#include <typeinfo>
#include <utility>
#if defined(_OPENMP)
#include <omp.h>
#endif
#if defined(__linux__)
#include <sys/mman.h>
#include <unistd.h>
#endif
/* -------------------------------------------------------------------------- */

namespace {
#if defined (_OPENMP)
  // Below this number of kernel evaluations a fill runs on one thread: starting
  // the threads would cost more than the work (one GSL Bessel J1 evaluation
  // takes tens of nanoseconds, a file kernel interpolation a few)
  const Idx min_evaluations_for_threads = 2048;
#endif

  // Bit pattern of a double, used to compare modal numbers exactly. For
  // positive finite numbers this is the same as ==. It also keeps +0 and -0
  // apart, since they give entries of different sign. Two NaNs share a row only
  // if their bit patterns are equal, in which case their entries are identical.
  std::uint64_t bitsOf(Real value) {
    std::uint64_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    return bits;
  }
}

/* -------------------------------------------------------------------------- */
PreintegratedKernels::PreintegratedKernels(Real dx, const std::vector<Real> & modal_numbers,
                                           const std::vector<UInt> & cuts,
                                           UInt nb_kernels)
  : dx(dx), nb_kernels(nb_kernels), nb_filled(0), functors(nb_kernels), table(nullptr) {

  const Idx table_size = layOutRows(modal_numbers, cuts, nb_kernels, distinct_rows, row_of_mode);
  last_sample.assign(distinct_rows.size() * nb_kernels, 0.);

  // Not written here: the kernel entries are written by extendTo. The
  // operating system commits a page when it is first written, so pages of
  // entries a run never reaches are never committed, and on a machine with
  // several memory sockets each page lands next to the thread that fills it.
  table = static_cast<Real *>(::operator new(table_size * sizeof(Real),
                                             std::align_val_t(alignment)));
}

/* -------------------------------------------------------------------------- */
PreintegratedKernels::~PreintegratedKernels() {

  ::operator delete(table, std::align_val_t(alignment));
}

/* -------------------------------------------------------------------------- */
Idx PreintegratedKernels::layOutRows(const std::vector<Real> & modal_numbers,
                                     const std::vector<UInt> & cuts,
                                     UInt nb_kernels,
                                     std::vector<DistinctRow> & distinct_rows,
                                     std::vector<UInt> & row_of_mode) {

  if (modal_numbers.size() != cuts.size())
    cRacklet::error("PreintegratedKernels: one cut per modal number is required");

  const UInt nb_modes = modal_numbers.size();

  // Group the modes with equal (modal number, cut) by sorting them on that
  // key, with the mode number as last criterion so that the first mode of each
  // group of equal keys is the smallest one, which we call its leader.
  struct ModeKey {
    std::uint64_t bits;
    UInt cut;
    UInt mode;
    bool operator<(const ModeKey & other) const {
      if (bits != other.bits) return bits < other.bits;
      if (cut != other.cut) return cut < other.cut;
      return mode < other.mode;
    }
  };
  std::vector<ModeKey> keys(nb_modes);
  for (UInt mode = 0; mode < nb_modes; ++mode)
    keys[mode] = {bitsOf(modal_numbers[mode]), cuts[mode], mode};
  std::sort(keys.begin(), keys.end());

  // First pass: row_of_mode[mode] is the leader of the mode's group
  row_of_mode.resize(nb_modes);
  for (Idx i = 0; i < keys.size(); ++i) {
    bool starts_group = (i == 0) || keys[i].bits != keys[i-1].bits
                                 || keys[i].cut != keys[i-1].cut;
    row_of_mode[keys[i].mode] = starts_group ? keys[i].mode : row_of_mode[keys[i-1].mode];
  }
  std::vector<ModeKey>().swap(keys);

  // Second pass, in mode order: a leader (row_of_mode[mode] == mode) opens a
  // new distinct row, so rows are numbered in the order of the first mode using
  // them. Every other mode comes after its leader and takes the leader's row.
  // Entries per row are rounded up to a multiple of entries_per_alignment, so
  // that every row starts on an aligned address.
  const Idx entries_per_alignment = alignment / sizeof(Real);
  distinct_rows.clear();
  Idx table_size = 0;

  for (UInt mode = 0; mode < nb_modes; ++mode) {
    UInt leader = row_of_mode[mode];
    if (leader != mode) {
      row_of_mode[mode] = row_of_mode[leader];
      continue;
    }

    DistinctRow distinct_row;
    distinct_row.modal_number = modal_numbers[mode];
    distinct_row.cut = cuts[mode];
    distinct_row.offset = table_size;
    distinct_row.stride = ((Idx)cuts[mode] + entries_per_alignment - 1)
                          / entries_per_alignment * entries_per_alignment;
    table_size += distinct_row.stride * nb_kernels;

    row_of_mode[mode] = distinct_rows.size();
    distinct_rows.push_back(distinct_row);
  }
  return table_size;
}

/* -------------------------------------------------------------------------- */
Idx PreintegratedKernels::memoryInBytes(const std::vector<Real> & modal_numbers,
                                        const std::vector<UInt> & cuts, UInt nb_kernels) {

  std::vector<DistinctRow> distinct_rows;
  std::vector<UInt> row_of_mode;
  Idx table_size = layOutRows(modal_numbers, cuts, nb_kernels, distinct_rows, row_of_mode);
  return table_size * sizeof(Real)
    + row_of_mode.size() * sizeof(UInt)                          // row_of_mode
    + distinct_rows.size() * (sizeof(DistinctRow) + nb_kernels * sizeof(Real)); // last_sample
}

/* -------------------------------------------------------------------------- */
void PreintegratedKernels::setFunctor(UInt kernel_id, std::unique_ptr<KernelFunctor> functor) {

  const KernelFunctor & kernel = *functor;
  if (typeid(kernel) == typeid(ConvolutionManager::KernelFunctor))
    checkFileCoversRows(kernel);
  functors[kernel_id] = std::move(functor);
}

/* -------------------------------------------------------------------------- */
void PreintegratedKernels::checkFileCoversRows(const KernelFunctor & kernel) const {

  // KernelFunctor::operator() interpolates the samples of a kernel file and
  // does not check that tau lies inside the file: a longer cut-off time would
  // make fillRow read past the end of the samples. The rows are checked once
  // here so that operator() and fillRow stay without a test. A user subclass
  // may evaluate its kernel differently, so only the built-in type is checked.
  //
  // The largest tau of a row is the end point of its last entry, which fillRow
  // computes as ((Real)(cut-1)+1)*dx*alpha, the same double as below. A row
  // with a cut of 0 evaluates nothing and gives tau = 0, which every file covers.
  Real largest_tau = 0.;
  for (const DistinctRow & distinct_row : distinct_rows)
    largest_tau = std::max(largest_tau, (Real)distinct_row.cut * dx * distinct_row.modal_number);

  if (!kernel.coversTau(largest_tau)) {
    std::stringstream err;
    err << "The kernel cut-off time is longer than the kernel file covers: the history needs"
        << " the kernel up to tau = " << largest_tau
        << ". Use a shorter cut-off time or fewer time steps.";
    cRacklet::error(err);
  }
}


/* -------------------------------------------------------------------------- */
void PreintegratedKernels::extendTo(UInt nb_entries) {

  if (nb_entries <= nb_filled)
    return;

  const UInt nb_rows = distinct_rows.size();
  const UInt previous = nb_filled;

  Idx nb_evaluations = 0;
  for (UInt r = 0; r < nb_rows; ++r) {
    UInt cut = distinct_rows[r].cut;
    UInt from = std::min(cut, previous);
    UInt to = std::min(cut, nb_entries);
    if (from < to)
      nb_evaluations += ((Idx)to - from + (from == 0)) * nb_kernels;
  }

#if defined (_OPENMP)
  // Rows have different lengths, hence dynamic scheduling. Each row is
  // computed by one thread with the same operations whatever the thread count.
  // KernelFunctor::operator() only reads its samples, and H_33 calls
  // gsl_sf_bessel_J1, which keeps no state between calls.
#pragma omp parallel for schedule(dynamic, 16) if (nb_evaluations >= min_evaluations_for_threads)
#endif
  for (UInt r = 0; r < nb_rows; ++r) {
    UInt cut = distinct_rows[r].cut;
    UInt from = std::min(cut, previous);
    UInt to = std::min(cut, nb_entries);
    if (from < to)
      fillRow(r, from, to);
  }

  nb_filled = nb_entries;
}

/* -------------------------------------------------------------------------- */
void PreintegratedKernels::fillRow(UInt r, UInt from, UInt to) {

  const DistinctRow & distinct_row = distinct_rows[r];
  const Real alpha = distinct_row.modal_number;

  for (UInt k = 0; k < nb_kernels; ++k) {
    KernelFunctor & kernel = *functors[k];
    Real * K = table + distinct_row.offset + k * distinct_row.stride;
    Real & saved_sample = last_sample[(Idx)r * nb_kernels + k];

    // Same expressions as ConvolutionManager::preintegrateKernel. The end point
    // ((Real)i+1)*dx*alpha of entry i is the same double as the start point
    // (Real)(i+1)*dx*alpha of entry i+1, because (Real)i + 1 is exact for any
    // UInt i. Its kernel value is therefore reused instead of evaluated again,
    // also across calls through saved_sample.
    Real k_tau;
    if (from == 0) {
      Real tau = (Real)from*dx*alpha;
      k_tau = kernel(tau);
    }
    else
      k_tau = saved_sample;

    for (UInt i = from; i < to; ++i) {
      Real next = ((Real)i+1)*dx*alpha;
      Real k_next = kernel(next);
      K[i] = 0.5*(k_tau + k_next)*dx*alpha;
      k_tau = k_next;
    }
    saved_sample = k_tau;
  }
}

/* -------------------------------------------------------------------------- */
// The sweep below is compiled for baseline x86-64 and for x86-64-v3 (AVX2
// with FMA), and the loader picks one for the machine, where src/CMakeLists.txt
// found that the compiler and the linker accept target_clones (x86-64 ELF
// only). Elsewhere it is compiled for the baseline only.
#if defined(__x86_64__) && defined(__ELF__) && defined(CRACKLET_SWEEP_TARGET_CLONES)
#define CRACKLET_SWEEP_ATTRIBUTES __attribute__((target_clones("default", "arch=x86-64-v3")))
#else
#define CRACKLET_SWEEP_ATTRIBUTES
#endif

// Below about 0.1 ms of single-thread work, starting threads costs more than it saves
Idx ModalConvolutionEngine::parallel_work_threshold = 200000;
bool ModalConvolutionEngine::skip_zero_inputs = true;

namespace {

constexpr UInt B = ModalConvolutionEngine::block_length;
constexpr UInt entry_size = ModalConvolutionEngine::entry_size;
// Type of the stored samples, double or float (see the header)
using HistoryValue = ModalConvolutionEngine::HistoryValue;
// Values of a lane: real and imaginary parts of the five convolutions
constexpr UInt values_per_lane = 2 * ModalConvolutionEngine::nb_convolutions;

// Whether to ask for transparent huge pages: yes unless the environment
// variable CRACKLET_HUGE_PAGES is 0, read once, when the first engine is
// built (see the header).
bool hugePagesRequested() {
  static const bool requested = [] {
    const char * value = std::getenv("CRACKLET_HUGE_PAGES");
    return value == nullptr || std::strcmp(value, "0") != 0;
  }();
  return requested;
}

// Ask for transparent huge pages for a large array, unless turned off (Linux,
// where they are enabled in "madvise" mode): the sweep walks through hundreds
// of MB, and 2 MB pages cut its TLB misses. Must be called before the array
// is touched.
template <class Value>
inline void adviseHugePages(Value * data, Idx count) {
#if defined(__linux__) && defined(MADV_HUGEPAGE)
  if (!hugePagesRequested())
    return;
  const Idx page = sysconf(_SC_PAGESIZE);
  const Idx begin = ((Idx)data + page - 1) / page * page;
  const Idx end = ((Idx)data + count * sizeof(Value)) / page * page;
  if (end > begin + (Idx(4) << 20)) // only worth it for arrays of several huge pages
    madvise(reinterpret_cast<void *>(begin), end - begin, MADV_HUGEPAGE); // a hint: errors ignored
#else
  (void)data;
  (void)count;
#endif
}

// Ring entry of the sample stored `back` samples before the sample in entry newest
inline UInt ringEntryBack(UInt newest, UInt back, UInt N) {
  return newest >= back ? newest - back : newest + N - back;
}

// Number of entries a kernel table must hold for a block starting after
// block_start pushes: lanes up to B-1 see kernel indices up to block_start+B-1.
// Computed in 64 bits and capped, so that it cannot wrap around.
inline UInt kernelEntriesForBlock(UInt block_start) {
  const Idx needed = (Idx)block_start + ModalConvolutionEngine::block_length;
  return (UInt)std::min<Idx>(needed, std::numeric_limits<UInt>::max());
}

// The inputs of the convolutions (uL, u2, uT) for one history entry
// {u1 re, u1 im, u2 re, u2 im, u3 re, u3 im}
struct RotatedEntry {
  Real L_re, L_im, n_re, n_im, T_re, T_im;
};
inline RotatedEntry rotate(const HistoryValue * entry, Real c, Real s) {
  RotatedEntry u;
  u.L_re = c * entry[0] + s * entry[4]; // uL = c*u1 + s*u3
  u.L_im = c * entry[1] + s * entry[5];
  u.n_re = entry[2];                    // u2
  u.n_im = entry[3];
  // uT = -s*u1 + c*u3, written c*u3 - s*u1, while the sweep computes
  // (-s)*u1 + c*u3. With multiply-add contraction the two forms round
  // differently. Each is kept as it is, since changing either changes results
  // at roundoff level; a restart replays the same code paths, so continuing
  // stays bitwise.
  u.T_re = c * entry[4] - s * entry[0];
  u.T_im = c * entry[5] - s * entry[1];
  return u;
}

// Add the terms of one entry, weighted by the kernel entries at lag, to one
// lane of partial sums (lane[2*convolution] real part, lane[2*convolution+1] imaginary part)
inline void addTerms(const RotatedEntry & u, const Real * const * kernel_rows, UInt lag,
                     Real * lane) {
  using Engine = ModalConvolutionEngine;
  const Real K11 = kernel_rows[Engine::_h11][lag];
  const Real K12 = kernel_rows[Engine::_h12][lag];
  const Real K22 = kernel_rows[Engine::_h22][lag];
  const Real K33 = kernel_rows[Engine::_h33][lag];
  lane[2 * Engine::_h11_uL] += K11 * u.L_re;
  lane[2 * Engine::_h11_uL + 1] += K11 * u.L_im;
  lane[2 * Engine::_h12_uL] += K12 * u.L_re;
  lane[2 * Engine::_h12_uL + 1] += K12 * u.L_im;
  lane[2 * Engine::_h12_u2] += K12 * u.n_re;
  lane[2 * Engine::_h12_u2 + 1] += K12 * u.n_im;
  lane[2 * Engine::_h22_u2] += K22 * u.n_re;
  lane[2 * Engine::_h22_u2 + 1] += K22 * u.n_im;
  lane[2 * Engine::_h33_uT] += K33 * u.T_re;
  lane[2 * Engine::_h33_uT + 1] += K33 * u.T_im;
}

// Whether the inputs uL, u2, uT of one sample are exactly zero, whatever the
// compiler makes of c*u1 + s*u3 (with or without multiply-add contraction): a
// term w*u is zero when u is zero, or when w is zero and u is finite (0 times
// an infinity or a NaN is a NaN). A sum of two nonzero terms that cancels is
// not counted as zero, since with a multiply-add it need not cancel.
inline bool termIsZero(Real w, Real u) { return (u == 0.) || ((w == 0.) && std::isfinite(u)); }
inline bool uLIsZero(const HistoryValue * entry, Real c, Real s) {
  return termIsZero(c, entry[0]) && termIsZero(c, entry[1]) && termIsZero(s, entry[4]) &&
         termIsZero(s, entry[5]);
}
inline bool u2IsZero(const HistoryValue * entry) { return (entry[2] == 0.) && (entry[3] == 0.); }
inline bool uTIsZero(const HistoryValue * entry, Real c, Real s) {
  return termIsZero(-s, entry[0]) && termIsZero(-s, entry[1]) && termIsZero(c, entry[4]) &&
         termIsZero(c, entry[5]);
}

// Note each input still flagged in `flagged` (indexed by Input) that is not
// zero in entry: set nonzero[k], shared by the threads, if it is still false,
// and clear flagged[k] if clear_found. Only the flagged inputs are tested, u2
// first as the cheapest.
inline void noteNonzeroInputs(bool * flagged, bool clear_found, std::atomic<bool> * nonzero,
                              const HistoryValue * entry, Real c, Real s) {
  using Engine = ModalConvolutionEngine;
  auto note = [&](Engine::Input k) {
    if (clear_found)
      flagged[k] = false;
    if (!nonzero[k].load(std::memory_order_relaxed))
      nonzero[k].store(true, std::memory_order_relaxed);
  };
  if (flagged[Engine::_u2] && !u2IsZero(entry))
    note(Engine::_u2);
  if (flagged[Engine::_uL] && !uLIsZero(entry, c, s))
    note(Engine::_uL);
  if (flagged[Engine::_uT] && !uTIsZero(entry, c, s))
    note(Engine::_uT);
}

/* -------------------------------------------------------------------------- */
// Main part of the block sweep: the samples 0..nb_past-1 entries before the
// sample stored in entry newest of the ring (the newest sample of the previous
// block, block_start). Lane l weights the sample `back` entries before it with
// kernel index l+1+back; for these samples that index is within the history
// length for every lane.
// kernel_rows are indexed by ModalConvolutionEngine::Kernel, input_zero by
// ModalConvolutionEngine::Input. The sums
// ([lane][real or imaginary part of a convolution]) are accumulated into.
//
// This function takes most of the run time, hence the per-instruction-set
// versions (see CRACKLET_SWEEP_ATTRIBUTES above). It calls no other function
// on purpose: GCC does not inline a function compiled for the baseline
// instruction set into a clone compiled for another (arch=...), so the three
// passes below are written out one after the other instead of calling a
// helper, and the sums are indexed directly.
CRACKLET_SWEEP_ATTRIBUTES
void modalConvolutionSweep(const HistoryValue * history, UInt N, UInt newest, UInt nb_past,
                           const Real * const * kernel_rows, Real c, Real s,
                           const bool * input_zero, Real * sums) {

  using Engine = ModalConvolutionEngine;
  // Lanes are summed in groups of G, so that the sums of one pass (four
  // families of G values: two kernels, real and imaginary parts) stay in
  // vector registers: 8 registers of 4 doubles with AVX2
  constexpr UInt G = 8;
  static_assert(B % G == 0, "the block length must be a multiple of 8");
  const Real * K11 = kernel_rows[Engine::_h11];
  const Real * K12 = kernel_rows[Engine::_h12];
  const Real * K22 = kernel_rows[Engine::_h22];
  const Real * K33 = kernel_rows[Engine::_h33];
  const Real minus_s = -s;
  // sums: [lane][real or imaginary part of a convolution]

  UInt back = 0; // samples before the newest one already swept
  while (back < nb_past) {
    // A tile ends at the end of the sweep, at the start of the ring
    // (entry 0, the next sample wraps around to entry N-1) or after lag_tile
    // samples, so that its entries stay in cache during the passes below
    const UInt first_entry = (newest >= back) ? newest - back : newest + N - back;
    UInt nb = nb_past - back;
    if (nb > first_entry + 1)
      nb = first_entry + 1;
    if (nb > Engine::lag_tile)
      nb = Engine::lag_tile;
    // The sample back+e entries before the newest one is e entries below the first
    const HistoryValue * first = history + (Idx)entry_size * first_entry;

    for (UInt group = 0; group < B; group += G) {
      // Lane group+l (output p0+1+group+l) weights the sample back+e entries
      // before the newest one with kernel index group+l+1+back+e. The pragmas
      // ask the compiler to vectorise the loops over the lanes (GCC does not
      // on its own); the lanes do not depend on each other, so each lane
      // receives the same additions, in the same order, as without them.
      const Idx k0 = (Idx)group + 1 + back;

      // uL = c*u1 + s*u3 with H11 and H12 (skipped while uL is zero, see input_zero)
      if (!input_zero[Engine::_uL]) {
        Real a_re[G], a_im[G], b_re[G], b_im[G];
        for (UInt l = 0; l < G; ++l) {
          a_re[l] = sums[(group + l) * values_per_lane + 2 * Engine::_h11_uL + 0];
          a_im[l] = sums[(group + l) * values_per_lane + 2 * Engine::_h11_uL + 1];
          b_re[l] = sums[(group + l) * values_per_lane + 2 * Engine::_h12_uL + 0];
          b_im[l] = sums[(group + l) * values_per_lane + 2 * Engine::_h12_uL + 1];
        }
        for (UInt e = 0; e < nb; ++e) {
          const HistoryValue * entry = first - (Idx)entry_size * e;
          const Real uL_re = c * entry[0] + s * entry[4];
          const Real uL_im = c * entry[1] + s * entry[5];
          const Real * k11 = K11 + k0 + e;
          const Real * k12 = K12 + k0 + e;
#pragma omp simd
          for (UInt l = 0; l < G; ++l) {
            a_re[l] += k11[l] * uL_re;
            a_im[l] += k11[l] * uL_im;
            b_re[l] += k12[l] * uL_re;
            b_im[l] += k12[l] * uL_im;
          }
        }
        for (UInt l = 0; l < G; ++l) {
          sums[(group + l) * values_per_lane + 2 * Engine::_h11_uL + 0] = a_re[l];
          sums[(group + l) * values_per_lane + 2 * Engine::_h11_uL + 1] = a_im[l];
          sums[(group + l) * values_per_lane + 2 * Engine::_h12_uL + 0] = b_re[l];
          sums[(group + l) * values_per_lane + 2 * Engine::_h12_uL + 1] = b_im[l];
        }
      }

      // u2 with H12 and H22
      if (!input_zero[Engine::_u2]) {
        Real a_re[G], a_im[G], b_re[G], b_im[G];
        for (UInt l = 0; l < G; ++l) {
          a_re[l] = sums[(group + l) * values_per_lane + 2 * Engine::_h12_u2 + 0];
          a_im[l] = sums[(group + l) * values_per_lane + 2 * Engine::_h12_u2 + 1];
          b_re[l] = sums[(group + l) * values_per_lane + 2 * Engine::_h22_u2 + 0];
          b_im[l] = sums[(group + l) * values_per_lane + 2 * Engine::_h22_u2 + 1];
        }
        for (UInt e = 0; e < nb; ++e) {
          const HistoryValue * entry = first - (Idx)entry_size * e;
          const Real u2_re = entry[2];
          const Real u2_im = entry[3];
          const Real * k12 = K12 + k0 + e;
          const Real * k22 = K22 + k0 + e;
#pragma omp simd
          for (UInt l = 0; l < G; ++l) {
            a_re[l] += k12[l] * u2_re;
            a_im[l] += k12[l] * u2_im;
            b_re[l] += k22[l] * u2_re;
            b_im[l] += k22[l] * u2_im;
          }
        }
        for (UInt l = 0; l < G; ++l) {
          sums[(group + l) * values_per_lane + 2 * Engine::_h12_u2 + 0] = a_re[l];
          sums[(group + l) * values_per_lane + 2 * Engine::_h12_u2 + 1] = a_im[l];
          sums[(group + l) * values_per_lane + 2 * Engine::_h22_u2 + 0] = b_re[l];
          sums[(group + l) * values_per_lane + 2 * Engine::_h22_u2 + 1] = b_im[l];
        }
      }
    }

    // uT = -s*u1 + c*u3 with H33, all B lanes at once: with only one kernel,
    // a group of 8 lanes would keep only 4 vector sums in flight, too few to
    // hide the latency of a multiply-add
    if (!input_zero[Engine::_uT]) {
      Real a_re[B], a_im[B];
      for (UInt l = 0; l < B; ++l) {
        a_re[l] = sums[l * values_per_lane + 2 * Engine::_h33_uT + 0];
        a_im[l] = sums[l * values_per_lane + 2 * Engine::_h33_uT + 1];
      }
      for (UInt e = 0; e < nb; ++e) {
        const HistoryValue * entry = first - (Idx)entry_size * e;
        // Written (-s)*u1 + c*u3, while the tail and the lane completion
        // compute c*u3 - s*u1 (see rotate). With multiply-add contraction the
        // two forms round differently; changing either changes results.
        const Real uT_re = minus_s * entry[0] + c * entry[4];
        const Real uT_im = minus_s * entry[1] + c * entry[5];
        const Real * k33 = K33 + back + 1 + e;
#pragma omp simd
        for (UInt l = 0; l < B; ++l) {
          a_re[l] += k33[l] * uT_re;
          a_im[l] += k33[l] * uT_im;
        }
      }
      for (UInt l = 0; l < B; ++l) {
        sums[l * values_per_lane + 2 * Engine::_h33_uT + 0] = a_re[l];
        sums[l * values_per_lane + 2 * Engine::_h33_uT + 1] = a_im[l];
      }
    }
    back += nb;
  }
}

} // namespace

/* -------------------------------------------------------------------------- */
namespace {
// Run body(engine, engine index, mode) for the items [begin, end) of the list
// formed by the modes of all engines, one engine after the other
template <class Body>
void runItems(const std::vector<ModalConvolutionEngine *> & engines, Idx begin, Idx end,
              Body && body) {
  Idx first_item = 0;
  for (UInt e = 0; e < engines.size(); ++e) {
    const Idx nb_modes = engines[e]->getNbModes();
    const Idx from = std::max(begin, first_item);
    const Idx to = std::min(end, first_item + nb_modes);
    for (Idx item = from; item < to; ++item)
      body(engines[e], e, item - first_item);
    first_item += nb_modes;
  }
}

Idx totalNbModes(const std::vector<ModalConvolutionEngine *> & engines) {
  Idx nb_items = 0;
  for (auto * engine : engines)
    nb_items += engine->getNbModes();
  return nb_items;
}
} // namespace

/* -------------------------------------------------------------------------- */
template <class Work, class Body>
void ModalConvolutionEngine::forEachMode(const std::vector<ModalConvolutionEngine *> & engines,
                                         Work work, Body body) {

  const Idx nb_items = totalNbModes(engines);

#if defined(_OPENMP)
  // Above this many modes there is always enough work for threads; below, the
  // work is added up to decide (cheap at that size)
  bool parallel = true;
  if (nb_items <= (Idx(1) << 16)) {
    Idx total_work = 0;
    runItems(engines, 0, nb_items, [&](ModalConvolutionEngine * e, UInt, UInt mode) {
      total_work += work(e, mode);
    });
    parallel = (total_work >= parallel_work_threshold);
  }

  if (parallel && !omp_in_parallel() && (omp_get_max_threads() > 1)) {
    // Contiguous ranges of items of equal total work, found by the threads
    // themselves so that no serial pass over all modes is needed: each thread
    // adds up the work of an equal share of the items, then finds the range
    // boundaries that fall in its share. The work of an item is at least 1.
    std::vector<Idx> & share_work = engines[0]->split_work;
    std::vector<Idx> & bounds = engines[0]->split_bounds;
    const Idx max_threads = omp_get_max_threads();
    share_work.assign(max_threads + 1, 0);
    bounds.assign(max_threads + 1, 0);
#pragma omp parallel
    {
      const Idx t = omp_get_thread_num();
      const Idx nb_threads = omp_get_num_threads();
      const Idx begin = nb_items * t / nb_threads;
      const Idx end = nb_items * (t + 1) / nb_threads;
      Idx my_work = 0;
      runItems(engines, begin, end, [&](ModalConvolutionEngine * e, UInt, UInt mode) {
        my_work += work(e, mode);
      });
      share_work[t + 1] = my_work;
#pragma omp barrier
#pragma omp single
      {
        for (Idx k = 0; k < nb_threads; ++k)
          share_work[k + 1] += share_work[k]; // work before each share
        bounds[nb_threads] = nb_items;
      }
      // Range k starts at the first item i whose preceding work W(i) reaches
      // total*k/nb_threads; W is strictly increasing, so for targets in
      // (W(begin), W(end)] that item lies in (begin, end]
      const Idx total = share_work[nb_threads];
      Idx k = 1;
      while ((k < nb_threads) && (total * k / nb_threads <= share_work[t]))
        ++k;
      Idx before = share_work[t]; // W(item) while visiting item
      Idx item = begin;
      runItems(engines, begin, end, [&](ModalConvolutionEngine * e, UInt, UInt mode) {
        before += work(e, mode);
        ++item; // now W(item) == before
        while ((k < nb_threads) && (total * k / nb_threads <= before)) {
          bounds[k] = item;
          ++k;
        }
      });
#pragma omp barrier
      runItems(engines, bounds[t], bounds[t + 1], body);
    }
    return;
  }
#else
  (void)work; // the work only decides how the modes are split between threads
#endif
  runItems(engines, 0, nb_items, body);
}

/* -------------------------------------------------------------------------- */
template <class Body>
void ModalConvolutionEngine::forEachModeEvenly(
    const std::vector<ModalConvolutionEngine *> & engines, Idx work, Body body) {

  const Idx nb_items = totalNbModes(engines);
#if defined(_OPENMP)
  if ((nb_items * work >= parallel_work_threshold) && !omp_in_parallel() &&
      (omp_get_max_threads() > 1)) {
#pragma omp parallel
    {
      const Idx t = omp_get_thread_num();
      const Idx nb_threads = omp_get_num_threads();
      runItems(engines, nb_items * t / nb_threads, nb_items * (t + 1) / nb_threads, body);
    }
    return;
  }
#else
  (void)work;
#endif
  runItems(engines, 0, nb_items, body);
}

/* -------------------------------------------------------------------------- */
ModalConvolutionEngine::ModalConvolutionEngine(std::shared_ptr<PreintegratedKernels> kernels,
                                               const std::vector<UInt> & history_lengths,
                                               const std::vector<Real> & cos_angle,
                                               const std::vector<Real> & sin_angle)
  : kernels(kernels), history_length(history_lengths), cos_angle(cos_angle),
    sin_angle(sin_angle), nb_pushes(0) {

  const UInt nb_modes = history_length.size();
  if ((cos_angle.size() != nb_modes) || (sin_angle.size() != nb_modes))
    cRacklet::error("ModalConvolutionEngine: one rotation per mode is needed");

  history_offset.resize(nb_modes);
  Idx size = 0;
  for (UInt mode = 0; mode < nb_modes; ++mode) {
    if (history_length[mode] == 0)
      cRacklet::error("ModalConvolutionEngine: a mode has an empty history (time cut too short)");
    history_offset[mode] = size;
    size += (Idx)entry_size * history_length[mode];
  }

  kernel_rows.resize(nb_modes);
  for (UInt mode = 0; mode < nb_modes; ++mode)
    for (UInt k = 0; k < nb_kernels; ++k)
      kernel_rows[mode].k[k] = this->kernels->row(k, mode);

  // Not initialised here: each mode is zeroed below by the thread that will
  // later process it, so that memory pages land near that thread
  history.reset(new HistoryValue[size]);
  pending.reset(new Real[(Idx)nb_modes * pending_values_per_mode]);
  const Idx block_size = (Idx)entry_size * B * nb_modes;
  block.reset(new HistoryValue[block_size]);
  adviseHugePages(history.get(), size);
  adviseHugePages(pending.get(), (Idx)nb_modes * pending_values_per_mode);
  adviseHugePages(block.get(), block_size);

  forEachMode({this},
              [](const ModalConvolutionEngine * e, UInt mode) -> Idx {
                return e->history_length[mode];
              },
              [](ModalConvolutionEngine * e, UInt, UInt mode) {
                std::fill_n(e->historyOf(mode), (Idx)entry_size * e->history_length[mode], 0.);
                for (UInt l = 0; l < B; ++l)
                  std::fill_n(e->laneOf(mode, l), values_per_lane, 0.);
                std::fill_n(e->blockOf(mode), (Idx)entry_size * B, 0.);
              });
}

/* -------------------------------------------------------------------------- */
std::vector<UInt> ModalConvolutionEngine::historyLengths(Real time_cut, UInt nb_time_steps,
                                                         Real dx,
                                                         const std::vector<Real> & modal_numbers) {
  if (nb_time_steps == 0) // unknown number of time steps
    nb_time_steps = std::numeric_limits<UInt>::max();

  std::vector<UInt> lengths(modal_numbers.size());
  for (UInt mode = 0; mode < modal_numbers.size(); ++mode) {
    const Real steps_in_cut = time_cut / (dx * modal_numbers[mode]);
    // Upstream converts this quotient to UInt, which is undefined behaviour for
    // a NaN (domain size 0), an infinity, 2^32 or more, or -1 or less
    if (!std::isfinite(steps_in_cut) || (steps_in_cut < 0)) {
      std::stringstream err;
      err << "The kernel cut-off time " << time_cut << " gives " << steps_in_cut
          << " time steps of history for the mode with modal number " << modal_numbers[mode]
          << " (time step " << dx << "): this must be a finite non-negative number" << std::endl;
      cRacklet::error(err);
    }
    // Upstream's length is min(nb_time_steps, (UInt)steps_in_cut - 1), where the
    // unsigned subtraction wraps to UINT_MAX when the cut is shorter than one step
    // (then nb_time_steps decides). The same value, bounded before the narrowing
    // so that it stays defined for a quotient of 2^32 or more:
    lengths[mode] = nb_time_steps;
    if (steps_in_cut >= 1) {
      const Real steps_kept = std::floor(steps_in_cut) - 1;
      if (steps_kept < (Real)nb_time_steps)
        lengths[mode] = (UInt)steps_kept;
    }
    // Upstream divides by zero on the first push for a length of 0 and tries to
    // allocate 2^32 entries per mode for UINT_MAX: stop with a message instead
    if ((lengths[mode] == 0) || (lengths[mode] == std::numeric_limits<UInt>::max())) {
      const bool cut_too_long = (steps_in_cut >= 1) && (lengths[mode] != 0);
      std::stringstream err;
      if (cut_too_long)
        err << "The kernel cut-off time " << time_cut << " keeps more time steps of history than "
            << std::numeric_limits<UInt>::max() - 1 << " for the mode with modal number "
            << modal_numbers[mode] << " (give the number of time steps)" << std::endl;
      else
        err << "The kernel cut-off time " << time_cut << " is too short for the mode with modal number "
            << modal_numbers[mode] << ": it keeps " << (lengths[mode] == 0 ? "no" : "an unbounded")
            << " history (give the number of time steps or a longer cut-off)" << std::endl;
      cRacklet::error(err);
    }
  }
  return lengths;
}

/* -------------------------------------------------------------------------- */
Idx ModalConvolutionEngine::memoryInBytes(const std::vector<UInt> & history_lengths) {

  const Idx nb_modes = history_lengths.size();
  Idx nb_entries = 0;
  for (UInt N : history_lengths)
    nb_entries += N;
  return sizeof(HistoryValue) * entry_size * (nb_entries + B * nb_modes) // history, block
         + sizeof(Real) * pending_values_per_mode * nb_modes             // partial sums
         + nb_modes * (sizeof(UInt) + 2 * sizeof(Real) + sizeof(Idx)     // per-mode data
                       + sizeof(KernelRows));
}

/* -------------------------------------------------------------------------- */
void ModalConvolutionEngine::push(const std::vector<ModalConvolutionEngine *> & engines,
                                  const std::vector<const Real *> & spectra) {

  const UInt nb_pushes = engines[0]->nb_pushes;
  for (auto * engine : engines) {
    if (engine->nb_pushes != nb_pushes)
      cRacklet::error("ModalConvolutionEngine: engines pushed together must be at the same step");
  }

  // Restart files store the number of pushes as UInt
  if (nb_pushes == std::numeric_limits<UInt>::max())
    cRacklet::error("ModalConvolutionEngine: too many pushes for the restart file format");

  const bool starts_block = (nb_pushes % B == 0);
  if (starts_block) {
    for (auto * engine : engines)
      engine->kernels->extendTo(kernelEntriesForBlock(nb_pushes));
  }

  // Work in multiply-adds: the sweep (if any) plus the in-block update
  auto work = [starts_block, nb_pushes](const ModalConvolutionEngine * e, UInt mode) -> Idx {
    const Idx in_block = 2 * nb_convolutions * B;
    if (!starts_block)
      return in_block;
    const Idx past = std::min(nb_pushes, e->history_length[mode] - 1);
    return past * 2 * nb_convolutions * B + in_block;
  };
  auto push_mode = [&spectra](ModalConvolutionEngine * e, UInt engine_index, UInt mode) {
    e->pushMode(mode, spectra[engine_index]);
  };
  // Between block starts every mode costs the same
  if (starts_block)
    forEachMode(engines, work, push_mode);
  else
    forEachModeEvenly(engines, 2 * nb_convolutions * B, push_mode);

  // Only the sweep reads the flags, and it sums samples of earlier pushes:
  // the samples of this push are taken into account for the next ones
  for (auto * engine : engines) {
    engine->updateZeroInputs();
    ++engine->nb_pushes;
  }
}

/* -------------------------------------------------------------------------- */
void ModalConvolutionEngine::pushMode(UInt mode, const Real * spectrum) {

  // Samples are counted from 1, and nb_pushes samples were pushed before this
  // one, so the new sample is sample nb_pushes+1. The current block started
  // after block_start = nb_pushes-h pushes, and lane h holds the output of this
  // push. The sample goes to entry h of the block buffer, and reaches ring
  // entry nb_pushes mod N at the next block start (sample j is always in ring
  // entry (j-1) mod N). In output p, sample j has lag p-j. Worked example:
  // docs/design/convolution-engine.md#a-worked-example
  const UInt h = nb_pushes % B;
  const UInt block_start = nb_pushes - h;

  if (h == 0) {
    moveBlockToHistory(mode, block_start);
    sweepPastSamples(mode, block_start, 0);
  }

  // The sample is rounded to HistoryValue here, once (a no-op for double)
  HistoryValue * entry = blockOf(mode) + (Idx)entry_size * h;
  const Idx nb_modes = getNbModes();
  for (UInt component = 0; component < 3; ++component) {
    entry[2 * component] = HistoryValue(spectrum[2 * (component * nb_modes + mode)]);
    entry[2 * component + 1] = HistoryValue(spectrum[2 * (component * nb_modes + mode) + 1]);
  }
  // (inline and tests only the inputs still flagged: with few modes the
  // pushes between block starts run on one thread, on the critical path)
  if (input_zero[_uL] || input_zero[_u2] || input_zero[_uT])
    noteNonzeroInputs(input_zero, false, input_nonzero, entry, cos_angle[mode], sin_angle[mode]);

  completeLane(mode, block_start, h);
}

/* -------------------------------------------------------------------------- */
void ModalConvolutionEngine::moveBlockToHistory(UInt mode, UInt block_start) {

  if (block_start == 0)
    return;
  // Sample block_start-B+1+i, in entry i of the block, goes to ring entry
  // (block_start-B+i) mod N. A ring shorter than a block keeps only the last N.
  const UInt N = history_length[mode];
  HistoryValue * ring = historyOf(mode);
  const HistoryValue * samples = blockOf(mode);
  const UInt first = (N < B) ? B - N : 0;
  UInt slot = (block_start - B + first) % N;
  for (UInt i = first; i < B; ++i) {
    std::copy_n(samples + (Idx)entry_size * i, entry_size, ring + (Idx)entry_size * slot);
    slot = (slot + 1 == N) ? 0 : slot + 1;
  }
}

/* -------------------------------------------------------------------------- */
void ModalConvolutionEngine::sweepPastSamples(UInt mode, UInt block_start, UInt first_lane) {

  // The lanes are summed in a local array, [lane][real or imaginary part of a
  // convolution], and written out once at the end
  Real sums[pending_values_per_mode] = {};
  if (block_start == 0) { // first block: no past sample
    for (UInt l = 0; l < B; ++l)
      std::fill_n(laneOf(mode, l), values_per_lane, 0.);
    return;
  }

  const UInt N = history_length[mode];
  const HistoryValue * ring = historyOf(mode);
  const UInt newest = (block_start - 1) % N; // entry of sample block_start
  const Real c = cos_angle[mode];
  const Real s = sin_angle[mode];
  const KernelRows & rows = kernelRows(mode);

  // Lane l weights sample block_start-back with kernel index l+1+back, which
  // must be at most N-1, and the sample must exist (back < block_start).
  // For back < N-B the index is in range for every lane.
  const UInt nb_common = (N > B) ? std::min(block_start, N - B) : 0;
  // This call sums all lanes, also those before first_lane. After a restart at
  // push p = block_start+1+first_lane the ring holds the samples from p-N+1 on;
  // back < N-B gives block_start-back >= block_start+B-N+1 >= p-N+1, so every
  // sample read here is still in the ring.
  modalConvolutionSweep(ring, N, newest, nb_common, rows.k, c, s, input_zero, sums);

  // The remaining samples (at most B-1) have an in-range kernel index only for
  // the lanes l <= N-2-back, and only lanes from first_lane on are summed, for
  // which l <= N-2-back gives block_start-back >= p-N+1 as well. Each lane
  // still receives its terms in order.
  const UInt nb_past = std::min(block_start, N - 1);
  for (UInt back = nb_common; back < nb_past; ++back) {
    const UInt last_lane = std::min(B - 1, N - 2 - back);
    if (last_lane < first_lane)
      continue;
    const RotatedEntry u = rotate(ring + (Idx)entry_size * ringEntryBack(newest, back, N), c, s);
    for (UInt l = first_lane; l <= last_lane; ++l)
      addTerms(u, rows.k, l + 1 + back, sums + l * values_per_lane);
  }

  // Lanes before first_lane are not needed any more (outputs already read)
  std::fill_n(sums, first_lane * values_per_lane, 0.);
  for (UInt l = 0; l < B; ++l)
    std::copy_n(sums + l * values_per_lane, values_per_lane, laneOf(mode, l));
}

/* -------------------------------------------------------------------------- */
void ModalConvolutionEngine::completeLane(UInt mode, UInt block_start, UInt h) {

  const UInt N = history_length[mode];
  const Real c = cos_angle[mode];
  const Real s = sin_angle[mode];
  const KernelRows & rows = kernelRows(mode);
  Real * lane = laneOf(mode, h);
  Real sums[values_per_lane];
  std::copy_n(lane, values_per_lane, sums);
  // Samples block_start+1+i of the block, oldest first, in entry i of the
  // block buffer, with lag h-i at most N-1
  const HistoryValue * samples = blockOf(mode);
  const UInt first = (h + 1 > N) ? h + 1 - N : 0;
  for (UInt i = first; i <= h; ++i)
    addTerms(rotate(samples + (Idx)entry_size * i, c, s), rows.k, h - i, sums);
  std::copy_n(sums, values_per_lane, lane);
}

/* -------------------------------------------------------------------------- */
void ModalConvolutionEngine::rebuildPendingSums() {

  if (nb_pushes == 0) {
    forEachModeEvenly({this}, pending_values_per_mode,
                      [](ModalConvolutionEngine * e, UInt, UInt mode) {
                        for (UInt l = 0; l < B; ++l)
                          std::fill_n(e->laneOf(mode, l), values_per_lane, 0.);
                      });
    return;
  }

  // The last push stored the sample at lane h of the block that started at block_start
  const BlockPosition last = lastPushPosition();
  const UInt h = last.lane;
  const UInt block_start = last.block_start;
  kernels->extendTo(kernelEntriesForBlock(block_start));

  auto work = [block_start](const ModalConvolutionEngine * e, UInt mode) -> Idx {
    return (Idx)std::min(block_start, e->history_length[mode] - 1) * 2 * nb_convolutions * B + 1;
  };
  // Same sweep and same completion of lane h, with the same terms in the same
  // order, as the uninterrupted run, for the lanes h..B-1 only. Those never read
  // a sample older than nb_pushes-N+1, so overwritten entries of the ring are
  // never used.
  forEachMode({this}, work, [block_start, h](ModalConvolutionEngine * e, UInt, UInt mode) {
    // The samples of the current block are in the ring (restart files hold
    // them there): copy them into the block buffer, where pushes put them. In
    // a ring shorter than the block, the oldest ones have been overwritten by
    // newer samples, which nothing reads from those entries.
    const UInt N = e->history_length[mode];
    for (UInt i = 0; i <= h; ++i)
      std::copy_n(e->historyOf(mode) + (Idx)entry_size * ((block_start + i) % N), entry_size,
                  e->blockOf(mode) + (Idx)entry_size * i);
    e->sweepPastSamples(mode, block_start, h);
    e->completeLane(mode, block_start, h);
  });
}

/* -------------------------------------------------------------------------- */
ModalConvolutionEngine::BlockPosition ModalConvolutionEngine::lastPushPosition() const {

  if (nb_pushes == 0)
    return {0, 0};
  const UInt lane = (nb_pushes - 1) % B;
  return {nb_pushes - 1 - lane, lane};
}

/* -------------------------------------------------------------------------- */
void ModalConvolutionEngine::updateZeroInputs() {

  for (UInt k = 0; k < nb_inputs; ++k) {
    if (!skip_zero_inputs || input_nonzero[k].load(std::memory_order_relaxed))
      input_zero[k] = false;
    input_nonzero[k].store(false, std::memory_order_relaxed);
  }
}

/* -------------------------------------------------------------------------- */
void ModalConvolutionEngine::updateZeroInputsFromHistory() {

  // Every entry of every ring: the samples still within reach of the
  // convolutions, and zero entries never written. An input whose nonzero
  // samples have all left the rings is flagged again, which is right: the
  // sweep only reads the rings. The modes are scanned on the threads (a
  // production history is tens of GB, and u2 with the rate and state law is
  // zero everywhere, so it cannot stop early); a mode stops scanning an input
  // at its first nonzero sample. The flags are an "or" over the modes, so
  // they do not depend on the number of threads.
  for (UInt k = 0; k < nb_inputs; ++k) {
    input_zero[k] = skip_zero_inputs;
    input_nonzero[k].store(false, std::memory_order_relaxed);
  }
  if (!skip_zero_inputs)
    return;
  auto work = [](const ModalConvolutionEngine * e, UInt mode) -> Idx {
    return e->history_length[mode];
  };
  forEachMode({this}, work, [](ModalConvolutionEngine * e, UInt, UInt mode) {
    bool flagged[nb_inputs];
    for (UInt k = 0; k < nb_inputs; ++k)
      flagged[k] = !e->input_nonzero[k].load(std::memory_order_relaxed);
    const HistoryValue * ring = e->historyOf(mode);
    const Real c = e->cos_angle[mode];
    const Real s = e->sin_angle[mode];
    for (UInt slot = 0; slot < e->history_length[mode]; ++slot) {
      if (!flagged[_uL] && !flagged[_u2] && !flagged[_uT])
        break;
      noteNonzeroInputs(flagged, true, e->input_nonzero, ring + (Idx)entry_size * slot, c, s);
    }
  });
  updateZeroInputs();
}

/* -------------------------------------------------------------------------- */
UInt ModalConvolutionEngine::restartBatchEnd(UInt first, UInt end) const {

  Idx nb_values = 2 * (Idx)history_length[first];
  UInt next = first + 1;
  while ((next < end) && (nb_values + 2 * (Idx)history_length[next] <= restart_batch_values)) {
    nb_values += 2 * (Idx)history_length[next];
    ++next;
  }
  return next;
}

Idx ModalConvolutionEngine::restartBatchSize(UInt first, UInt end) const {

  Idx nb_values = 0;
  for (UInt mode = first; mode < end; ++mode)
    nb_values += 2 * (Idx)history_length[mode];
  return nb_values;
}

/* -------------------------------------------------------------------------- */
void ModalConvolutionEngine::writeRestart(const std::string & filename, bool mirror_image) const {

  std::ofstream file(filename, std::ios::out | std::ios::binary);
  if (!file.is_open())
    cRacklet::error("Unable to create the restart file for convolutions " + filename);

  const UInt nb_modes = getNbModes();
  // Samples of the current block still in the block buffer (block_start+1+i, i <= h)
  const BlockPosition last = lastPushPosition();
  const UInt h = last.lane;
  const UInt block_start = last.block_start;
  std::vector<Real> batch;
  for (UInt component = 0; component < 3; ++component) {
    for (UInt first = 0, end; first < nb_modes; first = end) {
      end = restartBatchEnd(first, nb_modes);
      batch.resize(restartBatchSize(first, end));
      Real * values = batch.data();
      for (UInt mode = first; mode < end; ++mode) {
        const UInt N = history_length[mode];
        const HistoryValue * ring = historyOf(mode);
        for (UInt part = 0; part < 2; ++part, values += N) {
          for (UInt slot = 0; slot < N; ++slot)
            values[slot] = ring[(Idx)entry_size * slot + 2 * component + part];
          // The file holds the ring as if every sample had been stored there
          // (the newest sample of each slot, as i increases)
          if (nb_pushes > 0) {
            for (UInt i = 0; i <= h; ++i)
              values[(block_start + i) % N] =
                  blockOf(mode)[(Idx)entry_size * i + 2 * component + part];
          }
        }
      }
      // u1 and u3 lie along the interface, u2 is normal to it
      if (mirror_image && (component != 1))
        for (Real & value : batch)
          value = mirroredAlongInterface(value);
      file.write(reinterpret_cast<const char *>(batch.data()), sizeof(Real) * batch.size());
    }
  }
  UInt step = nb_pushes;
  file.write(reinterpret_cast<const char *>(&step), sizeof(UInt));
  file.close();
  if (!file)
    cRacklet::error("Writing the restart file for convolutions " + filename + " failed");
}

/* -------------------------------------------------------------------------- */
template <class Visit>
ModalConvolutionEngine::RestartFileOutcome
ModalConvolutionEngine::readRestartValues(std::ifstream & file, UInt nb_2d_modes,
                                          Real scaling_2d, Visit visit, UInt & step) const {

  const bool from_2d = (nb_2d_modes != 0);
  const UInt nb_modes_in_file = from_2d ? nb_2d_modes : getNbModes();
  std::vector<Real> batch;
  for (UInt component = 0; component < 3; ++component) {
    for (UInt first = 0, end; first < nb_modes_in_file; first = end) {
      end = restartBatchEnd(first, nb_modes_in_file);
      batch.resize(restartBatchSize(first, end));
      if (!file.read(reinterpret_cast<char *>(batch.data()), sizeof(Real) * batch.size()))
        return RestartFileOutcome::too_short;
      const Real * values = batch.data();
      for (UInt mode = first; mode < end; ++mode) {
        const UInt N = history_length[mode];
        for (UInt part = 0; part < 2; ++part, values += N) {
          for (UInt slot = 0; slot < N; ++slot) {
            Real value = values[slot];
            if (from_2d) // the 3D mode (k, 0) is nz times the 2D mode k
              value *= scaling_2d;
            if (!visit(mode, (Idx)entry_size * slot + 2 * component + part, value))
              return RestartFileOutcome::different;
          }
        }
      }
    }
  }
  file.read(reinterpret_cast<char *>(&step), sizeof(UInt));
  if (!file)
    return RestartFileOutcome::too_short;
  // A longer file comes from another grid, other history lengths, or a 3D run
  // read as 2D: its step count would be read from the wrong bytes
  if (file.peek() != std::char_traits<char>::eof())
    return RestartFileOutcome::too_long;
  return RestartFileOutcome::read;
}

/* -------------------------------------------------------------------------- */
UInt ModalConvolutionEngine::readRestart(const std::string & filename, UInt nb_2d_modes,
                                         Real scaling_2d) {

  std::ifstream file(filename, std::ios::in | std::ios::binary);
  if (!file.is_open())
    cRacklet::error("Unable to open the restart file for convolutions " + filename);

  const bool from_2d = (nb_2d_modes != 0);
  if (nb_2d_modes > getNbModes())
    cRacklet::error("A 2D restart file has more modes than this model");
  const UInt nb_modes_in_file = from_2d ? nb_2d_modes : getNbModes();
  // Modes of a 3D model that a 2D file does not hold start from zero
  for (UInt mode = nb_modes_in_file; mode < getNbModes(); ++mode)
    std::fill_n(historyOf(mode), (Idx)entry_size * history_length[mode], 0.);

  UInt step;
  const RestartFileOutcome outcome = readRestartValues(
      file, nb_2d_modes, scaling_2d,
      [this](UInt mode, Idx index, Real value) {
        // Rounded to HistoryValue as in pushMode (a no-op for double)
        historyOf(mode)[index] = HistoryValue(value);
        return true;
      },
      step);
  if (outcome == RestartFileOutcome::too_short)
    cRacklet::error("The restart file for convolutions is shorter than this model expects");
  if (outcome == RestartFileOutcome::too_long) {
    const Idx expected = file.tellg();
    file.seekg(0, std::ios::end);
    std::stringstream err;
    err << "The restart file for convolutions " << filename << " is longer than this model expects ("
        << (Idx)file.tellg() << " bytes instead of " << expected << ")";
    cRacklet::error(err);
  }

  nb_pushes = step;
  updateZeroInputsFromHistory();
  rebuildPendingSums();

  std::cout << "Restarting convolution from step no " << step << std::endl;
  return step;
}

/* -------------------------------------------------------------------------- */
namespace {
// Whether stored samples may be mirrored: mirror is the mirror image of
// value (u1 and u3 with the opposite sign, u2 the same), +0 and -0 counted
// equal, and value is 0 or within bounds (see the class comment). False for
// a NaN.
template <class Value>
inline bool mirrorsSample(Value value, Value mirror, bool normal, const Real * bounds) {
  const Value expected = normal ? value : Value(ModalConvolutionEngine::mirroredAlongInterface(value));
  const Real magnitude = std::fabs(value);
  return (mirror == expected) && ((value == 0) || ((magnitude >= bounds[0]) && (magnitude <= bounds[1])));
}
} // namespace

/* -------------------------------------------------------------------------- */
bool ModalConvolutionEngine::restartFileIsMirrorImage(const std::string & filename,
                                                      UInt nb_2d_modes, Real scaling_2d) const {

  std::ifstream file(filename, std::ios::in | std::ios::binary);
  if (!file.is_open() || (nb_2d_modes > getNbModes()))
    return false;
  // The modes of a 3D model that a 2D file does not hold start from zero on
  // both sides, as do the slots a file holds as zero
  const BlockPosition last = lastPushPosition();
  UInt step;
  const RestartFileOutcome outcome = readRestartValues(
      file, nb_2d_modes, scaling_2d,
      [this, last](UInt mode, Idx index, Real value) {
        // What writeRestart writes: the ring, with the samples of the current
        // block from the block buffer
        HistoryValue here = historyOf(mode)[index];
        if (nb_pushes > 0) {
          const UInt N = history_length[mode];
          const UInt slot = index / entry_size;
          // The newest sample of the block in this slot: entry i <= lane with
          // block_start+i = slot (mod N)
          const UInt in_block = (slot + N - last.block_start % N) % N;
          if (in_block <= last.lane) {
            const UInt i = in_block + (last.lane - in_block) / N * N;
            here = blockOf(mode)[(Idx)entry_size * i + index % entry_size];
          }
        }
        // index % entry_size is 2*component + part: u2 is component 1. The
        // value is compared as an engine reading the file would store it.
        const bool normal = (index % entry_size) / 2 == 1;
        return mirrorsSample(here, HistoryValue(value), normal, mirrored_sample_bounds);
      },
      step);
  return (outcome == RestartFileOutcome::read) && (step == nb_pushes);
}

/* -------------------------------------------------------------------------- */
bool ModalConvolutionEngine::isMirrorImage(const Real * spectrum, const Real * mirror_spectrum,
                                           UInt nb_modes) {

  const Idx n = 2 * (Idx)nb_modes; // values per component
  bool mirrored = true;
  // An "and" over the values, so the result does not depend on the threads.
  // The reduction variable is written by name: what happens to a write
  // through a reference (a lambda capturing it) is unspecified in OpenMP.
#pragma omp parallel for schedule(static) reduction(&& : mirrored) \
  if (n * 3 >= parallel_work_threshold)
  for (Idx i = 0; i < n; ++i)
    for (UInt component = 0; component < 3; ++component) // u2 is component 1
      mirrored = mirrored && mirrorsSample(HistoryValue(spectrum[component * n + i]),
                                           HistoryValue(mirror_spectrum[component * n + i]),
                                           component == 1, mirrored_sample_bounds);
  return mirrored;
}

/* -------------------------------------------------------------------------- */
void ModalConvolutionEngine::setToMirrorImageOf(const ModalConvolutionEngine & other) {

  if ((other.history_length != history_length) || (other.kernels != kernels) ||
      (other.cos_angle != cos_angle) || (other.sin_angle != sin_angle))
    cRacklet::error("ModalConvolutionEngine: a mirror image needs the same modes and kernels");

  // Each mode is copied by the thread that zeroed it in the constructor, so
  // that memory pages stay near that thread
  forEachMode(
      {this},
      [](const ModalConvolutionEngine * e, UInt mode) -> Idx { return e->history_length[mode]; },
      [&other](ModalConvolutionEngine * e, UInt, UInt mode) {
        // History entries and block buffer: {u1, u2, u3}, real and imaginary parts
        auto mirrorEntries = [](const HistoryValue * from, HistoryValue * to, Idx nb_entries) {
          for (Idx i = 0; i < nb_entries * entry_size; ++i)
            to[i] = ((i % entry_size) / 2 == 1) ? from[i] : mirroredAlongInterface(from[i]);
        };
        mirrorEntries(other.historyOf(mode), e->historyOf(mode), e->history_length[mode]);
        mirrorEntries(other.blockOf(mode), e->blockOf(mode), B);
        // Partial sums: the convolutions of u2 are the same, those of uL and uT mirrored
        for (UInt l = 0; l < B; ++l) {
          const Real * from = other.laneOf(mode, l);
          Real * to = e->laneOf(mode, l);
          for (UInt c = 0; c < nb_convolutions; ++c) {
            const bool of_u2 = (c == _h12_u2) || (c == _h22_u2);
            for (UInt part = 0; part < 2; ++part)
              to[2 * c + part] = of_u2 ? from[2 * c + part] : mirroredAlongInterface(from[2 * c + part]);
          }
        }
      });
  // The inputs found zero are the same on both sides (the test does not see
  // the sign of a zero)
  for (UInt k = 0; k < nb_inputs; ++k) {
    input_zero[k] = other.input_zero[k];
    input_nonzero[k].store(false, std::memory_order_relaxed);
  }
  nb_pushes = other.nb_pushes;
}
