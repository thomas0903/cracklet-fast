/**
 * @file   preintegrated_kernels.cc
 *
 * @brief  Implementation of the PreintegratedKernels class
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
#include "preintegrated_kernels.hh"
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <limits>
#include <new>
#include <typeinfo>
#include <utility>
/* -------------------------------------------------------------------------- */

namespace {
#if defined (_OPENMP)
  // Below this number of kernel evaluations a fill runs on one thread: starting
  // the threads would cost more than the work (one GSL Bessel J1 evaluation
  // takes tens of nanoseconds, a file kernel interpolation a few)
  const Idx min_evaluations_for_threads = 2048;
  // Below this number of rows the zero tails are written by one thread
  const Idx min_rows_for_threads = 4096;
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
                                           UInt nb_kernels, UInt padding)
  : dx(dx), nb_kernels(nb_kernels), padding(padding), nb_filled(0),
    functors(nb_kernels), table(nullptr), table_size(0) {

  // A cut of UINT_MAX is what SpectralConvolutionManager::init computes when
  // cut/(dx*alpha) < 1 and the number of time steps is unknown (the unsigned
  // subtraction wraps around). Such a row would need 32 GB per kernel, and the
  // legacy manager cannot allocate its history either. The caller must clamp
  // the cut, for instance to the number of time steps.
  for (UInt cut : cuts) {
    if (cut == std::numeric_limits<UInt>::max())
      cRacklet::error("PreintegratedKernels: a cut of UINT_MAX (wrapped-around mod_cut) "
                      "cannot be stored; clamp the cuts before building the table");
  }

  table_size = layOutRows(modal_numbers, cuts, nb_kernels, padding,
                          distinct_rows, row_of_mode);
  last_sample.assign(distinct_rows.size() * nb_kernels, 0.);

  table = static_cast<Real *>(::operator new(table_size * sizeof(Real),
                                             std::align_val_t(alignment)));

  // Only the tail of each row (from the cut to the end of the row) is written
  // here, so that it reads as zero. The kernel entries are written by extendTo.
  // The operating system commits a page when it is first written, so pages of
  // entries a run never reaches are never committed, and on a machine with
  // several memory sockets each page lands next to the thread that fills it.
  const UInt nb_rows = distinct_rows.size();
#if defined (_OPENMP)
#pragma omp parallel for schedule(static) if (nb_rows >= min_rows_for_threads)
#endif
  for (UInt r = 0; r < nb_rows; ++r) {
    const DistinctRow & distinct_row = distinct_rows[r];
    for (UInt k = 0; k < nb_kernels; ++k) {
      Real * row = table + distinct_row.offset + k * distinct_row.stride;
      std::fill(row + distinct_row.cut, row + distinct_row.stride, 0.);
    }
  }
}

/* -------------------------------------------------------------------------- */
PreintegratedKernels::~PreintegratedKernels() {

  ::operator delete(table, std::align_val_t(alignment));
}

/* -------------------------------------------------------------------------- */
Idx PreintegratedKernels::layOutRows(const std::vector<Real> & modal_numbers,
                                     const std::vector<UInt> & cuts,
                                     UInt nb_kernels, UInt padding,
                                     std::vector<DistinctRow> & distinct_rows,
                                     std::vector<UInt> & row_of_mode) {

  if (modal_numbers.size() != cuts.size())
    cRacklet::error("PreintegratedKernels: one cut per modal number is required");
  if (modal_numbers.size() > std::numeric_limits<UInt>::max())
    cRacklet::error("PreintegratedKernels: too many modes");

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
    Idx length = (Idx)cuts[mode] + padding;
    distinct_row.stride = (length + entries_per_alignment - 1)
                          / entries_per_alignment * entries_per_alignment;
    table_size += distinct_row.stride * nb_kernels;

    row_of_mode[mode] = distinct_rows.size();
    distinct_rows.push_back(distinct_row);
  }
  return table_size;
}

/* -------------------------------------------------------------------------- */
Idx PreintegratedKernels::bookkeepingInBytes(Idx nb_modes, Idx nb_distinct_rows,
                                             UInt nb_kernels) {

  return nb_modes * sizeof(UInt)                       // row_of_mode
    + nb_distinct_rows * sizeof(DistinctRow)            // distinct_rows
    + nb_distinct_rows * nb_kernels * sizeof(Real);     // last_sample
}

/* -------------------------------------------------------------------------- */
Idx PreintegratedKernels::memoryInBytes() const {

  return table_size * sizeof(Real)
    + bookkeepingInBytes(row_of_mode.size(), distinct_rows.size(), nb_kernels);
}

/* -------------------------------------------------------------------------- */
Idx PreintegratedKernels::memoryInBytes(const std::vector<Real> & modal_numbers,
                                        const std::vector<UInt> & cuts,
                                        UInt nb_kernels, UInt padding) {

  std::vector<DistinctRow> distinct_rows;
  std::vector<UInt> row_of_mode;
  Idx table_size = layOutRows(modal_numbers, cuts, nb_kernels, padding,
                              distinct_rows, row_of_mode);
  return table_size * sizeof(Real)
    + bookkeepingInBytes(row_of_mode.size(), distinct_rows.size(), nb_kernels);
}

/* -------------------------------------------------------------------------- */
void PreintegratedKernels::setFunctor(UInt kernel_id, std::unique_ptr<KernelFunctor> functor) {

  if (nb_filled > 0)
    cRacklet::error("PreintegratedKernels: kernel functors must be set before the table is filled");
  if (functor) {
    const KernelFunctor & kernel = *functor;
    if (typeid(kernel) == typeid(ConvolutionManager::KernelFunctor))
      checkFileCoversRows(kernel);
  }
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

  if (kernel.coversTau(largest_tau))
    return;
  if (kernel.getFileName().empty())
    cRacklet::error("PreintegratedKernels: a KernelFunctor without a kernel file cannot be evaluated");

  std::stringstream err;
  err << "The kernel cut-off time is longer than the kernel file " << kernel.getFileName()
      << " covers: the convolution history needs the kernel up to tau = " << largest_tau
      << ", and the file ends at tau = " << kernel.getLastSampleTau()
      << ". Use a cut-off time of at most " << kernel.getLastSampleTau()
      << ", or give the model a number of time steps small enough that the history"
      << " stays inside the file.";
  cRacklet::error(err);
}

/* -------------------------------------------------------------------------- */
const ConvolutionManager::KernelFunctor & PreintegratedKernels::getFunctor(UInt kernel_id) const {

  if (!functors[kernel_id])
    cRacklet::error("PreintegratedKernels: no functor set for this kernel");
  return *functors[kernel_id];
}

/* -------------------------------------------------------------------------- */
bool PreintegratedKernels::canFillInParallel() const {

  // KernelFunctor::operator() only reads its table, and H_33 calls
  // gsl_sf_bessel_J1, which keeps no state between calls. A subclass written
  // by a user may keep state, so it is only called from one thread.
  for (const auto & functor : functors) {
    if (!functor)
      return false;
    const KernelFunctor & kernel = *functor;
    const std::type_info & type = typeid(kernel);
    if (type != typeid(ConvolutionManager::KernelFunctor)
        && type != typeid(ConvolutionManager::H_33))
      return false;
  }
  return true;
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

  if (nb_evaluations > 0) {
    for (UInt k = 0; k < nb_kernels; ++k) {
      if (!functors[k])
        cRacklet::error("PreintegratedKernels: no functor set for this kernel");
    }
  }

#if defined (_OPENMP)
  const bool use_threads = canFillInParallel()
    && nb_evaluations >= min_evaluations_for_threads;
  // Rows have different lengths, hence dynamic scheduling. Each row is
  // computed by one thread with the same operations whatever the thread count.
#pragma omp parallel for schedule(dynamic, 16) if (use_threads)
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
