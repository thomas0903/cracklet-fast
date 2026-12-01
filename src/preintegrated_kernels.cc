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
#include <map>
#include <new>
#include <typeinfo>
#include <utility>
/* -------------------------------------------------------------------------- */

namespace {
  // Below this number of kernel evaluations a fill runs on one thread: starting
  // the threads would cost more than the work (one GSL Bessel J1 evaluation
  // takes tens of nanoseconds, a file kernel interpolation a few)
  const Idx min_evaluations_for_threads = 2048;

  // Bit pattern of a double, used to compare modal numbers exactly. For
  // positive finite numbers this is the same as ==, but it also keeps +0 and -0
  // apart (they give entries of different sign) and never merges NaNs.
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

  table_size = layOutRows(modal_numbers, cuts, nb_kernels, padding,
                          distinct_rows, row_of_mode);
  last_sample.assign(distinct_rows.size() * nb_kernels, 0.);

  // Zero everything: entries beyond the cut must read as zero
  table = static_cast<Real *>(::operator new(table_size * sizeof(Real),
                                             std::align_val_t(alignment)));
  std::fill(table, table + table_size, 0.);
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

  const UInt nb_modes = modal_numbers.size();
  distinct_rows.clear();
  row_of_mode.resize(nb_modes);

  // Entries per row are rounded up to a multiple of this, so that every row
  // starts on an aligned address
  const Idx entries_per_alignment = alignment / sizeof(Real);

  // Distinct rows are numbered in the order of the first mode using them
  std::map<std::pair<std::uint64_t, UInt>, UInt> row_of_key;
  Idx table_size = 0;

  for (UInt mode = 0; mode < nb_modes; ++mode) {
    std::pair<std::uint64_t, UInt> key(bitsOf(modal_numbers[mode]), cuts[mode]);
    auto found = row_of_key.find(key);

    if (found != row_of_key.end()) {
      row_of_mode[mode] = found->second;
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
    row_of_key[key] = distinct_rows.size();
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
  functors[kernel_id] = std::move(functor);
}

/* -------------------------------------------------------------------------- */
ConvolutionManager::KernelFunctor & PreintegratedKernels::getFunctor(UInt kernel_id) {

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
      nb_evaluations += (Idx)(to - from + (from == 0)) * nb_kernels;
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
    Real & saved_sample = last_sample[r * nb_kernels + k];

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
