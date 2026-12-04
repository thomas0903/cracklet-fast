/**
 * @file   modal_convolution_engine.cc
 *
 * @brief  Pre-integrated kernels of every mode, shared by the modes that have
 *         the same ones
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
#include <cstdint>
#include <cstring>
#include <new>
#include <sstream>
#include <typeinfo>
#include <utility>
#if defined(_OPENMP)
#include <omp.h>
#endif
/* -------------------------------------------------------------------------- */

namespace {
#if defined (_OPENMP)
  // Below this number of kernel evaluations a fill runs on one thread
  const Idx min_evaluations_for_threads = 2048;
#endif

  // Bit pattern of a double, to compare modal numbers exactly: modes share a
  // row only if their entries are identical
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

  // Not written here: a page is committed when extendTo first fills it, by
  // the thread that fills it, and entries a run never reaches cost no memory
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
  // key and the mode: the first mode of a group, its leader, is the smallest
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

  // Second pass, in mode order: a leader opens a new distinct row, every other
  // mode takes its leader's row. Rows are rounded up to the alignment.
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
  return table_size * sizeof(Real) + row_of_mode.size() * sizeof(UInt)
         + distinct_rows.size() * (sizeof(DistinctRow) + nb_kernels * sizeof(Real));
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

  // KernelFunctor::operator() reads past the samples of its file for a tau
  // beyond them, so the rows are checked once here. The largest tau of a row
  // is the end of its last entry, the same double as fillRow computes.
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
  // Rows have different lengths, hence dynamic scheduling. A row is computed
  // by one thread with the same operations whatever the thread count.
#pragma omp parallel for schedule(dynamic, 16) \
  if ((nb_evaluations >= min_evaluations_for_threads) && !omp_in_parallel())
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
    // of entry i is the same double as the start point of entry i+1 ((Real)i + 1
    // is exact), so its kernel value is reused, also across calls.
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
