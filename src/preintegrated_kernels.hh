/**
 * @file   preintegrated_kernels.hh
 *
 * @brief  Table of pre-integrated convolution kernels shared between modes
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
#ifndef __PREINTEGRATED_KERNELS__
#define __PREINTEGRATED_KERNELS__
/* -------------------------------------------------------------------------- */
#include "cRacklet_common.hh"
#include "convolution_manager.hh"
#include <memory>
#include <vector>
/* -------------------------------------------------------------------------- */

/* What this table holds
 *
 * The convolution of a mode with modal number alpha (the wavenumber q of the
 * mode divided by the wave speed ratio of its side) sums past field values
 * weighted by the kernel k evaluated at the dimensionless times tau = t*alpha.
 * Over one time step of the numerical integration, [i*dx, (i+1)*dx] in units
 * of t (dx is cs*dt), the kernel is integrated with the trapezoidal rule. This
 * integral is the pre-integrated kernel entry i of the mode:
 *
 *   K[i] = 0.5 * (k(i*dx*alpha) + k((i+1)*dx*alpha)) * dx * alpha
 *
 * The entries of a mode depend only on its modal number alpha, the step dx
 * and the kernel function. A mode keeps cut entries (the number of history
 * steps retained for it, mod_cut in SpectralConvolutionManager).
 *
 * Why rows are shared
 *
 * Many modes have exactly the same modal number. In 3D the modes (k, m) and
 * (k, nz - m) always have the same q, and modes such as (3, 4) and (5, 0)
 * may coincide as well. Modes with the same modal number and the same cut
 * have identical entries, so the table stores one row per distinct
 * (modal number, cut) pair and every mode reads the row of its pair. Two modal
 * numbers are equal only if they are the same double, bit for bit: merging
 * nearly equal values would change the results.
 *
 * How rows are filled
 *
 * Rows are filled lazily. extendTo(n) makes entries 0 to n-1 valid (or up to
 * the cut of the row if it is shorter), continuing each row from where the
 * previous call stopped. Each sample k(i*dx*alpha) is evaluated once: the end
 * point of entry i is the start point of entry i+1, and both are the same
 * double. The values are bit for bit those of
 * ConvolutionManager::preintegrateKernel.
 *
 * The rows are filled in parallel with OpenMP when every kernel functor is one
 * of the built-in types (ConvolutionManager::KernelFunctor, which interpolates
 * a kernel file, or ConvolutionManager::H_33). A user subclass of KernelFunctor
 * is not known to be thread-safe, so the rows are then filled by one thread.
 * Every entry is computed by the same expression whatever the thread count,
 * so the table does not depend on it.
 *
 * Memory layout
 *
 * One 64-byte aligned allocation. The rows of all kernels of one distinct
 * (modal number, cut) pair are adjacent: kernel 0, kernel 1, ... Each row has
 * cut + padding entries, rounded up to a multiple of 8 doubles (64 bytes), so
 * every row starts on a 64-byte boundary. Entries from the cut onwards are
 * zero, so a reader may run up to padding entries past the cut without a
 * branch. The constructor writes only these zero tails; the kernel entries are
 * written when extendTo reaches them. Memory pages are committed when first
 * written, so the part of long rows that a run never reaches costs no memory.
 *
 * Threading
 *
 * row() and the other const methods may be called from many threads at once.
 * extendTo writes the entries from the previous nbFilledEntries() up to its
 * argument, so it must run alone: no other call on the table at the same time,
 * and no thread reading entries at or above the previous nbFilledEntries()
 * until it returns. Entries below that stay untouched and may be read during
 * the call. Call extendTo from one thread only. Inside an OpenMP parallel
 * region (from a single or master construct, followed by a barrier before
 * the new entries are read) it fills on the calling thread alone, unless
 * nested parallelism is enabled, in which case it starts a nested team.
  */
class PreintegratedKernels {

public:
  using KernelFunctor = ConvolutionManager::KernelFunctor;

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:

  // dx: step of the numerical integration (what SpectralConvolutionManager receives as dx)
  // modal_numbers[mode]: alpha of each mode
  // cuts[mode]: number of retained history steps of each mode (SpectralConvolutionManager::mod_cut).
  //   A cut of UINT_MAX (mod_cut wrapped around) is rejected: clamp it first.
  // padding: number of zero entries kept after the last valid entry of every row
  PreintegratedKernels(Real dx, const std::vector<Real> & modal_numbers,
                       const std::vector<UInt> & cuts, UInt nb_kernels, UInt padding);
  ~PreintegratedKernels();

  PreintegratedKernels(const PreintegratedKernels &) = delete;
  PreintegratedKernels & operator=(const PreintegratedKernels &) = delete;

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:

  // Set the functor computing kernel kernel_id. The table owns it.
  // Must be called before any entry is filled. A built-in KernelFunctor must
  // cover every tau at which the rows evaluate it (see checkFileCoversRows).
  void setFunctor(UInt kernel_id, std::unique_ptr<KernelFunctor> functor);
  // The functor of kernel kernel_id. It is const so that it cannot be changed
  // (for instance by loading another kernel file) once rows have been filled.
  const KernelFunctor & getFunctor(UInt kernel_id) const;

  // Make entries [0, min(cuts[mode], nb_entries)) valid in every row.
  // Calls must come with non-decreasing arguments; a smaller or equal argument does nothing.
  void extendTo(UInt nb_entries);
  // Largest argument given to extendTo so far
  UInt nbFilledEntries() const { return nb_filled; }

  // Row of kernel kernel_id for mode, 64-byte aligned, with rowStride(mode) >= getCut(mode)
  // + padding readable entries. Entries [0, min(getCut(mode), nbFilledEntries())) hold the
  // kernel and entries [getCut(mode), rowStride(mode)) are zero. The others are not filled
  // yet and their values are unspecified. Modes with the same modal number and cut return
  // the same pointer.
  inline const Real * row(UInt kernel_id, UInt mode) const;
  // Distance in entries between the rows of two consecutive kernels of a mode:
  // row(k+1, mode) == row(k, mode) + rowStride(mode)
  inline Idx rowStride(UInt mode) const;

  // Number of distinct rows per kernel
  UInt nbDistinctRows() const { return distinct_rows.size(); }
  // True if extendTo fills rows with several threads (all functors are built-in types)
  bool canFillInParallel() const;

  // Bytes allocated by the table: the rows plus the bookkeeping per mode and per distinct row
  Idx memoryInBytes() const;
  // Same number without allocating, for SpectralModel's "blank" memory estimate
  static Idx memoryInBytes(const std::vector<Real> & modal_numbers,
                           const std::vector<UInt> & cuts,
                           UInt nb_kernels, UInt padding);

private:

  // One distinct (modal number, cut) pair
  struct DistinctRow {
    Real modal_number;
    UInt cut;
    // Position of the row of kernel 0 in the table
    Idx offset;
    // Entries per kernel row: cut + padding rounded up to a multiple of 8
    Idx stride;
  };

  // Group the modes by (modal number, cut), lay out the rows,
  // and return the size of the table in entries
  static Idx layOutRows(const std::vector<Real> & modal_numbers,
                        const std::vector<UInt> & cuts, UInt nb_kernels, UInt padding,
                        std::vector<DistinctRow> & distinct_rows,
                        std::vector<UInt> & row_of_mode);
  static Idx bookkeepingInBytes(Idx nb_modes, Idx nb_distinct_rows, UInt nb_kernels);
  // Stop with an error if the kernel file of a built-in KernelFunctor ends
  // before the largest tau at which the rows evaluate it
  void checkFileCoversRows(const KernelFunctor & kernel) const;
  // Compute entries [from, to) of distinct row r for every kernel
  void fillRow(UInt r, UInt from, UInt to);

  /* ------------------------------------------------------------------------ */
  /* Accessors                                                                */
  /* ------------------------------------------------------------------------ */
public:

  UInt getNbModes() const { return row_of_mode.size(); }
  UInt getNbKernels() const { return nb_kernels; }
  UInt getPadding() const { return padding; }
  UInt getCut(UInt mode) const { return distinct_rows[row_of_mode[mode]].cut; }

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
private:

  // Alignment of the table and of every row, in bytes
  static constexpr std::size_t alignment = 64;

  // Discretization used for numerical integration
  Real dx;
  UInt nb_kernels;
  UInt padding;
  // Number of entries made valid so far (largest argument of extendTo)
  UInt nb_filled;
  std::vector<DistinctRow> distinct_rows;
  // Index in distinct_rows of the row read by each mode
  std::vector<UInt> row_of_mode;
  std::vector<std::unique_ptr<KernelFunctor>> functors;
  // Kernel value at the end point of the last filled entry, per distinct row and kernel
  // ([r*nb_kernels + k]), so that the next fill does not evaluate it again
  std::vector<Real> last_sample;
  // The rows
  Real * table;
  Idx table_size;
};

/* -------------------------------------------------------------------------- */
/* inline functions                                                           */
/* -------------------------------------------------------------------------- */
inline const Real * PreintegratedKernels::row(UInt kernel_id, UInt mode) const {

  const DistinctRow & distinct_row = distinct_rows[row_of_mode[mode]];
  return table + distinct_row.offset + kernel_id * distinct_row.stride;
}

/* -------------------------------------------------------------------------- */
inline Idx PreintegratedKernels::rowStride(UInt mode) const {

  return distinct_rows[row_of_mode[mode]].stride;
}

#endif /* __PREINTEGRATED_KERNELS__ */
