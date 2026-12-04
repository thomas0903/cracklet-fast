/**
 * @file   modal_convolution_engine.hh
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
#ifndef __MODAL_CONVOLUTION_ENGINE__
#define __MODAL_CONVOLUTION_ENGINE__
/* -------------------------------------------------------------------------- */
#include "cRacklet_common.hh"
#include "convolution_manager.hh"
#include <memory>
#include <vector>
/* -------------------------------------------------------------------------- */

/* Pre-integrated kernels of every mode, as ConvolutionManager::preintegrateKernel
 * computes them for a mode of modal number alpha keeping cut history steps
 * (mod_cut in SpectralConvolutionManager):
 *
 *   K[i] = 0.5 * (k(i*dx*alpha) + k((i+1)*dx*alpha)) * dx * alpha,   i < cut
 *
 * Modes with the same modal number (the same double) and the same cut read one
 * shared row; in 3D the modes (k, m) and (k, nz-m) always do. extendTo fills
 * the rows lazily, on the threads, evaluating each kernel sample once, bit for
 * bit as preintegrateKernel does. The table is allocated without being
 * written, so a page is committed when it is first filled, and every row
 * starts on a 64-byte boundary.
 *
 * row() may be called from many threads at once. extendTo must run alone, and
 * entries at or above its previous argument may not be read until it returns.
 * The functors must be safe to call from several threads, as the built-in
 * KernelFunctor and H_33 are.
 */
class PreintegratedKernels {

public:
  using KernelFunctor = ConvolutionManager::KernelFunctor;

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:

  // dx: step of the numerical integration, modal_numbers and cuts: alpha and cut of each mode
  PreintegratedKernels(Real dx, const std::vector<Real> & modal_numbers,
                       const std::vector<UInt> & cuts, UInt nb_kernels);
  ~PreintegratedKernels();

  PreintegratedKernels(const PreintegratedKernels &) = delete;
  PreintegratedKernels & operator=(const PreintegratedKernels &) = delete;

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:

  // Set the functor of kernel kernel_id (owned by the table), before the first extendTo
  void setFunctor(UInt kernel_id, std::unique_ptr<KernelFunctor> functor);

  // Make entries [0, min(cut, nb_entries)) of every row valid; arguments never decrease
  void extendTo(UInt nb_entries);

  // Row of kernel kernel_id for mode
  inline const Real * row(UInt kernel_id, UInt mode) const;

  // Bytes a table would allocate, for SpectralModel's "blank" memory estimate
  static Idx memoryInBytes(const std::vector<Real> & modal_numbers,
                           const std::vector<UInt> & cuts, UInt nb_kernels);

private:

  // One distinct (modal number, cut) pair
  struct DistinctRow {
    Real modal_number;
    UInt cut;
    // Position of its row of kernel 0 in the table
    Idx offset;
    // Entries per row: cut rounded up to a multiple of 8
    Idx stride;
  };

  // Group the modes by (modal number, cut) and lay out the rows; returns the table size in entries
  static Idx layOutRows(const std::vector<Real> & modal_numbers,
                        const std::vector<UInt> & cuts, UInt nb_kernels,
                        std::vector<DistinctRow> & distinct_rows,
                        std::vector<UInt> & row_of_mode);
  // Stop if a kernel file ends before the largest tau the rows evaluate
  void checkFileCoversRows(const KernelFunctor & kernel) const;
  // Compute entries [from, to) of distinct row r for every kernel
  void fillRow(UInt r, UInt from, UInt to);

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
private:

  // Alignment of the table and of every row, in bytes
  static constexpr std::size_t alignment = 64;

  // Discretization used for numerical integration
  Real dx;
  UInt nb_kernels;
  // Largest argument of extendTo so far
  UInt nb_filled;
  std::vector<DistinctRow> distinct_rows;
  // Index in distinct_rows of the row of each mode
  std::vector<UInt> row_of_mode;
  std::vector<std::unique_ptr<KernelFunctor>> functors;
  // Kernel value at the end of the last filled entry, [r*nb_kernels + k], for the next fill
  std::vector<Real> last_sample;
  // The rows
  Real * table;
};

/* -------------------------------------------------------------------------- */
/* inline functions                                                           */
/* -------------------------------------------------------------------------- */
inline const Real * PreintegratedKernels::row(UInt kernel_id, UInt mode) const {

  const DistinctRow & distinct_row = distinct_rows[row_of_mode[mode]];
  return table + distinct_row.offset + kernel_id * distinct_row.stride;
}

#endif /* __MODAL_CONVOLUTION_ENGINE__ */
