/**
 * @file   preintegrated_kernels.hh
 *
 * @brief  TEMPORARY stand-in for the kernel table of branch perf-kernel-table.
 *         Same interface, simplest implementation. To be replaced by that branch.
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

// K[i] = 0.5 * (k(i*dx*alpha) + k((i+1)*dx*alpha)) * dx * alpha, one row per
// distinct (modal number, cut) pair and kernel, cut + padding entries, zero beyond the cut.
class PreintegratedKernels {

public:
  using KernelFunctor = ConvolutionManager::KernelFunctor;

  PreintegratedKernels(Real dx, const std::vector<Real> & modal_numbers,
                       const std::vector<UInt> & cuts, UInt nb_kernels, UInt padding);

  PreintegratedKernels(const PreintegratedKernels &) = delete;
  PreintegratedKernels & operator=(const PreintegratedKernels &) = delete;

  void setFunctor(UInt kernel_id, std::unique_ptr<KernelFunctor> functor);
  KernelFunctor & getFunctor(UInt kernel_id) { return *functors[kernel_id]; }

  // Make entries [0, min(cut, nb_entries)) valid in every row
  void extendTo(UInt nb_entries);
  UInt nbFilledEntries() const { return nb_filled; }

  const Real * row(UInt kernel_id, UInt mode) const {
    return table.data() + row_offset[row_of_mode[mode]] + kernel_id * row_length[row_of_mode[mode]];
  }

  Idx memoryInBytes() const;
  static Idx memoryInBytes(const std::vector<Real> & modal_numbers,
                           const std::vector<UInt> & cuts,
                           UInt nb_kernels, UInt padding);

private:
  static void layOut(const std::vector<Real> & modal_numbers, const std::vector<UInt> & cuts,
                     UInt nb_kernels, UInt padding, std::vector<UInt> & row_of_mode,
                     std::vector<Idx> & row_offset, std::vector<Idx> & row_length,
                     std::vector<Real> & row_modal_number, std::vector<UInt> & row_cut, Idx & size);

  Real dx;
  UInt nb_kernels;
  UInt nb_filled;
  std::vector<UInt> row_of_mode;
  std::vector<Idx> row_offset;
  std::vector<Idx> row_length;
  std::vector<Real> row_modal_number;
  std::vector<UInt> row_cut;
  std::vector<std::unique_ptr<KernelFunctor>> functors;
  std::vector<Real> table;
};

#endif /* __PREINTEGRATED_KERNELS__ */
