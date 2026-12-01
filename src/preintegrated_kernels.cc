/**
 * @file   preintegrated_kernels.cc
 *
 * @brief  TEMPORARY stand-in for the kernel table of branch perf-kernel-table.
 */
/* -------------------------------------------------------------------------- */
#include "preintegrated_kernels.hh"
#include <cstdint>
#include <cstring>
#include <map>
#include <utility>
/* -------------------------------------------------------------------------- */
PreintegratedKernels::PreintegratedKernels(Real dx, const std::vector<Real> & modal_numbers,
                                           const std::vector<UInt> & cuts, UInt nb_kernels,
                                           UInt padding)
  : dx(dx), nb_kernels(nb_kernels), nb_filled(0), functors(nb_kernels) {
  Idx size;
  layOut(modal_numbers, cuts, nb_kernels, padding, row_of_mode, row_offset, row_length,
         row_modal_number, row_cut, size);
  table.assign(size, 0.);
}

/* -------------------------------------------------------------------------- */
void PreintegratedKernels::layOut(const std::vector<Real> & modal_numbers,
                                  const std::vector<UInt> & cuts, UInt nb_kernels, UInt padding,
                                  std::vector<UInt> & row_of_mode, std::vector<Idx> & row_offset,
                                  std::vector<Idx> & row_length,
                                  std::vector<Real> & row_modal_number,
                                  std::vector<UInt> & row_cut, Idx & size) {
  std::map<std::pair<std::uint64_t, UInt>, UInt> rows;
  row_of_mode.resize(modal_numbers.size());
  size = 0;
  for (UInt m = 0; m < modal_numbers.size(); ++m) {
    std::uint64_t bits;
    std::memcpy(&bits, &modal_numbers[m], sizeof(bits));
    auto key = std::make_pair(bits, cuts[m]);
    auto found = rows.find(key);
    if (found == rows.end()) {
      UInt r = row_offset.size();
      rows[key] = r;
      row_offset.push_back(size);
      row_length.push_back((Idx)cuts[m] + padding);
      row_modal_number.push_back(modal_numbers[m]);
      row_cut.push_back(cuts[m]);
      size += row_length.back() * nb_kernels;
      row_of_mode[m] = r;
    } else
      row_of_mode[m] = found->second;
  }
}

/* -------------------------------------------------------------------------- */
void PreintegratedKernels::setFunctor(UInt kernel_id, std::unique_ptr<KernelFunctor> functor) {
  functors[kernel_id] = std::move(functor);
}

/* -------------------------------------------------------------------------- */
void PreintegratedKernels::extendTo(UInt nb_entries) {
  if (nb_entries <= nb_filled)
    return;
  for (UInt r = 0; r < row_offset.size(); ++r) {
    Real alpha = row_modal_number[r];
    UInt end = std::min(nb_entries, row_cut[r]);
    for (UInt k = 0; k < nb_kernels; ++k) {
      Real * K = table.data() + row_offset[r] + k * row_length[r];
      for (UInt i = nb_filled; i < end; ++i) {
        // Same expression as ConvolutionManager::preintegrateKernel
        Real tau = (Real)i * dx * alpha;
        Real k_tau = (*functors[k])(tau);
        Real next = ((Real)i + 1) * dx * alpha;
        Real k_next = (*functors[k])(next);
        K[i] = 0.5 * (k_tau + k_next) * dx * alpha;
      }
    }
  }
  nb_filled = nb_entries;
}

/* -------------------------------------------------------------------------- */
Idx PreintegratedKernels::memoryInBytes() const {
  return table.size() * sizeof(Real) + row_of_mode.size() * sizeof(UInt) +
         row_offset.size() * (2 * sizeof(Idx) + sizeof(Real) + sizeof(UInt));
}

/* -------------------------------------------------------------------------- */
Idx PreintegratedKernels::memoryInBytes(const std::vector<Real> & modal_numbers,
                                        const std::vector<UInt> & cuts, UInt nb_kernels,
                                        UInt padding) {
  std::vector<UInt> row_of_mode, row_cut;
  std::vector<Idx> row_offset, row_length;
  std::vector<Real> row_modal_number;
  Idx size;
  layOut(modal_numbers, cuts, nb_kernels, padding, row_of_mode, row_offset, row_length,
         row_modal_number, row_cut, size);
  return size * sizeof(Real) + row_of_mode.size() * sizeof(UInt) +
         row_offset.size() * (2 * sizeof(Idx) + sizeof(Real) + sizeof(UInt));
}
