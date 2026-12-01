/**
 * @file   modal_convolution_engine.cc
 *
 * @brief  History convolutions of one half-space, computed block-wise in time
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
#include "preintegrated_kernels.hh"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <limits>
#if defined(_OPENMP)
#include <omp.h>
#endif
/* -------------------------------------------------------------------------- */

// Below about 0.1 ms of single-thread work, starting threads costs more than it saves
Idx ModalConvolutionEngine::parallel_work_threshold = 200000;

namespace {

constexpr UInt B = ModalConvolutionEngine::block_length;
constexpr UInt entry_size = ModalConvolutionEngine::entry_size;

// Displacement components seen by the convolutions of a mode (see the header)
enum class Component { along, normal, across };

// Value of a component for one history entry {u1 re, u1 im, u2 re, u2 im, u3 re, u3 im}
template <Component component>
inline void project(const Real * entry, Real c, Real s, Real & re, Real & im) {
  if (component == Component::along) {     // uL = c*u1 + s*u3
    re = c * entry[0] + s * entry[4];
    im = c * entry[1] + s * entry[5];
  } else if (component == Component::normal) {  // u2
    re = entry[2];
    im = entry[3];
  } else {                                 // uT = -s*u1 + c*u3
    re = c * entry[4] - s * entry[0];
    im = c * entry[5] - s * entry[1];
  }
}

// Entry of the ring holding the sample at lag d before the sample stored in entry newest
inline UInt entryAtLag(UInt newest, UInt d, UInt N) {
  return newest >= d ? newest - d : newest + N - d;
}

// The three components of a history entry seen by the convolutions
struct RotatedEntry {
  Real L_re, L_im, n_re, n_im, T_re, T_im;
};
inline RotatedEntry rotate(const Real * entry, Real c, Real s) {
  RotatedEntry u;
  project<Component::along>(entry, c, s, u.L_re, u.L_im);
  project<Component::normal>(entry, c, s, u.n_re, u.n_im);
  project<Component::across>(entry, c, s, u.T_re, u.T_im);
  return u;
}

// Add one rotated entry to the lanes first..last of the five convolutions:
// lane l of a convolution with kernel row K receives K[offset + l] times the
// entry's component. sums is laid out as [real or imaginary part][lane].
inline void addToLanes(const RotatedEntry & u, const Real * const * kernel_rows, Idx offset,
                       UInt first, UInt last, Real * sums) {
  using Engine = ModalConvolutionEngine;
  struct Term {
    Engine::Convolution convolution;
    Engine::Kernel kernel;
    Real re, im;
  };
  const Term terms[Engine::nb_convolutions] = {{Engine::_h11_uL, Engine::_h11, u.L_re, u.L_im},
                                               {Engine::_h12_uL, Engine::_h12, u.L_re, u.L_im},
                                               {Engine::_h12_u2, Engine::_h12, u.n_re, u.n_im},
                                               {Engine::_h22_u2, Engine::_h22, u.n_re, u.n_im},
                                               {Engine::_h33_uT, Engine::_h33, u.T_re, u.T_im}};
  for (const Term & term : terms) {
    Real * sum_re = sums + (2 * term.convolution) * B;
    Real * sum_im = sums + (2 * term.convolution + 1) * B;
    const Real * k = kernel_rows[term.kernel] + offset;
    for (UInt l = first; l <= last; ++l) {
      sum_re[l] += k[l] * term.re;
      sum_im[l] += k[l] * term.im;
    }
  }
}

} // namespace

/* -------------------------------------------------------------------------- */
// Main part of the block sweep: the lags 0..nb_lags-1 before the sample stored in
// entry newest of the ring, which are within the history length for every lane.
// kernel_rows are indexed by ModalConvolutionEngine::Kernel. The sums
// ([real or imaginary part of a convolution][lane]) are accumulated into.
//
// This function takes most of the run time, hence the per-instruction-set clones.
// It calls no other function on purpose: compilers do not inline a function
// compiled for the baseline instruction set into a clone compiled for another.
CRACKLET_TARGET_CLONES
void modalConvolutionSweep(const Real * history, UInt N, UInt newest, UInt nb_lags,
                           const Real * const * kernel_rows, Real c, Real s, Real * sums) {

  using Engine = ModalConvolutionEngine;

  // The five passes over a tile: which displacement component, which kernel,
  // and where its sums are. In-plane components are w1*u1 + w3*u3.
  struct Pass {
    bool normal; // u2 instead of an in-plane component
    Real w1, w3;
    Engine::Kernel kernel;
    Engine::Convolution convolution;
  };
  const Pass passes[Engine::nb_convolutions] = {
    {false, c, s, Engine::_h11, Engine::_h11_uL},    // uL = c*u1 + s*u3
    {false, c, s, Engine::_h12, Engine::_h12_uL},
    {true, 0., 0., Engine::_h12, Engine::_h12_u2},
    {true, 0., 0., Engine::_h22, Engine::_h22_u2},
    {false, -s, c, Engine::_h33, Engine::_h33_uT}};  // uT = -s*u1 + c*u3

  UInt d = 0;
  while (d < nb_lags) {
    // A tile ends at the end of the sweep, at the start of the ring
    // (entry 0, the next lag wraps around to entry N-1) or after lag_tile lags,
    // so that its entries stay in cache during the five passes
    const UInt first_entry = (newest >= d) ? newest - d : newest + N - d;
    UInt nb = nb_lags - d;
    if (nb > first_entry + 1)
      nb = first_entry + 1;
    if (nb > Engine::lag_tile)
      nb = Engine::lag_tile;
    // The entry at lag d+e is e entries below the first one
    const Real * first = history + (Idx)entry_size * first_entry;

    for (const Pass & pass : passes) {
      Real * sum_re = sums + (2 * pass.convolution) * B;
      Real * sum_im = sums + (2 * pass.convolution + 1) * B;
      // Lane l of output p0+1+l sees the sample at lag d+e with kernel entry l+1+d+e
      const Real * kernel = kernel_rows[pass.kernel] + d + 1;
      Real re[B], im[B];
      for (UInt l = 0; l < B; ++l) {
        re[l] = sum_re[l];
        im[l] = sum_im[l];
      }
      // Two lags per iteration. Each lane receives the same additions in the
      // same order as with one lag per iteration; GCC only vectorises the lane
      // loop (B independent sums) when it has this much work.
      UInt e = 0;
      for (; e + 1 < nb; e += 2) {
        const Real * entry_a = first - (Idx)entry_size * e;
        const Real * entry_b = entry_a - entry_size;
        Real a_re, a_im, b_re, b_im;
        if (pass.normal) {
          a_re = entry_a[2];
          a_im = entry_a[3];
          b_re = entry_b[2];
          b_im = entry_b[3];
        } else {
          a_re = pass.w1 * entry_a[0] + pass.w3 * entry_a[4];
          a_im = pass.w1 * entry_a[1] + pass.w3 * entry_a[5];
          b_re = pass.w1 * entry_b[0] + pass.w3 * entry_b[4];
          b_im = pass.w1 * entry_b[1] + pass.w3 * entry_b[5];
        }
        const Real * k = kernel + e;
        for (UInt l = 0; l < B; ++l) {
          re[l] += k[l] * a_re;
          im[l] += k[l] * a_im;
          re[l] += k[l + 1] * b_re;
          im[l] += k[l + 1] * b_im;
        }
      }
      if (e < nb) { // last lag of an odd-sized tile
        const Real * entry_a = first - (Idx)entry_size * e;
        Real a_re, a_im;
        if (pass.normal) {
          a_re = entry_a[2];
          a_im = entry_a[3];
        } else {
          a_re = pass.w1 * entry_a[0] + pass.w3 * entry_a[4];
          a_im = pass.w1 * entry_a[1] + pass.w3 * entry_a[5];
        }
        const Real * k = kernel + e;
        for (UInt l = 0; l < B; ++l) {
          re[l] += k[l] * a_re;
          im[l] += k[l] * a_im;
        }
      }
      for (UInt l = 0; l < B; ++l) {
        sum_re[l] = re[l];
        sum_im[l] = im[l];
      }
    }
    d += nb;
  }
}

/* -------------------------------------------------------------------------- */
template <class Work, class Body>
void ModalConvolutionEngine::forEachMode(const std::vector<ModalConvolutionEngine *> & engines,
                                         Work work, Body body) {

  // The modes of all engines, one after the other, form the items of the loop
  std::vector<Idx> first_item(engines.size() + 1, 0);
  for (UInt e = 0; e < engines.size(); ++e)
    first_item[e + 1] = first_item[e] + engines[e]->getNbModes();
  const Idx nb_items = first_item.back();

  auto run_items = [&](Idx begin, Idx end) {
    for (UInt e = 0; e < engines.size(); ++e) {
      const Idx from = std::max(begin, first_item[e]);
      const Idx to = std::min(end, first_item[e + 1]);
      for (Idx item = from; item < to; ++item)
        body(engines[e], e, item - first_item[e]);
    }
  };

#if defined(_OPENMP)
  // Work done before each item
  std::vector<Idx> work_before(nb_items + 1, 0);
  for (UInt e = 0; e < engines.size(); ++e) {
    for (UInt mode = 0; mode < engines[e]->getNbModes(); ++mode) {
      const Idx item = first_item[e] + mode;
      work_before[item + 1] = work_before[item] + work(engines[e], mode);
    }
  }
  const Idx total_work = work_before.back();

  if ((total_work >= parallel_work_threshold) && !omp_in_parallel() &&
      (omp_get_max_threads() > 1)) {
#pragma omp parallel
    {
      // Thread t takes the items that start in the t-th share of the total work
      const Idx t = omp_get_thread_num();
      const Idx nb_threads = omp_get_num_threads();
      auto first_starting_at = [&](Idx amount) -> Idx {
        return std::lower_bound(work_before.begin(), work_before.end() - 1, amount) -
               work_before.begin();
      };
      const Idx begin = first_starting_at(total_work * t / nb_threads);
      const Idx end =
          (t + 1 == nb_threads) ? nb_items : first_starting_at(total_work * (t + 1) / nb_threads);
      run_items(begin, end);
    }
    return;
  }
#else
  (void)work; // the work only decides how the modes are split between threads
#endif
  run_items(0, nb_items);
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

  // Not initialised here: each mode is zeroed below by the thread that will
  // later process it, so that memory pages land near that thread
  history.reset(new Real[size]);
  pending.reset(new Real[(Idx)nb_modes * pending_size]);

  forEachMode({this},
              [](const ModalConvolutionEngine * e, UInt mode) -> Idx {
                return e->history_length[mode];
              },
              [](ModalConvolutionEngine * e, UInt, UInt mode) {
                std::fill_n(e->historyOf(mode), (Idx)entry_size * e->history_length[mode], 0.);
                std::fill_n(e->pendingOf(mode), pending_size, 0.);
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
    // Same expression as upstream, including the unsigned wrap to UINT_MAX when
    // the cut is shorter than one step (then nb_time_steps decides)
    lengths[mode] = std::min(nb_time_steps, (UInt)(time_cut / (dx * modal_numbers[mode])) - 1);
    // Upstream divides by zero on the first push for a length of 0 and tries to
    // allocate 2^32 entries per mode for UINT_MAX: stop with a message instead
    if ((lengths[mode] == 0) || (lengths[mode] == std::numeric_limits<UInt>::max())) {
      std::stringstream err;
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
  return sizeof(Real) * (entry_size * nb_entries + pending_size * nb_modes) // history, sums
         + nb_modes * (sizeof(UInt) + 2 * sizeof(Real) + sizeof(Idx));      // per-mode data
}

/* -------------------------------------------------------------------------- */
ModalConvolutionEngine::KernelRows ModalConvolutionEngine::kernelRows(UInt mode) const {

  KernelRows rows;
  for (UInt k = 0; k < nb_kernels; ++k)
    rows.k[k] = kernels->row(k, mode);
  return rows;
}

/* -------------------------------------------------------------------------- */
void ModalConvolutionEngine::push(const Real * spectrum) {
  push(std::vector<ModalConvolutionEngine *>{this}, std::vector<const Real *>{spectrum});
}

/* -------------------------------------------------------------------------- */
void ModalConvolutionEngine::push(const std::vector<ModalConvolutionEngine *> & engines,
                                  const std::vector<const Real *> & spectra) {

  const UInt nb_pushes = engines[0]->nb_pushes;
  for (auto * engine : engines) {
    if (engine->nb_pushes != nb_pushes)
      cRacklet::error("ModalConvolutionEngine: engines pushed together must be at the same step");
  }

  const bool block_start = (nb_pushes % B == 0);
  if (block_start) {
    // The sweep reads kernel entries up to nb_pushes+B-1 (lane B-1, lag nb_pushes-1)
    for (auto * engine : engines)
      engine->kernels->extendTo(nb_pushes + B);
  }

  // Work in multiply-adds: the sweep (if any) plus the in-block update
  auto work = [block_start, nb_pushes](const ModalConvolutionEngine * e, UInt mode) -> Idx {
    const Idx in_block = 2 * nb_convolutions * B;
    if (!block_start)
      return in_block;
    const Idx past = std::min(nb_pushes, e->history_length[mode] - 1);
    return past * 2 * nb_convolutions * B + in_block;
  };
  forEachMode(engines, work, [&spectra](ModalConvolutionEngine * e, UInt engine_index, UInt mode) {
    e->pushMode(mode, spectra[engine_index]);
  });

  for (auto * engine : engines)
    ++engine->nb_pushes;
}

/* -------------------------------------------------------------------------- */
void ModalConvolutionEngine::pushMode(UInt mode, const Real * spectrum) {

  const UInt N = history_length[mode];
  const UInt h = nb_pushes % B; // lane of the new sample in its block

  if (h == 0)
    sweepPastSamples(mode, nb_pushes, 0);

  // Store sample nb_pushes+1 in entry nb_pushes mod N, over the sample nb_pushes+1-N,
  // which no remaining output of the block needs (its lag would be at least N)
  Real * entry = historyOf(mode) + (Idx)entry_size * (nb_pushes % N);
  const Idx nb_modes = getNbModes();
  for (UInt component = 0; component < 3; ++component) {
    entry[2 * component] = spectrum[2 * (component * nb_modes + mode)];
    entry[2 * component + 1] = spectrum[2 * (component * nb_modes + mode) + 1];
  }

  addSampleToBlock(mode, h, entry, 0);
}

/* -------------------------------------------------------------------------- */
void ModalConvolutionEngine::sweepPastSamples(UInt mode, UInt block_start, UInt first_lane) {

  Real * sums = pendingOf(mode);
  std::fill_n(sums, pending_size, 0.);
  if (block_start == 0) // first block: no past sample
    return;

  const UInt N = history_length[mode];
  const Real * ring = historyOf(mode);
  const UInt newest = (block_start - 1) % N; // entry of sample block_start
  const Real c = cos_angle[mode];
  const Real s = sin_angle[mode];
  const KernelRows rows = kernelRows(mode);

  // Lane l needs the lags d with l+1+d <= N-1 and block_start-d >= 1.
  // Lags d < N-B satisfy the first condition for every lane.
  const UInt nb_common_lags = (N > B) ? std::min(block_start, N - B) : 0;
  modalConvolutionSweep(ring, N, newest, nb_common_lags, rows.k, c, s, sums);

  // The remaining lags (at most B-1) are only within the history length for
  // the lanes l <= N-2-d. Each lane still receives its terms in order of lag.
  const UInt nb_lags = std::min(block_start, N - 1);
  for (UInt d = nb_common_lags; d < nb_lags; ++d) {
    const UInt last_lane = std::min(B - 1, N - 2 - d);
    if (last_lane < first_lane)
      continue;
    // Lane l sees the sample at lag d with kernel entry l+1+d
    const RotatedEntry u = rotate(ring + (Idx)entry_size * entryAtLag(newest, d, N), c, s);
    addToLanes(u, rows.k, d + 1, first_lane, last_lane, sums);
  }

  // Lanes before first_lane are not needed any more (outputs already read)
  for (UInt stream = 0; stream < 2 * nb_convolutions; ++stream)
    std::fill_n(sums + stream * B, first_lane, 0.);
}

/* -------------------------------------------------------------------------- */
void ModalConvolutionEngine::addSampleToBlock(UInt mode, UInt h, const Real * entry,
                                              UInt first_lane) {

  const UInt N = history_length[mode];
  // Lane l receives the sample with lag l-h, which must be at most N-1
  const UInt first = std::max(h, first_lane);
  const UInt last = std::min(B - 1, h + N - 1);
  if (first > last)
    return;
  const RotatedEntry u = rotate(entry, cos_angle[mode], sin_angle[mode]);
  // Kernel entry of lane l is K[l-h]: offset -h, applied to lanes >= h only
  const KernelRows rows = kernelRows(mode);
  const Real * shifted[nb_kernels];
  for (UInt k = 0; k < nb_kernels; ++k)
    shifted[k] = rows.k[k] + (first - h);
  addToLanes(u, shifted, 0, 0, last - first, pendingOf(mode) + first);
}

/* -------------------------------------------------------------------------- */
void ModalConvolutionEngine::rebuildPendingSums() {

  if (nb_pushes == 0) {
    forEachMode({this}, [](const ModalConvolutionEngine *, UInt) -> Idx { return 1; },
                [](ModalConvolutionEngine * e, UInt, UInt mode) {
                  std::fill_n(e->pendingOf(mode), pending_size, 0.);
                });
    return;
  }

  // The last push stored the sample at lane h of the block that started at block_start
  const UInt h = (nb_pushes - 1) % B;
  const UInt block_start = nb_pushes - 1 - h;
  kernels->extendTo(block_start + B);

  auto work = [block_start](const ModalConvolutionEngine * e, UInt mode) -> Idx {
    return (Idx)std::min(block_start, e->history_length[mode] - 1) * 2 * nb_convolutions * B;
  };
  // Same sweep and same in-block updates, in the same order, as the uninterrupted
  // run, for the lanes h..B-1 only. Those never read a sample older than
  // nb_pushes-N+1, so the overwritten entries of the ring are never used.
  forEachMode({this}, work, [block_start, h](ModalConvolutionEngine * e, UInt, UInt mode) {
    const UInt N = e->history_length[mode];
    e->sweepPastSamples(mode, block_start, h);
    for (UInt in_block = 0; in_block <= h; ++in_block) {
      if (in_block + N - 1 < h) // too old for the lanes h..B-1
        continue;
      const Real * entry = e->historyOf(mode) + (Idx)entry_size * ((block_start + in_block) % N);
      e->addSampleToBlock(mode, in_block, entry, h);
    }
  });
}

/* -------------------------------------------------------------------------- */
void ModalConvolutionEngine::writeRestart(const std::string & filename) const {

  std::ofstream file(filename, std::ios::out | std::ios::binary);

  const UInt nb_modes = getNbModes();
  std::vector<Real> ring_values;
  for (UInt component = 0; component < 3; ++component) {
    for (UInt mode = 0; mode < nb_modes; ++mode) {
      const UInt N = history_length[mode];
      const Real * ring = historyOf(mode);
      ring_values.resize(N);
      for (UInt part = 0; part < 2; ++part) {
        for (UInt slot = 0; slot < N; ++slot)
          ring_values[slot] = ring[(Idx)entry_size * slot + 2 * component + part];
        file.write(reinterpret_cast<const char *>(ring_values.data()), sizeof(Real) * N);
      }
    }
  }
  UInt step = nb_pushes;
  file.write(reinterpret_cast<const char *>(&step), sizeof(UInt));
}

/* -------------------------------------------------------------------------- */
UInt ModalConvolutionEngine::readRestart(const std::string & filename, UInt nb_2d_modes,
                                         Real scaling_2d) {

  std::ifstream file(filename, std::ios::in | std::ios::binary);
  if (!file.is_open())
    cRacklet::error("Unable to open the restart files for convolutions");

  const bool from_2d = (nb_2d_modes != 0);
  const UInt nb_modes_in_file = from_2d ? nb_2d_modes : getNbModes();
  std::vector<Real> ring_values;
  for (UInt component = 0; component < 3; ++component) {
    for (UInt mode = 0; mode < nb_modes_in_file; ++mode) {
      const UInt N = history_length[mode];
      Real * ring = historyOf(mode);
      ring_values.resize(N);
      for (UInt part = 0; part < 2; ++part) {
        file.read(reinterpret_cast<char *>(ring_values.data()), sizeof(Real) * N);
        for (UInt slot = 0; slot < N; ++slot) {
          Real value = ring_values[slot];
          if (from_2d) // the 3D mode (k, 0) is nz times the 2D mode k
            value *= scaling_2d;
          ring[(Idx)entry_size * slot + 2 * component + part] = value;
        }
      }
    }
  }
  UInt step;
  file.read(reinterpret_cast<char *>(&step), sizeof(UInt));
  if (!file)
    cRacklet::error("The restart file for convolutions is shorter than expected");

  nb_pushes = step;
  rebuildPendingSums();

  std::cout << "Restarting convolution from step no " << step << std::endl;
  return step;
}
