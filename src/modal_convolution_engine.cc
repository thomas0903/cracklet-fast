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
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#if defined(_OPENMP)
#include <omp.h>
#endif
#if defined(__linux__)
#include <sys/mman.h>
#include <unistd.h>
#endif
/* -------------------------------------------------------------------------- */

// The sweep below is compiled for baseline x86-64 and for AVX2 with FMA, and
// the loader picks one for the machine; AVX-512 machines run the AVX2 code.
// cmake/cRackletSweepVersions.cmake defines one of the following after
// checking that the compiler and the linker accept it (x86-64 ELF only):
//  - CRACKLET_SWEEP_TARGET_CLONES (GCC 12 and newer, clang): target_clones
//    for "default" and "arch=x86-64-v3".
//  - CRACKLET_SWEEP_AVX2_FMA (GCC 11, which has no dispatcher for
//    arch=x86-64-v3): two versions of the function, target("default") and
//    target("avx2,fma"), dispatched on both features, with the same body
//    inlined into each. The AVX2 version gives the same bits as the
//    x86-64-v3 clone: the sweep only needs 256-bit registers and fused
//    multiply-adds.
// Without either, the sweep is compiled for the baseline only.
// There is no AVX-512 clone: it gave the same bits and was slower on an Ice
// Lake server CPU (docs/design/convolution-engine.md#vectorisation-without-intrinsics).
#if defined(__x86_64__) && defined(__ELF__) && defined(CRACKLET_SWEEP_TARGET_CLONES)
#define CRACKLET_SWEEP_NAME modalConvolutionSweep
#define CRACKLET_SWEEP_ATTRIBUTES __attribute__((target_clones("default", "arch=x86-64-v3")))
#elif defined(__x86_64__) && defined(__ELF__) && defined(CRACKLET_SWEEP_AVX2_FMA)
#define CRACKLET_SWEEP_TWO_VERSIONS
#define CRACKLET_SWEEP_NAME modalConvolutionSweepBody
#define CRACKLET_SWEEP_ATTRIBUTES __attribute__((always_inline)) inline
#else
#define CRACKLET_SWEEP_NAME modalConvolutionSweep
#define CRACKLET_SWEEP_ATTRIBUTES
#endif

// Below about 0.1 ms of single-thread work, starting threads costs more than it saves
Idx ModalConvolutionEngine::parallel_work_threshold = 200000;
UInt ModalConvolutionEngine::min_modes_for_block_buffer = 4097;
bool ModalConvolutionEngine::skip_zero_inputs = true;

namespace {

constexpr UInt B = ModalConvolutionEngine::block_length;
constexpr UInt sample_size = ModalConvolutionEngine::sample_size;
constexpr UInt shear_entry_size = ModalConvolutionEngine::shear_entry_size;
constexpr UInt normal_entry_size = ModalConvolutionEngine::normal_entry_size;
// The Cartesian components of a sample are u1, u2, u3, as in a spectrum and
// in restart files; u2 is the one normal to the interface
constexpr UInt normal_component = 1;
// Position of the real part of u1, u2, u3 in a sample of the block buffer,
// which holds them in the order u1, u3, u2; u1 and u3 have the same position
// in an entry of the shear ring
constexpr UInt position_in_sample[3] = {0, 4, 2};
// Values of a lane: real and imaginary parts of the five convolutions
constexpr UInt values_per_lane = 2 * ModalConvolutionEngine::nb_convolutions;

// Displacement components seen by the convolutions of a mode (see the header)
enum class Component { along, normal, across };

// Value of a component for one sample, given by its shear entry
// {u1 re, u1 im, u3 re, u3 im} and its normal entry {u2 re, u2 im}
template <Component component>
inline void project(const Real * shear, const Real * normal, Real c, Real s, Real & re,
                    Real & im) {
  if (component == Component::along) {     // uL = c*u1 + s*u3
    re = c * shear[0] + s * shear[2];
    im = c * shear[1] + s * shear[3];
  } else if (component == Component::normal) {  // u2
    re = normal[0];
    im = normal[1];
  } else {                                 // uT = -s*u1 + c*u3
    // Written c*u3 - s*u1, while the sweep computes (-s)*u1 + c*u3. With
    // multiply-add contraction the two forms round differently. Each is kept
    // as it is, since changing either changes results at roundoff level; a
    // restart replays the same code paths, so continuing stays bitwise.
    re = c * shear[2] - s * shear[0];
    im = c * shear[3] - s * shear[1];
  }
}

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
inline void adviseHugePages(Real * data, Idx count) {
#if defined(__linux__) && defined(MADV_HUGEPAGE)
  if (!hugePagesRequested())
    return;
  const Idx page = sysconf(_SC_PAGESIZE);
  const Idx begin = ((Idx)data + page - 1) / page * page;
  const Idx end = ((Idx)data + count * sizeof(Real)) / page * page;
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

// The three components of a sample seen by the convolutions
struct RotatedEntry {
  Real L_re, L_im, n_re, n_im, T_re, T_im;
};
inline RotatedEntry rotate(const Real * shear, const Real * normal, Real c, Real s) {
  RotatedEntry u;
  project<Component::along>(shear, normal, c, s, u.L_re, u.L_im);
  project<Component::normal>(shear, normal, c, s, u.n_re, u.n_im);
  project<Component::across>(shear, normal, c, s, u.T_re, u.T_im);
  return u;
}
// Same for a sample of the block buffer
inline RotatedEntry rotate(const Real * sample, Real c, Real s) {
  return rotate(sample, sample + shear_entry_size, c, s);
}

// Whether every one of count values is +0, bit for bit (a -0 is not). A mode
// starts its normal ring at the first u2 value that is not, so that every
// value it stores is kept as it was, signs of zeros included.
inline bool allPositiveZero(const Real * values, Idx count) {
  for (Idx i = 0; i < count; ++i)
    if ((values[i] != 0.) || std::signbit(values[i]))
      return false;
  return true;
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
inline bool uLIsZero(const Real * shear, Real c, Real s) {
  return termIsZero(c, shear[0]) && termIsZero(c, shear[1]) && termIsZero(s, shear[2]) &&
         termIsZero(s, shear[3]);
}
inline bool u2IsZero(const Real * normal) { return (normal[0] == 0.) && (normal[1] == 0.); }
inline bool uTIsZero(const Real * shear, Real c, Real s) {
  return termIsZero(-s, shear[0]) && termIsZero(-s, shear[1]) && termIsZero(c, shear[2]) &&
         termIsZero(c, shear[3]);
}

// Input k found nonzero: clear its flag if clear_found, and set nonzero[k],
// shared by the threads, if it is still false
inline void noteNonzeroInput(ModalConvolutionEngine::Input k, bool * flagged, bool clear_found,
                             std::atomic<bool> * nonzero) {
  if (clear_found)
    flagged[k] = false;
  if (!nonzero[k].load(std::memory_order_relaxed))
    nonzero[k].store(true, std::memory_order_relaxed);
}
// Note each input still flagged in `flagged` (indexed by Input) that is not
// zero in the sample (shear and normal entries); only the flagged inputs are
// tested, u2 first as the cheapest
inline void noteNonzeroInputs(bool * flagged, bool clear_found, std::atomic<bool> * nonzero,
                              const Real * shear, const Real * normal, Real c, Real s) {
  using Engine = ModalConvolutionEngine;
  if (flagged[Engine::_u2] && !u2IsZero(normal))
    noteNonzeroInput(Engine::_u2, flagged, clear_found, nonzero);
  if (flagged[Engine::_uL] && !uLIsZero(shear, c, s))
    noteNonzeroInput(Engine::_uL, flagged, clear_found, nonzero);
  if (flagged[Engine::_uT] && !uTIsZero(shear, c, s))
    noteNonzeroInput(Engine::_uT, flagged, clear_found, nonzero);
}

/* -------------------------------------------------------------------------- */
// Main part of the block sweep: the samples 0..nb_past-1 entries before the
// sample stored in entry newest of the rings (the newest sample of the previous
// block, block_start). Lane l weights the sample `back` entries before it with
// kernel index l+1+back; for these samples that index is within the history
// length for every lane.
// shear_ring and normal_ring are the rings of the mode (normal_ring is only
// read when u2 is not skipped). kernel_rows are indexed by
// ModalConvolutionEngine::Kernel, skip (the inputs whose passes are skipped)
// by ModalConvolutionEngine::Input. The sums
// ([lane][real or imaginary part of a convolution]) are accumulated into.
//
// This function takes most of the run time, hence the per-instruction-set
// versions (see CRACKLET_SWEEP_ATTRIBUTES above). It calls no other function
// on purpose: GCC does not inline a function compiled for the baseline
// instruction set into a clone compiled for another (arch=...), so the three
// passes below are written out one after the other instead of calling a
// helper, and the sums are indexed directly.
CRACKLET_SWEEP_ATTRIBUTES
void CRACKLET_SWEEP_NAME(const Real * shear_ring, const Real * normal_ring, UInt N, UInt newest,
                         UInt nb_past, const Real * const * kernel_rows, Real c, Real s,
                         const bool * skip, Real * sums) {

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
    const Real * first = shear_ring + (Idx)shear_entry_size * first_entry;

    for (UInt group = 0; group < B; group += G) {
      // Lane group+l (output p0+1+group+l) weights the sample back+e entries
      // before the newest one with kernel index group+l+1+back+e. The pragmas
      // ask the compiler to vectorise the loops over the lanes (GCC does not
      // on its own); the lanes do not depend on each other, so each lane
      // receives the same additions, in the same order, as without them.
      const Idx k0 = (Idx)group + 1 + back;

      // uL = c*u1 + s*u3 with H11 and H12 (each pass is skipped while skip flags its input)
      if (!skip[Engine::_uL]) {
        Real a_re[G], a_im[G], b_re[G], b_im[G];
        for (UInt l = 0; l < G; ++l) {
          a_re[l] = sums[(group + l) * values_per_lane + 2 * Engine::_h11_uL + 0];
          a_im[l] = sums[(group + l) * values_per_lane + 2 * Engine::_h11_uL + 1];
          b_re[l] = sums[(group + l) * values_per_lane + 2 * Engine::_h12_uL + 0];
          b_im[l] = sums[(group + l) * values_per_lane + 2 * Engine::_h12_uL + 1];
        }
        for (UInt e = 0; e < nb; ++e) {
          const Real * entry = first - (Idx)shear_entry_size * e;
          const Real uL_re = c * entry[0] + s * entry[2];
          const Real uL_im = c * entry[1] + s * entry[3];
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
      if (!skip[Engine::_u2]) {
        const Real * first_normal = normal_ring + (Idx)normal_entry_size * first_entry;
        Real a_re[G], a_im[G], b_re[G], b_im[G];
        for (UInt l = 0; l < G; ++l) {
          a_re[l] = sums[(group + l) * values_per_lane + 2 * Engine::_h12_u2 + 0];
          a_im[l] = sums[(group + l) * values_per_lane + 2 * Engine::_h12_u2 + 1];
          b_re[l] = sums[(group + l) * values_per_lane + 2 * Engine::_h22_u2 + 0];
          b_im[l] = sums[(group + l) * values_per_lane + 2 * Engine::_h22_u2 + 1];
        }
        for (UInt e = 0; e < nb; ++e) {
          const Real * entry = first_normal - (Idx)normal_entry_size * e;
          const Real u2_re = entry[0];
          const Real u2_im = entry[1];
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
    if (!skip[Engine::_uT]) {
      Real a_re[B], a_im[B];
      for (UInt l = 0; l < B; ++l) {
        a_re[l] = sums[l * values_per_lane + 2 * Engine::_h33_uT + 0];
        a_im[l] = sums[l * values_per_lane + 2 * Engine::_h33_uT + 1];
      }
      for (UInt e = 0; e < nb; ++e) {
        const Real * entry = first - (Idx)shear_entry_size * e;
        // Written (-s)*u1 + c*u3, while the tail and the lane completion
        // compute c*u3 - s*u1 (see project). With multiply-add contraction the
        // two forms round differently; changing either changes results.
        const Real uT_re = minus_s * entry[0] + c * entry[2];
        const Real uT_im = minus_s * entry[1] + c * entry[3];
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

#if defined(CRACKLET_SWEEP_TWO_VERSIONS)
// The two versions, picked by an ifunc resolver when the library is loaded
__attribute__((target("default"))) void
modalConvolutionSweep(const Real * shear_ring, const Real * normal_ring, UInt N, UInt newest,
                      UInt nb_past, const Real * const * kernel_rows, Real c, Real s,
                      const bool * skip, Real * sums) {
  modalConvolutionSweepBody(shear_ring, normal_ring, N, newest, nb_past, kernel_rows, c, s, skip,
                            sums);
}
__attribute__((target("avx2,fma"))) void
modalConvolutionSweep(const Real * shear_ring, const Real * normal_ring, UInt N, UInt newest,
                      UInt nb_past, const Real * const * kernel_rows, Real c, Real s,
                      const bool * skip, Real * sums) {
  modalConvolutionSweepBody(shear_ring, normal_ring, N, newest, nb_past, kernel_rows, c, s, skip,
                            sums);
}
#endif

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
    sin_angle(sin_angle),
    use_block_buffer(history_lengths.size() >= min_modes_for_block_buffer), nb_pushes(0) {

  const UInt nb_modes = history_length.size();
  if ((cos_angle.size() != nb_modes) || (sin_angle.size() != nb_modes))
    cRacklet::error("ModalConvolutionEngine: one rotation per mode is needed");

  ring_offset.resize(nb_modes);
  Idx nb_ring_entries = 0;
  for (UInt mode = 0; mode < nb_modes; ++mode) {
    if (history_length[mode] == 0)
      cRacklet::error("ModalConvolutionEngine: a mode has an empty history (time cut too short)");
    ring_offset[mode] = nb_ring_entries;
    nb_ring_entries += history_length[mode];
  }

  block_offset.resize(nb_modes);
  Idx block_size = 0;
  for (UInt mode = 0; mode < nb_modes; ++mode) {
    block_offset[mode] = block_size;
    if (hasBlockBuffer(mode))
      block_size += (Idx)sample_size * B;
  }

  kernel_rows.resize(nb_modes);
  for (UInt mode = 0; mode < nb_modes; ++mode)
    for (UInt k = 0; k < nb_kernels; ++k)
      kernel_rows[mode].k[k] = this->kernels->row(k, mode);

  // Not initialised here: each mode is zeroed below by the thread that will
  // later process it, so that memory pages land near that thread. The normal
  // rings are not touched at all: a mode zeroes its own when it first needs it
  // (startNormalHistory), and the pages of the others never take memory.
  shear_history.reset(new Real[shear_entry_size * nb_ring_entries]);
  normal_history.reset(new Real[normal_entry_size * nb_ring_entries]);
  has_normal_history.reset(new bool[nb_modes]);
  std::fill_n(has_normal_history.get(), nb_modes, false);
  pending.reset(new Real[(Idx)nb_modes * pending_values_per_mode]);
  block.reset(new Real[block_size]);
  adviseHugePages(shear_history.get(), shear_entry_size * nb_ring_entries);
  adviseHugePages(normal_history.get(), normal_entry_size * nb_ring_entries);
  adviseHugePages(pending.get(), (Idx)nb_modes * pending_values_per_mode);
  adviseHugePages(block.get(), block_size);

  forEachMode({this},
              [](const ModalConvolutionEngine * e, UInt mode) -> Idx {
                return e->history_length[mode];
              },
              [](ModalConvolutionEngine * e, UInt, UInt mode) {
                std::fill_n(e->shearRingOf(mode), (Idx)shear_entry_size * e->history_length[mode],
                            0.);
                for (UInt l = 0; l < B; ++l)
                  std::fill_n(e->laneOf(mode, l), values_per_lane, 0.);
                if (e->hasBlockBuffer(mode))
                  std::fill_n(e->blockOf(mode), (Idx)sample_size * B, 0.);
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
  Idx nb_block_entries = 0;
  const bool use_block_buffer = (history_lengths.size() >= min_modes_for_block_buffer);
  for (UInt N : history_lengths) {
    nb_entries += N;
    if (use_block_buffer && (N > B))
      nb_block_entries += B;
  }
  return sizeof(Real) * (sample_size * (nb_entries + nb_block_entries)  // history, block
                         + pending_values_per_mode * nb_modes)           // partial sums
         + nb_modes * (sizeof(UInt) + 2 * sizeof(Real) + 2 * sizeof(Idx) // per-mode data
                       + sizeof(KernelRows) + sizeof(bool));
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
  // push. The sample goes to entry h of the block buffer, or, for a mode
  // without one, to ring entry nb_pushes mod N (sample j is always in ring
  // entry (j-1) mod N). In output p, sample j has lag p-j. Worked example:
  // docs/design/convolution-engine.md#a-worked-example
  const UInt N = history_length[mode];
  const UInt h = nb_pushes % B;
  const UInt block_start = nb_pushes - h;

  if (h == 0) {
    moveBlockToHistory(mode, block_start);
    sweepPastSamples(mode, block_start, 0);
  }

  const Idx nb_modes = getNbModes();
  auto value = [&](UInt component, UInt part) {
    return spectrum[2 * (component * nb_modes + mode) + part];
  };
  const Real u2[normal_entry_size] = {value(normal_component, 0), value(normal_component, 1)};
  if (!has_normal_history[mode] && !allPositiveZero(u2, normal_entry_size))
    startNormalHistory(mode);

  // In the ring the new sample overwrites sample nb_pushes+1-N, which no
  // remaining output of the block needs (its lag would be at least N). A mode
  // without a normal ring does not store u2, which is +0.
  Real * shear;
  Real * normal = nullptr;
  if (hasBlockBuffer(mode)) {
    shear = blockOf(mode) + (Idx)sample_size * h;
    normal = shear + shear_entry_size;
  } else {
    const UInt slot = nb_pushes % N;
    shear = shearRingOf(mode) + (Idx)shear_entry_size * slot;
    if (has_normal_history[mode])
      normal = normalRingOf(mode) + (Idx)normal_entry_size * slot;
  }
  shear[0] = value(0, 0); // u1
  shear[1] = value(0, 1);
  shear[2] = value(2, 0); // u3
  shear[3] = value(2, 1);
  if (normal) {
    normal[0] = u2[0];
    normal[1] = u2[1];
  }
  // (inline and tests only the inputs still flagged: with few modes the
  // pushes between block starts run on one thread, on the critical path)
  if (input_zero[_uL] || input_zero[_u2] || input_zero[_uT])
    noteNonzeroInputs(input_zero, false, input_nonzero, shear, u2, cos_angle[mode],
                      sin_angle[mode]);

  completeLane(mode, block_start, h);
}

/* -------------------------------------------------------------------------- */
void ModalConvolutionEngine::startNormalHistory(UInt mode) {

  std::fill_n(normalRingOf(mode), (Idx)normal_entry_size * history_length[mode], 0.);
  has_normal_history[mode] = true;
}

/* -------------------------------------------------------------------------- */
void ModalConvolutionEngine::moveBlockToHistory(UInt mode, UInt block_start) {

  if ((block_start == 0) || !hasBlockBuffer(mode))
    return;
  // Sample block_start-B+1+i, in entry i of the block, goes to ring entry
  // (block_start-B+i) mod N; N > B, so the B entries are distinct. Without a
  // normal ring, u2 is +0 in every sample and is not stored.
  const UInt N = history_length[mode];
  const Real * samples = blockOf(mode);
  Real * shear_ring = shearRingOf(mode);
  Real * normal_ring = has_normal_history[mode] ? normalRingOf(mode) : nullptr;
  UInt slot = (block_start - B) % N;
  for (UInt i = 0; i < B; ++i) {
    const Real * sample = samples + (Idx)sample_size * i;
    std::copy_n(sample, shear_entry_size, shear_ring + (Idx)shear_entry_size * slot);
    if (normal_ring)
      std::copy_n(sample + shear_entry_size, normal_entry_size,
                  normal_ring + (Idx)normal_entry_size * slot);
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
  const Real * shear_ring = shearRingOf(mode);
  const UInt newest = (block_start - 1) % N; // entry of sample block_start
  const Real c = cos_angle[mode];
  const Real s = sin_angle[mode];
  const KernelRows & rows = kernelRows(mode);
  // A mode without a normal ring skips u2 as well: its u2 terms are all +0
  const bool skip[nb_inputs] = {input_zero[_uL], input_zero[_u2] || !has_normal_history[mode],
                                input_zero[_uT]};

  // Lane l weights sample block_start-back with kernel index l+1+back, which
  // must be at most N-1, and the sample must exist (back < block_start).
  // For back < N-B the index is in range for every lane.
  const UInt nb_common = (N > B) ? std::min(block_start, N - B) : 0;
  // This call sums all lanes, also those before first_lane. After a restart at
  // push p = block_start+1+first_lane the ring holds the samples from p-N+1 on;
  // back < N-B gives block_start-back >= block_start+B-N+1 >= p-N+1, so every
  // sample read here is still in the ring.
  modalConvolutionSweep(shear_ring, has_normal_history[mode] ? normalRingOf(mode) : nullptr, N,
                        newest, nb_common, rows.k, c, s, skip, sums);

  // The remaining samples (at most B-1) have an in-range kernel index only for
  // the lanes l <= N-2-back, and only lanes from first_lane on are summed, for
  // which l <= N-2-back gives block_start-back >= p-N+1 as well. Each lane
  // still receives its terms in order.
  const UInt nb_past = std::min(block_start, N - 1);
  for (UInt back = nb_common; back < nb_past; ++back) {
    const UInt last_lane = std::min(B - 1, N - 2 - back);
    if (last_lane < first_lane)
      continue;
    const UInt entry = ringEntryBack(newest, back, N);
    const RotatedEntry u =
        rotate(shear_ring + (Idx)shear_entry_size * entry, normalEntry(mode, entry), c, s);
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
  if (hasBlockBuffer(mode)) {
    // Samples block_start+1+i of the block, oldest first, in entry i of the block buffer
    const Real * samples = blockOf(mode);
    for (UInt i = 0; i <= h; ++i)
      addTerms(rotate(samples + (Idx)sample_size * i, c, s), rows.k, h - i, sums);
  } else {
    // Samples block_start+1+i, oldest first, with lag h-i at most N-1, in ring
    // entry (block_start+i) mod N
    const UInt first = (h + 1 > N) ? h + 1 - N : 0;
    const Real * shear_ring = shearRingOf(mode);
    UInt entry = (block_start + first) % N;
    for (UInt i = first; i <= h; ++i) {
      addTerms(rotate(shear_ring + (Idx)shear_entry_size * entry, normalEntry(mode, entry), c, s),
               rows.k, h - i, sums);
      entry = (entry + 1 == N) ? 0 : entry + 1;
    }
  }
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
    // them there): copy them into the block buffer, where pushes put them
    if (e->hasBlockBuffer(mode)) {
      const UInt N = e->history_length[mode];
      for (UInt i = 0; i <= h; ++i) {
        const UInt entry = (block_start + i) % N;
        Real * sample = e->blockOf(mode) + (Idx)sample_size * i;
        std::copy_n(e->shearRingOf(mode) + (Idx)shear_entry_size * entry, shear_entry_size, sample);
        std::copy_n(e->normalEntry(mode, entry), normal_entry_size, sample + shear_entry_size);
      }
    }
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
  // convolutions, and zero entries never written. The u2 of a mode without a
  // normal ring is +0 everywhere and is not scanned, so with the rate and
  // state law, whose u2 is zero, the scan reads only the shear rings. An
  // input whose nonzero samples have all left the rings is flagged again,
  // which is right: the sweep only reads the rings. The modes are scanned on
  // the threads (a production history is tens of GB); a mode stops scanning
  // an input at its first nonzero sample. The flags are an "or" over the
  // modes, so they do not depend on the number of threads.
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
    if (!e->has_normal_history[mode])
      flagged[_u2] = false;
    const Real * shear_ring = e->shearRingOf(mode);
    const Real c = e->cos_angle[mode];
    const Real s = e->sin_angle[mode];
    for (UInt slot = 0; slot < e->history_length[mode]; ++slot) {
      if (!flagged[_uL] && !flagged[_u2] && !flagged[_uT])
        break;
      noteNonzeroInputs(flagged, true, e->input_nonzero,
                        shear_ring + (Idx)shear_entry_size * slot, e->normalEntry(mode, slot), c,
                        s);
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
void ModalConvolutionEngine::writeRestart(const std::string & filename) const {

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
        for (UInt part = 0; part < 2; ++part, values += N) {
          if (component == normal_component) {
            for (UInt slot = 0; slot < N; ++slot)
              values[slot] = normalEntry(mode, slot)[part];
          } else {
            const Real * shear_ring = shearRingOf(mode) + position_in_sample[component] + part;
            for (UInt slot = 0; slot < N; ++slot)
              values[slot] = shear_ring[(Idx)shear_entry_size * slot];
          }
          // The file holds the ring as if every sample had been stored there
          if (hasBlockBuffer(mode) && (nb_pushes > 0)) {
            for (UInt i = 0; i <= h; ++i)
              values[(block_start + i) % N] =
                  blockOf(mode)[(Idx)sample_size * i + position_in_sample[component] + part];
          }
        }
      }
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
  for (UInt mode = nb_modes_in_file; mode < getNbModes(); ++mode) {
    std::fill_n(shearRingOf(mode), (Idx)shear_entry_size * history_length[mode], 0.);
    if (has_normal_history[mode])
      startNormalHistory(mode);
  }
  const char * too_short = "The restart file for convolutions is shorter than this model expects";
  std::vector<Real> batch;
  for (UInt component = 0; component < 3; ++component) {
    for (UInt first = 0, end; first < nb_modes_in_file; first = end) {
      end = restartBatchEnd(first, nb_modes_in_file);
      batch.resize(restartBatchSize(first, end));
      if (!file.read(reinterpret_cast<char *>(batch.data()), sizeof(Real) * batch.size()))
        cRacklet::error(too_short);
      if (from_2d) // the 3D mode (k, 0) is nz times the 2D mode k
        for (Real & value : batch)
          value *= scaling_2d;
      const Real * values = batch.data();
      for (UInt mode = first; mode < end; ++mode) {
        // The real parts of the N slots of the mode, then the imaginary parts
        const UInt N = history_length[mode];
        const Real * ring_values = values;
        values += 2 * (Idx)N;
        if (component == normal_component) {
          // Stored as a push stores u2: in a normal ring that the mode starts
          // at its first value other than +0
          if (!has_normal_history[mode] && !allPositiveZero(ring_values, 2 * (Idx)N))
            startNormalHistory(mode);
          if (!has_normal_history[mode])
            continue;
          Real * normal_ring = normalRingOf(mode);
          for (UInt part = 0; part < 2; ++part)
            for (UInt slot = 0; slot < N; ++slot)
              normal_ring[(Idx)normal_entry_size * slot + part] = ring_values[(Idx)part * N + slot];
        } else {
          for (UInt part = 0; part < 2; ++part) {
            Real * shear_ring = shearRingOf(mode) + position_in_sample[component] + part;
            for (UInt slot = 0; slot < N; ++slot)
              shear_ring[(Idx)shear_entry_size * slot] = ring_values[(Idx)part * N + slot];
          }
        }
      }
    }
  }
  UInt step;
  file.read(reinterpret_cast<char *>(&step), sizeof(UInt));
  if (!file)
    cRacklet::error(too_short);
  // A longer file comes from another grid, other history lengths, or a 3D run
  // read as 2D: its step count would be read from the wrong bytes
  if (file.peek() != std::char_traits<char>::eof()) {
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
