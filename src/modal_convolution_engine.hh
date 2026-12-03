/**
 * @file   modal_convolution_engine.hh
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
#ifndef __MODAL_CONVOLUTION_ENGINE__
#define __MODAL_CONVOLUTION_ENGINE__
/* -------------------------------------------------------------------------- */
#include "cRacklet_common.hh"
#include "convolution_manager.hh"
#include <atomic>
#include <complex>
#include <iosfwd>
#include <memory>
#include <string>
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

/* -------------------------------------------------------------------------- */
/* History convolutions of one half-space. For a Fourier mode with history
 * length N (mod_cut in SpectralConvolutionManager), after p pushes of samples
 * U^1 ... U^p, each convolution is, as in ConvolutionManager::convolute,
 *
 *   y_p = sum_{i=0}^{min(p,N)-1} K[i] * U^{p-i}                          (1)
 *
 * The in-plane displacement is taken along and across the wavevector,
 * uL = c*u1 + s*u3 and uT = -s*u1 + c*u3 with c = k/q and s = m/q, so that the
 * traction needs five convolutions (H11*uL, H12*uL, H12*u2, H22*u2, H33*uT)
 * instead of eight. The history stays Cartesian, as in upstream's restart files.
 *
 * Time is cut into blocks of B = block_length pushes. In the block that starts
 * after p0 pushes, lane r holds the partial sums of output y_{p0+1+r}, and (1)
 * splits at the block start:
 *
 *   y_{p0+1+r} = sum_{back} K[r+1+back] U^{p0-back} + sum_{h<=r} K[r-h] U^{p0+1+h}
 *
 * The block sweep adds the first part to all B lanes at the first push of the
 * block, in one pass over the history: the history is read once per B steps
 * instead of eight times per step. Lane completion adds the second part to
 * lane h at push p0+1+h. Only lags up to N-1 are summed. These are the terms
 * of (1) in another order, so results differ from upstream at roundoff level.
 *
 * Restart files hold the history in upstream's layout. Reading one at push
 * p0+1+h replays the sweep for lanes h..B-1, which need only samples still in
 * the history, and completes lane h: the same terms in the same order, so a
 * restarted run continues bitwise as the uninterrupted one. Each mode is
 * processed by one thread, so results do not depend on the thread count. On
 * Linux the large arrays ask for transparent huge pages, unless the
 * environment variable CRACKLET_HUGE_PAGES is 0.
 */
class ModalConvolutionEngine {

public:
  // Kernel ids, in the order SpectralModel loads them
  enum Kernel { _h11 = 0, _h22 = 1, _h12 = 2, _h33 = 3 };
  static constexpr UInt nb_kernels = 4;
  // The five convolutions of a mode
  enum Convolution { _h11_uL = 0, _h12_uL = 1, _h12_u2 = 2, _h22_u2 = 3, _h33_uT = 4 };
  static constexpr UInt nb_convolutions = 5;
  // The inputs of the convolutions
  enum Input { _uL = 0, _u2 = 1, _uT = 2 };
  static constexpr UInt nb_inputs = 3;
  // Number of pushes per block (B)
  static constexpr UInt block_length = 16;
  // Lags the sweep reads at once, so that a tile stays in cache across its three passes
  static constexpr UInt lag_tile = 256;
  // A history entry: one sample (u1, u2, u3), real and imaginary parts
  static constexpr UInt entry_size = 6;
  // Type of the stored samples: double, or float with the CMake option
  // CRACKLET_SINGLE_PRECISION_HISTORY. A sample is rounded once, when pushed
  // or read from a restart file; sums, kernels and outputs stay double.
#if defined(CRACKLET_SINGLE_PRECISION_HISTORY)
  using HistoryValue = float;
#else
  using HistoryValue = double;
#endif
  // Test hooks; the library only reads them.
  // Below this amount of work (roughly in multiply-adds) a phase runs serially
  static Idx parallel_work_threshold;
  // Skip the sweep passes of an input that has been exactly zero so far (see input_zero)
  static bool skip_zero_inputs;

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:
  // kernels: the rows of every mode (may be shared with another engine);
  // history_lengths: N of each mode; cos_angle, sin_angle: c and s of each mode
  ModalConvolutionEngine(std::shared_ptr<PreintegratedKernels> kernels,
                         const std::vector<UInt> & history_lengths,
                         const std::vector<Real> & cos_angle,
                         const std::vector<Real> & sin_angle);

  ModalConvolutionEngine(const ModalConvolutionEngine &) = delete;
  ModalConvolutionEngine & operator=(const ModalConvolutionEngine &) = delete;

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:
  // History length of each mode, as SpectralConvolutionManager::init computes it, with
  // nb_time_steps = 0 meaning unknown; stops on lengths upstream leaves undefined
  static std::vector<UInt> historyLengths(Real time_cut, UInt nb_time_steps, Real dx,
                                          const std::vector<Real> & modal_numbers);
  // Bytes allocated by an engine with these history lengths (kernel table not included)
  static Idx memoryInBytes(const std::vector<UInt> & history_lengths);

  // Push the next sample of every mode of several engines (the two half-spaces),
  // which have received the same number of pushes. Each spectrum is laid out
  // [component][mode][re|im], like the output of CrackProfile::stridedFFT.
  static void push(const std::vector<ModalConvolutionEngine *> & engines,
                   const std::vector<const Real *> & spectra);

  // Convolution of a mode after the last push, equation (1)
  inline std::complex<Real> convolution(UInt mode, Convolution which) const;

  // Write the history in the layout of SpectralConvolutionManager::restart, or
  // with mirror_image its mirror image (see below)
  void writeRestart(const std::string & filename, bool mirror_image = false) const;
  // Read such a file, of this model or of a 2D model with nb_2d_modes modes
  // scaled by scaling_2d (as SpectralConvolutionManager::restart), and rebuild
  // the partial sums. Returns the number of pushes.
  UInt readRestart(const std::string & filename, UInt nb_2d_modes = 0, Real scaling_2d = 1.);

  /* The mirror image. With the same material on both sides, the bottom side
     often moves as the mirror image of the top: u1 and u3 with the opposite
     sign, u2 the same. An engine fed the mirror image of every sample of
     another with the same kernel rows then computes the mirror image of every
     convolution, bit for bit: round-to-nearest gives -x for negated operands,
     with or without a fused multiply-add, and sums start at +0, so the signs
     of exact zeros in the samples change nothing. This needs no product to
     underflow or overflow: every nonzero sample within mirrored_sample_bounds
     and every nonzero kernel entry within 2^-300 and 2^300 (c and s are 0 or
     at least 2^-30). The histories, and the restart files, may then differ
     only in the signs of zeros. SpectralModel keeps one engine while this holds. */

  // A displacement along the interface, or a convolution of uL or uT, of the mirror image
  static Real mirroredAlongInterface(Real value) { return (value == 0) ? value : -value; }
  // Smallest and largest magnitude of a nonzero sample that may be mirrored
  static constexpr Real mirrored_sample_bounds[2] = {0x1p-500, 0x1p500};
  // Whether mirror_spectrum is the mirror image of spectrum (laid out as in push)
  // as the engine stores them, +0 and -0 counted equal, samples within bounds
  static bool isMirrorImage(const Real * spectrum, const Real * mirror_spectrum, UInt nb_modes);
  // Make this engine hold the mirror image of other, built with the same kernels and modes
  void setToMirrorImageOf(const ModalConvolutionEngine & other);
  // Whether a restart file holds the mirror image of this engine and its
  // number of pushes, read as readRestart would (false for a wrong size).
  // Only right after readRestart, while the rings hold what the file held.
  bool restartFileIsMirrorImage(const std::string & filename, UInt nb_2d_modes,
                                Real scaling_2d) const;

private:
  // Pointers to the kernel rows of a mode, indexed by Kernel
  struct KernelRows {
    const Real * k[nb_kernels];
  };
  const KernelRows & kernelRows(UInt mode) const { return kernel_rows[mode]; }
  // History ring of a mode: sample j (counted from 1) in entry (j-1) mod N
  inline HistoryValue * historyOf(UInt mode) { return history.get() + history_offset[mode]; }
  inline const HistoryValue * historyOf(UInt mode) const {
    return history.get() + history_offset[mode];
  }
  // Partial sums of lane l of a mode
  inline Real * laneOf(UInt mode, UInt l) {
    return pending.get() + ((Idx)l * history_length.size() + mode) * values_per_lane;
  }
  inline const Real * laneOf(UInt mode, UInt l) const {
    return pending.get() + ((Idx)l * history_length.size() + mode) * values_per_lane;
  }
  // Block buffer of a mode: sample block_start+1+i in entry i
  inline HistoryValue * blockOf(UInt mode) {
    return block.get() + (Idx)entry_size * block_length * mode;
  }
  inline const HistoryValue * blockOf(UInt mode) const {
    return block.get() + (Idx)entry_size * block_length * mode;
  }

  // One push for one mode: block sweep at a block start, store, lane completion
  void pushMode(UInt mode, const Real * spectrum);
  // Block sweep: set lanes first_lane..B-1 to the terms of the samples up to block_start
  void sweepPastSamples(UInt mode, UInt block_start, UInt first_lane);
  // Add to lane h the terms of the samples pushed since block_start
  void completeLane(UInt mode, UInt block_start, UInt h);
  // Move the last min(B, N) samples of the block that ended at block_start into the ring
  void moveBlockToHistory(UInt mode, UInt block_start);
  // Rebuild the partial sums of the current block from the history (after a restart)
  void rebuildPendingSums();
  // Where the last push stored its sample ({0, 0} before the first push)
  struct BlockPosition {
    UInt block_start;
    UInt lane;
  };
  BlockPosition lastPushPosition() const;
  // Turn the inputs found nonzero during a push into input_zero
  void updateZeroInputs();
  // Set input_zero from the whole history, on the threads (after a restart)
  void updateZeroInputsFromHistory();
  // Restart files are read and written in batches of consecutive modes of at
  // most restart_batch_values values (or one mode). Returns the mode after the
  // batch that starts at first (modes before end only) and its number of values.
  UInt restartBatchEnd(UInt first, UInt end, Idx & nb_values) const;
  // Read the history values of a restart file, calling visit(mode, index in
  // the ring, value) for each until it returns false, then the number of pushes
  enum class RestartFileOutcome { read, too_short, too_long, different };
  template <class Visit>
  RestartFileOutcome readRestartValues(std::ifstream & file, UInt nb_2d_modes,
                                       Real scaling_2d, Visit visit, UInt & step) const;

  // Run body(engine, engine index, mode) for every mode of every engine, in
  // contiguous ranges of equal total work(engine, mode); serial below the threshold
  template <class Work, class Body>
  static void forEachMode(const std::vector<ModalConvolutionEngine *> & engines, Work work,
                          Body body);
  // Same with the same work for every mode
  template <class Body>
  static void forEachModeEvenly(const std::vector<ModalConvolutionEngine *> & engines, Idx work,
                                Body body);

  /* ------------------------------------------------------------------------ */
  /* Accessors                                                                */
  /* ------------------------------------------------------------------------ */
public:
  UInt getNbModes() const { return history_length.size(); }
  UInt getNbPushes() const { return nb_pushes; }
  const std::vector<UInt> & getHistoryLengths() const { return history_length; }
  const std::shared_ptr<PreintegratedKernels> & getKernels() const { return kernels; }
  Idx memoryInBytes() const { return memoryInBytes(history_length); }

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
private:
  // A lane holds the real and imaginary parts of the five convolutions
  static constexpr UInt values_per_lane = 2 * nb_convolutions;
  // Values of the partial sums of one mode (B lanes)
  static constexpr UInt pending_values_per_mode = values_per_lane * block_length;
  // Values of a batch of restart file I/O (1 MB)
  static constexpr Idx restart_batch_values = Idx(1) << 17;

  std::shared_ptr<PreintegratedKernels> kernels;
  // N of each mode
  std::vector<UInt> history_length;
  // c and s of each mode
  std::vector<Real> cos_angle;
  std::vector<Real> sin_angle;
  // Position of the history of each mode in history
  std::vector<Idx> history_offset;
  // History rings, mode after mode
  std::unique_ptr<HistoryValue[]> history;
  // Partial sums [lane][mode][value]: a push reads and writes one lane of every mode
  std::unique_ptr<Real[]> pending;
  // Samples of the current block, B entries per mode, moved into the rings at
  // the next block start, so that pushes and lane completion read memory in order
  std::unique_ptr<HistoryValue[]> block;
  // Inputs that have been exactly zero in every sample so far (after a
  // restart: in every sample of the rings). Their convolutions are sums of +0
  // terms, which the sweep skips; the tail of the sweep and lane completion
  // still add them.
  bool input_zero[nb_inputs] = {true, true, true};
  // Inputs found nonzero by the threads during a push, turned into input_zero after it
  std::atomic<bool> input_nonzero[nb_inputs] = {false, false, false};
  // Kernel rows of each mode, looked up once
  std::vector<KernelRows> kernel_rows;
  // Number of samples pushed so far
  UInt nb_pushes;
  // Scratch of forEachMode (one value per thread), kept to avoid allocations
  std::vector<Idx> split_work;
  std::vector<Idx> split_bounds;
};

/* -------------------------------------------------------------------------- */
/* inline functions                                                           */
/* -------------------------------------------------------------------------- */
inline std::complex<Real>
ModalConvolutionEngine::convolution(UInt mode, Convolution which) const {

  // Lane of the last push (every lane is zero before the first push)
  const UInt lane = nb_pushes == 0 ? 0 : (nb_pushes - 1) % block_length;
  const Real * sums = pending.get() + ((Idx)lane * history_length.size() + mode) * values_per_lane;
  return {sums[2 * which], sums[2 * which + 1]};
}

#endif /* __MODAL_CONVOLUTION_ENGINE__ */
