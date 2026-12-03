/**
 * @file   modal_convolution_engine.hh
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
#ifndef __MODAL_CONVOLUTION_ENGINE__
#define __MODAL_CONVOLUTION_ENGINE__
/* -------------------------------------------------------------------------- */
#include "cRacklet_common.hh"
#include <atomic>
#include <complex>
#include <iosfwd>
#include <memory>
#include <string>
#include <vector>
/* -------------------------------------------------------------------------- */
class PreintegratedKernels;
/* -------------------------------------------------------------------------- */

/* What this class computes
 *
 * SpectralModel needs, for every Fourier mode of the interface displacement of
 * one half-space and at every time step, the convolution of the displacement
 * history with the pre-integrated kernels of the material (H11, H22, H12 and
 * H33, see PreintegratedKernels). For a mode with history length N (mod_cut in
 * SpectralConvolutionManager), after p samples U^1 ... U^p have been pushed,
 * each convolution is
 *
 *   y_p = sum_{i=0}^{min(p,N)-1} K[i] * U^{p-i}                          (1)
 *
 * (the newest sample is weighted by K[0]; with no sample, y_0 = 0). This is
 * exactly what ConvolutionManager::convolute computes, with the same kernel
 * values and the same truncation.
 *
 * Five convolutions per mode instead of eight
 *
 * For a mode with wavevector (k, m), q = |(k, m)|, c = k/q and s = m/q, write
 * the in-plane displacement along and across the wavevector:
 *
 *   uL = c*u1 + s*u3,     uT = -s*u1 + c*u3.
 *
 * The traction of the 3D model only needs H11*uL, H12*uL, H12*u2, H22*u2 and
 * H33*uT (SpectralModel::assembleTractionSpectrum<2> rotates the result back). In
 * 2D, c = 1 and s = 0. The history keeps the Cartesian components (u1, u2,
 * u3), as upstream did, so restart files are unchanged; the rotation is
 * applied while the history is read.
 *
 * The block scheme
 *
 * Upstream evaluated (1) from scratch at every step, reading the whole history
 * eight times. Here time is cut into blocks of B = block_length pushes. A block
 * starts after p0 = 0, B, 2B, ... pushes and holds the outputs y_{p0+1} to
 * y_{p0+B}. For every mode the engine keeps one partial sum per output of the
 * block, pending[r] (lane r = 0..B-1 holds y_{p0+1+r}). Equation (1) for
 * output p0+1+r splits into the samples pushed before the block and those
 * pushed inside it:
 *
 *   y_{p0+1+r} = sum_{back}    K[r+1+back] * U^{p0-back}  (samples <= p0)
 *              + sum_{h <= r}  K[r-h]      * U^{p0+1+h}   (samples in the block)
 *
 * with only the terms whose lag (the index of K) is at most N-1 and whose
 * sample exists (p0-back >= 1). The engine evaluates the two parts at
 * different times:
 *
 *  - Block sweep, at the first push of a block, before the new sample is
 *    stored: the first part for all B lanes at once. This is the expensive
 *    step. The history of the mode is cut into tiles of lag_tile entries
 *    that fit in the L1/L2 cache, and each tile is read by three passes
 *    (uL with H11 and H12, u2 with H12 and H22, uT with H33) while it stays
 *    in cache. A pass is skipped while its input has been exactly zero in
 *    every sample (input_zero: the u3 of an in-plane 2D run, the u2 of a
 *    rate and state run). The history therefore comes from main memory once
 *    per B steps instead of eight times per step, which is the point of the
 *    scheme. The inner loops run over the lanes: one history value times B
 *    consecutive kernel entries, added to B independent sums, which
 *    compilers vectorise without any change to the floating-point semantics.
 *  - Lane completion, at every push: after sample U^{p0+1+h} is stored, lane
 *    h receives the second part, the samples U^{p0+1} (lag h) to U^{p0+1+h}
 *    (lag 0) of the current block, oldest first. Adding the new sample to
 *    the lanes h..B-1 instead would give the same sums, but reads and writes
 *    the B partial sums of every mode at every push, which measured slower.
 *
 * The output of push p0+1+h is then pending[h]. Reading it (convolution())
 * changes nothing, so SpectralModel::computeStress can be called any number of
 * times. The same terms as (1) are summed, in a different order, so results
 * differ from upstream at roundoff level.
 *
 * Every lane only reads the lags within the history length (at most N-1):
 * the lag ranges are clamped per lane instead of padding the kernel rows with
 * zeros past N. A kernel value within the range may itself be zero, and its
 * term is summed like any other, as upstream does. Two reasons for the clamp:
 * the sums stay bit for bit reproducible when a restart rebuilds them from a
 * history whose oldest slots have been overwritten (below), and no padding
 * term 0*U can change the sign of an exact zero. In the sweep the lags valid
 * for all lanes form the vectorised main loop; the last B-1 lags, valid only
 * for some lanes, are summed lane by lane.
 *
 * Where the data lives
 *
 *  - Huge pages: on Linux the history, the partial sums and the block
 *    buffer are advised to use transparent huge pages
 *    (madvise(MADV_HUGEPAGE)), unless the environment variable
 *    CRACKLET_HUGE_PAGES is 0 (read once, when the first engine is built).
 *    Results do not depend on it. Where huge pages are available a long run
 *    gains in every step, while a machine with fragmented memory pays once,
 *    at set-up, when the pages are first written; CRACKLET_HUGE_PAGES=0 is
 *    for short runs on such machines. Measurements in
 *    docs/design/convolution-engine.md#known-limits.
 *  - The history ring of each mode: N entries of six values (u1, u2, u3,
 *    real and imaginary parts), sample j in entry (j-1) mod N, as upstream.
 *    The values are HistoryValue: double, or float in a library built with
 *    CRACKLET_SINGLE_PRECISION_HISTORY (docs/design/convolution-engine.md#single-precision-history).
 *  - The samples of the current block: for a mode longer than a block, in
 *    the block buffer, B entries per mode, laid out mode after mode. Every
 *    push writes the new sample there and lane completion reads the block's
 *    samples from there, so both walk through memory in order instead of
 *    jumping between rings. At the next block start, just before the sweep,
 *    the B samples move into the ring, which the sweep reads anyway. Modes no
 *    longer than a block, and every mode of an engine with few modes (see
 *    min_modes_for_block_buffer), put their samples straight into the ring.
 *  - The partial sums: [lane][mode][real or imaginary part of each of the
 *    five convolutions]. A push reads and writes lane h of every mode, which
 *    are adjacent.
 *
 * Restart
 *
 * Nothing about blocks is written to disk: restart files hold the history in
 * upstream's layout. writeRestart overlays the samples still in the block
 * buffer on the rings it writes, so the file holds every sample as if it had
 * been stored in the ring at its push. After reading a file at push count
 * p = p0+1+h, readRestart copies the samples of the current block back from
 * the rings into the block buffer, then runs the same block sweep that the
 * uninterrupted run executed for the current block, limited to the lanes
 * h..B-1 that are still to be read, and completes lane h as the last push
 * did. Those lanes only need samples newer than p-N, which are all still in
 * the history, and they are built from the same terms in the same order.
 * Continuing after a restart is therefore bitwise identical to an
 * uninterrupted run.
 *
 * Threads
 *
 * Each mode is processed by one thread, always in the same order, so results
 * do not depend on the number of threads. The modes are split into
 * contiguous ranges balanced by their work, and small problems run serially.
 */
class ModalConvolutionEngine {

public:
  // Kernel ids, in the order SpectralModel loads them
  enum Kernel { _h11 = 0, _h22 = 1, _h12 = 2, _h33 = 3 };
  static constexpr UInt nb_kernels = 4;
  // The five convolutions of a mode
  enum Convolution { _h11_uL = 0, _h12_uL = 1, _h12_u2 = 2, _h22_u2 = 3, _h33_uT = 4 };
  static constexpr UInt nb_convolutions = 5;
  // The inputs of the convolutions: the displacement along the wavevector,
  // normal to the interface and across the wavevector
  enum Input { _uL = 0, _u2 = 1, _uT = 2 };
  static constexpr UInt nb_inputs = 3;
  // Number of pushes per block (B)
  static constexpr UInt block_length = 16;
  // Number of lags the sweep processes at once, so that the history and
  // kernel entries of a tile stay in the L1/L2 cache across its three passes
  static constexpr UInt lag_tile = 256;
  // A history entry: one sample (u1, u2, u3), real and imaginary parts
  static constexpr UInt entry_size = 6;
  // Type of the stored samples (history rings and block buffer): double, or
  // float in a library built with the CMake option
  // CRACKLET_SINGLE_PRECISION_HISTORY, which halves the engine's largest
  // arrays. A sample is rounded once, when it is pushed or read from a
  // restart file, and has that value wherever it is read; every read converts
  // it to double exactly, and all sums, kernels and outputs stay double.
  // Values beyond the range of float (about 3.4e38) would become infinite;
  // spectral displacements in metres are far from it.
#if defined(CRACKLET_SINGLE_PRECISION_HISTORY)
  using HistoryValue = float;
#else
  using HistoryValue = double;
#endif
  // The three settings below are static so that tests can change them; the
  // library only reads them.
  // Below this amount of work (roughly in multiply-adds) a phase runs serially
  static Idx parallel_work_threshold;
  // An engine with fewer modes keeps no block buffer. With few modes the steps
  // between block starts run on one thread and the rings of the current block
  // fit in the L2 cache, so copying the block costs time and saves nothing:
  // the 2D harness cases (at most 1023 modes per side) were about 3% slower
  // with the buffer at 4 and 16 threads, while the 3D cases (more than 8000
  // modes per side) gain from it. Read when an engine is constructed.
  static UInt min_modes_for_block_buffer;
  // Skip, in the sweep, the convolutions of an input that has been exactly
  // zero so far (see input_zero). Always on in a simulation; tests turn it off to compare.
  static bool skip_zero_inputs;

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:
  // kernels: table holding the rows of every mode (may be shared with another engine)
  // history_lengths[mode]: N of each mode (see historyLengths)
  // cos_angle, sin_angle: c and s of each mode (1 and 0 in 2D)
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
  // History length of each mode, computed exactly as SpectralConvolutionManager::init:
  // N = min(nb_time_steps, (UInt)(time_cut/(dx*modal_number)) - 1), nb_time_steps = 0 meaning unknown.
  // The bound is applied before the conversion to UInt, so a quotient of 2^32 or
  // more gives nb_time_steps; a quotient that is negative or not finite stops with a message
  static std::vector<UInt> historyLengths(Real time_cut, UInt nb_time_steps, Real dx,
                                          const std::vector<Real> & modal_numbers);
  // Bytes allocated by an engine with these history lengths (kernel table not included)
  static Idx memoryInBytes(const std::vector<UInt> & history_lengths);

  // Push the next sample of every mode. spectrum is laid out as
  // [component][mode][re|im], like the output of CrackProfile::stridedFFT
  void push(const Real * spectrum);
  // Same for several engines (the two half-spaces) in one parallel loop.
  // All engines must have received the same number of pushes.
  static void push(const std::vector<ModalConvolutionEngine *> & engines,
                   const std::vector<const Real *> & spectra);

  // Convolution of a mode after the last push, equation (1)
  inline std::complex<Real> convolution(UInt mode, Convolution which) const;

  // Write the history in the layout of SpectralConvolutionManager::restart:
  // [component][mode][re|im][slot], sample j in slot (j-1) mod N, unused slots
  // zero, followed by the number of pushes as UInt. With mirror_image, write
  // the mirror image of the history instead (see setToMirrorImageOf): the
  // file of an engine that received the mirror image of every sample.
  void writeRestart(const std::string & filename, bool mirror_image = false) const;
  // Read such a file and rebuild the partial sums. Returns the number of pushes.
  // To load a 2D file into a 3D model, nb_2d_modes is the number of modes of the
  // 2D model (they are the first modes here) and scaling_2d is nz. As upstream,
  // this assumes that the imported modes have the same history lengths in both
  // models (same dxmin, beta, cut-off and number of time steps); a different
  // length shifts the data, which is only detected when the file size differs.
  // A file whose size does not match the model is rejected. The file holds
  // doubles in every build; a library storing the history in single precision
  // writes its stored values, which convert to double exactly, and rounds
  // each value it reads to HistoryValue.
  UInt readRestart(const std::string & filename, UInt nb_2d_modes = 0, Real scaling_2d = 1.);

  /* The mirror image of an engine

     When both half-spaces are of the same material, the bottom side often
     moves as the mirror image of the top side: its displacements along the
     interface (u1, u3) have the opposite sign and its normal displacement u2
     is the same. The rate and state law always moves them so: it writes the
     bottom velocities as minus the top ones and never writes u2.

     An engine that receives the mirror image of every sample of another
     engine with the same kernel rows holds the mirror image of everything
     the other holds, bit for bit. Every value it computes is a sum of
     products of a kernel entry (or c, s) and a sample, and round-to-nearest
     gives -x for the negated operands of x, with or without a fused
     multiply-add. The exceptions are exact zeros:
      - A sum that cancels exactly is +0 on both sides. Every partial sum
        starts at +0, and adding +0 or -0 to it changes nothing, so a sum
        never depends on the signs of the zeros it adds. The mirror image of
        a convolution of uL or uT is therefore the value with the opposite
        sign, or the same zero (mirroredAlongInterface), and the convolutions
        of u2 are the same on both sides.
      - A product or a sum whose exact value is not zero but rounds to zero
        (underflow) gives +0 on one side and -0 on the other, and a partial
        sum left at -0 that way would break the rule above. It cannot happen
        while every nonzero sample is at least smallest_mirrored_sample in
        magnitude and every nonzero kernel entry at least 2^-300 (the shipped
        kernels are many orders of magnitude above it, see the unit tests):
        every product is then 0 or above 2^-969, so every sum is exactly 0 or
        at least the smallest subnormal number. compareWithMirrorImage counts
        a smaller nonzero sample as a difference.
      - Single-precision storage (CRACKLET_SINGLE_PRECISION_HISTORY): rounding
        to float commutes with negation, except that a sample too small for
        float becomes a zero with its own sign. The comparison and the list
        below therefore look at the samples as the engine stores them, where
        such a sample is one more zero of the other sign.
      - The samples themselves: the FFT gives a field and its mirror image
        the same zeros, except a few values that are exactly zero by symmetry
        and come out with the other sign (observed with FFTW 3.3.10 on planes
        of 256x256 and 512x512 points, not 64x64, 128x128 or 256x128: four
        values in one push out of 400 of a 256x256 rate and state run). A
        zero made by multiplying a value with a twiddle factor that is
        exactly zero takes the sign of that value, which would explain it;
        this was not traced in FFTW's code. These zeros change no convolution
        (see above), but the history holds them, and a restart file must hold
        them as the bottom engine would have. The engine keeps a list of them
        (noteZerosOfOtherSignInMirrorImage), used where the mirror image of
        the history is written or copied. A sample leaves the list when it
        leaves the history, and a list longer than the number of modes is
        refused, so that it can never take a noticeable amount of memory.

     SpectralModel uses this to keep one engine for both sides while the
     bottom spectrum is the mirror image of the top one. */

  // The value a mirror image has where the original has value, for a
  // displacement along the interface and for a convolution of uL or uT
  static Real mirroredAlongInterface(Real value) { return (value == 0) ? value : -value; }
  // The smallest magnitude of a nonzero stored sample that may be mirrored
  // (see above). No nonzero float is smaller than 2^-149, so with
  // single-precision storage every sample qualifies.
  static constexpr Real smallest_mirrored_sample = 0x1p-500;
  // How a spectrum relates to the mirror image of another
  enum class MirrorImage {
    exact,               // bit for bit, signs of zeros included
    zeros_of_other_sign, // the same numbers, but some zeros have the other sign
    different            // other numbers, a NaN, or a sample below smallest_mirrored_sample
  };
  // Compare mirror_spectrum with the mirror image of spectrum, value by value
  // as the engine stores them (u1 and u3 with the opposite sign or the same
  // zero, u2 the same). Both are laid out as in push. On the threads for a
  // large spectrum.
  static MirrorImage compareWithMirrorImage(const Real * spectrum, const Real * mirror_spectrum,
                                            UInt nb_modes);
  // Make this engine, built with the same kernel table, history lengths and
  // angles as other, hold what it would hold had it received the mirror
  // image of every sample other received: history, block buffer, partial
  // sums, zero-input flags and number of pushes
  void setToMirrorImageOf(const ModalConvolutionEngine & other);
  // Note the values of mirror_spectrum that are zeros of the other sign than
  // the mirror image of spectrum (compareWithMirrorImage found
  // zeros_of_other_sign), spectrum being the next sample to be pushed.
  // Returns false, and notes nothing, if the list would become longer than
  // the number of modes.
  bool noteZerosOfOtherSignInMirrorImage(const Real * spectrum, const Real * mirror_spectrum);
  // Whether the restart file holds, bit for bit, the mirror image of the
  // history of this engine and the same number of pushes, as read by
  // readRestart(filename, nb_2d_modes, scaling_2d). False for a file of the
  // wrong size as well (readRestart reports it).
  bool restartFileIsMirrorImage(const std::string & filename, UInt nb_2d_modes,
                                Real scaling_2d) const;

private:
  // Pointers to the kernel rows of a mode, indexed by Kernel
  struct KernelRows {
    const Real * k[nb_kernels];
  };
  const KernelRows & kernelRows(UInt mode) const { return kernel_rows[mode]; }
  // History ring of a mode: N entries of entry_size values, sample j (counted
  // from 1) in entry (j-1) mod N
  inline HistoryValue * historyOf(UInt mode) { return history.get() + history_offset[mode]; }
  inline const HistoryValue * historyOf(UInt mode) const {
    return history.get() + history_offset[mode];
  }
  // Partial sums of lane l of a mode, which hold the output of push
  // block_start+1+l: values_per_lane values, laid out [lane][mode][value]
  inline Real * laneOf(UInt mode, UInt l) {
    return pending.get() + ((Idx)l * history_length.size() + mode) * values_per_lane;
  }
  inline const Real * laneOf(UInt mode, UInt l) const {
    return pending.get() + ((Idx)l * history_length.size() + mode) * values_per_lane;
  }
  // A mode keeps the samples of the current block in the block buffer when its
  // history is longer than a block and the engine has enough modes
  // (min_modes_for_block_buffer); otherwise they go straight into its ring
  inline bool hasBlockBuffer(UInt mode) const {
    return use_block_buffer && (history_length[mode] > block_length);
  }
  // Block buffer of a mode: B entries of entry_size values, sample
  // block_start+1+i in entry i
  inline HistoryValue * blockOf(UInt mode) { return block.get() + block_offset[mode]; }
  inline const HistoryValue * blockOf(UInt mode) const { return block.get() + block_offset[mode]; }
  // Whether sample `sample` of a mode is still in its history
  bool holdsSample(UInt mode, UInt sample) const {
    return (sample <= nb_pushes) && ((Idx)sample + history_length[mode] > nb_pushes);
  }
  // Where value `index` of sample `sample` of a mode is stored (holdsSample
  // must be true): the block buffer for a sample of the current block, the
  // ring otherwise
  HistoryValue * storageOf(UInt mode, UInt sample, UInt index);
  // One value of one sample of a mode: sample counted from 1, index in
  // {u1 re, u1 im, u2 re, u2 im, u3 re, u3 im}
  struct SampleValue {
    UInt mode;
    UInt sample;
    UInt index;
  };

  // Phase of a push for one mode: block sweep if a block starts, store, in-block update
  void pushMode(UInt mode, const Real * spectrum);
  // Block sweep: set the lanes first_lane..B-1 of the mode to the contribution of the
  // samples pushed up to block_start (the other lanes are set to zero)
  void sweepPastSamples(UInt mode, UInt block_start, UInt first_lane);
  // Add to lane h the terms of the samples pushed since block_start (lags 0..h)
  void completeLane(UInt mode, UInt block_start, UInt h);
  // Copy the B samples of the block that ended at block_start from the block
  // buffer into the ring (before the sweep of the next block reads them)
  void moveBlockToHistory(UInt mode, UInt block_start);
  // Recompute the partial sums of the current block from the history (after a restart)
  void rebuildPendingSums();
  // Where the last push stored its sample: the block started after block_start
  // pushes and the sample went to lane `lane` ({0, 0} before the first push)
  struct BlockPosition {
    UInt block_start;
    UInt lane;
  };
  BlockPosition lastPushPosition() const;
  // Clear the flags of the inputs noted in input_nonzero (after the modes of a push)
  void updateZeroInputs();
  // Set the flags from the whole history, on the threads (after a restart)
  void updateZeroInputsFromHistory();
  // Restart files hold, for each component, the real and imaginary parts of
  // the ring of every mode in turn. They are written and read in batches of
  // consecutive modes, at most restart_batch_values values or one mode, so
  // that a large model needs few stream calls. restartBatchEnd gives the mode
  // after the last one of the batch that starts at mode first (taking modes
  // before end only), restartBatchSize the number of values of a batch.
  UInt restartBatchEnd(UInt first, UInt end) const;
  Idx restartBatchSize(UInt first, UInt end) const;
  // Read the history values of a restart file (of a 2D model with
  // nb_2d_modes modes, whose values are multiplied by scaling_2d, if
  // nb_2d_modes is not 0; see readRestart), calling visit(mode, index in the ring of
  // the mode, value) for each, then the number of pushes into step. Stops
  // when visit returns false (different).
  enum class RestartFileOutcome { read, too_short, too_long, different };
  template <class Visit>
  RestartFileOutcome readRestartValues(std::ifstream & file, UInt nb_2d_modes,
                                       Real scaling_2d, Visit visit, UInt & step) const;

  // Run body(engine, mode) for every mode of every engine, the modes being split
  // into contiguous ranges of equal total work(engine, mode); serial below the threshold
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
  // True while input `which` has been exactly zero in every sample of every
  // mode pushed so far, or, after a restart, in every sample in the rings; the
  // sweep then skips its convolutions
  bool inputIsZero(Input which) const { return input_zero[which]; }
  UInt getHistoryLength(UInt mode) const { return history_length[mode]; }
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
  // Values of a batch of restart file I/O (1 MB, see restartBatchEnd)
  static constexpr Idx restart_batch_values = Idx(1) << 17;

  std::shared_ptr<PreintegratedKernels> kernels;
  // N of each mode
  std::vector<UInt> history_length;
  // c and s of each mode
  std::vector<Real> cos_angle;
  std::vector<Real> sin_angle;
  // Position of the history of each mode in history
  std::vector<Idx> history_offset;
  // History ring of each mode: N entries of entry_size values, sample j in entry (j-1) mod N
  std::unique_ptr<HistoryValue[]> history;
  // Partial sums of the current block, laid out [lane][mode][real or imaginary
  // part of a convolution]: a push reads and writes one lane of every mode, so
  // the modes of a lane are adjacent
  std::unique_ptr<Real[]> pending;
  // Samples of the current block, mode after mode, B entries per mode with a
  // block buffer (sample block_start+1+i in entry i). Pushes and lane completion
  // then walk through memory in order; the rings are only written at block starts.
  std::vector<Idx> block_offset;
  std::unique_ptr<HistoryValue[]> block;
  // False for an engine with fewer modes than min_modes_for_block_buffer
  bool use_block_buffer;
  // Inputs of the convolutions (uL, u2, uT) that have been exactly zero in
  // every sample of every mode so far, as in the u3 of an in-plane 2D run.
  // Their convolutions are sums of zero terms, which are +0 as long as the
  // kernel values are finite (an infinite kernel value times zero would be a
  // NaN that a skipped pass hides; the kernels are finite): the sweep skips
  // them and leaves their partial sums at +0. The tail of the sweep and the
  // lane completion add the zero terms (they leave the sums at +0 as well):
  // tested per term they ran slower at 8 and 16 threads, where they lie on
  // the critical path. Pushes only turn a flag from true to false; a restart
  // sets the flags from the samples in the rings, so an input whose nonzero
  // samples have all left the rings is flagged again (the sweep reads only
  // the rings, so skipping it is still exact).
  bool input_zero[nb_inputs] = {true, true, true};
  // Set during the modes of a push for the flagged inputs found nonzero, and
  // turned into input_zero after them, so that no pass over the modes runs on
  // one thread. Written only while an input is still flagged and the first
  // nonzero samples arrive, so the threads rarely write it at all.
  std::atomic<bool> input_nonzero[nb_inputs] = {false, false, false};
  // Kernel rows of each mode, looked up once
  std::vector<KernelRows> kernel_rows;
  // Number of samples pushed so far
  UInt nb_pushes;
  // Scratch of forEachMode (one value per thread), kept to avoid allocations
  std::vector<Idx> split_work;
  std::vector<Idx> split_bounds;
  // The values of the history whose mirror image is a zero of the other sign
  // than mirroredAlongInterface gives (see noteZerosOfOtherSignInMirrorImage),
  // the samples still in the history only. Last, so that the members the
  // time step reads keep their place.
  std::vector<SampleValue> zeros_of_other_sign_in_mirror;
};

/* -------------------------------------------------------------------------- */
/* inline functions                                                           */
/* -------------------------------------------------------------------------- */
inline std::complex<Real>
ModalConvolutionEngine::convolution(UInt mode, Convolution which) const {

  // Lane of the last push; before the first push every lane is zero. Computed
  // here rather than with lastPushPosition and laneOf: this runs five times per
  // mode and step, and stays as small as possible.
  const UInt lane = nb_pushes == 0 ? 0 : (nb_pushes - 1) % block_length;
  const Real * sums = pending.get() + ((Idx)lane * history_length.size() + mode) * values_per_lane;
  return {sums[2 * which], sums[2 * which + 1]};
}

#endif /* __MODAL_CONVOLUTION_ENGINE__ */
