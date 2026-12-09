# Design details

The derivations and records behind [How the code works](../design.md): why the engine sums upstream's terms, why restart, skipped zeros and the mirror image are exact, memory, FFT alignment, the thresholds, what was tried and rejected, and the known limits. It describes the code on `main`; speed tables are in [measurements](measurements.md).

Notation: $B$ is `block_length`, $N$ the history length of a mode, $p$ the number of pushes so far, $U^j$ the $j$-th sample of a mode (counted from 1), $K[i]$ the pre-integrated kernel entry at lag $i$.

## The convolution

For each side, mode and kernel, upstream keeps the last $N$ samples of the spectral displacement in a ring buffer and one row of pre-integrated kernel values. After $p$ pushes, `ConvolutionManager::convolute` returns

$$
y_p = \sum_{i=0}^{\min(p,N)-1} K[i]\, U^{p-i}, \qquad y_0 = 0 .
$$

Lag 0 is included: the newest sample is weighted by $K[0]$. The history length of a mode with modal number $\alpha$ (its wavenumber divided by the wave speed ratio of its side) is

$$
N = \min\Bigl(n_\text{steps},\ \Bigl\lfloor \frac{t_\text{cut}}{\Delta x\,\alpha} \Bigr\rfloor - 1\Bigr),
$$

with $\Delta x = \beta\,\Delta x_\text{min}$ and $n_\text{steps}$ the number of time steps if the user gave one. `ModalConvolutionEngine::historyLengths` computes it as `SpectralConvolutionManager::init` does and stops with a message where upstream's expression divides by zero, allocates $2^{32}$ entries per mode or is undefined. The kernel entries are the trapezoidal integral over one step,

$$
K[i] = \tfrac12 \bigl(k(i\,\Delta x\,\alpha) + k((i+1)\,\Delta x\,\alpha)\bigr)\,\Delta x\,\alpha .
$$

Upstream computes eight convolutions per mode and side in 3D (five in 2D) at every step, each two dot products of length $N$. A dot product is a chain of dependent additions and does not vectorise without reassociation, which the project rules out.

### The rotated basis

For a 3D mode with wavevector $(k, m)$, $q = \lvert (k,m) \rvert$, $c = k/q$, $s = m/q$, split the in-plane displacement along and across the wavevector:

$$
u_L = c\,u_1 + s\,u_3, \qquad u_T = -s\,u_1 + c\,u_3 .
$$

With $\sigma = +1$ on the top side and $-1$ at the bottom, $D = 2 - \eta$ of the side, $C_{ab}(u)$ the convolution of the history of $u$ with $H_{ab}$ and $U$ the current displacement spectrum, the traction of a mode is

$$
\begin{aligned}
F_L &= \mu q \bigl( -\sigma\,C_{11}(u_L) + i\,( C_{12}(u_2) + D\,U_2 ) \bigr) \\
F_T &= \mu q \bigl( -\sigma\,C_{33}(u_T) \bigr) \\
F_2 &= \mu q \bigl( -\sigma\,C_{22}(u_2) - i\,( C_{12}(u_L) + D\,U_L ) \bigr) \\
F_1 &= c\,F_L - s\,F_T, \qquad F_3 = s\,F_L + c\,F_T .
\end{aligned}
$$

Five convolutions remain: $C_{11}(u_L)$, $C_{12}(u_L)$, $C_{12}(u_2)$, $C_{22}(u_2)$, $C_{33}(u_T)$. Since $c$ and $s$ are constant for a mode, $C(c\,u_1 + s\,u_3) = c\,C(u_1) + s\,C(u_3)$, and expanding $F_1$ and $F_3$ gives upstream's eight products term by term. The history part of $F_1$, for example, is

$$
-\sigma\mu q\,\bigl( c^2 C_{11}(u_1) + cs\,C_{11}(u_3) + s^2 C_{33}(u_1) - cs\,C_{33}(u_3) \bigr),
$$

which is upstream's expression in `spectral_model_inline_impl.hh`. For $m = 0$ the rotation is the identity, for $k = 0$ the sign of $s$ carries the direction, the Nyquist modes keep upstream's wavevectors, and the mean mode is still set to zero. In 2D, $c = 1$ and $s = 0$: upstream's five convolutions.

The engine stores $(u_1, u_2, u_3)$ and rotates while it reads: restart files keep upstream's layout in both directions, a 2D file still loads into a 3D model, no roundoff of the rotation is stored, and the rotation costs a few multiplications per history entry against the $10B$ multiply-adds the sweep spends on it.

## The block split

A block starts after $p_0 = 0, B, 2B, \dots$ pushes and produces the outputs $y_{p_0+1}, \dots, y_{p_0+B}$. Each mode keeps $B$ partial sums, the lanes, lane $r$ holding $y_{p_0+1+r}$. Split the sum of $y_{p_0+1+r}$ at the block start:

$$
y_{p_0+1+r} = \sum_{b \ge 0} K[r+1+b]\; U^{p_0-b} \; + \; \sum_{h=0}^{r} K[r-h]\; U^{p_0+1+h} ,
$$

keeping only the terms whose kernel index is at most $N-1$ and whose sample exists ($p_0 - b \ge 1$).

Why these are upstream's terms: in the first sum the lag of $U^{p_0-b}$ is $r+1+b \ge r+1$, in the second the lag of $U^{p_0+1+h}$ is $r-h \le r$. The ranges are disjoint, together they are every lag from 0 to $p_0+r$, and the bound $N-1$ cuts both. The terms are those of $y_p$ in another order, newest first in the first sum and oldest first in the second, which is the only source of the roundoff-level differences from upstream.

- Block sweep (`sweepPastSamples`). At the first push of a block, before the new sample is stored, one pass over the mode's ring adds the first sum to all $B$ lanes. Its main part (`modalConvolutionSweep`) covers the $\min(p_0, N-B)$ newest samples, for which every lane's kernel index is at most $N-1$. The remaining samples, at most $B-1$, are valid only for the lanes $r \le N-2-b$ and are added lane by lane (the tail).
- Lane completion (`completeLane`). At push $p_0+1+h$, after the sample is stored, lane $h$ receives the second sum, the samples of the block from $U^{p_0+1}$ (lag $h$) to $U^{p_0+1+h}$ (lag 0), oldest first, skipping lags above $N-1$ when the ring is shorter than the block. Lane $h$ is then the output of the push.
- Reading an output (`convolution`) changes nothing, so `computeStress` may run any number of times between pushes.

The samples of the current block are kept in a block buffer, $B$ entries per mode, which pushes and lane completion walk in memory order; `moveBlockToHistory` copies them into the ring at the next block start. The lanes are laid out `[lane][mode][10]`, so a push touches one contiguous lane of all modes.

## A worked example

$B = 4$ and $N = 6$ for legibility. The block starts after $p_0 = 8$ pushes and produces $y_9$ to $y_{12}$.

Block sweep at push 9, before $U^9$ is stored. Lane $r$ gets $K[r+1+b]\,U^{8-b}$ while $r+1+b \le 5$:

```
lane 0 (y9):   K1 U8 + K2 U7 + K3 U6 + K4 U5 + K5 U4
lane 1 (y10):  K2 U8 + K3 U7 + K4 U6 + K5 U5
lane 2 (y11):  K3 U8 + K4 U7 + K5 U6
lane 3 (y12):  K4 U8 + K5 U7
               '--- b = 0, 1 ---'  '--- b = 2, 3, 4: some lanes only ---'
```

The first $N - B = 2$ samples have a valid index for every lane and form the main loop; the rest is the tail. At push 12 ($h = 3$) lane 3 receives $K_3 U^9 + K_2 U^{10} + K_1 U^{11} + K_0 U^{12}$, so

$$
y_{12} = K_0 U^{12} + K_1 U^{11} + K_2 U^{10} + K_3 U^9 + K_4 U^8 + K_5 U^7 ,
$$

the six newest samples: upstream's $y_{12}$ in another order.

## Ring overwrite and restart replay

The ring of a mode holds $N$ entries, sample $j$ in entry $(j-1) \bmod N$, as upstream's. Storing sample $p$ overwrites sample $p-N$, whose lag in every output from $p$ on is at least $N$; its contributions to earlier outputs are already in their lanes. In the example, $U^{12}$ overwrites $U^6$, which $y_{11}$ needed and got in the sweep at push 9.

Restart files hold the history as upstream writes it, `[component][mode][re|im][slot]` in doubles, then the number of pushes. `writeRestart` lays the samples still in the block buffer over the ring, as if every sample had been stored there.

The replay. After reading a file at push count $p = p_0+1+h$, the engine copies the samples of the current block from the ring into the block buffer and runs the same two routines the uninterrupted run executed: the block sweep at $p_0$ for the lanes $h, \dots, B-1$, then the completion of lane $h$. Those lanes use only samples from $p-N+1$ on, all still in the ring:

- main loop of the sweep ($b < N-B$): $p_0 - b \ge p_0 + B - N + 1 \ge p - N + 1$ for every lane, since $h \le B-1$; the main loop may therefore sweep all lanes, the dead ones too, without reading an overwritten entry;
- tail: a live lane $l \ge h$ reads sample $p_0 - b$ only if $l \le N-2-b$, so $p_0 - b \ge p_0 + l + 2 - N \ge p - N + 1$; the dead lanes are skipped there and cleared afterwards;
- lane completion reads samples from $\max(p_0+1, p-N+1)$ on by construction.

The live lanes receive the same terms in the same order as in the uninterrupted run, so a continued run is bitwise the uninterrupted one. In the example, a restart at push 10 ($h = 1$) finds $U^5, \dots, U^{10}$ in the ring; lane 1 needs $U^5$ to $U^8$ from the sweep, and only the dead lane 0 would have needed $U^4$.

This is why the kernel rows are not padded with zeros past $N$ and every lane is clamped to its own range: with padding the replay would multiply overwritten, possibly non-finite, entries by zero, and a $0 \cdot U$ term can flip the sign of an exact zero or turn into a NaN.

Smaller points: the kernel entries a block needs are requested in 64-bit arithmetic and capped, so a push count near $2^{32}$ cannot wrap the request to zero; the current displacement spectra are not restored, as upstream; a 2D file read into a 3D model fills the modes $(k, 0)$, scaled by $n_z$; a file of the wrong size stops with an error; and the step counter is set to one more than the number of pushes, as upstream ([question 27](upstream-bugs-and-questions.md#27-the-step-counter-after-a-restart-is-one-ahead)).

## Inputs that are exactly zero

Each engine keeps a flag per input of its convolutions ($u_L$, $u_2$, $u_T$) that stays true while every sample of every mode gave that input exactly zero. The sweep skips the passes of a flagged input and leaves its partial sums at $+0$.

Why it is exact, given finite kernel entries:

- Every partial sum starts at $+0$. In round-to-nearest, $+0$ plus a signed zero is $+0$, and an exact cancellation of nonzero terms also gives $+0$. A computed sum of zero terms is therefore exactly $+0$, the value the skipped pass leaves.
- When an input becomes nonzero in the middle of a block, the skipped sweep of that block is the $+0$ the computation would have given, and the in-block terms are computed in any case.
- A rotated term $w u$ counts as zero only when $u$ is zero, or when $w$ is zero and $u$ is finite, since $0 \cdot \infty$ is a NaN (`termIsZero`). A cancellation $c u_1 = -s u_3$ is not counted: with a fused multiply-add it need not cancel. In 3D the rotated inputs need both $u_1$ and $u_3$ zero; in 2D $u_T$ is zero when $u_3$ is.
- An infinite kernel entry times zero would be a NaN that a skipped pass hides; the kernel functors give finite values.

Bookkeeping. While any input is flagged, the threads of a push test the samples they store and set an atomic flag, which updates the engine's flags after the push: the sweep reads them at a later block start and sums only samples pushed before it. After a restart the flags are recomputed from the rings, which the sweep alone reads. The tail of the sweep and the lane completion still add the zero terms ([tried and rejected](#tried-and-rejected)).

With the rate and state law $u_2$ is zero on both sides and the sweep skips two of its five products; with the slip-weakening law nothing is skipped in 3D; an in-plane 2D run skips $u_T$. The switch `ModalConvolutionEngine::skip_zero_inputs` exists for the tests, which compare runs with and without skipping bitwise.

## Why the mirror image is exact

The mirror image of a sample has $u_1$ and $u_3$ negated and $u_2$ the same. Claim: an engine fed the mirror image of every sample of another engine with the same kernel rows computes, bit for bit, the convolutions of $u_L$ and $u_T$ with the opposite sign and those of $u_2$ unchanged (`mirroredAlongInterface` keeps a zero as it is).

Proof. Every value is a sum of products of a kernel entry, or of $c$ and $s$ in the rotation, with a sample. Round-to-nearest is symmetric: the rounded result of the negated operands is the negated rounded result, with or without a fused multiply-add. So every nonzero intermediate value of the mirrored engine is the negation of the original's. Zeros need the next three points.

- A sum that cancels exactly is $+0$ on both sides, and adding a zero of either sign to a partial sum changes nothing, since every partial sum starts at $+0$ and a sum is $-0$ only when both operands are. A sample may therefore be $+0$ on one side and $-0$ on the other, as the FFT sometimes gives for values that are zero by symmetry, without changing anything the engine computes. The zero-input test does not see the sign either.
- A product whose exact value is not zero but rounds to zero would give $+0$ on one side and $-0$ on the other, and a fused multiply-add of such a product into $+0$ can leave a partial sum at $-0$, which breaks the previous point. A product that overflows gives infinities and NaNs whose signs need not mirror. Both are ruled out while every nonzero sample lies between $2^{-500}$ and $2^{500}$ in magnitude (`mirrored_sample_bounds`), every nonzero kernel entry between $2^{-300}$ and $2^{300}$, and $c$ and $s$ are 0 or at least $2^{-30}$ in magnitude (true on any grid of up to $2^{20}$ points along a side). Then $u_L = c u_1 + s u_3$ is 0 or at least $2^{-635}$ in magnitude even where it cancels (its exact value is a multiple of $2^{-634}$), every product is 0 or between $2^{-935}$ and $2^{801}$, and every sum is exactly 0 or between the smallest subnormal and the largest double. A sample outside the bounds, or a NaN, breaks the mirror. A unit test checks the kernel bound for the shipped kernel files; a user's own files are not checked.
- With the single-precision history, the comparison looks at the samples as the engine stores them, rounded to `float`. Rounding commutes with negation, and a sample too small for `float` becomes a zero, whose sign does not matter.

So the history of the mirror image can differ from that of a bottom engine of its own only in the signs of some exact zeros, and nothing the engine computes depends on them.

What the model does with it:

- The bottom side starts without an engine when it would share the top kernel table: same Poisson ratio, shear modulus, modal numbers and history lengths. No option decides it.
- At every push `isMirrorImage` compares the two spectra with the bounds above, as an "and" reduction whose result does not depend on the threads. A template parameter of `assembleTractionSpectrum` selects the mirrored traction, so a model with two engines runs its own code unchanged.
- At the first push that breaks the mirror, `setToMirrorImageOf` fills a new bottom engine with the mirror image of the top history, block buffer, lanes, zero-input flags and push count, without a message. Memory never exceeds that of two engines from the start, but the second engine's share arrives at that step.
- `pauseModel` writes the bottom file as the mirror image of the top history; `restartModel` keeps one engine if the bottom file mirrors what the top engine read (`restartFileIsMirrorImage`), and prints the two "Restarting convolution" lines as upstream.
- In a bottom file written with one engine, and in the bottom history after a switch, the exact zeros that the FFT gave the other sign carry the top side's sign. Every result is the same, and either kind of run continues from the other's files with the same results.

## The kernel table

`PreintegratedKernels` is declared in `modal_convolution_engine.hh`.

- Sharing. A row depends only on $\alpha$, $\Delta x$, the kernel and $N$. Modes share a row when their modal numbers are the same double and their history lengths are equal; merging nearly equal values would change results.
- Layout. One 64-byte aligned allocation, each row on a 64-byte boundary, its length rounded up to a multiple of 8 entries. The part past $N$ is never written or read. Nothing is written at allocation, so a page is committed by the thread that first fills it.
- Filling. `extendTo(n)` makes entries $0, \dots, n-1$ valid, continuing where the previous call stopped, once per block. The end point of entry $i$ is the same double as the start point of entry $i+1$, so its kernel value is kept, and each sample is evaluated once where upstream evaluates it twice. The expression is upstream's, so every entry is bit for bit upstream's. Rows are filled on threads under a dynamic schedule, each row by one thread.
- File coverage. `KernelFunctor` interpolates its file without a bound check. `setFunctor` checks once, at set-up, that each file covers the largest $\tau$ any row will evaluate (`KernelFunctor::coversTau`), and stops with a message otherwise. The shipped files end at $\tau = 100$, so a cut-off of 100 or less always passes.

## Single-precision history

The CMake option `CRACKLET_SINGLE_PRECISION_HISTORY` (off by default) makes `ModalConvolutionEngine::HistoryValue` a `float`.

- Stored in `float`: the rings and the block buffer. A sample must have one value wherever it is read (block buffer, ring, restart file, replay), or a paused run would not continue bitwise; `pushMode` rounds it once and every later copy is exact.
- Kept in double: the partial sums (a `float` sum would round at each of tens of thousands of additions), the kernel table, the current spectrum, the outputs and all arithmetic. A `float` converts to a `double` exactly, so the multiply-adds are the default build's applied to rounded samples; the sweep converts each value once.
- Restart files keep upstream's format in doubles. `readRestart` rounds each value to `float`, exact for a file of a single-precision build.
- A run-time switch would need the engine compiled twice behind an interface and a public way to choose it in C++ and Python. A CMake option leaves the default build's code unchanged. `Simulation_Summary.cra` says when a build uses it.

With identical materials and a cohesive law, the coarser roundoff can flip the contact test of broken points and change crack states unless the normal load is exactly zero; [compatibility details](compatibility-details.md#single-precision-history) explain it, and [measurements](measurements.md#single-precision) give the differences.

## Vectorisation

The sweep (`modalConvolutionSweep`) is plain C++:

```c++
for (UInt e = 0; e < nb; ++e) {                 // history entries of a tile
  const Real uL_re = c * entry[0] + s * entry[4];
  ...
#pragma omp simd
  for (UInt l = 0; l < G; ++l) {                 // lanes
    a_re[l] += k11[l] * uL_re;                   // one kernel entry per lane
    ...
  }
}
```

Each lane is an independent sum, so vectorising across lanes gives every lane the same additions in the same order as the scalar loop. No horizontal reduction is needed, which is what lets the compiler vectorise without `-ffast-math`.

- Tiles of `lag_tile` entries stay in cache across the passes that read them. A tile ends at the end of the sweep, at the ring wrap, or after `lag_tile` entries.
- Three passes per tile: $u_L$ with $H_{11}$ and $H_{12}$, $u_2$ with $H_{12}$ and $H_{22}$, $u_T$ with $H_{33}$. The first two run over groups of $G = 8$ lanes, so that their sums fit in eight 256-bit registers; the $u_T$ pass, with one kernel, runs over all $B$ lanes, since eight would keep too few sums in flight to hide the latency of a multiply-add.
- Each pass copies its sums into local arrays and back: in the lane array they could alias the history and the kernels, which would keep them out of registers.
- $u_T$ is written `(-s)*u1 + c*u3`; with contraction `c*u3 - s*u1` rounds differently.
- GCC 13 did not vectorise the lane loop without `#pragma omp simd`. `modal_convolution_engine.cc` is compiled with `-fopenmp-simd` where the compiler accepts it.
- On x86-64 ELF a configure probe (`CRACKLET_HAVE_TARGET_CLONES`) checks that compiler and linker accept `target_clones("default", "arch=x86-64-v3")`; the loader then picks the baseline or the AVX2 version through an ifunc resolver. GCC 11 has no dispatcher for this form and builds the baseline only, as do other platforms.
- The sweep calls no other function, since GCC does not inline a baseline function into a clone. Only the sweep is cloned; the tail and lane completion stay baseline, which keeps an ifunc call off the per-push path.

## Memory

Per mode and side:

| | upstream | fork |
|---|---|---|
| history | $6N$ doubles | $6N$ `HistoryValue`, layout `[mode][slot][6]` |
| kernels | $4N$ doubles, per mode | $4N$ rounded up to a multiple of 8, per distinct row, shared by both sides of a homogeneous model |
| partial sums | none | $10B$ doubles |
| block buffer | none | $6B$ `HistoryValue` |
| per-mode data | small | history length, $c$, $s$, ring offset, four row pointers |

The history dominates both. A blank model (`initModel(beta, true)`) prints the memory of the engines and tables with upstream's line of text, counting an engine for each side.

Where the memory goes at 4096x4096, from the history lengths with the `memoryInBytes` functions, for a homogeneous model with $\beta = 0.2$, $t_\text{cut} = 100$ and every mode at its full history (GB = $10^9$ bytes):

| | two engines | one engine |
|---|---|---|
| history rings | 225 GB, of which $u_2$ is 75 GB | 112 GB |
| partial sums | 21.5 GB | 10.7 GB |
| block buffer | 12.9 GB | 6.4 GB |
| per-mode data | 1.1 GB | 0.5 GB |
| kernel table, shared, after 20 000 steps | 13.4 GB | 13.4 GB |
| everything else (fields, FFT buffers, the law, libraries) | 8 to 9 GB | 8 to 9 GB |
| peak | about 283 GB | about 152 GB |

A core request on the maintainers' cluster gives 7000 MiB per core: 16, 32 and 64 cores are 117, 235 and 470 GB. The measured peaks and their projection to 4096x4096 are in [measurements](measurements.md#memory-and-the-core-requests).

On Linux the rings, the partial sums and the block buffer are advised to use transparent huge pages (`madvise(MADV_HUGEPAGE)`) before they are first written, for arrays of more than a few huge pages, unless `CRACKLET_HUGE_PAGES` is `0` (read once, when the first engine is built). Results do not depend on it.

## FFT buffers and alignment

The values of a `CrackProfile` are interleaved, `{x, y, z}` per point; the spectrum has one block per component, $n_z$ rows of $n_x/2+1$ modes. With `n_modes` $= n_z (n_x/2+1)$:

| buffer | size | layout | owner |
|---|---|---|---|
| values, `getValues()` | $n_x n_z \cdot$ `dim` reals | `{x, y, z}` per point, rows of $n_x$ points | the profile |
| spectrum, `getSpectrum()` | 3 `n_modes` complex values | `[component][mode][re, im]`, each component starting with its mean | the profile, from `initFFT` to `finalizeFFT` or its destructor |
| output of `stridedFFT(output, dim)` | `dim` (`n_modes` - 1) complex values | as the spectrum, without the means | the caller |
| input of `backwardFFT(input, dim)` | 3 `n_modes` complex values | as the spectrum, means set by the caller | the caller |

`SpectralModel` transforms the displacements with `stridedFFT` into its own arrays, which hold the modes from 1 on, and writes the traction spectra straight into `getSpectrum()` of the stress profiles before calling `backwardFFT()`. The plans keep the addresses of both buffers: values written in place keep them valid, `SetGridSize` releases the set-up, and an assignment releases the target's set-up first.

Alignment. On large planes a plan made on the first block of a component runs on its other blocks through the `fftw_execute_dft*` functions, which FFTW allows only at the alignment of the arrays the plan was made on and with the same in-place status (rows out of place, columns in place). Each component has its own plans, since the components start at different alignments. Every other block starts a multiple of 64 bytes after the first, which covers every alignment FFTW checks:

- rows of values: `first_row * nex * dim * 8` bytes, a multiple of 64 when `first_row` is a multiple of 8, or of 4 with an even `nex`, for any `dim` (`rowsPerBlock`);
- rows of modes: `first_row * (nex/2+1) * 16` bytes, a multiple of 64 since `first_row` is a multiple of 4;
- columns: `first_column * 16` bytes, a multiple of 64 since `first_column` is a multiple of 8 (`columns_per_block`).

A change of the block sizes must keep these three conditions.

Bits against upstream's plan. FFTW's plan for the whole grid also works row by row and then column by column, so both methods give the same bits on most grids. With FFTW 3.3.10 on x86-64, relative to the largest value of the field:

| grid | forward | backward |
|---|---|---|
| 21 other grids, among them 256x256, 300x300, 1021x1031, 2187x729, 4096x16 and 2048x2048 | identical | identical |
| 512x128 | 494 of 197376 values differ, at most 1.8e-16 | 7887 of 196608, at most 2.2e-16 |
| 768x128 | 513 of 295680, at most 1.9e-16 | 9782 of 294912, at most 3.0e-16 |
| 1024x64 | 209 of 196992, at most 1.2e-16 | 3905 of 196608, at most 2.2e-16 |
| 4096x64 | 221 of 786816, at most 2.3e-16 | 9396 of 786432, at most 2.2e-16 |

Since the two methods differ in bits on some grids, the choice depends on the grid only, and one thread on a large plane uses the blocks too. Lines keep the plan for the whole grid: a single row cannot be cut into blocks. FFTW's threaded plans, which upstream used, give other bits on 16 threads than on one on some grids ([bug 21](upstream-bugs-and-questions.md#21-upstreams-results-depend-on-the-thread-count-on-small-grids)); the library no longer calls `fftw_init_threads`. Speed: [measurements](measurements.md#ffts).

## Thresholds

Every threshold changes only which thread computes a value or whether a phase uses threads, never a result.

| Constant | Value | Where | What it decides | Where the value comes from |
|---|---|---|---|---|
| `point_loop_min_points` | 4096 points | `point_threads.hh` | point loops of `SpectralModel` and `CohesiveLaw`, traction spectra, transforms side by side | whole steps of the 3D asperity case, four threads or more |
| `CohesiveLawViscoelastic::pointLoopThreshold` | 512 points | `cohesive_law_viscoelastic.cc` | the viscoelastic law | smallest interface measured; threads won on 2 to 16 threads |
| `element_loop_threshold` | 256 elements | `rate_and_state_law.cc` | the rate and state law | smallest interface measured; threads won at every size |
| `parallel_work_threshold` | 200 000 multiply-adds | `modal_convolution_engine.cc` | a phase of the engine, the mirror test | about 0.1 ms on one thread |
| always on threads | more than $2^{16}$ modes | `forEachMode` | skips adding up the work | always enough work |
| `min_evaluations_for_threads` | 2048 evaluations | `modal_convolution_engine.cc` | kernel table fill | none recorded |
| `min_points_for_rows_then_columns` | $2^{16}$ points | `crack_profile.cc` | blocked FFTs | below it the blocks lost on one thread and with sleeping threads; from 512x128 they won from 2 threads |
| `rowsPerBlock`, `columns_per_block` | 4 or 8 rows, 8 columns | `crack_profile.cc` | FFT blocks | the alignment conditions |
| `block_length` | 16 | `modal_convolution_engine.hh` | the block | 8, 16, 32 measured ([tried and rejected](#tried-and-rejected)) |
| `lag_tile` | 256 entries | `modal_convolution_engine.hh` | sweep tile | no other size measured |
| `G` | 8 lanes | `modalConvolutionSweep` | lane groups | eight 256-bit registers |

The point loops share one minimum so that a step runs all of them on threads or none: a serial loop after a threaded one reads every field from the caches of other cores. The two laws whose points cost many times more (Newton iterations) have smaller minimums and may run on threads between serial loops, where threads still won.

The values are those that were measured best on four threads or more. The code before this reduction had a second set for teams of two or three threads (8192 points for the point loops, 1024 elements for the rate and state law) and a minimum per thread when idle threads sleep; both were dropped ([dropped pieces](#dropped-in-the-reduction)). The measurements behind each value are in [measurements](measurements.md#thresholds).

## Idle threads that sleep

An idle OpenMP thread either spins, checking for the next region, or sleeps until the runtime wakes it. Waking sleeping threads costs microseconds per thread at every region, so small loops on large teams pay off only with spinning threads, the default of GCC's and LLVM's runtimes.

The library no longer reads how idle threads wait (`OMP_WAIT_POLICY`, `GOMP_SPINCOUNT`, `KMP_BLOCKTIME`): one minimum per loop serves both cases. Production grids are far above every minimum and do not notice. Small models on many threads with `OMP_WAIT_POLICY=passive` are slower than they were, the small 2D rate-and-state cases most ([dropped pieces](#dropped-in-the-reduction)). For such runs, leave the wait policy at its default.

## Full teams

Every parallel region of the library takes the whole team, also when only some threads have work, such as the two side-by-side transforms. No region has a `num_threads` clause: GCC's runtime ends the threads that a smaller team leaves out and starts new ones for the next full team, which made the convolution push after a two-thread region slower. A thread without work waits at the barrier, which costs less. New code should do the same.

## Retuning a threshold

1. Measure the whole time step, not the loop alone: whether one loop runs on threads changes the cost of the loops around it.
2. Measure on 2, 3, 4 and 16 threads, or the team sizes of the target machine, on both sides of the threshold, with `OMP_WAIT_POLICY` unset and `passive`. Repeat runs: a few percent is noise on a shared machine.
3. Check that results stay bitwise by running the tests at one and at several threads. The thread tests of the cohesive laws take their size from `point_loop_min_points`; the viscoelastic and rate and state tests use sizes well above their own thresholds, which are private to their `.cc` files: raise those sizes if a threshold goes above them.

A threshold changes only the speed, so a change needs measurements and no new reference files.

## Tried and rejected

These were measured or analysed and left out, listed so that nobody measures them again. Unless said otherwise, timings are from the project's 16-core AMD EPYC Milan cloud machine with GCC 13, on the code of the time.

| Idea | What happened |
|---|---|
| Scatter instead of gather in the block (add each new sample to lanes $h..B-1$) | The same sums. Gather was faster at one thread (5.3 against 6.9 ms per engine step), the same at 16, and makes the replay two existing calls. |
| Zero padding of the kernel rows | Every lane would run to the same length, but the replay would multiply overwritten entries by zero and could flip the sign of a zero. The tail it would save took 2.6% of a one-thread run. |
| Block length 8 or 32 | 16 was the fastest or close everywhere. On a 512x512 run 8 took 7% longer than 16 at 16 threads and 32 took 21% longer, and 76% longer on one thread, where a long block crowds registers and caches. |
| Storing the rotated components of the block samples | 5.7 against 5.35 ms per engine step: twice the buffer traffic, and lane completion is limited by memory. |
| A `float` history by default | Moves the difference from upstream from about 1e-12 to up to about 1e-6 of a field's largest value. Kept as an option, off by default. |
| Fitting the kernels (sums of exponentials, a Chebyshev table for the Bessel kernel $H_{33}$) | Not bitwise. Not implemented. |
| FFT-based convolution for the long tails of low modes | Modes with $N > 512$ carry about a quarter of the work in the production regime, so even free tails would gain at most about 25%. Not built. |
| One fixed split of each side's modes in every phase (for two sockets) | 3 to 7% slower on the 2D cases on one socket; the benefit on two sockets could not be measured. |
| Placing each history on the NUMA nodes of the threads that sweep it (one socket, four nodes) | 0 to 2.5% gained, and the pushes then cost 5 to 6%. Interleaving the memory gained more. |
| clang loop variants (one lane loop per family of sums, `simdlen`, `safelen`) | No change in what clang 18 emits. |
| An AVX-512 clone of the sweep | The same bits as the AVX2 clone, but 7 to 10% slower on a 4-core Intel Ice Lake machine at 1 to 8 threads, and as fast when limited to 256-bit vectors ([measurements](measurements.md#intel-ice-lake)). |
| Advising huge pages only after the first write | Gained nothing: the kernel merges pages in the background too slowly. |
| A test per term in lane completion, to skip zero inputs there too | Lane completion lost its vectorisation: small 2D cases 5 to 9% slower at 8 and 16 threads. |
| The plan for the whole grid on one thread, blocks on several | Results would depend on the thread count where the methods differ in bits. |
| `num_threads(2)` on the side-by-side transforms | The convolution push after it was slower on 16 threads ([full teams](#full-teams)). |
| Storing the $u_2$ history only for modes where it is not exactly zero | With rate and state and one engine, the 4096x4096 case would need about 115 GB instead of about 153 GB, at the edge of a 16-core request (117 GB). It costs slip weakening 3 to 4% at 1 to 4 threads, about 110 lines and one more concept, and its saving depends on huge pages. One engine already brings rate and state under the 32-core request, so it was not merged. The branch `memory-sparse-normal-history` keeps it. |

### Dropped in the reduction

To make the difference from upstream small enough to review, these pieces were removed; none cost more than about 2% on the production cases. The second column is what putting a piece back would gain, each piece timed alone on the same machine against the code before the reduction. Where the [sum measured as a whole](measurements.md#what-the-reduction-of-the-code-cost) differs, the row says so, and the sum holds.

| Dropped | What it would gain back |
|---|---|
| Thresholds tuned to how idle threads wait, and a second set for teams of two or three threads | Production nothing. With `OMP_WAIT_POLICY=passive` the small 2D rate-and-state cases were 1.4x to 1.9x faster at 8 to 16 threads; with the defaults `rate_state_2d` about 5% at 2 threads, and some small cases are faster without it |
| The fork's rewrite of the viscoelastic Newton solvers | `viscoelastic_2d` 4 to 5% at 1 to 4 threads; in the sum, with the ring path, 4%, 7% and 9% at 1, 4 and 16 threads |
| The state-log split of the rate and state formulations | Alone, up to 1.6% on `mode2_rate_state_3d` and 1.5% on 2D rate and state at 1 thread. In the sum, `rate_state_3d` 3%, 6% and 4% at 1, 4 and 16 threads, with 14% more instructions: the state term is computed again in every Newton iteration. Without it, formulations written to upstream's guide compile again |
| Hand-devirtualised cohesive formulations | Production within noise; `bimaterial_2d` 2% at 4 threads |
| A ring path for histories shorter than a block | `viscoelastic_2d` about 4% at 16 threads. Production was 1 to 4% faster at 1 thread without it |
| The work-balanced split of the modes between threads | Taken back on 9 December 2026. On the maintainers' two-socket node it was 1.08x (rate and state) and 1.11x (slip weakening) faster than the dynamic schedule at 64 threads and the same at 16 and 32 ([measurements](measurements.md#job-a-the-split-of-modes-between-threads)). On the 16-core machine it had been up to about 4% faster on 2D at 4 threads and 0 to 4% slower on production |
| One parallel region for the whole of `computeStress` on small planes | 1 to 2% on small 3D grids (`asperity_3d` 128x32) at 4 and 16 threads |
| The fork's restructuring of the points dumper | One kind of text dump about 4% per dump; a points dump is back to upstream's cost, microseconds |
| A second dispatch form for GCC 11 | GCC 11 builds would run the AVX2 sweep: 7 to 8% at 16 threads, 22% at 1. The maintainers' cluster uses GCC 13 |
| The options `CRACKLET_OPTIMIZE_FOR_HOST_CPU` and `CRACKLET_SWEEP_VERSIONS` | Nothing in speed. A ThreadSanitizer build is configured with `-DCRACKLET_HAVE_TARGET_CLONES=OFF` instead |
| Threads and a shared solver in `RateAndStateLaw::computeNextAverageVelocity` | Nothing measured: no case, example or benchmark calls it |
| A record of zeros of the other sign in the one-engine mode | No result; the bottom restart file can differ from a two-engine run's in the signs of a few exact zeros |
| A line on the standard error when the bottom side gets its engine late | No result; a job sized for one engine gets no warning before it runs out of memory |

## Known limits

- Results depend on the instruction set at roundoff level. One binary runs the baseline sweep on x86-64 machines without AVX2 and FMA and the AVX2 sweep, with multiply-add contraction, on newer ones, AVX-512 machines included; the two differ by about 1e-13 of a field's largest value after a few hundred steps. A run paused on one kind of machine and continued on the other is not bitwise the uninterrupted run. Upstream gave the same bits on every x86-64 machine ([question 7](upstream-bugs-and-questions.md#7-do-runs-continue-on-a-different-kind-of-node)). GCC 11 builds run the baseline everywhere. ARM results differ from x86 at roundoff level, as upstream's do.
- AVX-512 machines run the AVX2 version. The AVX-512 clone was slower on an Intel Ice Lake machine of the generation of the maintainers' nodes ([tried and rejected](#tried-and-rejected)). Not timed on two sockets or at 32 to 64 threads.
- Memory placement on two sockets. On the maintainers' node (two sockets, four NUMA domains) the fork got 1.5x faster from 16 to 32 threads and 1.2x from 32 to 64. Each engine zeroes its arrays in its constructor in ranges of equal history length per thread, and a block start gives each thread a range of equal work, so in a run with one engine a thread sweeps the memory it first wrote. With two engines the modes of both are split over the team together, so about half of each engine's memory is first touched by other threads than those that process it. The kernel table and the spatial fields have no placement. `numactl --interleave=all` made the code of the cluster run, with the dynamic schedule, 1.2x to 1.4x faster, even at 16 threads on one NUMA domain, where the pages it spreads reach the memory controllers of three more domains. That was one run per point, on a node the job had to itself, before the balanced split came back ([measurements](measurements.md#the-maintainers-cluster-node)). Start from `OMP_PROC_BIND=close OMP_PLACES=cores` and time a run with and without it.
- More than 16 threads. `tests/unit/test_large_teams.cc` checks the bits of the engine, the blocked FFT and the kernel table with teams of up to 100 threads; no split assumes a thread count. Speed beyond 16 threads was measured on one socket of a 96-core server before the reduction, and on the maintainers' two-socket node at 32 and 64 threads.
- clang 18 vectorises the sweep less well than GCC (it pairs the real and imaginary parts of a lane in one register): about 3% at one thread on the 256x64 asperity case, nothing at 16. Apple clang on arm64 vectorises across the lanes.
- One engine depends on FFTW giving the mirrored field the mirror image of the spectrum, bit for bit up to the signs of exact zeros. That holds with Ubuntu's FFTW 3.3.10 on x86-64, Homebrew's on ARM and the FFTW module of the maintainers' cluster; another build could lose the gain from the first step, with the same results ([question 57](upstream-bugs-and-questions.md#57-does-fftw-on-your-nodes-keep-the-mirror-image)). A model that leaves the mirror late gets the second engine's memory without a message: size a job for two engines unless the program is known to keep the mirror.
- Non-finite values reach more components. In 2D and on the $k = 0$ and $m = 0$ modes the rotated formula has terms $0 \cdot u$, so an infinite or NaN displacement reaches the other traction components.
- A 2D restart file loads into a 3D model only if the imported modes have the same history lengths in both models (same $\Delta x_\text{min}$, $\beta$, cut-off and number of steps), as with upstream. A different length shifts the data; it is detected only when the file size differs.
- With the viscoelastic law, two points that fail in the same step on two threads can interleave their diagnostic lines before the program stops.
- On one thread the blocked FFT costs a little more than the plan for the whole grid ([measurements](measurements.md#ffts)).
- ThreadSanitizer crashes at load in the instrumented ifunc resolver, so a TSan build is configured with `-DCRACKLET_HAVE_TARGET_CLONES=OFF`. With LLVM's libomp it also reports a race inside libomp's own set-up; `race:libomp.so.5` suppresses it.
- Huge pages. The hint is on by default because production runs are long: where huge pages are available it gains in every step; on a machine with fragmented memory it costs once, while the arrays are first written. `CRACKLET_HUGE_PAGES=0` is for short runs on machines that have been up a long time. To tell which case a machine is in: the benchmark cases print their set-up time (`setup_s`), which should be about a second; `/sys/kernel/mm/transparent_hugepage/enabled` and `defrag` say whether the hint is used and whether a fault compacts memory; `AnonHugePages` in `/proc/<pid>/smaps_rollup` shows how much memory got huge pages ([measurements](measurements.md#huge-pages)).
