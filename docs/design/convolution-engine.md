# The block convolution engine

This page is for readers who know the spectral boundary integral method and want to know what the fork changed in the history convolutions, why it is faster, what it costs and why the results are still upstream's. The code is in `src/modal_convolution_engine.{hh,cc}` (the engine), `src/preintegrated_kernels.{hh,cc}` (the kernel table) and `SpectralModel::assembleTractionSpectrum` in `src/spectral_model.cc` (the traction).

The page describes the engine as it is on `main`: the engine of [#16](https://github.com/thomas0903/cracklet-fast/pull/16) on the kernel table of [#4](https://github.com/thomas0903/cracklet-fast/pull/4), with the block buffer, partial sums by lane, three-pass sweep and huge pages of [#17](https://github.com/thomas0903/cracklet-fast/pull/17), the skipping of inputs that are exactly zero of [#24](https://github.com/thomas0903/cracklet-fast/pull/24), the removal of the AVX-512 clone in [#27](https://github.com/thomas0903/cracklet-fast/pull/27) and the huge-page switch and GCC 11 sweep of [#30](https://github.com/thomas0903/cracklet-fast/pull/30). The changes of December 3 ([#35](https://github.com/thomas0903/cracklet-fast/pull/35) names and comments, [#39](https://github.com/thomas0903/cracklet-fast/pull/39) the CMake module, [#43](https://github.com/thomas0903/cracklet-fast/pull/43) and [#44](https://github.com/thomas0903/cracklet-fast/pull/44) input checks, [#50](https://github.com/thomas0903/cracklet-fast/pull/50) the set-up in named steps) changed no result. The end-to-end results are in [../benchmarks.md](../benchmarks.md); [../architecture.md](../architecture.md) places the engine among the other objects.

## Contents

1. [What upstream computes in a time step](#what-upstream-computes-in-a-time-step)
2. [Idea 1: the rotated basis](#idea-1-the-rotated-basis)
3. [Idea 2: blocks in time](#idea-2-blocks-in-time)
4. [Idea 3: the shared kernel table](#idea-3-the-shared-kernel-table)
5. [Vectorisation without intrinsics](#vectorisation-without-intrinsics)
6. [Threads](#threads)
7. [Memory](#memory)
8. [Single-precision history](#single-precision-history)
9. [One engine for identical materials](#one-engine-for-identical-materials)
10. [How we know the results are right](#how-we-know-the-results-are-right)
11. [Tried and rejected](#tried-and-rejected)
12. [Known limits](#known-limits)
13. [Where things are in the code](#where-things-are-in-the-code)

## What upstream computes in a time step

### The convolution

For each side of the interface, each Fourier mode of the displacement and each kernel, upstream keeps a ring buffer of the last $N$ spectral displacement samples of the mode ($N$ is `mod_cut` in `SpectralConvolutionManager`) and one row of pre-integrated kernel values. After $p$ samples $U^1, \dots, U^p$ have been pushed, `ConvolutionManager::convolute` returns

$$
y_p = \sum_{i=0}^{\min(p,N)-1} K[i]\, U^{p-i}, \qquad y_0 = 0 .
$$

Lag 0 is included: the newest sample is weighted by $K[0]$ (the loop runs to `buffer.current()+1`). The first version of the engine design left this term out; both reviewers of the design caught it from the code and from the first nonzero line of `tests/cRacklet_engine/test_discrete_convolution.verified`. The sum runs oldest sample first.

The history length of a mode with modal number $\alpha$ (its wavenumber $q$ divided by the wave speed ratio of its side) is

$$
N = \min\Bigl(n_\text{steps},\ \Bigl\lfloor \frac{t_\text{cut}}{\Delta x\,\alpha} \Bigr\rfloor - 1\Bigr),
$$

with $\Delta x = \beta\,\Delta x_\text{min}$ and $n_\text{steps}$ the number of time steps if the user gave one (unbounded otherwise). The kernel entries are the trapezoidal integral of the kernel over one step,

$$
K[i] = \tfrac12 \bigl(k(i\,\Delta x\,\alpha) + k((i+1)\,\Delta x\,\alpha)\bigr)\,\Delta x\,\alpha ,
$$

filled one index per step, so a run evaluates every kernel sample of every mode twice (once as the end of entry $i$, once as the start of entry $i+1$).

### What a time step costs upstream

`SpectralModel::computeStress` calls `SpectralConvolutionManager::computeConvolution` eight times per side in 3D (five in 2D), once per (displacement component, kernel) pair:

| 3D convolutions upstream | 2D convolutions upstream |
|---|---|
| $H_{11} * u_1$, $H_{11} * u_3$, $H_{33} * u_1$, $H_{33} * u_3$, $H_{12} * u_1$, $H_{12} * u_3$, $H_{12} * u_2$, $H_{22} * u_2$ | $H_{11} * u_1$, $H_{12} * u_1$, $H_{12} * u_2$, $H_{22} * u_2$, $H_{33} * u_3$ |

Each call is its own OpenMP parallel region (dynamic schedule) and computes, for every mode, two scalar dot products (real and imaginary part) of length $N$. That is 16 dot products per mode and side in 3D, each reading $N$ history values and $N$ kernel values, at every step. A dot product is one chain of dependent additions, so it does not vectorise without reassociation, which `-ffast-math` would allow and the project rules out.

Memory layout upstream: the history is one array laid out `[component][mode][re|im][slot]`, so the six rings of one mode lie in three regions tens of MB apart, and each mode has its own kernel rows, `[kernel][mode][lag]`, with no sharing. Per mode and side that is $6N$ history values and $4N$ kernel values, $10N$ doubles. On the 3D asperity case at 256x64 (8255 modes per side, bimaterial) the mean history length is 141 on the top side and 312 on the bottom side, which gives about 180 MB of history and 120 MB of kernels.

The pushes (`storeFields`) write six values per mode into six rings and first pre-integrate the next kernel entry of every mode that is not full yet (four virtual functor call pairs per mode).

Profile of upstream on the benchmark machine (AMD EPYC Milan, GCC 13.3, `perf`, 3D asperity case at 256x64, 300 steps, one thread): 85.1% `SpectralConvolutionManager::computeConvolution`, 3.9% `gsl_sf_bessel_J1_e` (the $H_{33}$ kernel), 2.0% `storeFields`, 1.2% `sincos`, 1.0% the traction assembly, about 2% interface law and spatial-field temporaries, FFTW negligible. At 16 threads, 56% of the samples were OpenMP threads waiting (51.9% plus 4.3% in libgomp) while serial code ran, and 38.5% were the convolution.

## Idea 1: the rotated basis

All three ideation reports proposed this independently.

For a 3D mode with wavevector $(k, m)$, $q = \lvert (k,m) \rvert$, write $c = k/q$ and $s = m/q$, and split the in-plane displacement into its components along and across the wavevector:

$$
u_L = c\,u_1 + s\,u_3, \qquad u_T = -s\,u_1 + c\,u_3 .
$$

In that basis the 3D problem decouples into the 2D in-plane problem for $(u_L, u_2)$ and the antiplane problem for $u_T$. With $\sigma = +1$ on the top side and $-1$ on the bottom side, $D = 2 - \eta$ of the side, $C_{ab}(u)$ the convolution of the history of $u$ with $H_{ab}$, and $U$ the current displacement spectrum, the traction of a mode is

$$
\begin{aligned}
F_L &= \mu q \bigl( -\sigma\,C_{11}(u_L) + i\,( C_{12}(u_2) + D\,U_2 ) \bigr) \\
F_T &= \mu q \bigl( -\sigma\,C_{33}(u_T) \bigr) \\
F_2 &= \mu q \bigl( -\sigma\,C_{22}(u_2) - i\,( C_{12}(u_L) + D\,U_L ) \bigr)
\end{aligned}
$$

followed by the rotation back,

$$
F_1 = c\,F_L - s\,F_T, \qquad F_3 = s\,F_L + c\,F_T .
$$

Only five convolutions are left: $C_{11}(u_L)$, $C_{12}(u_L)$, $C_{12}(u_2)$, $C_{22}(u_2)$ and $C_{33}(u_T)$. Because $c$ and $s$ are constant for a mode, convolution commutes with the rotation, $C(c\,u_1 + s\,u_3) = c\,C(u_1) + s\,C(u_3)$, and expanding $F_1$ and $F_3$ gives back upstream's eight products term by term. For example, the history part of $F_1$ is

$$
-\sigma\mu q\,\bigl( c^2 C_{11}(u_1) + cs\,C_{11}(u_3) + s^2 C_{33}(u_1) - cs\,C_{33}(u_3) \bigr),
$$

which is line 270 onwards of upstream's `spectral_model_inline_impl.hh`. The two reviewers of the design and the two reviewers of #16 each re-derived this, including the modes with $m = 0$ (the rotation is the identity), $k = 0$ (signed $s$), the Nyquist row and column (upstream's stored wavevectors are kept) and the mean mode (still zeroed before the inverse transform). In 2D, $c = 1$ and $s = 0$: the five convolutions are upstream's five, and the gain in 2D comes from ideas 2 and 3 only.

![One mode in the rotated basis: the wavevector sets the along and across directions, and five convolutions replace eight](../diagrams/rotated-basis.svg)

[HTML version](../diagrams/rotated-basis.html)

### Why the history stays Cartesian

The engine stores $(u_1, u_2, u_3)$, as upstream does, and applies the rotation while it reads the history. The reasons:

- Restart files keep upstream's exact content and layout, with no conversion and no conversion error, in both directions between upstream and the fork.
- A 2D restart file still loads into a 3D model (the $m = 0$ modes, scaled by $n_z$), as upstream allows.
- No roundoff from the rotation accumulates in stored state.
- The rotation costs a few multiplications per history entry, against the 160 multiply-adds per entry of a block sweep (10 real sums times $B = 16$ lanes).

Storing the rotated components of the current block was tried in [#17] and measured slower (see [Tried and rejected](#tried-and-rejected)).

One side effect: in 2D and on the $k = 0$ and $m = 0$ modes the rotated formula contains terms $0 \cdot u$, so an infinite or NaN displacement component reaches the other traction components, where upstream kept it out. This only matters once a run has already gone non-finite; `docs/compatibility.md` lists it.

## Idea 2: blocks in time

This is where most of the speed comes from. Upstream evaluates $y_p$ from scratch at every step and reads the whole history 16 times per step. The engine cuts time into blocks of $B = 16$ pushes and reads the history once per block.

### Lanes and the split of the sum

A block starts after $p_0 = 0, B, 2B, \dots$ pushes and produces the outputs $y_{p_0+1}, \dots, y_{p_0+B}$. For each mode the engine keeps one partial sum per output of the block, the lane $r = 0, \dots, B-1$ holding $y_{p_0+1+r}$. The sum for output $p_0+1+r$ splits at the block start into the samples pushed before the block and those pushed inside it:

$$
y_{p_0+1+r} = \underbrace{\sum_{b \ge 0} K[r+1+b]\; U^{p_0-b}}_{\text{block sweep, at the block start}} \; + \; \underbrace{\sum_{h=0}^{r} K[r-h]\; U^{p_0+1+h}}_{\text{lane completion, at push } p_0+1+r} ,
$$

keeping only terms whose kernel index is at most $N-1$ and whose sample exists ($p_0 - b \ge 1$). Lag 0 is the term $h = r$ of the second sum.

- Block sweep. At the first push of a block, before the new sample is stored, one pass over the mode's history computes the first sum for all $B$ lanes at once. This is the expensive part: $10 B$ multiply-adds per history entry (five complex convolutions, $B$ lanes).
- Lane completion. At push $p_0+1+h$, after the sample is stored, lane $h$ receives the second sum: the samples $U^{p_0+1}$ (lag $h$) to $U^{p_0+1+h}$ (lag 0), oldest first. Lane $h$ is then complete and is the output of that push.

Reading the output (`ModalConvolutionEngine::convolution`) changes nothing, so `computeStress` can be called any number of times between pushes, and a push without a following `computeStress` is fine too.

The two ranges of kernel indices are disjoint and together cover $0, \dots, \min(p,N)-1$, so the engine sums exactly upstream's terms, with the same kernel values and the same truncation, in a different order: newest first within the pre-block part, oldest first within the block. Different orders round differently, which is why results differ from upstream at roundoff level (measured sizes below). The reviewers of #16 (council members GPT-6.2 Sol and Gemini 4 Neon) re-derived the partition independently; Sol also enumerated the ring and lane indices for 11 history lengths.

The history is read from memory once per $B$ steps instead of 16 times per step, and the inner loop of the sweep runs over the lanes: one history value times $B$ consecutive kernel entries added into $B$ independent sums, which vectorises without changing any rounding (next section).

### A worked example

$B = 4$ and $N = 6$ for legibility (the code uses $B = 16$ and $N$ from tens to tens of thousands). The block starts after $p_0 = 8$ pushes and produces $y_9$ to $y_{12}$.

Block sweep at push 9, before $U^9$ is stored. Lane $r$ gets $K[r+1+b]\,U^{8-b}$ while $r+1+b \le 5$:

```
lane 0 (y9):   K1 U8 + K2 U7 + K3 U6 + K4 U5 + K5 U4
lane 1 (y10):  K2 U8 + K3 U7 + K4 U6 + K5 U5
lane 2 (y11):  K3 U8 + K4 U7 + K5 U6
lane 3 (y12):  K4 U8 + K5 U7
               '--- b = 0, 1 ---'  '--- b = 2, 3, 4: some lanes only ---'
```

The first $N - B = 2$ samples ($b = 0, 1$) have a valid kernel index for every lane; they form the vectorised main loop. The remaining at most $B - 1$ samples are valid only for the lanes $r \le N - 2 - b$ and are summed lane by lane (the "tail").

Lane completion. At push 12 ($h = 3$) lane 3 receives $K_3 U^9 + K_2 U^{10} + K_1 U^{11} + K_0 U^{12}$, so

$$
y_{12} = K_0 U^{12} + K_1 U^{11} + K_2 U^{10} + K_3 U^9 + K_4 U^8 + K_5 U^7 ,
$$

the $N = 6$ newest samples, which is upstream's $y_{12}$ summed in another order.

![The block scheme for one mode: history ring, block buffer, B lanes of partial sums, the sweep at the block start and the completion of one lane per push](../diagrams/block-scheme.svg)

[HTML version](../diagrams/block-scheme.html)

### Ring overwrite

The ring of a mode holds $N$ entries, sample $j$ in entry $(j-1) \bmod N$, as upstream. Storing sample $p$ overwrites sample $p - N$. Its lag in every output from $p$ on is at least $N$, so no remaining output needs it, and its contributions to earlier outputs are already in their lanes. In the example, $U^{12}$ overwrites $U^6$, which $y_{11}$ needed; $y_{11}$ got it in the sweep at push 9.

### The block buffer

In #16 each push wrote its sample straight into the mode's ring and lane completion read the block's samples back from there. The rings of different modes are tens of KB apart and the written slot moves every step, so both cost one or two cache misses per mode and step at addresses the prefetcher cannot predict; in the 1-thread profile of #16, `pushMode` and `completeLane` together took 26% of the run. #17 keeps the samples of the current block in a separate buffer laid out mode after mode ($B$ entries per mode), which pushes and lane completion walk in memory order, and moves the block into the ring at the next block start, just before the sweep reads the ring anyway. Modes whose history is no longer than a block keep using their ring directly, and so does every mode of an engine with fewer than 4097 modes (`min_modes_for_block_buffer`): with few modes the steps between block starts run on one thread and the rings of the current block fit in the L2 cache, so the copy costs time and saves nothing. The harness measured the 2D cases (at most 1023 modes per side) about 3% slower with the buffer at 4 and 16 threads; every 3D case has more than 8000 modes per side and keeps it. The partial sums are laid out `[lane][mode][10]`, so a push reads and writes one contiguous lane of all modes (1.3 MB per step at 256x64 instead of striding through 21 MB). On the 256x64 asperity case at one thread this took `pushMode` plus `completeLane` from 1.13 s to 0.69 s. Results are bitwise those of #16. `writeRestart` overlays the samples still in the buffer on the rings it writes, so restart files are those of #16; `readRestart` copies the samples of the current block from the rings back into the buffer before it rebuilds the partial sums.

### Inputs that are exactly zero

In an in-plane 2D run the out-of-plane displacement $u_3$ is exactly zero for the whole run, and in an anti-plane run $u_2$ may be; one or two of the five convolutions then sum zero terms at full cost. Since #24 each engine keeps a flag per input of its convolutions ($u_L$, $u_2$, $u_T$) that stays true while every sample of every mode gave that input exactly zero. While any input is flagged, the threads of a push check the samples they store (an inline test of the flagged inputs only), and the flags are cleared after the modes of the push; only the sweep reads them, and it sums samples of earlier pushes. During pushes no pass over the modes runs on one thread, and once all three inputs have been nonzero the check is a single test per mode and push. After a restart the flags are recomputed from the samples in the rings, by a scan over the modes on the threads in which each mode stops scanning an input at its first nonzero sample (with the rate and state law $u_2$ is zero everywhere, so that scan reads the whole history, tens of GB per side on a production grid). An input whose nonzero samples have all left the rings is then flagged again, which is exact since the sweep reads only the rings. Pushes only clear flags. The sweep passes of a flagged input are skipped and its partial sums stay at $+0$. The tail of the sweep and the lane completion still add the zero terms, which leave the sums at $+0$: with a test per term the lane completion lost its vectorisation and `rate_state_2d` and `viscoelastic_2d` ran 5 to 9% slower at 8 and 16 threads, where the steps between block starts are short and that completion is on the critical path. The sweep is where nearly all the work is.

The results do not change, provided the kernel values are finite (an infinite kernel value times zero is a NaN that a skipped pass would hide; the kernel functors give finite values). Every partial sum starts at $+0$; adding a signed zero to $+0$ gives $+0$ in round-to-nearest, and so does an exact cancellation of nonzero terms, so a computed sum of zero terms is exactly $+0$, as is the skipped one. When an input becomes nonzero in the middle of a block, the skipped sweep of the block is exactly the $+0$ the computation would have given, and the in-block terms are computed in any case. A rotated term $w u$ counts as zero only when $u$ is zero, or when $w$ is zero and $u$ finite ($0$ times an infinity is a NaN); a cancellation $c u_1 = -s u_3$ is not counted, since with a multiply-add it need not cancel. In 2D ($c = 1$, $s = 0$) $u_T$ is zero when $u_3$ is, and $u_L$ when $u_1$ is; in 3D the rotated inputs need both $u_1$ and $u_3$ zero. The unit tests compare runs with and without skipping bitwise, with an input that becomes nonzero at every phase of a block, with restarts at every push count around that point, and at several thread counts.

Of the standard benchmark cases, `bimaterial_2d` has $u_3 = 0$ ($u_T$ skipped) and `rate_state_2d` has $u_2 = 0$ (both $u_2$ convolutions skipped); the $u_1$ of `rate_state_2d` is about $10^{-20}$, not zero (its loading angle has a cosine of $6 \cdot 10^{-17}$), so $u_L$ is computed. `viscoelastic_2d` loads all three components. In 3D, `rate_state_3d` has $u_2 = 0$ (both $u_2$ convolutions skipped); `asperity_3d` has $u_3 = 0$, which skips nothing in 3D since $u_L$ and $u_T$ both take $u_1$; `bimaterial_3d` and `rough_surface_3d` have no zero component.

Production runs (3D, homogeneous, rate and state or slip weakening): `RateAndStateLaw` sets only the two shear components of the velocities and leaves the normal ones at zero, so with that law $u_2$ stays exactly zero on both sides, whatever the loading direction, and the sweep skips the two $u_2$ convolutions, two of its five products. With the slip-weakening cohesive law ($u_2$ follows the normal traction) nothing is skipped: `rough_surface_3d`, homogeneous and loaded in shear, has $u_2$ about 1.5% of $u_1$. The flags then cost one test per pass and tile of the sweep and one per mode and push.

### Restart replay

Nothing about blocks is written to disk: restart files hold the history in upstream's layout, `[component][mode][re|im][slot]` followed by the push count, and upstream and the fork read each other's files. After reading a file at push count $p = p_0+1+h$, the engine rebuilds the lanes it still needs by running the same two routines the uninterrupted run executed for the current block: the block sweep at $p_0$, limited to the lanes $h, \dots, B-1$, then the completion of lane $h$.

Those lanes only use samples newer than $p - N$, which are all still in the ring:

- in the main loop of the sweep ($b < N - B$): $p_0 - b \ge p_0 + B - N + 1 \ge p - N + 1$, for every lane, so the main loop can sweep all lanes, the dead ones included, without reading an overwritten entry;
- in the tail, a live lane $l \ge h$ with $l \le N - 2 - b$ gives $p_0 - b \ge p - N + 1$ as well, and dead lanes are skipped;
- lane completion reads samples from $p - N + 1$ on by construction.

The live lanes receive the same terms in the same order as in the uninterrupted run, so continuing after a restart is bitwise identical to not stopping, as it is upstream. In the example, a restart at push 10 ($h = 1$) finds $U^5, \dots, U^{10}$ in the ring; lane 1 needs $U^5$ to $U^8$ from the sweep, and only the dead lane 0 would have needed $U^4$.

This is why the kernel rows are not padded with zeros past $N$: each lane sums only the indices within its history length. With padding, the replay would multiply overwritten (possibly non-finite) entries by zero, and a $0 \cdot U$ term can flip the sign of an exact zero. The unit test fills the never-written slots of a restart file with NaN and checks bitwise continuation after every push count up to past the longest ring, for rings of up to 549 entries (several sweep tiles) and every block phase.

The kernel entries a block needs are requested in 64-bit arithmetic and capped, so a push count near $2^{32}$ (possible after a restart file with such a count) cannot wrap the request to zero; a push past the count a restart file can store is an error. The council review of #16 found the wrap with a 52-byte reproducer; the regression test uses it.

After a restart the instantaneous spectral displacement arrays (`U_top`, `U_bot`) are not restored, exactly as upstream; a `computeStress` before the next `fftOnDisplacements` behaves as upstream's.

## Idea 3: the shared kernel table

`PreintegratedKernels` ([#4](https://github.com/thomas0903/cracklet-fast/pull/4)) stores one row per kernel and distinct (modal number, history length) pair instead of one per mode.

- Why rows can be shared. A kernel row depends only on $\alpha$, $\Delta x$, the kernel function and $N$. In 3D the modes $(k, m)$ and $(k, n_z - m)$ always have the same $q$, and modes such as $(3, 4)$ and $(5, 0)$ can coincide too. Modal numbers are compared bit for bit, with no tolerance, since merging nearly equal values would change results. At 256x64 (bimaterial asperity case) 2871 rows remain on the top side and 2836 on the bottom side, out of 8255 modes. A homogeneous model, as in the production runs, uses one table for both sides (`SpectralModel::initConvolutionEngines`, [#16]).
- Lazy filling. `extendTo(n)` makes entries $0, \dots, n-1$ of every row valid, continuing from where the previous call stopped, and the engine calls it once per block for the entries the block will read. The end point of entry $i$ is reused as the start point of entry $i+1$, so each kernel sample is evaluated once instead of twice. The expression is upstream's (`ConvolutionManager::preintegrateKernel`), so every entry is bit for bit upstream's; the unit test compares every entry with the legacy manager's `K` array, and a deliberate change of the expression makes it fail at the first entry. The fill runs in parallel over rows when every functor is a built-in type (`KernelFunctor` file interpolation or `H_33`), serially when a user functor subclass is installed, and serially below 2048 evaluations.
- Page commit. The table is one 64-byte aligned allocation. The constructor writes only the zero tail of each row, so a memory page is committed when `extendTo` first writes it, by the thread that fills it. The part of long rows a run never reaches costs no memory: an 8.0 GB table (1000 rows, 250000 entries, 4 kernels) took 0.024 s and 21 MB to construct instead of 4.19 s and 7.6 GB before the review of #4 asked for this.

Measured in #4 on the benchmark machine (256x64 bimaterial asperity distribution, 600 steps, both sides, standalone program): filling the table in blocks of 8 took 0.195 s at one thread and 0.037 s at 16, against 1.25 s for upstream's pre-integration inside `storeFields`; kernel memory for both sides went from 119.7 MB to 43.8 MB.

## Vectorisation without intrinsics

The sweep (`modalConvolutionSweep` in `modal_convolution_engine.cc`) is plain C++. Its inner loop has the form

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

Each lane is an independent sum, so vectorising across lanes changes no rounding: every lane receives the same additions in the same order as the scalar loop. No horizontal reduction is needed, which is what lets the compiler vectorise without `-ffast-math`.

- The history of a mode is swept in tiles of 256 entries (`lag_tile`), so a tile stays in L1/L2 across the passes that read it. A tile ends at the end of the sweep, at the ring wrap, or after 256 entries. The PRs record no measurement of other tile sizes.
- In #16 each tile is read by five passes, one per convolution. In #17 it is read by three passes, $u_L$ with $H_{11}$ and $H_{12}$, $u_2$ with $H_{12}$ and $H_{22}$, $u_T$ with $H_{33}$, over groups of $G = 8$ lanes, so that the sums of a pass (four families of eight values) fit in eight 256-bit registers. Since #24 the $u_T$ pass, which has a single kernel, runs over all $B$ lanes at once: a group of eight lanes kept only four vector sums in flight, too few to hide the latency of a multiply-add (about 5% of a one-thread `viscoelastic_2d` run). $u_T$ is written `(-s)*u1 + c*u3`, the form of #16: with multiply-add contraction, `c*u3 - s*u1` rounds differently, and an early version of #17 differed from #16 by up to 3.7e-14 of the field scale because of it.
- GCC 13 did not vectorise the lane loop on its own (scalar code with stack spills in the AVX2 clone); `#pragma omp simd` fixes that. `cmake/cRackletSweepVersions.cmake` compiles `modal_convolution_engine.cc` with `-fopenmp-simd` when the compiler accepts it, so builds without OpenMP vectorise too.
- `target_clones`. The sweep is compiled twice, for baseline x86-64 and `x86-64-v3` (AVX2 and FMA), and the dynamic loader picks one at start-up through an ifunc resolver. A CMake probe in `cmake/cRackletSweepVersions.cmake` (`CRACKLET_HAVE_TARGET_CLONES`, x86-64 ELF with GCC 12 or newer or clang) enables it. GCC 11 has no dispatcher for `arch=x86-64-v3` ("no dispatcher found"); since [#30](https://github.com/thomas0903/cracklet-fast/pull/30) a second probe (`CRACKLET_HAVE_SWEEP_AVX2_FMA`) then builds two versions of the function, `target("default")` and `target("avx2,fma")`, with the body inlined into each (inlining a baseline function into a `target` version is allowed, unlike into an `arch=` clone), and GCC's resolver picks the second when the CPU has both AVX2 and FMA. It gives the bits of GCC 13's `x86-64-v3` clone: the 256 test output files and the field dumps of `asperity_3d`, `rate_state_2d` and `rough_surface_3d` are byte-identical between a GCC 11 and a GCC 13 build on an AMD EPYC Milan, and so are the test programs and `asperity_3d` under Intel SDE as a Haswell and as an Ice Lake server, while the baseline sweep differs by 6.5e-14 of the field maximum. As a Sandy Bridge (AVX without AVX2 or FMA) the baseline version runs. Without either, the configure step prints a note: the sweep then runs the baseline code everywhere (7 to 8% slower in the time loop at 16 threads on an EPYC 9654, 22% slower at one thread in a review of #16), and `-DCRACKLET_OPTIMIZE_FOR_HOST_CPU=ON` gives the AVX2 code back for the build machine's CPU. Off x86-64 ELF the sweep is compiled once. With the spelling `"avx2,fma"` GCC makes two clones, `avx2` without FMA and `fma`, and picks the first on AVX2 machines, hence the `arch=` spelling. The sweep has internal linkage and calls no other function (compilers do not inline a baseline function into a clone). In the AVX2 clone GCC 13 emits `vbroadcastsd` and `vfmadd231pd` in the hot loop (perf annotate, #16), 20 packed 256-bit multiply-adds per entry after #17. The review of #16 measured the baseline clone 22% slower than the AVX2 clone. Until #27 there was a third clone, `x86-64-v4` (AVX-512); it gave the same bits as the AVX2 clone but was 7 to 10% slower on whole runs on an Intel Ice Lake server CPU at 1 to 8 threads, and tied it when limited to 256-bit vectors, so #27 removed it (details below).
- Only the sweep is cloned. The tail and lane completion are compiled for the baseline, which keeps an ifunc dispatch off the per-push path. One consequence is the instruction-set dependence described under [Known limits](#known-limits).

## Threads

Each mode is processed by exactly one thread, always in the same order, and no sum crosses modes, so the results do not depend on the number of threads. The tests check this bitwise at 1, 2, 3, 4 and 7 threads (engine) and 1, 2, 3, 4, 7, 8 and 16 threads (review of #16).

- One parallel region per push covers the modes of both sides (`ModalConvolutionEngine::push` with both engines).
- At a block start the work of a mode is about $\min(p_0, N-1) \cdot 10B$ multiply-adds, which varies by orders of magnitude between modes and, while histories fill, from block to block. `forEachMode` splits the modes into contiguous ranges of equal total work. The threads compute the split themselves: each adds up the work of an equal share of the modes, then finds the range boundaries that fall in its share (two barriers, no serial pass over all modes; the review of #16 measured 82 ms per push for a serial prefix array at 4096x4096 before this was changed).
- Between block starts every mode costs the same, and the modes are split into equal counts (`forEachModeEvenly`).
- Below about 0.1 ms of single-thread work (`parallel_work_threshold`, 200000 multiply-adds) a phase runs serially.
- History, partial sums and block buffer are first touched in the constructor by the thread that later processes the mode, with the same split.
- The traction assembly gives each thread an equal share of the modes of each side and writes the two sides into separate buffers, the inputs of each side's backward FFT ([#6](https://github.com/thomas0903/cracklet-fast/pull/6) made the assembly write there directly).
- The kernel table is filled in parallel over rows; each entry is computed by the same expression whatever the thread count.

Running on many cores and on several NUMA nodes, from measurements on a shared 96-core AMD EPYC 9654 with four NUMA nodes in one socket ([../../benchmarks/results/many-threads-epyc9654.md](../../benchmarks/results/many-threads-epyc9654.md)):

- Bind the threads, one per core: `OMP_PROC_BIND=close OMP_PLACES=cores`. Unbound threads were 10% slower on idle cores, and many times slower (a 12 s time loop took 137 to 234 s) when some cores were shared with other jobs, because every barrier waits for the slowest thread.
- Interleaving the memory over the NUMA nodes of the threads (`numactl --interleave=all`, or the list of those nodes) gained 12% at 32 threads and 14% at 64 threads over three nodes of the socket. Placing each engine's history on the nodes of the threads that sweep it, by a first touch with the sweep's split, gained 0 to 2.5%, and making the pushes between block starts use the same split cost 5 to 6%, so the placement code was left as it is. All memory on one node cost 37% at 32 threads and 78% at 64.
- Not measured: two-socket nodes, where the remote distance and the link between sockets are worse than between the nodes of one EPYC socket and interleaving sends half of all accesses over that link, so it may lose there. The cheap check on such a node: bound threads, one run with `numactl --interleave=all` and one without.
- Huge pages: on by default; `CRACKLET_HUGE_PAGES=0` turns them off, for short runs on machines whose memory is fragmented (see Known limits).

The rest of the time step (FFTs, interface laws, point loops) follows the same rule: each value is computed by one thread with the same operations, so results do not depend on the thread count anywhere in the fork. [threading.md](threading.md) explains which stages of the time step run on threads and the rule that decides it for the loops over the interface points. [../optimisations.md](../optimisations.md) describes those changes ([#12](https://github.com/thomas0903/cracklet-fast/pull/12), [#15](https://github.com/thomas0903/cracklet-fast/pull/15), [#18](https://github.com/thomas0903/cracklet-fast/pull/18), [#19](https://github.com/thomas0903/cracklet-fast/pull/19)). Upstream's own results do depend on the thread count on small grids and on grids whose sides are not powers of two, through FFTW's multi-threaded plans (bug 21 in [../upstream-bugs.md](../upstream-bugs.md#21-upstreams-results-depend-on-the-thread-count-on-small-grids)).

![One time step before and after: which stages exist, which run on threads, and where the time went](../diagrams/time-step.svg)

[HTML version](../diagrams/time-step.html). The threading shown for the fork is that of `main` at `23fa345`; the time shares are the 1-thread profiles of upstream and of #16; the fork's wall time per step is the 256x64 asperity run of the final benchmark run divided by its 600 steps, set-up included (3.01 s at 1 thread, 0.77 s at 16).

## Memory

Per mode and side, in doubles:

| | upstream | fork |
|---|---|---|
| history | $6N$ | $6N$ (same values, layout `[mode][slot][6]`) |
| kernels | $4N$, per mode | $4N$ rounded up to a multiple of 8, per distinct (modal number, $N$), shared by both sides of a homogeneous model |
| partial sums | none | $10B = 160$ |
| block buffer | none | $6B = 96$ when $N > B$ and the engine has at least 4097 modes |

The history dominates both. The fork saves most of the kernel memory and adds $16B$ doubles per mode, which is 4.7% of the engine's memory in the production regime (where every mode is longer than a block); a 2D model has no block buffer.

Totals for the production-like configuration (square grid, homogeneous material, $\beta = 0.2$, $t_\text{cut} = 100$, unbounded run length, so every mode keeps its full history), computed from the mode counts in #17; the #16 column matches the blank memory estimate of `initModel(beta, true)`:

| grid | upstream | fork, #16 | fork, with #17 |
|---|---|---|---|
| 256x256 | 1.48 GB | 1.04 GB | 1.09 GB |
| 512x512 | 5.89 GB | 4.11 GB | 4.32 GB |
| 1024x1024 | 23.5 GB | 16.4 GB | 17.2 GB |
| 4096x4096 | 375 GB | 260 GB | 273 GB |

Upstream's 4096x4096 figure is what the JOSS-paper run size would need; the README of the harness notes that the paper ran it on a 512 GiB node. These totals count the engine and the kernels only. Extrapolating the measured peak RSS of whole runs instead (#26: 22.1 KiB per grid point for upstream, 16.5 for the fork, at 1024x1024 with both production laws) gives 380 GB and 283 GB at 4096x4096, so on the maintainers' nodes, at 7 GB per core, both codes need the 64-core request ([../benchmarks.md](../benchmarks.md#memory-and-the-core-request-at-4096x4096)).

Where the memory goes at 4096x4096, exactly, for the production configuration of the table above (homogeneous, every mode with its full history, GB = 10^9 bytes), computed from the history lengths with the `memoryInBytes` functions of the engine and the table; the same accounting predicted a memory saving measured at 512x512 to 0.4%:

| | both sides |
|---|---|
| history rings | 225 GB, of which the normal displacement $u_2$ is 75 GB |
| partial sums | 21.5 GB |
| block buffer | 12.9 GB |
| per-mode data (lengths, angles, offsets, row pointers) | 1.1 GB |
| kernel table, shared by both sides | 13.4 GB after 20 000 steps |
| everything else (fields, FFT buffers, the law, libraries) | 8 to 9 GB |
| peak | about 283 GB |

A 32-core request on the maintainers' nodes gives 7000 MiB per core, 235 GB (219 GiB). The history rings of the slip-weakening case alone take about as much, and that case stores every ring in full. The rate-and-state case gets well under it, at about 152 GB, because since [#67](https://github.com/thomas0903/cracklet-fast/pull/67) its bottom side needs no engine of its own ([next section](#one-engine-for-identical-materials)).

Measured peak RSS of whole runs (benchmark machine):

| case | upstream | fork, #16 | fork, with #17 | source |
|---|---|---|---|---|
| asperity 256x64, 600 steps | 316 MB | 255 MB | 268 MB | `time_asperity.sh`, #16 and #17 |
| harness `asperity_3d` 256x64 | 308 MiB | 249 MiB | 262 MiB | harness, standard tier |
| harness `rough_surface_3d` 256x256 | 1458 MiB | 1027 MiB | 1077 MiB | harness, standard tier |
| `onset_of_sliding` 512x512 | 5.80 GB | 4.14 GB | 4.34 GB | #16, #17 |
| harness `bimaterial_2d` 2048 | 98 MiB | 101 MiB | 102 MiB | harness, standard tier |

The 2D bimaterial case is the one case where the fork uses more memory than upstream (3 to 4%); the cause was not investigated.

The blank estimate printed by `initModel(beta, true)` keeps upstream's line of text and counts the engine and table: 220.7 MB instead of 298.2 MB at 256x64 with 600 steps (#16; the #17 buffer adds to it for models with at least 4097 modes per side).

## Single-precision history

The CMake option `CRACKLET_SINGLE_PRECISION_HISTORY` (default `OFF`) stores the history rings and the block buffer as `float`. The history is about 80% of the memory of a production run, so a 3D run needs about 0.58 of the memory of the default build. Each stored sample keeps about seven significant digits, and results differ from the default build by up to about 1e-6 of the field scale, where the default build agrees with upstream to about 1e-12. Whether that is enough is the maintainers' decision ([question 54](../questions-for-maintainers.md#54-is-a-single-precision-history-acceptable-for-your-science)), so the option is off by default.

The option is not for homogeneous slip-weakening runs that use the crack state or the crack tip, unless their normal load is exactly zero: with identical materials and a slip-weakening (cohesive) law, broken points can be flagged in contact (crack state 3) instead of open (state 2), which changes `getCrackTipPosition`, `getNbBrokenNodes`, the tip window of the energy integrator and `SimulationDriver::launchCrack`, so that upstream's 2D example `mode_II_slip_weakening.cc` arrests (details [below](#what-changes-beyond-the-fields-crack-state-3-in-homogeneous-slip-weakening)). Rate-and-state runs are not affected. With it off the engine compiles to the same machine code as before (GCC 13 on x86-64: every function of `modal_convolution_engine.cc`; Apple clang on ARM: every function but `memoryInBytes`, which is set-up code), and the test outputs and benchmark fields are byte for byte those of `main`.

```sh
cmake -S . -B build-sp -DCRACKLET_MULTI_THREADED=ON -DCRACKLET_SINGLE_PRECISION_HISTORY=ON
```

### What is stored in single precision

- The rings, $6N$ values per mode: the samples the sweep reads.
- The block buffer, $6B$ values per mode. A sample must have one value wherever it is read, in the block buffer, in the ring, in a restart file and in the replay after a restart, or a paused run would no longer continue with the bits of an uninterrupted one: lane completion reads the block buffer, the sweep of the next block reads the ring, and the replay refills the buffer from the ring. With both in `float`, `pushMode` rounds each sample once, as it stores it, and every copy after that is exact. The buffer also halves.
- Everything else stays double. The partial sums add up to tens of thousands of terms, and in `float` every addition would round. The kernel table is shared between modes, is about 5% of the memory, and keeps upstream's values bit for bit. The spectrum of the current displacement (the instantaneous term of the traction), the outputs and all arithmetic stay double: a `float` converts to a `double` exactly, so the multiply-adds are those of the default build, applied to rounded samples.

The type is `ModalConvolutionEngine::HistoryValue`. The pointers to the rings and the block buffer, `memoryInBytes`, the rounding in `pushMode` and `readRestart` and the conversions where the history is read are the whole change; nothing else in the library knows the type.

### At compile time

A switch at run time would need the engine as a template on the storage type, compiled twice, an interface in `SpectralModel` that hides which one it holds (it calls the inline `convolution` five times per mode and step), and a public way to choose: a new method on `SpectralModel` and in the Python module, which this fork keeps as upstream's. That is a few hundred lines against about forty, and a hot call behind an indirection in the default build. With a CMake option the default build cannot be affected, and a user who wants both configures two build directories. The option is a compile definition of the library target, public so that the unit tests, which include the engine's private header, see the same type.

### Restart files

Restart files keep upstream's format and layout, doubles. A `float` converts to a `double` exactly, so the file holds the stored values. `readRestart` rounds each value to `float`, which is exact for a file of a single-precision build and a rounding for a file of the default build or of upstream. `tools/compat/cross_restart.py` loads and continues every case in all directions between a single-precision build, the default build and upstream; every field, file and history value agrees within 2.3e-7 of its scale. Between two single-precision builds every comparison is bitwise, and a paused single-precision run continues with the bits of the uninterrupted run (`SpectralModelConvolutions.PauseRestartContinuesBitwise` and the engine's restart tests, which run in both builds).

### Vectorisation

The sweep reads one history value per entry and multiplies it with $B$ consecutive kernel entries. The value is converted once and broadcast, and the loop over the lanes is unchanged: in the AVX2 version GCC 13 emits the same 24 packed multiply-adds as in the default build, and one `vcvtss2sd` per history value read; the baseline version converts with `cvtss2sd` in the same way. Apple clang on ARM vectorises across the lanes as in the default build. No intrinsics.

### Measured differences

The default and the single-precision build of the same commit, on the 16-core AMD EPYC Milan machine with GCC 13.3, with the measure of `benchmarks/compare.py`: for each field, the largest difference divided by the field's largest value. Every case of the standard tier at 1 and at 16 threads (the same numbers at both), and the production cases of the large tier at 4 threads:

| case | grid, steps | single against default | default against upstream |
|---|---|---:|---:|
| `mode2_slip_weakening_3d` | 256x256, 1000 | 1.9e-7 (crack state: see below) | 2.3e-14 |
| | 512x512, 500 | 2.6e-8 (crack state: see below) | 1.1e-14 |
| `mode2_rate_state_3d` | 256x256, 1000 | 4.2e-9 | 4.8e-13 |
| | 512x512, 500 | 7.1e-10 | 1.0e-13 |
| `rough_surface_3d` | 256x256, 2000 | 1.8e-8 (output files 1.2e-7) | 2.6e-13 |
| | 512x512, 2000 | 1.3e-8 | 1.6e-13 |
| `mode2_slip_weakening_2d` | 1024, 5000 | 1 (a different run, see below) | 4.1e-14 |
| `mode2_rate_state_2d` | 512, 20 000 | 6.0e-11 | 4.2e-12 |
| `asperity_3d` | 256x64, 600 | 1.2e-7 | 8.1e-14 |
| `asperity_restart_3d` | 256x64, 400 | 1.6e-7 | 4.8e-14 |
| `asperity_restart_3d_output` | 256x64, 400 | 1.6e-7 (output files 2.3e-7) | 5.7e-14 |
| `bimaterial_3d` | 128x128, 400 | 1.5e-8 | 1.1e-13 |
| `rate_state_3d` | 128x128, 400 | 1.5e-9 | 6.0e-14 |
| `bimaterial_2d` | 2048, 3500 | 1.4e-8 | 4.6e-13 |
| `rate_state_2d` | 256, 20 001 | 3.0e-11 | 1.3e-12 |
| `viscoelastic_2d` | 512, 5000 | 9.8e-7 | 5.3e-13 |

The last column is the default build against upstream from [../benchmark-tables.md](../benchmark-tables.md#measured-differences-against-upstream); the two versions of the sweep differ from each other by about 1e-13.

Value by value, over values above a thousandth of their field's maximum, the relative difference is up to 1e-4 in these runs (in `viscoelastic_2d`, near zero crossings of the velocities), 1e-6 to 7e-5 in the other cohesive cases and below 1e-7 with rate and state; the longer slip-weakening run below reaches 6e-4. The observables written with `--dump` (energies, mean slip, slip rates) deviate by at most 1.6e-7 of their largest value over the run, apart from the crack-tip and broken-area observables of `mode2_slip_weakening_3d`, explained below. The results are identical at 1, 2, 4 and 16 threads.

Against run length, the difference falls in the rate-and-state and rough-surface runs, stays level on a propagating slip-weakening crack, and grows in `viscoelastic_2d`. Fields compared at several steps of one run of each case:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../figures/single-precision-history-dark.svg">
  <img alt="Largest difference between the single-precision and the default build against the number of steps: viscoelastic_2d grows from 1e-7 to 1e-6 over 5000 steps, mode2_slip_weakening_3d at 512x512 rises with the crack to about 1.5e-7 and levels off, rough_surface_3d falls from 7e-7 to 3e-8 over 8000 steps, the rate-and-state cases stay between 3e-11 and 3e-9, all above the default build's 4e-12 against upstream" src="../figures/single-precision-history-light.svg">
</picture>

The rate-and-state runs peak while the instability grows and fall to about 1e-10 once the interface slides; the rough surface peaks in the first thousand steps and falls as the interface breaks. On `mode2_slip_weakening_3d` the difference rises while the crack grows and levels off: at 512x512 about 1.4e-7 from step 1250 to 2000, while the broken area goes from 27% to 99%; at 256x256, where the interface is broken everywhere after about 1500 steps, 1.9e-7 at step 1000 and 5e-8 to 6e-8 from step 1500 to 4000 (fields other than the tractions, which are zero there, see below). `viscoelastic_2d`, whose crack does not move while its load is raised every step, grows about linearly to 1e-6 after 5000 steps. The measure is relative to the field's largest value, so it grows where that value shrinks: on a crack that arrests (`mode2_slip_weakening_3d` at 128x128, where the broken set stays the seed patch and the largest velocity decays from 0.38 to 0.007 m/s) it reaches 1.3e-6 after 4000 steps, and the review of [#66](https://github.com/thomas0903/cracklet-fast/pull/66) measured 4.5e-6 after 8000 and 2.7e-5 after 20 000 steps, with values differing by up to 1% of the velocities.

### What changes beyond the fields: crack state 3 in homogeneous slip weakening

In a homogeneous model loaded in shear, the normal opening is zero in exact arithmetic. In the default build it comes out as roundoff of 1e-25 to 3e-19 m at broken points; with single-precision storage it is about 1e-13 m. The cohesive law calls a point closed, computes contact velocities and sets its crack state to 3, when its predicted opening is below $-\varepsilon$ with $\varepsilon = 2.2 \cdot 10^{-16}$, the machine epsilon of `double` read as metres (`cRacklet::is_negative`, [upstream bug 55](../upstream-bugs.md#55-the-contact-test-compares-an-opening-in-metres-with-machine-epsilon)). The single-precision roundoff crosses it, so in `mode2_slip_weakening_3d` some broken points read state 3 instead of 2: 1484 of 36296 at 256x256 after 1000 steps, 715 of 16976 at 512x512 after 500 steps. The rupture step of every point (state 2 or 3) is the same in both builds, and the fields agree within 2e-7; at points in contact the interface tractions are tiny (up to 0.09 Pa, against a strength of 5 MPa) instead of exactly zero. What changes is everything that looks for state 2:

- `getCrackTipPosition` returns the first point of a row that is not in state 2, so a point in state 3 behind the front looks like the tip. The case's crack-tip observable reads 130 instead of 256 elements, half the row.
- `getNbBrokenNodes` and the broken fraction count state 2 only (4% fewer points), and the tip window of the energy `Integrator` follows the tip search.
- `SimulationDriver::launchCrack` stops when the tip it finds jumps by more than two elements between checks. In `mode2_slip_weakening_2d` it stopped after 11 checks with a crack of 0.09 m instead of 35 checks and 0.31 m, below the critical length, and the crack arrested: a different run (the difference of 1 in the table). Upstream's 2D example `examples/005_friction/mode_II_slip_weakening.cc` uses `launchCrack` the same way.

The bimaterial and rough-surface cases, where the normal opening is not zero, and the rate-and-state law, which has no contact test, are not affected. The viscoelastic law has the same test.

Why the default build is not affected, and how to keep the single-precision build out of it: the opening is not exactly zero in the default build only because the load is set through `cos(M_PI/2)`, which puts 6e-17 of the load on the normal axis ([question 8](../questions-for-maintainers.md#8-the-small-load-component-from-cosm_pi2)). With a normal load of exactly zero the two sides of a homogeneous model stay exact mirror images, bit for bit, and since rounding to `float` commutes with a change of sign, so do they in single precision: the opening stays exactly zero and no flag can flip. Measured with a scratch copy of the slip-weakening case whose normal load was set to zero after `initConstantLoading` (`getUniformLoading()[1] = 0`, then `updateLoads` and `initInterfaceFields`):

| case | crack states, single against default | `launchCrack` | largest field difference |
|---|---|---|---:|
| `mode2_slip_weakening_2d`, 1024, 5000 steps | identical (983 broken) | completes, 35 checks, 0.31 m, in both | 1.9e-7 |
| `mode2_slip_weakening_3d`, 256x256, 1000 steps | identical (36296 broken) | | 3.4e-7 |
| `mode2_slip_weakening_3d`, 512x512, 500 steps | identical (16976 broken) | | 2.8e-8 |

In both builds the normal opening is then exactly zero at every point, and the zero load itself changes the default build by at most 4.5e-14 with the same crack states. So the single-precision build is safe for homogeneous slip weakening when the load is set with an exactly zero normal component, for example by setting `getUniformLoading()[1]` to zero after `setLoadingCase`; an exact angle in `setLoadingCase` (question 8) would make that the default. Changing the contact test to a tolerance in metres would also remove the effect, but changes the results of the bimaterial cases, where the opening is not zero (question 55).

### Memory and speed

Peak resident memory of the production cases (default / single precision, MiB), and the 4096x4096 projection with the method of [../benchmarks.md](../benchmarks.md#memory-and-the-core-request-at-4096x4096) (linear in the grid points from 1024x1024):

| grid | `mode2_slip_weakening_3d` | `mode2_rate_state_3d` | `rough_surface_3d` | single / default |
|---|---:|---:|---:|---:|
| 256x256 | 1077 / 630 | 1078 / 631 | 1079 / 632 | 0.585 |
| 512x512 | 4247 / 2467 | 4253 / 2473 | 4252 / 2472 | 0.581 |
| 1024x1024 (40 steps) | 16835 / 9732 | 16863 / 9759 | 16836 / 9732 | 0.578 |
| 4096x4096, projected | 283 / 164 GB | 283 / 164 GB | 283 / 164 GB | |

At 4096x4096 the default build needs the 64-core request on the maintainers' nodes, and the single-precision build fits the 32-core request (235 GB at 7000 MiB per core) with both production laws. The design accounting of [Memory](#memory) gives the same: the rings go from 225 to 112 GB and the block buffer from 12.9 to 6.5 GB, which takes the peak from about 283 to about 164 GB.

Speed, the two builds interleaved (default, single, single, default, twice) with the machine to themselves, median of four runs of the whole process in seconds (default / single precision):

| case | grid, steps | 1 thread | 4 threads | 16 threads |
|---|---|---:|---:|---:|
| `mode2_slip_weakening_3d` | 256x256, 1000 | 25.35 / 25.01 | 7.46 / 7.57 | 3.08 / 2.72 |
| | 512x512, 500 | | | 7.42 / 6.17 |
| `mode2_rate_state_3d` | 256x256, 1000 | 29.08 / 29.00 | 8.65 / 8.73 | 3.64 / 3.29 |
| | 512x512, 500 | | | 9.09 / 8.24 |
| `rough_surface_3d` | 256x256, 2000 | 56.02 / 56.45 | 16.21 / 16.41 | 6.49 / 5.92 |
| | 512x512, 2000 | | | 31.81 / 27.08 |
| `mode2_rate_state_2d` | 512, 20 000 | 4.64 / 4.64 | 3.39 / 3.14 | 2.51 / 2.28 |
| `viscoelastic_2d` | 512, 5000 | 2.54 / 2.46 | 1.21 / 1.20 | 0.73 / 0.71 |

At 1 and 4 threads the two builds are within 1% of each other on the 3D cases, which is the noise of this machine. At 16 threads, where the sweep is limited by memory traffic, the single-precision build is 10 to 13% faster at 256x256 and 10 to 20% faster at 512x512. The single-precision build executes 10 to 13% more instructions in the second half of each run (user-space instructions of the full run minus a run of half the steps, one thread: 102.7 against 114.9 billion for `mode2_slip_weakening_3d`, 217.7 against 243.2 billion for `rough_surface_3d`), one conversion for each history value read where the default build folds the load into the multiply-add. On this machine that costs no time at one thread, where the step waits on memory as well; on a machine where the sweep is limited by arithmetic instead, the low thread counts could be slower. Not measured on the maintainers' Ice Lake nodes.

The upstream test programs that print values with six significant digits see the difference in their last digit: `test_bima_fract`, `test_bima_fract_restart`, `test_rate_and_state_PMMA`, `test_convergence_high_vlim` and `test_cohesive_viscoelastic` differ from their `.verified` files on ARM and with the AVX2 sweep on x86-64, and `test_asperity` and `test_asperity_restart` as well with the baseline sweep. The other upstream tests print values that do not change in six digits, or nothing that depends on the history. The `.verified` files stay as they are, so `ctest` in a build with the option reports these five (or seven) as failed; CONTRIBUTING says so. CI builds the option and runs its unit tests and a smoke comparison with upstream with a tolerance of 1e-5 on every pull request (the largest smoke difference is 9.7e-7). The step takes 41 to 43 s in the one-thread GCC job, which then ends within seconds of the slowest job.

### Where it would meet other work

Draft pull request [#62](https://github.com/thomas0903/cracklet-fast/pull/62) stores the $u_2$ history only for modes where it is not zero, in a second ring per mode. Its rings would take `HistoryValue` as well, and its test for an exact zero must read the stored (rounded) value, as `noteNonzeroInputs` does here: a sample below the smallest `float` rounds to zero. A shared engine for identical materials changes who owns the rings, not their type. Both meet this change in the declarations of the arrays and in `memoryInBytes`.

## One engine for identical materials

When the two half-spaces are the same material, the bottom side often moves as the mirror image of the top side: its displacements along the interface ($u_1$, $u_3$) have the opposite sign and its normal displacement $u_2$ is the same. The rate and state law always moves them so: it writes the bottom velocities as minus the top ones (`RateAndStateLaw::updateElement`), never writes $u_2$, and never reads the bottom stress. Since [#67](https://github.com/thomas0903/cracklet-fast/pull/67) a model whose two sides share the kernel table keeps one engine while that lasts.

### Why the mirror image is exact

An engine fed the mirror image of every sample of another engine with the same kernel rows computes the mirror image of every convolution the other computes, bit for bit: the convolutions of $u_L$ and $u_T$ with the opposite sign, those of $u_2$ the same. Every value is a sum of products of a kernel entry (or of $c$ and $s$ in the rotation) and a sample, and round-to-nearest gives $-x$ for the negated operands of $x$, with or without a fused multiply-add. Exact zeros need care:

- A sum that cancels exactly is +0 on both sides. Every partial sum starts at +0, and adding +0 or −0 to it changes nothing, so no sum depends on the signs of the zeros it adds. A sample may therefore be +0 on one side and −0 on the other without changing anything the engine computes, and the test for an input that is exactly zero (the skipped passes of the sweep) does not see the sign either. The FFT does give a few such zeros: values that are exactly zero by symmetry and come out with the other sign for the mirrored field. A standalone program reproduces it with FFTW 3.3.10 (`FFTW_ESTIMATE`, real-to-complex): a field symmetric about the centre of a 256x256 or 512x512 plane and its negation give four such zeros, a 64x64, 128x128 or 256x128 plane and a random field none. The affected values are imaginary parts in bins such as $k_x = n_x/4$, whose twiddle factor is exactly $-i$; a zero made by multiplying a value with an exactly zero factor takes the sign of that value, which would explain it, but this was not traced in FFTW's code.
- A product or sum whose exact value is not zero but rounds to zero would give +0 on one side and −0 on the other, and a partial sum left at −0 would break the rule above; a product that overflows gives infinities and NaNs whose signs need not mirror. Both are excluded while every nonzero sample lies between $2^{-500}$ and $2^{500}$ in magnitude and every nonzero kernel entry between $2^{-300}$ and $2^{300}$: $u_L = c u_1 + s u_3$ is then 0 or at least $2^{-635}$ even where it cancels ($c$ and $s$ are 0 or at least $2^{-30}$ on any grid of up to $2^{20}$ points along a side), every product is 0 or between $2^{-935}$ and $2^{801}$, and every sum is exactly 0 or between the smallest subnormal number and the largest double. A sample outside these bounds, or a NaN, counts as a break of the mirror. The kernel bound is checked by a unit test for the shipped kernel files (`ShippedKernelEntriesAreFarAboveTheMirrorBound`: entries between 3e-11 and 0.9); kernel files of a user's own are not checked.
- With the [single-precision history](#single-precision-history) the comparison looks at the samples as the engine stores them, rounded to `float`; rounding commutes with negation, and a sample too small for `float` becomes a zero, whose sign does not matter.

So the history of the mirror image can differ from that of a bottom engine of its own only in the signs of some exact zeros, and nothing the engine computes depends on them.

### What the model does

- Set-up (`SpectralModel::initConvolutionEngines`): the bottom side gets no engine when it would share the top kernel table, which needs the same Poisson ratio and shear modulus, the same wave speed (so the same modal numbers) and the same history lengths. Nothing else enters an engine, and nothing else decides it: no option, method or environment variable.
- Every push (`fftOnDisplacements`): both forward FFTs run as before. `ModalConvolutionEngine::isMirrorImage` then checks, in one pass on the threads (from 33 000 modes on, as a reduction whose result does not depend on the threads), that the bottom spectrum is the mirror image of the top one value by value, with +0 and −0 counted equal and every nonzero sample within the bounds above. If it is, only the top engine receives the push. If not, the bottom side gets its engine. The engines see nothing but these spectra and the restart files, so a setter called on one side, a load written into the bottom field from Python, or a law that treats the sides differently, before or during a run, is seen at the next push if it changes what the bottom engine would have received, and is harmless otherwise.
- Traction (`assembleTractionSpectrum`): the bottom side without an engine takes the top convolutions, those of $u_L$ and $u_T$ mirrored, through the unchanged formula. A template parameter selects this, so a model with two engines runs the code it ran before (same machine code for that path).
- The switch: `createBottomEngine` builds the engine as at set-up, and `ModalConvolutionEngine::setToMirrorImageOf` fills it with the mirror image of the top history, block buffer, partial sums of every lane, zero-input flags and push count. The run then continues with two engines, as a model with two materials does. The copy runs on the threads with the split the constructor used for its first touch, so the pages land where they would have at set-up. Before the first push nothing is copied: the cohesive laws leave the mirror at the first push, and their bottom engine is built then instead of at set-up, the same work at another time. A later switch adds the bottom engine's memory at that step, about half of the run's memory in a production run. A switch after the first 16 steps prints one line on the standard error with the step and the bytes added; an earlier one (the viscoelastic law leaves at the third push) prints nothing, so that the test outputs stay those of upstream. Memory never exceeds that of a model with two engines from the start, but a job sized for one engine ends at that step: size a job for two engines unless the program is known to keep the mirror for the whole run.
- Restart: `pauseModel` writes the bottom file from the top history as its mirror image (`writeRestart(file, true)`). `restartModel` reads the top file, then compares the bottom file with the mirror image of what it read, as the push does (`restartFileIsMirrorImage`): if it is one, the model keeps one engine; otherwise it creates the bottom engine and reads the file as before. Files of upstream, of the fork before this change and of a 2D model read into a 3D one go through the same test.
- What differs from `main`: in the bottom history file written by a model with one engine, and in the bottom history after a switch, the exact zeros that the FFT gave the other sign on the bottom side carry the top side's sign instead. Measured with FFTW 3.3.10 on x86-64: with the centred patch of `mode2_rate_state_3d` on a 256x256 or a 512x512 plane, 4 of the 55 or 221 million values of `restart_U_1.cra` have the other sign, the imaginary parts of $u_1$ in the modes $k_x \in \{11n/64, n/4\}$, $k_z \in \{0, -3n/8\}$, all in the sample of the eighth step; with a patch that is not centred, in the test programs and in the restart checks of `tools/compat/cross_restart.py`, none. Every result, every other file and every value of that file are those of `main`, and either build continues from the other's files with the same results.

### Which runs keep one engine

- Rate and state, homogeneous: every formulation and evolution law, 2D and 3D, mode II and III, with the perturbations of the law's API, in the default and the single-precision build. One engine for the whole run, unless the program treats the two sides differently.
- Cohesive laws (slip weakening, coupled, viscoelastic): the bottom side gets its engine at the first push or soon after. At a point that opens (`CohesiveLaw::computeIndepNormalVelocities`, a broken point with a normal load) the two sides move apart, which is a mode I component and no mirror image. `setLoadingCase` at `psi = 90` degrees gives a normal load of `load*cos(M_PI/2)`, 6.1e-17 times the load, not 0, and that is enough. With a load given as a vector whose normal component is exactly zero (`setLoadingFromVector`), slip-weakening runs keep one engine: tested in 2D with `launchCrack` and in 3D (question 8 of [../questions-for-maintainers.md](../questions-for-maintainers.md#8-the-small-load-component-from-cosm_pi2)).
- Two materials, and a model whose kernels differ for any reason: two engines from the start, as before.

### What it gives

Measured against `main` on the benchmark machine ([#67](https://github.com/thomas0903/cracklet-fast/pull/67) has the tables): the rate-and-state cases use about 0.54 of the memory, and the same saving per grid point at 256x256, 512x512 and 1024x1024, which projects the 4096x4096 production case from about 283 GB to about 152 GB (142 GiB), inside a 32-core request (219 GiB). A step of the 3D rate-and-state cases takes 0.72 to 0.89 of the time of `main` at 1 to 16 threads (0.73 to 0.75 for `mode2_rate_state_3d` at 512x512 at every thread count; the least gain, 0.87 to 0.89, for `rate_state_3d` at 16 threads, whose histories are capped at 400 steps), and a 2D step 0.67 to 0.79. The cases that switch or never qualify run the same instructions to 0.01% and the same wall time within the machine's noise.

Results, test outputs and field dumps are those of `main` byte for byte, and so are the restart files apart from the zero signs above. The unit tests `SpectralModelMirror.*` (`tests/unit/test_spectral_model_mirror.cc`) compare every registered field after every step with the same model given a bottom engine from the start: every rate-and-state formulation and evolution law, the switch at every phase of a block with and without block buffer and on threads, setters of one side before and during a run, restart files and continuation in every direction, a pause right after a perturbation that makes the FFT give zeros of the other sign, a 2D file read into a 3D model, the steps called inside a caller's parallel region, and slip weakening with and without a zero normal load. The engine tests (`ModalConvolutionEngine.MirrorImage*`) cover the comparison on 1 to 7 threads with one difference planted anywhere, including infinite and overflowing samples, the copy after every push count and the restart files with zeros of the other sign.

## How we know the results are right

- Engine against the legacy manager. `ConvolutionManager`, `SpectralConvolutionManager` and `RingBuffer` keep upstream's arithmetic (the fork added an include guard and, in #44, accessors that say how far a kernel file reaches) and serve as the reference. The unit tests compare the engine with them for history lengths 1, 2, $B-1$, $B$, $B+1$, $2B+3$, 37, 300 and 549, every block phase and ring wrap, the $k = 0$ and $m = 0$ directions and shared rows. The first review of #16 compared engine, legacy manager and a `long double` sum over 3000 pushes and more than 100 history lengths: largest difference 5.7e-16 relative for the engine, 3.9e-16 for the legacy manager.
- Traction. `SpectralModel` stresses against upstream's eight-product formula, copied into the test, on a 16x8 grid with Nyquist rows and columns and both signs of $m$, bimaterial and homogeneous, and in 2D: within 1.7e-15.
- Upstream tests. All 28 pass against their unchanged `.verified` files. A byte comparison of every output file of the 20 upstream test programs against upstream finds every file identical except 27 binary restart files, largest difference 4.1e-13 of the field scale (top velocities of `test_bima_fract_restart` after 2001 steps); the convolution histories in the restart files differ by at most 6.8e-16 of their scale.
- Whole runs. The harness compares full fields and observables of every benchmark case with upstream at the end of the run. The largest difference is 4.17e-12 of the field maximum (`mode2_rate_state_2d` velocities after 20 000 steps, final run); in the official runs it was 1.31e-12 (`rate_state_2d` after 20001 steps); the tolerance is 1e-9. Crack states are identical, including the 1024x1024 slip-weakening run. Details in [../benchmarks.md](../benchmarks.md#correctness-tolerances-and-measured-differences).
- Restart. Bitwise continuation in all four combinations of pausing with upstream or the fork and restarting with either (the first review of #16). `tools/compat/cross_restart.py` passes against upstream with a tolerance of 1e-12 (63 checks; in its bitwise mode it finds the roundoff-level differences of every result since #16, at most 4.0e-14 of the scale) and is bitwise against an earlier `main` of December 3 ([../compatibility.md](../compatibility.md#restart-and-output-files)).
- Thread count. Bitwise identical at every thread count tested (see [Threads](#threads)), with ThreadSanitizer and Archer reporting no race (review of #16).
- Mutations. Dropping lag 0, skipping the tail of live lanes in the replay, or flipping the sign of $s$ in $u_T$ each make 7 to 9 tests fail; the first review of #16 ran 9 mutations of its own, all caught.
- Reviews. In the second phase, three independent reviews of the engine found nothing wrong in it. One of them, an audit of the library, found no 32-bit overflow in the fork's code up to 16384x16384: every sum of history lengths, table offsets and byte counts is 64-bit, which matters because the total history at 4096x4096 is about 2.35e9 entries per side, above 2^31. A 2048x2048 run gave bitwise-identical results at 1 and 4 threads. Runs at 4096x4096 need about 35 GB even with short histories and were not made.
- #17, #19, #23, #24, #27 and #30 are each bitwise identical to the `main` they started from on all upstream test outputs and all harness fields, and so are the changes of December 3 to the engine. #24 was also checked with a differential driver against `main` on 20 000 random input patterns and 487 680 targeted runs (43 million pushes in all), every bit and restart byte equal.

## Tried and rejected

These were measured or analysed and left out. They are listed so that nobody has to measure them again.

| idea | what happened | source |
|---|---|---|
| Scatter instead of gather for the in-block step (add each new sample to lanes $h..B-1$) | Bitwise the same sums. Gather was faster at one thread, 5.3 ms against 6.9 ms per engine step (micro-benchmark, 256x64 history sizes), and the same at 16 threads, 0.60 against 0.59 ms. Gather also makes the restart replay two existing calls. | #16 |
| Zero padding of the kernel rows | Would let every lane run to the same length, but the replay would multiply overwritten entries by zero and could flip the sign of an exact zero. The lane-by-lane tail it would save took 2.6% of the run at one thread. | #16, council review of #16 |
| Block length 8 or 32 | 512x512 `onset_of_sliding`, 800 requested steps: $B = 8$ 12.6 s at 16 threads and 53.3 s at 1, $B = 16$ 11.8 s and 48.9 s, $B = 32$ 14.3 s and 86.3 s; peak RSS 4.08, 4.34 and 4.87 GB. 256x64 asperity: $B = 8$ 3.93 s and 1.50 s, $B = 16$ 3.67 s and 1.48 s, $B = 32$ 4.10 s and 1.45 s at 1 and 16 threads. $B = 16$ kept. Earlier prototypes on synthetic data had shown the sweep bandwidth-bound at 16 threads, so a longer block helps there and costs registers and cache at one thread. | #17, #16 |
| Storing the rotated components of the block samples | 5.7 ms against 5.35 ms per engine step: twice the buffer traffic, and lane completion is limited by memory, not by the rotations. Reverted. | #17 |
| float32 history by default | Halves the history, and moves results from about 1e-12 to about 1e-7 of upstream's. Built as an option, off by default ([Single-precision history](#single-precision-history)). | ideation, design; this option |
| Kernel fitting (sums of exponentials; a Chebyshev table for the $H_{33}$ Bessel kernel, about 1e-15) | Not bitwise, kept out of the default path; not implemented. The table fill already costs 3% of a run at one thread. | ideation, design |
| FFT-based convolution for the long tails of low modes | In the production regime the work is spread evenly over the wavenumber magnitude, and modes with $N > 512$ carry about a quarter of it, so even free tails would gain at most about 25%; one ideation report estimated less than 1.91x on the benchmark case from the share of modes with a cut-off of 256 or more (47% of the work). Not built. | design, ideation |
| One fixed split of each side's modes between all threads, the same in every phase (for two-socket placement) | 3 to 7% slower on the 2D cases at 2 to 16 threads on the single-socket benchmark machine (alternating runs, `bimaterial_2d` at 4 threads 1.62 to 1.82 s against 1.64 to 1.68 s); its benefit on two sockets cannot be measured there. Reverted. A split per side was 5 to 9% slower on 2D too. | #17 |
| clang loop variants (one lane loop per family of sums, `simdlen`, `safelen`) | No change in what clang 18 emits. Reverted. | #17 |
| Storing the history of $u_2$ only for the modes where it is not exactly +0 (a second ring per mode, created at the first nonzero sample) | With the rate and state law $u_2$ is +0 in every mode, so a prototype brought the peak of the rate-and-state case at 4096x4096 from about 283 GB to about 208 GB, under the 235 GB (219 GiB) of a 32-core request, with byte-identical results and restart files. But wherever $u_2$ is not zero (every slip-weakening and cohesive case) the runs were 4 to 8% slower at 1 to 4 threads: the $u_2$ pass of the sweep no longer found its data in the cache lines the first pass had loaded. At 16 threads the measurements were too few to decide. Not merged, since the rules forbid a slower step. It is a trade the maintainers could choose: the rate-and-state production runs would fit the 32-core request, at the cost of the low-thread speed of the other laws; slip weakening gains no memory. Measuring at 32 and 64 threads on their nodes would come first. The variant is kept ready as draft pull request [#62](https://github.com/thomas0903/cracklet-fast/pull/62); brought onto the current `main` it measures about 3 to 4% slower at 1 to 4 threads where $u_2$ is not zero, within the noise at 16 threads, and as fast or up to 5% faster with the rate and state law. Since [#67](https://github.com/thomas0903/cracklet-fast/pull/67) the rate-and-state case fits the 32-core request without it; together they would bring it to about 115 GB, against 117 GB for 16 cores, too close to count on from a projection. | December 3 memory study; [#62](https://github.com/thomas0903/cracklet-fast/pull/62), draft, not merged |

## Known limits

- Results depend on the CPU's instruction set at roundoff level. The same binary runs the baseline sweep clone on x86 machines without AVX2 and FMA and the AVX2 clone (with multiply-add contraction) on newer ones, AVX-512 machines included. After 600 steps of the 256x64 asperity case the two differ by up to 1.1e-13 of the field scale in the velocities (6e-16 in the histories). Continuing a paused run on a machine of the other kind is therefore not bitwise identical to the uninterrupted run, while it is on one machine. Upstream gave the same bits on every x86-64 machine. Compiling the tail and lane completion with the clone's contraction would make one binary self-consistent but not two machines, and was not done. ARM results differ from x86 at roundoff level, as upstream's do.
- AVX-512 machines run the AVX2 clone. Until [#27](https://github.com/thomas0903/cracklet-fast/pull/27) the sweep also had an `x86-64-v4` (AVX-512) clone. GCC 13 compiled it with the same operations for each lane as the AVX2 clone, with the eight lanes of a group in one 512-bit register (10 packed multiply-adds per history entry against 20 of 256 bits) and no masked operations. It gave the same bits under Intel SDE 9.58 (`sde64 -icx`, Ice Lake server, and `-skx`, Skylake server) on the whole `unit_tests` binary, every C++ test program (256 files, every `.verified` output passing), field dumps of five harness cases and `tools/compat/cross_restart.py` in both directions. It also gave them natively on a 4-core Intel Ice Lake cloud machine (Xeon Platinum 8375C): every test program wrote the same bytes as with the AVX2 clone on an AMD EPYC Milan machine and as a build without the AVX-512 clone. On that machine it was slower. Median solve time over six runs, the two builds interleaved, AVX2 clone / AVX-512 clone (7 to 10% slower):

  | case | 1 thread | 2 threads | 4 threads | 8 threads (4 cores, 2 threads each) |
  |---|---|---|---|---|
  | `asperity_3d`, 256x64, 600 steps | 4.43 / 4.80 s | 2.28 / 2.44 s | 1.24 / 1.35 s | 1.14 / 1.24 s |
  | `rough_surface_3d`, 256x256, 2000 steps | 73.36 / 80.42 s | 37.23 / 41.00 s | 19.47 / 21.26 s | 16.68 / 18.39 s |

  The ranges of the two never overlapped. With the AVX2 clone, `asperity_3d`, `rate_state_3d` and `rough_surface_3d` of the standard tier ran 10.2x to 14.4x faster than upstream on that machine at 1, 4 and 8 threads (the other cases were not timed there); with the AVX-512 clone `asperity_3d` and `rate_state_3d` were at 9.7x and 9.6x on one thread. The clock right after 512-bit multiply-adds measured 3.17 GHz against 3.36 GHz after 256-bit ones on one core, which accounts for part of the difference; the AVX-512 clone limited to 256-bit vectors (`-mprefer-vector-width=256`) was as fast as the AVX2 clone. The maintainers' Xeon Platinum 8360Y is the same generation with the same two 512-bit FMA units per core, so the AVX2 clone is expected to be the faster one there too, but it was not timed on two sockets or with 32 to 64 threads. The CI job `avx512-sde` (`tools/check_instruction_sets.sh`) runs every pull request as a Haswell and as an Ice Lake server under SDE and requires the same bits; it runs an AVX-512 clone if one is added again. Not checked: FFTW or libm builds with AVX-512 code of their own (Ubuntu's FFTW 3.3.10 has none), which would change the transforms at roundoff level.
- More than 16 threads. Results are bitwise those of one thread at 24, 32, 36, 64 and 72 threads, with idle threads sleeping (`OMP_WAIT_POLICY=passive`) and spinning (`active`), on every test program and on field dumps of 3D cases (1024x512, 512x512) and 2D cases (65536 points) large enough for every point loop, the blocked FFT and the engine to run on threads; also with `OMP_DYNAMIC=true` at 64 threads and with nested parallelism allowed (`OMP_MAX_ACTIVE_LEVELS=4`) at 16. ThreadSanitizer with Archer reports no race in the library at 32 and 64 threads on two 3D and two 2D cases. These runs had 2 to 4 cores, so they say nothing about speed. No array or split assumes a thread count: per-thread arrays are sized by `omp_get_max_threads()` and indexed by the thread number in the current team, and every split copes with a team larger than the items it shares (`tests/unit/test_large_teams.cc`, up to 100 threads).
- clang vectorises the sweep less well than GCC. Clang 18 unrolls the eight-lane loops and pairs the real and imaginary parts of a lane in one register for two of the three passes, and uses 128-bit registers for the third. On the 256x64 asperity case with #17 that costs about 3% at one thread (3.53 to 3.55 s against 3.41 to 3.49 s) and nothing at 16 threads; on #16 the review measured 19% at one thread. Apple clang 21 on arm64 vectorises across the lanes (57 `fmla.2d` by element in the sweep).
- Two-socket placement is not tuned, and first touch currently gives the engine no locality. Each engine zeroes its history, partial sums and block buffer in its constructor, split by the work of that engine alone over the whole team. The push splits the modes of both engines together, so the first half of the team processes the top side and the second half the bottom side. An instrumented build (`rough_surface_3d`, 128x128) found 50% of these bytes first written by a thread in the other half of the team, at 16, 32, 64 and 72 threads, after 160 and after 2000 steps. With threads bound in order (`OMP_PROC_BIND=close` or `spread`) on two sockets, half of the engine's memory therefore sits on the other socket from the thread that reads it, as with pages interleaved over both sockets. Other remote traffic, in decreasing expected cost: in a homogeneous model both sides read the same kernel rows from threads on different sockets, and the rows are written as the histories grow, under a dynamic schedule; between block starts the modes are split evenly by count, which differs from the work split of the first touch; the spatial fields are zeroed by the master thread, so all their pages are on its socket; the column pass of the blocked FFT reads every block of rows. Without `OMP_PROC_BIND` GCC's runtime does not bind threads and Linux may move them between sockets; SLURM's binding confines the job to its cores but does not order the threads within them, so `OMP_PROC_BIND=close OMP_PLACES=cores` is the setting to start from. What would settle it on a two-socket node: time per step at 64 threads with that setting, with and without `numactl --interleave=all`; 32 threads on one socket against 16 on each; and `numastat -p` or the remote-memory counters of `perf stat` during a run. On one socket with four NUMA nodes (EPYC 9654) a first touch with the sweep's split put each history on the nodes of its threads and gained 0 to 2.5%, interleaving gained 12 to 14%, and binding mattered most (see Threads). All measurements so far are from single-socket machines.
- A 2D restart file loads into a 3D model only if the imported modes have the same history lengths in both models (same $\Delta x_\text{min}$, $\beta$, cut-off and number of steps), as with upstream. A different length shifts the data; the fork detects it only when the file size differs.
- History lengths of 0 or `UINT_MAX` (a time cut shorter than two steps, or shorter than one step with an unknown run length) stop with an error message. Upstream divided by zero on the first push for 0 and tried to allocate $2^{32}$ entries per mode for `UINT_MAX`. Since [#43](https://github.com/thomas0903/cracklet-fast/pull/43) the length is bounded by the number of time steps before the conversion to `UInt`, which upstream's expression did not do (undefined for a quotient $t_\text{cut}/(\Delta t\, q)$ of $2^{32}$ or more), and a quotient that is NaN, infinite or negative stops with a message.
- A history longer than its kernel file. The shipped kernel files end at $\tau = 100$, and the kernel functor interpolates without a bound check. Since [#44](https://github.com/thomas0903/cracklet-fast/pull/44) `PreintegratedKernels::setFunctor` checks once per kernel at set-up that the file covers the longest row and stops with a message otherwise, for the built-in `KernelFunctor`; a cut-off of 100 or less always passes.
- ThreadSanitizer builds skip the clones when `-fsanitize=thread` is in the compile flags CMake sees ([#23](https://github.com/thomas0903/cracklet-fast/pull/23)); otherwise set `-DCRACKLET_SWEEP_VERSIONS=OFF`: an instrumented ifunc resolver runs before TSan is set up and the program crashes at load (found in #19). With LLVM's libomp, TSan also reports a race inside libomp's own mutex set-up at the first parallel region, with no library frame in either stack; the suppression `race:libomp.so.5` hides it.

- Transparent huge pages. On Linux the engine advises the kernel to back its history, partial sums and block buffer with huge pages (`madvise(MADV_HUGEPAGE)`, added in #17). Since [#30](https://github.com/thomas0903/cracklet-fast/pull/30) the environment variable `CRACKLET_HUGE_PAGES=0` turns the hint off; any other value, or none, leaves it on, and it is read once, when the first engine is built. Results do not depend on it. Two measurements disagree on what the hint is worth:
  - On our 16-vCPU benchmark machine (up about a day, huge pages available), hint on against off, interleaved, median wall time of the whole process: `asperity_3d` 256x64 3.06 against 3.37 s at 1 thread, 1.27 against 1.36 s at 4, 0.77 against 0.80 s at 16; `rough_surface_3d` 256x256 56.2 against 61.6 s at 1 thread, 16.5 against 17.7 s at 4, 5.94 against 7.09 s at 16; `rough_surface_3d` 512x512 75.5 against 78.3 s at 4 threads and 26.2 against 32.0 s at 16. Turning it off costs 4 to 22%, nearly all of it in the time loop and most at 16 threads on the larger grids; at one thread the fork stays above 10x upstream either way (`asperity_3d` 11.5x off, 12.7x on; `rough_surface_3d` 256x256 11.2x off, 12.2x on).
  - On a shared 96-core server up for four weeks, whose memory was fragmented (transparent huge pages in `madvise` mode with `defrag=madvise`, so every fault in an advised range tries direct compaction, which nearly always failed), `rough_surface_3d` 1024x1024 for 600 steps took 55.1 s with the hint against 39.6 s with huge pages disabled at 16 threads (set-up 16.0 against 1.3 s, time loop 37.5 against 37.2 s), and 40.2 against 22.4 s at 64 threads (set-up 13.2 against 1.2 s, time loop 26.3 against 19.7 s).

  The hint stays on by default because the maintainers' runs are long. What it costs on fragmented memory is paid while the pages are first written, once per run (13 to 16 s for about 16 GB on that server, in 600-step runs during which arrays were still being first written), and a run of 20 000 steps or more amortises it; what it gains where huge pages are available is in every step of the time loop. On the fragmented server the time loop at 16 threads was the same with and without huge pages. So the default serves long runs, and `CRACKLET_HUGE_PAGES=0` serves short runs on machines that have been up for a long time, and anyone who sees a long set-up phase. To tell which case a machine is in: the benchmark cases print the set-up time (`setup_s`), which should be about a second or less, not tens of seconds; `/sys/kernel/mm/transparent_hugepage/enabled` and `defrag` say whether the hint is used (`madvise` or `always`) and whether a fault compacts (`madvise` or `always` in `defrag`); and `AnonHugePages` in `/proc/<pid>/smaps_rollup` of a running simulation shows how much of its memory got huge pages. The cluster job script of [#26](https://github.com/thomas0903/cracklet-fast/pull/26) times both settings on the maintainers' node. Not measured: a two-socket node, and a run long enough to amortise the set-up on a fragmented machine. Advising the arrays only after their first write, so that the kernel merges pages in the background, gained nothing on the benchmark machine (khugepaged merges about 16 MB every 10 s there) and was not kept.

## Where things are in the code

The engine is `src/modal_convolution_engine.{hh,cc}` (the class comment states the equation, the split, the restart and the threading rules; the sweep, `pushMode`, `moveBlockToHistory`, `sweepPastSamples`, `completeLane`, `rebuildPendingSums`, `forEachMode` and the restart I/O are in the `.cc`), the kernel table is `src/preintegrated_kernels.{hh,cc}`, and `SpectralModel` sets them up in `initConvolutionEngines` and uses them in `fftOnDisplacements` (the push, and the mirror test of a model with one engine) and `assembleTractionSpectrum` (the traction). The mirror image is the part of the engine's class comment that starts at "The mirror image of an engine", with `isMirrorImage`, `setToMirrorImageOf` and `restartFileIsMirrorImage`. The tests named on this page are `tests/unit/test_modal_convolution_engine.cc`, `test_spectral_model_convolutions.cc`, `test_spectral_model_mirror.cc`, `test_preintegrated_kernels.cc` and `test_large_teams.cc`. The file map of the whole fork is in [../architecture.md](../architecture.md#file-map).
