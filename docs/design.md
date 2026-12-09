# How the code works

For a maintainer who knows the method and reviews the library changes; each section can go into the description of its topic's pull request. Proofs, thresholds and what was tried: [appendix](appendix/design-details.md).

## The objects

```text
SpectralModel                      the model; derives from DataRegister
├── CrackProfile                   fields of each side; each owns its FFT set-up
├── InterfaceFields ×2             displacement and velocity jumps
├── ModalConvolutionEngine ×2      convolutions of each side; bottom one null while
│   │                              the bottom side mirrors the top
│   └── PreintegratedKernels       kernel table, shared by both sides if homogeneous
└── InterfaceLaw                   cohesive, viscoelastic or rate and state law
    ├── formulation                built-in or a user's type
    └── ContactLaw                 cohesive laws only
```

`SpectralModel` creates the engines and the kernel table in `initModel` (`initConvolutionEngines`). `DataRegister` keeps its static members, so a process holds one model at a time, as upstream ([bug 20](appendix/upstream-bugs-and-questions.md#20-two-models-cannot-exist-at-the-same-time)). The engine and thread headers are not installed.

## One time step

A driver calls five methods, as in upstream's examples:

1. `updateDisplacements`: displacements and their jumps, in one pass over the points.
2. `fftOnDisplacements`: forward FFTs, then `ModalConvolutionEngine::push` stores the new sample of every mode. The first push of each block of `block_length` pushes first sweeps each mode's history once for the block.
3. `computeStress`: `assembleTractionSpectrum` writes each side's traction spectrum from five convolutions per mode into that side's FFT buffer; backward FFTs; normalisation and load in one pass.
4. `computeInterfaceFields`: the interface law, then the velocity jumps.
5. `increaseTimeStep`: jump fields, energy integrators, step counter.

## The convolution engine

For every mode of each side, upstream sums the last N samples of the displacement spectrum against N pre-integrated kernel entries, eight convolutions per mode in 3D, recomputed at every step. `ModalConvolutionEngine` sums the same terms, with the same kernel values and cut-off, in another order, so results differ from upstream's at roundoff level only.

### Five convolutions instead of eight

The in-plane displacement of a mode is taken along and across its wavevector, `uL = c*u1 + s*u3` and `uT = -s*u1 + c*u3`, with `c = k/q` and `s = m/q`. The traction then needs five convolutions: H11 and H12 of `uL`, H12 and H22 of `u2`, H33 of `uT`. The angle of a mode is constant, so the rotation commutes with the convolution, and expanding the traction gives upstream's eight products term by term ([picture](diagrams/rotated-basis.svg), [expansion](appendix/design-details.md#the-rotated-basis)). The history stays Cartesian, so restart files keep upstream's layout.

### Blocks of sixteen steps

Time is cut into blocks of `block_length` pushes. In the block that starts after p0 pushes, each mode keeps one partial sum per output, lane r holding the output of push p0+1+r. That output splits at the block start into the samples pushed before the block and those pushed inside it:

$$
y_{p_0+1+r} = \underbrace{\sum_{b \ge 0} K[r+1+b]\, U^{p_0-b}}_{\text{block sweep, at the first push of the block}} \;+\; \underbrace{\sum_{h=0}^{r} K[r-h]\, U^{p_0+1+h}}_{\text{lane completion, at push } p_0+1+r}
$$

Both sums keep only kernel indices up to N-1; the two ranges are disjoint and together cover upstream's. The first idea: everything before the block start can be summed early. The second: one pass over a mode's history adds the first sum to all lanes at once, so the history is read once per block instead of eight times per step, and each history value meets a run of consecutive kernel entries, one per lane. Lane completion adds the block's samples, kept in a block buffer, to one lane per push.

![The block scheme for one mode: history ring, block buffer, the lanes of partial sums, the sweep at the block start and the completion of one lane per push](diagrams/block-scheme.svg)

### The shared kernel table

- `PreintegratedKernels` (in `modal_convolution_engine.hh`) holds one row per kernel and distinct pair of modal number and history length, compared bit for bit. In 3D the modes (k, m) and (k, nz-m) always share a row; a homogeneous model has one table for both sides.
- `extendTo` fills the rows block by block, on threads, with upstream's expression (`ConvolutionManager::preintegrateKernel`), evaluating each kernel sample once. Every entry is bit for bit upstream's.
- The table is allocated without being written, so a page costs memory only once a row reaches it.

### Vectorisation without intrinsics

- Each lane is an independent sum, so vectorising the loop over the lanes changes no rounding and needs no `-ffast-math`. A `#pragma omp simd`, honoured through `-fopenmp-simd` also without OpenMP, makes GCC do it.
- On x86-64 ELF the sweep is built for baseline x86-64 and for AVX2 with FMA (`target_clones`), and the loader picks one. A configure probe in `src/CMakeLists.txt` decides; GCC 11 builds the baseline only.

### Inputs that are exactly zero

Each engine keeps a flag per input (`uL`, `u2`, `uT`) that stays set while every sample has given that input exactly zero, and the sweep skips the passes of a flagged input. This is exact: every partial sum starts at +0, and a sum of zero terms from +0 is +0 when the kernel entries are finite. With the rate and state law `u2` stays zero, so two of the five convolutions are skipped.

### One engine for identical materials

With the same material on both sides, the model keeps one engine while the bottom spectrum is the mirror image of the top one (`u1` and `u3` negated, `u2` the same), checked at every push by `isMirrorImage`. The bottom traction then takes the top convolutions, those of `uL` and `uT` negated. Rounding to nearest is symmetric, so an engine fed the mirror image would compute exactly these values, and signs of exact zeros cannot matter since every sum starts at +0. The first push where the mirror breaks creates the bottom engine as the mirror image of the top one (`setToMirrorImageOf`), without a message. The rate and state law keeps one engine throughout; the cohesive laws switch at the first push or soon after.

### Single-precision history

The CMake option `CRACKLET_SINGLE_PRECISION_HISTORY`, off by default, stores the history rings and the block buffer as `float`. A sample is rounded once, when pushed or read from a restart file; kernels, partial sums, outputs and arithmetic stay double. Being a compile-time option, it cannot affect the default build.

## The FFTs

Lines and smaller planes keep upstream's FFTW plan for the whole grid, on one thread. Planes of `min_points_for_rows_then_columns` points or more are transformed as 1D FFTs over fixed blocks of rows, then of columns of modes, each block by a serial plan made for it, and the threads share out whole blocks. The blocks depend on the grid only, so results do not depend on the thread count, which upstream's threaded FFTW plans did not ensure. `CrackProfile` owns its FFT set-up: a copy gets none, a move takes it along, the destructor releases it, and the last profile to go calls `fftw_cleanup`.

## Threads

![Which thread computes which point in one time step: every point loop gives each thread the same block of points, the spectral stages share out modes and FFT blocks in their own way, the energy integrators run on one thread](diagrams/threading.svg)

- Each value is computed by one thread with the same operations; the split only decides which thread.
- Every point loop gives each thread the same block of points (`pointBlockOfThisThread` in `src/point_threads.hh`), so a thread mostly reads what it last wrote.
- One minimum number of points, `point_loop_min_points`, decides whether the point loops of `SpectralModel` and `CohesiveLaw` use threads. The viscoelastic and rate and state laws, whose points cost more, have smaller minimums.
- At a block start each thread gets one contiguous range of modes of equal total work, since the work of a mode differs by orders of magnitude; between block starts each thread gets an equal number of modes. The constructor zeroes the modes in ranges of equal history length, close to the block-start ranges once the histories are full, so in a run with one engine a thread sweeps the memory it first wrote, which the system placed near it. Phases below `parallel_work_threshold` stay on one thread.
- A law, formulation or contact law of a user's type runs on one thread, in upstream's order (`CohesiveLaw::canUpdatePointsConcurrently`).
- No region asks for fewer threads than the team: GCC's runtime would end and restart the threads left out.

## Restart

Restart files keep upstream's format and load in both directions. Nothing about blocks is written: after reading the history, the engine replays the sweep of the current block for the lanes it still needs and completes the current lane, the same terms in the same order as the uninterrupted run, so on the same kind of machine a continued run gives its bits, with two exceptions. With `RegularizedCoulombLaw` the step counter, one ahead after a restart as in upstream ([bug 27](appendix/upstream-bugs-and-questions.md#27-the-step-counter-after-a-restart-is-one-ahead)), changes the fields. With one engine the bottom file is written as the mirror image of the top history, so it can differ from a two-engine run's in the signs of a few exact zeros, which change nothing; on reading, a bottom file that mirrors the top one keeps one engine.

## Invariants to keep

- Lanes are clamped. Each lane sums only kernel indices up to N-1; the kernel rows have no zero padding. The restart replay depends on it: the lanes it rebuilds never read a ring entry that a newer sample has overwritten.
- The blocked FFTs keep their alignment. A plan made on the first block of a component runs on the others, which FFTW allows only at the same alignment, so every block starts a multiple of 64 bytes after the first (`rowsPerBlock`, `columns_per_block`).
- The mirror stays inside its bounds. One engine is kept only while every nonzero sample lies within `mirrored_sample_bounds`, which, with the kernel and angle bounds stated beside it, keeps every product from overflow and underflow. A change to the kernels, the rotation or the sums must keep that true.
- Each value is computed by one thread with the same operations. No threaded loop sums across points or modes; the energy integrators, which do, stay on one thread.
- Rate and state failures follow a serial loop's order. A thread stops its block at its first failed element, the failed element of lowest index is updated again alone to print the warning or raise the error, and the state is written only after a pass where every element succeeded.

## How we know the results are right

- The engine against upstream's `SpectralConvolutionManager`, kept as the reference, for many history lengths, every block phase and ring wrap.
- The traction against upstream's eight-product formula, 2D and 3D, homogeneous and bimaterial.
- Every upstream test passes against its unchanged reference output.
- Whole benchmark runs match upstream within about 4e-12 of each field's largest value, with the same crack states.
- Results are bitwise the same at every thread count tested, and a paused run continues with the uninterrupted one's bits ([exceptions](#restart)).

## Where things are in the code

New files:

| File | What |
|---|---|
| `src/modal_convolution_engine.{hh,cc}` | The engine (push, sweep, lane completion, restart, mirror image) and the kernel table |
| `src/point_threads.hh` | When a point loop uses threads, and each thread's block |

Upstream files and what each gained:

| File | What |
|---|---|
| `src/spectral_model.{hh,cc}`, `spectral_model_inline_impl.hh` | Engine set-up, push, traction in the rotated basis, point loops on threads, one-engine mode, restart through the engine |
| `src/crack_profile.{hh,cc}` | Blocked FFTs, ownership of the FFT set-up, `getSpectrum`, `usesBlockedFFT` |
| `src/cohesive_law*`, `src/contact_law.hh` | Points updated on threads in one pass for built-in types |
| `src/rate_and_state_law.{hh,cc}` | Elements on threads with the serial failure order, `setV0` and its restart file |
| `src/data_dumper*`, `src/data_register.cc` | Buffered writers with the same bytes, checked restart I/O, FFTW set-up left to `CrackProfile` |
| `src/convolution_manager.{hh,cc}`, `spectral_convolution_manager.hh`, `interfacer_inline_impl.hh` | `KernelFunctor::coversTau`, an include guard, one `inline` |
| `CMakeLists.txt`, `src/CMakeLists.txt`, `cmake/` | Release by default, OpenMP linked publicly, the clone probe, the single-precision option, a test driver that can fail |
| `python/py_crack_profile.cc`, `get_release_info.sh`, `examples/003_3d_asperity/single_asp_3d.cc` | Upstream bug fixes |

Each pull request carries the unit tests that prove its topic; the benchmark harness, the compatibility guards, the fork's CI and the remaining tests stay in the fork.
