# Changes, in the order they were merged

One section per pull request of the first phase, and per pull request or group in the second: what it does, what it measurably changed, what it did to the results, and the files it touched. "Bitwise" means every output file of the 20 upstream test programs is byte-identical to the previous `main` at the thread counts given, as checked on the Linux machines by [`tools/compare_test_outputs.sh`](../tools/compare_test_outputs.sh). Unless stated otherwise, timings are from the benchmark machine (16-core AMD EPYC Milan, GCC 13.3, Release with OpenMP). The convolution engine has its own page, [design/convolution-engine.md](design/convolution-engine.md); the FFTs have [design/fft.md](design/fft.md); end-to-end results are in [benchmarks.md](benchmarks.md).

Merge times of the first phase are UTC, 1 and 2 December 2026. [#1](https://github.com/thomas0903/cracklet-fast/pull/1) imported upstream `64520a3` with its history; [#11](https://github.com/thomas0903/cracklet-fast/pull/11), [#22](https://github.com/thomas0903/cracklet-fast/pull/22) and [#25](https://github.com/thomas0903/cracklet-fast/pull/25) added documentation; [#20](https://github.com/thomas0903/cracklet-fast/pull/20) was closed without merging. None of them changes code. The first phase ends with #30, the last pull request before the final benchmark run of `main` at `23fa345`; the second phase, from #31 on, follows under [Second phase](#second-phase-2-and-3-december).

## Summary

| PR | merged | change | kind | effect on results |
|---|---|---|---|---|
| [#2](https://github.com/thomas0903/cracklet-fast/pull/2) | 12:53 | GitHub Actions CI | trust | none |
| [#3](https://github.com/thomas0903/cracklet-fast/pull/3) | 12:53 | Escape quotes in the release-info string | fix | none |
| [#4](https://github.com/thomas0903/cracklet-fast/pull/4) | 13:38 | Shared kernel table | speed, memory | none until #16 |
| [#5](https://github.com/thomas0903/cracklet-fast/pull/5) | 14:08 | Test harness able to fail; OpenMP linked publicly | trust | bitwise; OpenMP now reaches user code |
| [#8](https://github.com/thomas0903/cracklet-fast/pull/8) | 14:19 | Follow-ups to #5 | trust | none |
| [#6](https://github.com/thomas0903/cracklet-fast/pull/6) | 14:21 | No per-step temporaries in the spatial-field code | speed | bitwise |
| [#7](https://github.com/thomas0903/cracklet-fast/pull/7) | 14:32 | No per-point overhead in the interface laws | speed | bitwise, one uninitialised value now zero |
| [#9](https://github.com/thomas0903/cracklet-fast/pull/9) | 14:32 | Buffered dumpers | speed | byte-identical files |
| [#10](https://github.com/thomas0903/cracklet-fast/pull/10) | 16:10 | Dumper files tested against upstream bytes | trust | none |
| [#13](https://github.com/thomas0903/cracklet-fast/pull/13) | 17:57 | Compatibility audit and guards | trust | none |
| [#12](https://github.com/thomas0903/cracklet-fast/pull/12) | 22:27 | Interface laws on threads | speed at 4+ threads | bitwise at any thread count |
| [#15](https://github.com/thomas0903/cracklet-fast/pull/15) | 22:51 | FFT threads by grid size, `-fno-math-errno`, host-CPU option | speed at 16 threads | bitwise; no longer depends on the thread count |
| [#14](https://github.com/thomas0903/cracklet-fast/pull/14) | 23:56 | Benchmark and validation harness | trust | none |
| [#21](https://github.com/thomas0903/cracklet-fast/pull/21) | 01:56 | macOS jobs on every pull request | trust | none |
| [#16](https://github.com/thomas0903/cracklet-fast/pull/16) | 02:22 | Block convolution engine | speed, memory | roundoff (largest 1.3e-12 relative) |
| [#18](https://github.com/thomas0903/cracklet-fast/pull/18) | 03:05 | Blocked row and column FFTs on large planes | speed at 2+ threads | bitwise on most grids, at most 3e-16 on four |
| [#19](https://github.com/thomas0903/cracklet-fast/pull/19) | 04:49 | Threads for the rest of the time step | speed at 4+ threads | bitwise at any thread count |
| [#17](https://github.com/thomas0903/cracklet-fast/pull/17) | 06:48 | Engine: block buffer, three-pass sweep, huge pages | speed at 1 thread | bitwise |
| [#23](https://github.com/thomas0903/cracklet-fast/pull/23) | 09:45 | One threading rule for laws and step; threaded FFT copy; viscoelastic law on threads | speed at 2+ threads | bitwise at any thread count |
| [#27](https://github.com/thomas0903/cracklet-fast/pull/27) | 12:13 | AVX-512 sweep clone removed; CI job under Intel SDE; tests up to 100 threads | speed on AVX-512 machines; trust | bitwise (the AVX-512 clone gave the AVX2 clone's bits) |
| [#24](https://github.com/thomas0903/cracklet-fast/pull/24) | 13:47 | Engine: skip inputs that are exactly zero in the sweep; uT pass over all lanes | speed at 1 thread | bitwise |
| [#29](https://github.com/thomas0903/cracklet-fast/pull/29) | 13:54 | Two upstream tests that share a file no longer run at the same time | trust | none |
| [#28](https://github.com/thomas0903/cracklet-fast/pull/28) | 16:00 | Measurements at 16 to 64 threads on a 96-core server | measurement | none |
| [#30](https://github.com/thomas0903/cracklet-fast/pull/30) | 17:27 | Switch to turn huge pages off; AVX2 sweep with GCC 11 | set-up on fragmented memory (opt-in); speed of GCC 11 builds | bitwise (GCC 11 builds: roundoff, to the bits of newer compilers) |
| [#26](https://github.com/thomas0903/cracklet-fast/pull/26) | 18:17 | The maintainers' production cases, their upstream baseline, a cluster job script | measurement | none |

## End-to-end effect

The changes before the engine (#16) were within noise end to end, because the history convolution still took most of a step. The three official runs of `main` show what came after: the engine alone left most rows below 10x, the threading of the rest of the step (#17 to #19) lifted most 3D cases past it at 16 threads, and #23 and #24 lifted the one-thread rows and the 2D cases.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-progress-dark.svg">
  <img alt="Speedup over upstream of nine cases in the three official runs, at 1 and at 16 threads: after #16 most points lie below 10x; in the final run every point lies above it except two restart cases and two of the three 2D cases at 16 threads, and viscoelastic_2d at one thread" src="figures/speedup-progress-light.svg">
</picture>

Each dot is one case in one official run, against the same upstream baseline; [benchmarks.md](benchmarks.md) has the final results for every case and [diagrams/time-step.svg](diagrams/time-step.svg) shows one time step before and after.

## #2 GitHub Actions CI

Four Linux jobs on every pull request: GCC with OpenMP at 1 and at 4 threads (with the Python interface and all examples), clang 18 without OpenMP with `-Wall -Wextra`, and GCC with ASan and UBSan; macOS weekly and on demand (on every pull request since #21). The CI agent's review of upstream's harness found that it could not fail in several ways, which led to #5, and its clang warnings flagged the uninitialised `strength` that #7 later fixed. Also links `stdc++fs` only for GCC older than 9 so the unit tests link on macOS.

Files: `.github/workflows/ci.yml`, `tests/unit/CMakeLists.txt`.

## #3 Quotes in the release-info string

`get_release_info.sh` pasted the message of the checked-out commit into a C++ string literal without escaping it, so a commit message containing `"` broke the build of that commit. The two `git log` lines now escape quotes, as the `git status` and `git diff` lines already did. Backslashes are still replaced by the letters `bed`, as upstream does.

Files: `get_release_info.sh`.

## #4 Shared kernel table

`PreintegratedKernels`: one row per kernel and distinct (modal number, history length), filled lazily in blocks, each kernel sample evaluated once, filled in parallel over rows for the built-in kernel functors, memory committed when first written. Every entry is bit for bit upstream's. Nothing used it until #16. Details in [design/convolution-engine.md](design/convolution-engine.md#idea-3-the-shared-kernel-table).

Measured (256x64 bimaterial asperity distribution, 600 steps, both sides, standalone program): table fill 0.195 s at 1 thread and 0.037 s at 16, against 1.25 s for upstream's pre-integration inside `storeFields`; kernel memory 43.8 MB against 119.7 MB.

Files: `src/preintegrated_kernels.{hh,cc}`, `src/CMakeLists.txt`, `tests/unit/test_preintegrated_kernels.cc`.

## #5 A test harness that can fail; OpenMP linked publicly

- `cmake/diff.sh` fails a test when the program exits non-zero, aborts or crashes, as well as when its stdout differs from the `.verified` file.
- A test without a `.verified` file runs and must exit 0. `test_rate_and_state_refinement` ran for the first time (and passes).
- The three Python test scripts exit with pytest's status.
- `cRacklet` links `OpenMP::OpenMP_CXX` with PUBLIC visibility, so tests, examples, the Python module and downstream projects are compiled with OpenMP. This fixed the Apple clang with libomp build, and it is the one source incompatibility with upstream: code under `#ifdef _OPENMP` in user programs now compiles. Upstream's `single_asp_3d.cc` had an undeclared variable there, fixed in the fork's copy (bug 12 in [upstream-bugs.md](upstream-bugs.md#12-single_asp_3dcc-uses-an-undeclared-variable)).

Four injected failures that upstream's harness passed (a test returning 1 after correct output, an abort after correct output, a failing unreferenced test, a failing Python assertion) now fail. Results: bitwise at 1 thread.

Files: `cmake/diff.sh`, `cmake/cRackletTests.cmake`, `cmake/cRackletConfig.cmake.in`, `CMakeLists.txt`, `src/CMakeLists.txt`, `tests/python_interface/*.py`, `examples/003_3d_asperity/single_asp_3d.cc`.

## #8 Follow-ups to #5

`find_dependency(OpenMP COMPONENTS CXX)` in the package config, so a downstream project with a C or Fortran compiler without OpenMP can still find cRacklet; duplicate pytest steps removed from CI; an Apple clang with libomp CI entry; a comment in `single_asp_3d.cc`.

Files: `.github/workflows/ci.yml`, `cmake/cRackletConfig.cmake.in`, `examples/003_3d_asperity/single_asp_3d.cc`.

## #6 Spatial fields without per-step temporaries

- `InterfaceFields::computeJumpFields`, called four times per step, built about eight temporary arrays per call; it is now one loop over the points, with arrays allocated once.
- `updateDisplacements` adds `velocities*dt` in place; `fftOnDisplacements` no longer allocates the unused `U_t`.
- The traction spectrum is written straight into the input buffer of the backward FFT (new `CrackProfile::getSpectrum()` and `backwardFFT()`), which removes one copy of the spectrum per side and step; normalisation and load addition are one pass.
- The load setters walk the arrays in memory order.

Measured (`perf`, 256x64 asperity, 600 steps, 1 thread): the code touched went from about 0.59 s to 0.29 s per run; end to end within noise (38.40 to 38.59 s upstream against 38.00 to 38.64 s), because the convolution still took about 90% of a step. Results: bitwise at 1 and 4 threads. Products and sums stay in separate statements so that no compiler contracts them into multiply-adds.

Files: `src/spectral_model.cc`, `src/crack_profile.{hh,cc}`.

## #7 Interface laws without per-point overhead

Small `std::vector` temporaries per point became `std::array` or scalars; the cohesive and viscoelastic velocity computations make one pass over the points in memory order; a new virtual `CohesiveFormulation::updateInterfaceStrength` lets the built-in formulations inline their per-point method (user subclasses still get theirs called per point); loop invariants are computed once; the rate and state law no longer copies three arrays per step for a possible retry.

Measured: cohesive law functions from about 0.39 s to 0.19 s per 256x64 run (1 thread, `perf`); `RateAndStateLaw::updateInterfaceConditions` from about 0.31 s to 0.20 s in the hybrid rate and state test. End to end within noise. Results: bitwise at 1 and 4 threads, with two behaviour changes:

- With `preventSurfaceOverlapping(nullptr)`, a closed crack point now has a shear strength of 0 (frictionless contact). Upstream read an uninitialised variable there. The upstream tests give identical output, so none of them depends on it; six `005_friction` examples, `single_asp_3d` and five Python examples take this path. The maintainers confirmed that frictionless contact is intended (question 1 in [questions-for-maintainers.md](questions-for-maintainers.md#answered)).
- `CohesiveLawViscoelastic` with overlap prevention and no contact law dereferenced a null pointer; it now behaves like `CohesiveLaw`.
- In 3D the contact law was called in memory order (x fastest) instead of z fastest, and `contact_law.hh` said the order is unspecified. Since #40 that holds for the built-in contact laws only; a contact law of a user type is called in upstream's order again and sees this step's velocities everywhere.

Files: `src/cohesive_law*`, `src/cohesive_law_formulations.hh`, `src/cohesive_law_viscoelastic*`, `src/contact_law.hh`, `src/rate_and_state_law.{hh,cc}`.

## #9 Buffered dumpers

Text values are formatted into a 64 KiB buffer per dumper with `std::to_chars` (or `snprintf` where the standard library lacks it), with a fallback to the stream when the user changed its flags or locale; contiguous binary ranges are written with one call; `PointsDumper` reads each field once.

Measured (512x128 fields, 300 dumps, 1 thread): a 65536-value text field 18.4 ms to 5.10 ms per dump, crack ids in text 2.32 ms to 0.38 ms, a binary field 1.08 ms to 0.29 ms; the whole driver 30.1 s to 8.3 s. Every output file is byte-identical (the review fuzzed the formatter against `ostringstream` with 300 million values on GCC 13, 0 differences). Behaviour changes: binary files are flushed after every dump, like text files; `DataDumper::dump(name)` with an unknown name stops with an error message where upstream crashed with a segmentation fault.

Files: `src/data_dumper*`, `src/data_register.cc`, `tests/unit/test_text_output_format.cc`.

## #10 Dumper files tested against upstream bytes

Ten unit tests build their expected bytes with upstream's dumper code copied into the test and compare every file the dumpers write, including buffer boundaries, stream state fallbacks and locales. 24 deliberate mutations of the dumper code were each caught. The tests run each case in a re-executed child process: a child forked after the parent had run an OpenMP parallel region hung in GCC's runtime, which also affected upstream's own nucleation test when the whole test binary ran in one process.

Files: `tests/unit/test_data_dumper_output.cc`.

## #13 Compatibility audit and guards

Six ctest guards (`compat_*`): every public C++ entity of the upstream headers (523) is present with its signature and defaults, no new pure virtual function appears in a class users subclass, a program written against upstream compiles and runs, and the Python module matches upstream's 282 entries. `tools/compat/` checks restart and output files across versions in both directions. The audit is [compatibility.md](compatibility.md).

Files: `tests/compat/*`, `tools/compat/*`, `docs/compatibility.md`, `.github/workflows/ci.yml`.

## #12 Interface laws on threads

The cohesive and viscoelastic laws update their points in one parallel region per step, each thread on a contiguous block; the rate and state law solves its elements in parallel, writes new states to a scratch array and commits them only after a pass succeeded everywhere, and handles a failed pass on one thread so the warning, the error and the element it names are the same as with the serial loop. The average velocity is summed serially in element order. Threads are used only on teams of four or more from 4096 points (cohesive laws) or from 256 elements (rate and state, 1024 on teams of two or three), and never when user code is involved (a user formulation, contact law or law subclass). #23 replaced these thresholds by the rule shared with the time step.

Measured, law update per step inside real time steps, `main` against the PR, 16 threads: asperity 16384 points 0.338 to 0.131 ms, rate and state 16384 elements 1.561 to 0.468 ms, viscoelastic 8192 points 1.106 to 0.161 ms; within about 2% of `main` where it stays serial. End to end the convolution still dominated at that point. Results: bitwise at every thread count.

Files: `src/cohesive_law*`, `src/cohesive_law_viscoelastic*`, `src/rate_and_state_law.{hh,cc}`, `src/interface_law.hh`, `src/interfacer_inline_impl.hh` (a header specialisation that broke linking from two source files), `tests/unit/test_interface_law_threads.cc`.

## #15 FFT threads by grid size, compiler flags

Upstream planned every FFT with all OpenMP threads. FFTW split its interleaved three-component plan over the components only (at most 3 threads), the threaded plans were slower than serial on small grids, and on grids whose sides are not powers of two they gave other bits, so upstream's results depended on the thread count there. The PR keeps upstream's serial plan except on power-of-two planes of at least 512x512, where one multi-threaded plan per component gives upstream's bits. FFTW set-up and clean-up moved into `CrackProfile`, which fixed an upstream bug: destroying one model called `fftw_cleanup` and invalidated the plans of any other live model (a Python script that replaces a model). `-fno-math-errno` was added to the Release flags (no result changes, a small gain in the kernel functors). The new option `CRACKLET_OPTIMIZE_FOR_HOST_CPU` (default off) adds `-march=native`; it changes results at roundoff level (3.7e-13 in restart files).

Measured, the four FFTs per step inside real time steps, `main` against the PR, 16 threads: 128x32 231 to 115 µs, 256x64 716 to 452 µs, 1024x1024 37.8 to 10.3 ms; unchanged at 1 thread. Large non-power-of-two grids got slower than `main` (640x160 at 16 threads 3.3 to 4.7 ms), accepted because `main` got that speed with results that depended on the thread count; #18 recovered it. Results: bitwise against `main` at 1 and 4 threads; the nine restart files of `test_asperity_restart` that differed between 1 and 16 threads on `main` no longer do.

Files: `src/crack_profile.{hh,cc}`, `src/data_register.cc`, `CMakeLists.txt`, `cmake/cRackletTools.cmake`, `cmake/cRackletExtraCompilationProfiles.cmake`, `README.md`, `tests/unit/test_crack_profile_fft.cc`.

## #14 Benchmark and validation harness

Eight benchmark programs written against the upstream public API (so the same source builds against both), `run.py` to time them, `compare.py` to compare speed, memory and full fields, the upstream baseline of the benchmark machine, and a smoke comparison in CI. See [benchmarks.md](benchmarks.md) and [../benchmarks/README.md](../benchmarks/README.md).

Files: `benchmarks/*`, `CMakeLists.txt`, `.github/workflows/ci.yml`.

## #21 macOS jobs on every pull request

Apple clang without OpenMP, Apple clang with Homebrew libomp and Homebrew GCC with OpenMP, all on ARM, on every pull request. Seven CI jobs in total since then.

Files: `.github/workflows/ci.yml`.

## #16 Block convolution engine

`SpectralModel` computes its history convolutions with `ModalConvolutionEngine`: five convolutions per mode in a rotated basis, evaluated in blocks of 16 steps with one vectorised sweep over the history per block, on the shared table of #4, one balanced parallel loop per push. Described in [design/convolution-engine.md](design/convolution-engine.md).

Measured, harness standard tier, `main` at `de76b0e` (this PR on top of #4 to #15) against upstream: 8.5x to 10.3x at 1 thread and 4.5x to 9.8x at 16 threads over the eight cases; peak RSS 0.69 to 0.88 of upstream on every case except `bimaterial_2d` (1.02). This was the first end-to-end gain; the changes before it were within noise end to end. Results: roundoff-level differences from upstream, largest 1.31e-12 of the field maximum over the harness cases and 4.1e-13 on the upstream tests; printed test output unchanged; restart files keep their format and load in both directions; results depend on the x86 instruction set at roundoff level.

Files: `src/modal_convolution_engine.{hh,cc}`, `src/spectral_model.{hh,cc}`, `src/spectral_model_inline_impl.hh`, `src/CMakeLists.txt`, `tests/unit/test_modal_convolution_engine.cc`, `tests/unit/test_spectral_model_convolutions.cc`, `docs/compatibility.md`.

## #18 Blocked row and column FFTs

On planes of at least $2^{16}$ points the 2D transforms are computed as 1D FFTW transforms over fixed blocks of 4 rows (8 when `nex` is odd) and then 8 columns, in the fork's own OpenMP loop. The blocks depend on the grid size only, so results cannot depend on the thread count. Lines and smaller grids, which include every upstream test, keep upstream's plan. FFTW's multi-threaded plans and `libfftw3_omp` are no longer used. Details in [design/fft.md](design/fft.md).

Measured, the four FFTs per step inside real time steps, `main` against the PR, 16 threads: 512x128 2.51 to 0.52 ms, 640x160 5.46 to 0.94 ms, 1000x1000 72.9 to 10.2 ms, 1024x1024 10.6 to 9.7 ms, 4096x4096 324 to 254 ms. At 1 thread the FFTs alone take 0.9% (1024x1024) to 2.5% (512x128) longer, 0.1 to 0.3% of a run, accepted as the price of thread-count independence. Results: bitwise identical to upstream's plan on 21 of 25 grids tested, at most 3e-16 of the largest value on 512x128, 768x128, 1024x64 and 4096x64; upstream tests bitwise.

Files: `src/crack_profile.{hh,cc}`, `src/CMakeLists.txt`, `tests/unit/test_crack_profile_fft.cc`, `docs/design/fft.md`, `docs/compatibility.md`, `README.md`.

## #19 Threads for the rest of the time step

After #12, #16 and #18 most of a step outside the convolutions still ran on one thread, and each serial loop had to fetch fields from the caches of the cores that had just written them: at 256x64 on 16 threads the serial parts took about 1.9 ms of a 2.1 ms step. The PR runs the displacement update, the jump fields, the velocity jumps, the stress normalisation with the load and the load setters on the threads, each thread on the same block of points as the interface laws; `computeStress` becomes one parallel region (traction spectra, the two backward FFTs side by side, then the points); the forward FFTs of the two sides run side by side when their plans are serial. One rule decides when a stage uses threads: four threads or more from 4096 points and 512 points per thread; on two or three threads only the transforms. #23 replaced this rule by one shared with the interface laws.

Measured, harness standard tier, `main` (with #18) and the PR in the same session, 16 threads: `asperity_3d` 256x64 1.51 to 0.80 s, `bimaterial_3d` 128x128 1.06 to 0.55 s, `rough_surface_3d` 256x256 15.8 to 9.6 s; at 4 threads `asperity_3d` 2.23 to 1.55 s; at 1 thread unchanged (4.17 against 4.13 s). The 2D cases run the same code as before (0.98x to 1.10x in that session). Results: bitwise identical to `main` at 1, 4 and 16 threads.

Files: `src/spectral_model.cc`, `tests/unit/test_spectral_model_threads.cc`.

## #17 Engine: block buffer, three-pass sweep, huge pages

The samples of the current block go into a buffer laid out mode after mode, moved into the rings at the next block start; partial sums are laid out by lane; the sweep reads each tile in three passes instead of five; kernel row pointers are looked up once; `madvise(MADV_HUGEPAGE)` on the engine arrays on Linux. Described in [design/convolution-engine.md](design/convolution-engine.md#the-block-buffer).

Measured, harness standard tier against `main` at `de76b0e` (another session in the same hour): `asperity_3d` 256x64 4.26 to 3.44 s at 1 thread (1.24x) and 1.54 to 1.47 s at 16 threads; `rough_surface_3d` 256x256 73.1 to 58.7 s at 1 thread and 23.0 to 21.6 s at 16; all 3D cases 1.04x to 1.24x; the 2D cases within 4% of `main` either way (`viscoelastic_2d` 0.96x to 0.98x at 4 to 16 threads). `madvise` alone: 3.41 to 3.49 s against 3.54 to 3.65 s at 1 thread (256x64). Peak RSS about 5% above #16 on the 3D cases (262 against 249 MiB on `asperity_3d`). Results: bitwise identical to `main` on all upstream test outputs and all harness fields.

Files: `src/modal_convolution_engine.{hh,cc}`, `src/spectral_model.cc`, `tests/unit/test_modal_convolution_engine.cc`.

## #23 One threading rule for the laws and the step

After #12 and #19 the cohesive law used threads from 4096 points on four threads or more while the loops of the step around it also required 512 points per thread, so at 4096 points on 16 threads the law ran on threads between serial loops, and on two or three threads the law stayed serial while the transforms did not. `src/point_threads.hh` now holds one rule for the cohesive laws and the step (from 8192 points on two or three threads, from 4096 on four or more), with the per-thread minimum (512 points) applied only when idle threads sleep, which the library reads from `OMP_WAIT_POLICY`, `GOMP_SPINCOUNT` and `KMP_BLOCKTIME` (see [compatibility.md](compatibility.md), #23). The decision and the block split live in a header that is not installed and are shared by `SpectralModel`, the cohesive laws and the rate and state law, which now splits its elements in the same blocks. The viscoelastic law, whose points cost about 270 ns, uses threads from 512 points; the rate and state law needs 64 elements per thread when threads sleep. The blocked forward FFT copies the spectrum on its own threads instead of serially after the transform.

Measured, harness standard tier, `main` with #17 and the PR in the same session: `viscoelastic_2d` 1.06 to 0.75 s at 16 threads and 1.41 to 1.22 s at 4; `rough_surface_3d` 256x256 8.52 to 6.01 s at 16 threads and 19.04 to 17.21 s at 4; `rate_state_3d` and `bimaterial_3d` 128x128 at 2 threads 2.26 to 1.92 s and 1.49 to 1.31 s; elsewhere the same code as before, within the drift of a session (eight interleaved runs show ties). With `OMP_WAIT_POLICY=passive` (not in the harness): `rate_state_2d` at 16 threads 6.23 to 2.67 s, at 8 threads 4.11 to 2.74 s. Tried and not kept: the energy integrators one per thread (saved 0.04 ms per step with spinning threads, cost 0.05 ms with sleeping ones), reading the FFT output in the engine without any copy (2 to 3% slower at 256x64), point loops and laws on threads below these sizes (slower under both policies). Results: bitwise identical to `main` at 1, 4 and 16 threads under both wait policies.

Files: `src/point_threads.hh`, `src/point_threads_internal.hh`, `src/spectral_model.cc`, `src/cohesive_law*`, `src/rate_and_state_law.{hh,cc}`, `src/interface_law.hh`, `src/crack_profile.{hh,cc}`, `src/CMakeLists.txt`, `tests/unit/test_interface_law_threads.cc`, `tests/unit/test_spectral_model_threads.cc`.

## #27 AVX-512 clone removed, CI under Intel SDE, more than 16 threads

The maintainers' nodes have AVX-512, so they would have run the sweep's `x86-64-v4` clone, which no machine of the project had executed. Under Intel SDE (as an Ice Lake and a Skylake server) and natively on a 4-core Intel Ice Lake cloud machine (Xeon Platinum 8375C), that clone gave the bits of the AVX2 clone on every test program (256 files), on field dumps of five harness cases and across restarts in both directions. It was 7 to 10% slower at 1 to 8 threads, because the clock dropped after 512-bit multiply-adds; the clone limited to 256-bit vectors tied the AVX2 clone ([the measurements](benchmark-tables.md#intel-ice-lake)). The PR removes the clone, so AVX-512 machines run the AVX2 clone. With it, `asperity_3d`, `rate_state_3d` and `rough_surface_3d` ran more than 10x faster than upstream on that machine at 1, 4 and 8 threads, where the AVX-512 clone had left the first two just under 10x on one thread.

- A CI job `avx512-sde` (`tools/check_instruction_sets.sh`) runs the library under SDE 9.58 as a Haswell and as an Ice Lake server and requires the same bits from both, with the `.verified` outputs.
- `tests/unit/test_large_teams.cc` compares the engine, the blocked FFT and the kernel table at 24 to 100 threads with one thread, bitwise, including teams larger than the items they share. Every test program and field dumps of four cases were also bitwise identical to one thread at 24, 32, 36, 64 and 72 threads under both wait policies (on 2 to 4 cores, so for correctness only), and ThreadSanitizer with Archer reported no race at 32 and 64 threads.
- `tools/compat/cross_restart.py` takes a launcher per build (`--upstream-launcher`, `--fork-launcher`), such as `sde64 -icx --`.
- Found by an instrumented build: each engine first writes its arrays with its own work split over the whole team, while the pushes split both engines together, so 50% of the engine memory is first written by the other half of the team at 16 to 72 threads. On two sockets with bound threads that half sits on the other socket. Placement was left as it is; #28 measured a fix on one socket ([design/convolution-engine.md](design/convolution-engine.md#known-limits)).

Results: bitwise identical to `main` (the AVX-512 clone gave the same bits).

Files: `src/modal_convolution_engine.cc`, `src/CMakeLists.txt`, `tests/unit/test_large_teams.cc`, `tools/check_instruction_sets.sh`, `tools/compat/cross_restart.py`, `.github/workflows/ci.yml`, `docs/design/convolution-engine.md`.

## #24 Engine: zero inputs skipped in the sweep, uT pass over all lanes

The sweep skips the passes of an input of the convolutions (uL, u2, uT) that has been exactly zero in every sample so far: u3 in an in-plane 2D run (the H33 pass), u2 with the rate and state law, which never sets the normal velocities (the H12 and H22 passes of u2, two of the five products). Skipping gives the same bits because a sum of zero terms that starts at +0 is +0, with finite kernel values. The threads of a push check the entries they store, inline and only for the inputs still flagged; a restart sets the flags by a scan of the rings over the modes on the threads. The tail of the sweep and the lane completion add the zero terms as before. The uT pass, which has one kernel, runs over the 16 lanes of a block at once instead of two groups of 8, so that enough vector sums are in flight. Described in [design/convolution-engine.md](design/convolution-engine.md#inputs-that-are-exactly-zero).

Measured, harness standard tier against `main` at `e4cfadc` (five interleaved repetitions, same session): `rate_state_2d` 3.83 to 2.81 s at 1 thread (1.36x), `bimaterial_2d` 3.81 to 3.29 s (1.16x), `asperity_3d` 3.40 to 3.13 s, `rate_state_3d` 3.39 to 3.07 s; `viscoelastic_2d`, which has no zero input, 1.02x from the uT pass; the other rows 0.99x to 1.06x. Against `main` at `c41f402` with the final code, 20 and 15 interleaved runs in two batches: `rate_state_2d` 1.335 to 1.261 s and 1.347 to 1.295 s at 16 threads, 1.569 to 1.464 s and 1.571 to 1.483 s at 8, `viscoelastic_2d` 0.709 to 0.697 s and 0.713 to 0.706 s at 16 (not significant). `rough_surface_3d` (no zero input) at 256x256 and 512x512, 1 to 16 threads: within 2% of `main`, mostly faster. Tried and not kept: skipping in the lane completion as well (a test per term cost its vectorisation, 5 to 9% at 8 and 16 threads on the 2D cases), checking the new samples of all modes on one thread before each push (a serial pass over the modes on every push with the rate and state law), the check as an out-of-line member testing all three inputs (on the critical path of `rate_state_2d` at 16 threads, where the pushes between block starts run on one thread; a review measured +3.5% there). Results: bitwise identical to `main` on all upstream test outputs at 1 and 4 threads and all harness fields.

Files: `src/modal_convolution_engine.{hh,cc}`, `tests/unit/test_modal_convolution_engine.cc`.

## #29 Two upstream tests that share a file

`test_constant_speed_writing_time_ctrl` and `test_constant_speed_writing_space_ctrl` both write and then read `./test_time_loading_file.txt` in the same build directory. Under parallel ctest one could read the other's file and fail against its reference, which happened once in CI on #24. The two tests now share a ctest `RESOURCE_LOCK`; the test sources and reference files are unchanged. This is bug 9 in [upstream-bugs.md](upstream-bugs.md#9-two-tests-share-one-file).

Files: `tests/cst_speed/CMakeLists.txt`.

## #28 Measurements at 16 to 64 threads

Upstream and `main` at `5ae6f6c` on a shared 96-core AMD EPYC 9654 with four NUMA nodes, in pinned containers: 11x to 12x faster at 16, 32 and 64 threads on `rough_surface_3d` 1024x1024, the fork's scaling curve and profiles, NUMA placements, the huge-page cost on fragmented memory, the AVX-512 clone on Zen 4 and a GCC 11 build. No change to `src/`, `tests/` or `docs/`. Summary in [benchmarks.md](benchmarks.md#16-to-64-threads-on-a-96-core-server), full record in [../benchmarks/results/many-threads-epyc9654.md](../benchmarks/results/many-threads-epyc9654.md). Its findings led to #30 and to the advice to bind threads.

Files: `benchmarks/many_threads/*`, `benchmarks/results/many-threads-epyc9654.md`.

## #30 Switch for huge pages, AVX2 sweep with GCC 11

The `madvise(MADV_HUGEPAGE)` hint of #17 stays on by default; `CRACKLET_HUGE_PAGES=0` turns it off. On a shared 96-core server with fragmented memory the hint made every first write in the engine arrays try compaction, which added 12 to 15 s of set-up to a `rough_surface_3d` 1024x1024 run at 16 and at 64 threads ([figure](../benchmarks/results/many-threads-epyc9654.md#huge-pages)). On the benchmark machine, where huge pages are available, turning the hint off cost 4 to 22% in the time loop instead; [design/convolution-engine.md](design/convolution-engine.md#known-limits) gives both measurements. A one-time set-up cost against a gain in every step: the default serves long runs, the switch short runs on long-running machines. Advising the arrays after their first write gained nothing and was not kept.

GCC 11 cannot dispatch `target_clones` on `arch=x86-64-v3`, so its builds ran the baseline sweep (7 to 8% slower in the time loop at 16 threads on the EPYC 9654). When that probe fails, the sweep is built as two `target` versions, `default` and `avx2,fma`, with the same body; GCC 12 and newer and clang keep `target_clones`. The GCC 11 version gives the bits of GCC 13's `x86-64-v3` clone (256 test files and three field dumps byte-identical, natively on an AMD EPYC Milan and under Intel SDE as Haswell and Ice Lake server). The SDE CI job runs a GCC 11 build too. Described in [design/convolution-engine.md](design/convolution-engine.md#vectorisation-without-intrinsics), with the advice for many-core and multi-socket nodes in its threads section.

Files: `src/modal_convolution_engine.{hh,cc}`, `src/CMakeLists.txt`, `tools/check_instruction_sets.sh`, `.github/workflows/ci.yml`.

## #26 The production cases and a cluster job script

The two programs the maintainers named, `examples/005_friction/mode_II_slip_weakening.cc` and `mode_II_rate_and_state.cc`, as benchmark cases in 2D and as 3D analogues with full histories, tcut 100 and beta 0.2 (`mode2_slip_weakening_2d`, `_3d`, `mode2_rate_state_2d`, `_3d`); their upstream baseline in all three tiers (3.3 hours of machine time); the wall time of the last fifth of the steps in the cases and a speedup for it in `compare.py`; `run.py --grid` for sizes outside the tiers; and `benchmarks/cluster/bench_node.sh`, which builds both codes on a cluster node and times them at 16, 32 and 64 threads with several placements, with defaults for the maintainers' cluster. The review found that `run.py` loaded the OpenMP runtime into its own process to read library versions; with `OMP_PROC_BIND` exported, every case it started then inherited a one-core affinity mask. `run.py` now reads the versions in a child process and starts every case with the affinity it had at start-up, and `selftest_run.py` checks that in CI.

Measured, upstream and the fork in one session: every 3D row 10.1x to 23.8x, whole run and last fifth; the 2D rows below 10x from 4 or 8 threads up. Peak memory 0.75 of upstream per grid point, so 4096x4096 needs the 64-core request with either code. Details in [benchmark-tables.md](benchmark-tables.md#the-production-cases-measured-in-26).

Files: `benchmarks/cases/mode2_*.cc`, `benchmarks/cases/bench_common.hh`, `benchmarks/cases/CMakeLists.txt`, `benchmarks/run.py`, `benchmarks/compare.py`, `benchmarks/selftest_compare.py`, `benchmarks/selftest_run.py`, `benchmarks/results/*`, `benchmarks/cluster/*`, `benchmarks/README.md`, `.github/workflows/ci.yml`.

## Second phase: 2 and 3 December

The second phase asked for faster CI, a search for bugs, cleaner code and documentation with fewer numbers, under the rules of the first: the same bits for a refactor, no slower step, no extra memory, the same API and files. Merge times are UTC. A pull request labelled "bitwise" below gave the same bytes as the `main` it started from on every test program (`tools/compare_test_outputs.sh` at 1 and 4 threads, Linux x86-64, GCC 13.3), and, where it touched the time step, on the field dumps of the benchmark standard tier.

| PR | merged | change | kind | effect on results |
|---|---|---|---|---|
| [#31](https://github.com/thomas0903/cracklet-fast/pull/31) | 2 Dec 20:15 | Documentation of the first phase | docs | none |
| [#32](https://github.com/thomas0903/cracklet-fast/pull/32) | 23:23 | Stale comments, unused includes, two upstream one-liners | readability, fix | bitwise |
| [#33](https://github.com/thomas0903/cracklet-fast/pull/33) | 23:23 | Compat tool in one function per kind of declaration | tools | none |
| [#34](https://github.com/thomas0903/cracklet-fast/pull/34) | 23:26 | Results as figures, full tables on a reference page | docs | none |
| [#35](https://github.com/thomas0903/cracklet-fast/pull/35) | 23:28 | Engine: names for the inputs, true comments | readability | bitwise, same sweep code |
| [#37](https://github.com/thomas0903/cracklet-fast/pull/37) | 23:39 | Threading rule in a design note | readability | bitwise |
| [#39](https://github.com/thomas0903/cracklet-fast/pull/39) | 23:42 | Sweep-version detection in a CMake module, `CRACKLET_SWEEP_VERSIONS` | build | bitwise |
| [#38](https://github.com/thomas0903/cracklet-fast/pull/38) | 23:43 | `tools/compare_test_outputs.sh` | tools | none |
| [#46](https://github.com/thomas0903/cracklet-fast/pull/46) | 3 Dec 00:17 | `setV0` past the end of `V_0`; 2D-to-3D restart of `V_0` | fix (upstream) | changed only where the bugs were |
| [#36](https://github.com/thomas0903/cracklet-fast/pull/36) | 01:13 | CI: every test sanitized, in four shards | CI | none |
| [#41](https://github.com/thomas0903/cracklet-fast/pull/41) | 01:46 | `computeStress` inside a caller's parallel region; destruction before `initModel` | fix | bitwise from serial code |
| [#43](https://github.com/thomas0903/cracklet-fast/pull/43) | 02:23 | History lengths bounded before the conversion to `UInt` | fix (upstream) | bitwise |
| [#44](https://github.com/thomas0903/cracklet-fast/pull/44) | 03:07 | Kernel file bound, tip search, field restart I/O | fix (upstream) | bitwise |
| [#47](https://github.com/thomas0903/cracklet-fast/pull/47) | 03:13 | Harness: failures survive a resume, the loaded library recorded | benchmarks | none |
| [#48](https://github.com/thomas0903/cracklet-fast/pull/48) | 03:19 | Harness: `run.py` in named steps | benchmarks | none |
| [#49](https://github.com/thomas0903/cracklet-fast/pull/49) | 03:24 | `PointsDumper` subscript past the end; `CrackProfile` destructor | fix | bitwise |
| [#51](https://github.com/thomas0903/cracklet-fast/pull/51) | 03:33 | CI: sanitizer jobs with the standard library's assertions | CI | none |
| [#40](https://github.com/thomas0903/cracklet-fast/pull/40) | 03:40 | User contact laws see this step's velocities, as upstream | fix | bitwise for the built-in laws |
| [#54](https://github.com/thomas0903/cracklet-fast/pull/54) | 03:52 | How the fork got faster, in plain words | docs | none |
| [#45](https://github.com/thomas0903/cracklet-fast/pull/45) | 04:14 | Cluster script: rebuilds, memory request, failures kept | benchmarks | none |
| [#42](https://github.com/thomas0903/cracklet-fast/pull/42) | 04:29 | Build system fixes | build, fix (upstream) | bitwise in Release |
| [#50](https://github.com/thomas0903/cracklet-fast/pull/50) | 05:14 | `SpectralModel` set-up in named steps; kernel file name fix | readability, fix (upstream) | bitwise |
| [#52](https://github.com/thomas0903/cracklet-fast/pull/52) | 05:19 | Rate and state law: threshold out of the header, one Newton solver | readability | bitwise |

## Readability: #32, #35, #37, #50, #52, #33

Each of these reorganises code without changing what it computes. Each was bitwise; where the time step was touched, the PR compared the machine code of the hot functions with `main`, and timed the cases when that code differed.

- [#32](https://github.com/thomas0903/cracklet-fast/pull/32): comments and includes that pointed at things no longer there; `Dumper::dump<Bed>()`, `PointsDumper::dump_text` and `dump_binary` marked as kept for upstream's API. Two upstream one-liners in their own commits: a `memcpy` of an array onto itself removed from `CohesiveLawViscoelastic::initPowerLawFormulation`, and an include guard for `spectral_convolution_manager.hh`.
- [#35](https://github.com/thomas0903/cracklet-fast/pull/35): the engine names its three inputs (`_uL`, `_u2`, `_uT`) instead of using indices, says why uT is computed in two forms that must both stay (they round differently under multiply-add contraction), and points to the design note instead of carrying measurements. The sweep in both versions, `pushMode`, `sweepPastSamples` and `completeLane` compile to the same instructions as on `main`.
- [#37](https://github.com/thomas0903/cracklet-fast/pull/37): [design/threading.md](design/threading.md) collects the threading rule, the thresholds and the measurements behind them; the installed headers lose their measurement tables, and a protected static of the viscoelastic law moves into its `.cc`.
- [#50](https://github.com/thomas0903/cracklet-fast/pull/50): `SpectralModel`'s set-up of the convolutions in named steps (`initConvolutionEngines`, `kernelFileName`, `loadKernelFunctors`), file-local helpers in an anonymous namespace, true comments on threads, a name for the work per mode of the traction spectra; the memory estimate runs only in a blank run, so a normal set-up no longer lays out the kernel table twice. On the way it fixes an upstream bug: a bottom side whose Poisson ratio prints fewer digits than the top one asked for another ratio's kernel files. A test writes kernel files for 0.05 to check it. `computeStress` compiled slightly differently, so the PR timed three cases against `main`: within the 2% noise of the machine.
- [#52](https://github.com/thomas0903/cracklet-fast/pull/52): the rate and state law's thread threshold leaves the installed header; one step limiter and one Newton solver, a member template on the type of the state (`Real` in the predictor, `long double` in the interface update, as upstream), replace two 90-line copies; a new test makes the threaded predictor's results count. Error messages are unchanged word for word. The PR's timings against `main` are in its description.
- [#33](https://github.com/thomas0903/cracklet-fast/pull/33): `tools/compat/cpp_api.py` in one function per kind of declaration; it reproduces the upstream snapshot and the probe byte for byte.

Files: `src/` files named above, `tests/unit/test_spectral_model_kernel_files.cc`, `tests/unit/test_interface_law_threads.cc`, `tools/compat/cpp_api.py`, `docs/design/threading.md`.

## Tools and CI: #38, #39, #36, #51

- [#38](https://github.com/thomas0903/cracklet-fast/pull/38) adds `tools/compare_test_outputs.sh`, the comparison that defines "bitwise" on this page: every C++ test program of two builds, stdout, stderr, exit status and every file written, byte for byte, on Linux and macOS ([tools/README.md](../tools/README.md)). Checked by a deliberate one-constant change (DIFFERENT, 41 files named), a crash and a hang.
- [#39](https://github.com/thomas0903/cracklet-fast/pull/39) moves the detection of the sweep versions into `cmake/cRackletSweepVersions.cmake` and adds the option `CRACKLET_SWEEP_VERSIONS` (default `ON`; `OFF` builds the baseline sweep only). The configure output and every compile command are identical to `main`'s with GCC 13, GCC 11, clang and Apple clang.
- [#36](https://github.com/thomas0903/cracklet-fast/pull/36) runs the sanitizers in four shards so that every pull request sanitizes every test (six were skipped before), speeds up the macOS and SDE steps, and skips documentation-only pull requests. Twelve checks since then.
- [#51](https://github.com/thomas0903/cracklet-fast/pull/51) builds the sanitizer jobs with `-D_GLIBCXX_ASSERTIONS`, which catches an index past the end of a vector that the sanitizers do not see (the `PointsDumper` bug of #49).

Files: `tools/compare_test_outputs.sh`, `tools/README.md`, `cmake/cRackletSweepVersions.cmake`, `src/CMakeLists.txt`, `.github/workflows/ci.yml`, `tools/check_instruction_sets.sh`.

## #46 `setV0` and the 2D-to-3D restart of `V_0`

Two upstream bugs in `RateAndStateLaw`. `setV0` looped over three directions into an array of two values per element, reading and writing past the end; it now takes exactly the two shear components and rejects any other length. A 2D-to-3D restart gave every 3D row the first half of the 2D row's `V_0` twice; it now passes the right count. For a user: `setV0` with two values sets them on every element, a three-value call stops with a message, and a non-uniform `V_0` survives a 2D-to-3D restart. Checked by four new tests, which fail on `main` under AddressSanitizer; bitwise otherwise, and `cross_restart.py` against upstream gives the same per-check results as `main`.

Files: `src/rate_and_state_law.{hh,cc}`, `tests/unit/test_rate_and_state_v0.cc`.

## #41 Stress inside a caller's parallel region, destruction before `initModel`

`computeStress()` called by one thread of a parallel region of the caller computed only that thread's share of the traction spectrum on small grids (since #19), so every stress value was wrong; the spectrum loop now takes its mode range as arguments. A model on which `initModel` was never called crashed when destroyed (upstream bug, also from Python). For a user: both work. The repository's programs call the time step from serial code and keep their bits; the disassembly of the traction loop is identical. New tests fail on `main` and pass here.

Files: `src/spectral_model.{hh,cc}`, `tests/unit/test_spectral_model_edge_cases.cc`, `tests/python_interface/test_pybind_3d.py`.

## #43 History lengths bounded before the conversion to `UInt`

Upstream's `(UInt)(time_cut/(dx*modal_number))` is undefined behaviour for a quotient of 2^32 or more, NaN or -1 or less; the fork now bounds the length by the number of time steps first and stops with a message on a NaN, infinite or negative quotient. No real run reaches such a quotient today. Checked against upstream's expression on about 600 000 inputs where it is defined; the time-step code compiles to the same instructions.

Files: `src/modal_convolution_engine.{hh,cc}`, `tests/unit/test_modal_convolution_engine.cc`.

## #44 Kernel file bound, tip search, field restart I/O

Three upstream defects. A cut-off time longer than the kernel files cover now stops at set-up with a message (it read past the samples). The tip searches no longer read the point after the row. Field restart files that cannot be written, or are too short, now stop with a message. For a user: runs with a cut-off of 100 or less, the shipped files' limit, behave as before. New tests for each; bitwise on every test program, and the disassembly of the kernel evaluation and table fill is unchanged.

Files: `src/convolution_manager.{hh,cc}`, `src/preintegrated_kernels.{hh,cc}`, `src/data_register.cc`, `tests/unit/test_kernel_file_cut_off.cc`, `tests/unit/test_tip_position.cc`, `tests/unit/test_restart_file_errors.cc`.

## #49 `PointsDumper` subscript, `CrackProfile` destructor

Fixes of code this fork wrote, found by an outside review. A `PointsDumper` whose last field was empty formed `&v[v.size()]`, which a standard library with bounds checks stops on. `CrackProfile`'s destructor did not release the FFT set-up, so a profile destroyed without `finalizeFFT` leaked its plans and kept `fftw_cleanup` from ever running again; `initFFT` on the only live set-up called `fftw_cleanup`. For a user: the files are the same bytes; a host program's own FFTW plans are no longer invalidated by `initFFT`, and are lost, as with upstream, when the last cRacklet profile with FFTs goes, now also by destruction. [design/fft.md](design/fft.md#buffers) documents the buffers. Checked with the standard library's assertions, AddressSanitizer and LeakSanitizer, and the field dumps of the standard tier.

Files: `src/crack_profile.{hh,cc}`, `src/data_dumper*`, `tests/unit/test_crack_profile_fft.cc`, `tests/unit/test_data_dumper_output.cc`, `docs/design/fft.md`.

## #40 User contact laws see this step's velocities

Since #7 a contact law of a user's type read the previous step's velocities at the points not visited yet, and was called in another order in 3D. The fork again sets the stuck velocities of every point first and visits the points in upstream's order for such a law; the built-in contact laws keep the fused loop. The extension contract is now one comment above `CohesiveLaw::updateInterfaceConditions`. For a user: a contact law of their own sees what upstream showed it, with one remaining difference for a law that writes other points' fields ([compatibility.md](compatibility.md#interface-laws-and-user-code)). A probe built against upstream, `main` and the PR printed every velocity seen at every call: the PR was byte-identical to upstream. Built-in laws bitwise; three cases timed against `main` within noise.

Files: `src/cohesive_law.cc`, `src/cohesive_law_viscoelastic.cc`, `src/contact_law.hh`, `tests/unit/test_contact_law_view.cc`.

## #42 Build system

Fixes from an audit of the build: a configure without a build type builds Release (upstream's plain `cmake ..` had no optimisation); user and parent-project flags are kept; `-DFORCE_COLORED_OUTPUT=ON` configures; the CMake minimum is what the build needs; the release information holds no credentials and is regenerated at each build; GoogleTest comes from an installed package or one download with a hash check; `tools/compat/run_examples.sh` can fail. For a user: [compatibility.md](compatibility.md#build-system). The compile commands of every CI configuration are identical to `main`'s, and the test outputs bitwise. A cost: any commit or edit of a tracked file now relinks the library and its programs.

Files: `CMakeLists.txt`, `cmake/cRackletExtraCompilationProfiles.cmake`, `cmake/cRackletTools.cmake`, `get_release_info.sh`, `tests/unit/CMakeLists.txt`, `benchmarks/run.py`, `tools/compat/run_examples.sh`, `README.md`.

## Benchmarks and cluster script: #47, #48, #45

- [#47](https://github.com/thomas0903/cracklet-fast/pull/47): a failure stays on record across `run.py --resume`; each self-test check asserts the reason it provokes; the `libcRacklet` the cases loaded and the `CRACKLET_*` variables are recorded, and `compare.py` refuses a set whose cases loaded another library through the environment. Every fix comes with a check that fails on the code before it.
- [#48](https://github.com/thomas0903/cracklet-fast/pull/48): `run.py`'s `main` in named steps and one measurement function shared with `many_threads/pair_run.py`; same command line and same `results.json`.
- [#45](https://github.com/thomas0903/cracklet-fast/pull/45): `benchmarks/cluster/bench_node.sh` rebuilds when the commit or settings change, is pinned to the tag `cluster-run-1`, asks the scheduler before submitting, estimates the time from a model that fits the measured upstream rows, keeps failures across jobs and packs the results into one archive. It has never run under SLURM.

Files: `benchmarks/`.

## Documentation: #31, #34, #54

[#31](https://github.com/thomas0903/cracklet-fast/pull/31) wrote the documentation of the first phase around the production cases; [#34](https://github.com/thomas0903/cracklet-fast/pull/34) replaced walls of numbers by figures drawn from small data files (`docs/figures/`) and moved every table to [benchmark-tables.md](benchmark-tables.md); [#54](https://github.com/thomas0903/cracklet-fast/pull/54) added [how-it-got-faster.md](how-it-got-faster.md), the plain-language explanation.

## #67 One engine for identical materials

A model with the same material on both sides keeps one convolution engine while the bottom side moves as the mirror image of the top side (displacements along the interface with the opposite sign, the normal one the same), which the rate and state law always does. At every push the bottom spectrum is compared with the mirror image of the top one, value by value with +0 and −0 counted equal; while it is one, the bottom traction takes the mirror image of the top convolutions, and at the first push where it is not the bottom side gets an engine holding the mirror image of the top history. Restart files are those of two engines up to the signs of a few exact zeros. [design/convolution-engine.md](design/convolution-engine.md#one-engine-for-identical-materials) explains why the mirror image is exact, why the signs of zeros change nothing, and why the cohesive laws do not qualify.

For a user: the homogeneous rate-and-state cases need about half the memory (0.54 of `main` at 256x256, 512x512 and 1024x1024), which projects the 4096x4096 production case from about 283 GB to about 152 GB, inside a 32-core request; a 3D step takes 0.72 to 0.89 of the time of `main`. Results, test outputs and field dumps are bitwise those of `main`, and restart files differ only in the signs of some exact zeros; cohesive and bimaterial cases run the same instructions within 0.01%. The pull request has the measurements.

Files: `src/modal_convolution_engine.{hh,cc}`, `src/spectral_model.{hh,cc}`, `tests/unit/test_modal_convolution_engine.cc`, `tests/unit/test_spectral_model_mirror.cc`, `docs/`.

## Where the time goes in one step

3D asperity case at 256x64. The sources differ in run length and state of the code, as noted per column; nobody has profiled the final state stage by stage yet.

| stage | upstream, 1 thread (a) | fork with #16, 1 thread (b) | upstream, 16 threads (c) | fork, 16 threads (d) |
|---|---|---|---|---|
| history convolutions | 85.1% | block sweep 44%, pushes and lane completion 29.5% | 38.5% | engine on threads |
| kernel pre-integration | 5.1% (Bessel $J_1$ 3.9%, `sincos` 1.2%) | 3.3% | serial | in parallel, per block |
| storing samples (`storeFields`) | 2.0% | in the 29.5% above | serial | on threads |
| traction assembly | 1.0% | 3.6% | serial | on threads |
| FFTs | negligible | 6% | FFTW threaded plans | side by side (#19) or blocked (#18) |
| interface law | about 0.9% | 4.6% | serial | on threads (#12) |
| jump fields, displacement update, normalisation | about 1.9% | jump fields 2.4% | serial | on threads (#19) |
| threads waiting | | | 56% (51.9% + 4.3% in libgomp) | |
| wall time per step | 62.7 ms | 6.8 ms | 15.6 ms | 1.33 ms |

(a) `perf`, 300 steps, upstream; law and spatial-field shares from the profiles in #7 and #6 (600 steps). Wall time per step: the project baseline, 37.6 s for 600 steps.
(b) `perf` by the second reviewer of #16, on the engine branch with #12 and #15 merged (run length not recorded); the review also lists 3.8% "kernel time" without saying whether it means the operating system kernel or the convolution kernels. Wall time per step from its 4.09 s run. With #17, `pushMode` and `completeLane` went from 1.13 s to 0.69 s per run and the run took 3.44 s, 5.7 ms per step (harness); not profiled by stage.
(c) `perf` at 16 threads, upstream; 9.33 s for 600 steps.
(d) Not profiled by stage. Before #19 about 1.9 ms of a 2.1 ms step ran serially outside the engine; with #19 the median step takes 0.92 ms (the transforms of the two sides side by side) and the whole run 0.80 s, 1.33 ms per step including set-up (#19's harness run, without #17). What stays serial: the energy integrators (about 40 µs per step) and the copy of the spectrum in `CrackProfile::stridedFFT`.

Later profiles cover other cases and machines, so they are not columns of this table. On the 96-core server at 16 to 64 threads, the sweep and the in-block pushes each took about 15 to 20% of the samples, and page faults in the operating system kernel more than a quarter at 32 and 64 threads (#28, [the profile table](../benchmarks/results/many-threads-epyc9654.md#profiles-at-16-32-and-64-threads)). At 1024x1024 on the benchmark machine at 16 threads the slip-weakening production case spent about half of its samples in the lane completion and the sweep (#26, [details](benchmark-tables.md#results-large-and-xlarge-tiers)). On one thread the 2D cases spend about two thirds of their solve time in the sweep; the interface law is next for `rate_state_2d` and `viscoelastic_2d` (0.69 s and 0.64 s), only 1.2x and 1.4x faster than upstream's (#24).
