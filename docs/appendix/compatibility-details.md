# Compatibility details

This page lists, by topic, every difference a user can observe between this fork and upstream cRacklet at commit `64520a3cec59c8c3db0bd5d5636395d969005c71`, and how it was checked; [changes.md](../changes.md) gives the main points. The counts were made on 4 December 2026 for `main` at the tag `code-slimmed`, on Linux x86-64 with GCC 13.3, Release with OpenMP. The earlier page, with the history of each difference by pull request of the fork, is at the tag [`pre-slim`](https://github.com/thomas0903/cracklet-fast/blob/pre-slim/docs/compatibility.md); several of its statements describe code that has since been removed.

## Summary

| Area | Result |
|---|---|
| C++ API, source level | Compatible: every public and protected entity of the upstream headers, unchanged. 18 additions. |
| C++ ABI | Not compatible. Four classes changed size and two have new virtual functions. Code compiled against upstream must be recompiled. |
| Installed package | The same 40 files as upstream. Targets that link the exported library are compiled with OpenMP in a multi-threaded build. |
| Build | Release by default; user flags kept; release information without credentials. |
| Python module | The same names and signatures. `CrackProfile.__call__` raises `IndexError` outside the profile. |
| Restart files | Same format; load in both directions, also 2D into 3D. Values differ at roundoff level. Wrong sizes are errors. |
| Output files | Same formats. Values differ at roundoff level. A points dumper writes values upstream dropped on some grid sizes. |
| Results | Upstream's within roundoff, independent of the thread count, dependent at roundoff level on AVX2. |
| Memory | Less than upstream; one convolution engine for identical materials while the sides mirror each other. |
| Upstream tests and examples | Tests pass unchanged. Examples write the same files, except where noted. One stops compiling with OpenMP. |

## How it was checked

The scripts are in `tools/compat/`; [tests/compat/README.md](../../tests/compat/README.md) describes them and the ctest guards built on them.

- C++ API: `cpp_api.py dump` parses the installed headers with libclang, one line per declaration with access, qualifiers, default arguments and canonical types, and `cpp_api.py diff` compares the dump with the upstream snapshot `tests/compat/upstream_cpp_api.txt`. The guards `compat_api_surface` and `compat_api_defaults` run in CI.
- C++ ABI: `nm -C -D --defined-only` on both libraries, and the size of every class of the snapshot, printed by the program `cpp_api.py sizes` writes, compiled against each tree.
- Installed package: `cmake --install` of both builds, and `check_installed_package.sh`, which CI runs.
- Python: the guard `compat_python_surface` compares the module with `tests/compat/upstream_python_api.txt`.
- Restart and output files: `cross_restart.py`, see [Restart files](#restart-files).
- Examples: `run_examples.sh`, see [Upstream tests and examples](#upstream-tests-and-examples).

## C++ API

Nothing was removed and no signature changed. `cpp_api.py diff` finds 0 removed, 0 changed and 18 added entries:

| Added | Where |
|---|---|
| Copy and move constructors, copy and move assignments | `CrackProfile` |
| `void backwardFFT()`, `Real * getSpectrum()`, `bool usesBlockedFFT() const` | `CrackProfile` |
| `bool coversTau(Real) const` | `ConvolutionManager::KernelFunctor` |
| Protected virtual `updateStrengthOfPoints`, `computeVelocitiesOfPoints`, `pointLoopThreshold`; protected `canUpdatePointsConcurrently`, `hasBuiltInContactLaw` and the member template `velocityLoop<Law>` | `CohesiveLaw` |
| Overrides of the three virtual functions above | `CohesiveLawViscoelastic` |
| The include guard `__SPECTRAL_CONVOLUTION_MANAGER__` | `spectral_convolution_manager.hh` |

The tool does not list two more names: `spectral_model.hh` declares `class ModalConvolutionEngine;` in the global namespace, and `SpectralModel` a friend class `SpectralModelTestAccess` for the unit tests. The additions are source compatible except in unlikely cases:

- User code that defines a global name `ModalConvolutionEngine`, or the macro `__SPECTRAL_CONVOLUTION_MANAGER__`, would no longer compile or would skip that header.
- A user subclass of `CohesiveLaw` that declares a member with one of the new names hides or overrides it. In particular `updateCohesiveLaw` now calls the virtual `updateStrengthOfPoints`, so a user override of that name would be called.
- A copy of a `CrackProfile` gets the values and the shape but no FFT set-up; a transform on the copy before its own `initFFT` stops with an error. Upstream's implicit copy shared the buffer and the plans of the original.

The headers of the fork's new code, `modal_convolution_engine.hh` and `point_threads.hh`, are not installed, and no installed header includes them.

## C++ ABI

User code compiled against upstream's headers must be recompiled before it links against this library. Four of the 35 classes and template instances of the upstream snapshot changed size (x86-64, GCC 13.3; every alignment is unchanged):

| Class | Upstream (bytes) | Fork | Cause |
|---|---:|---:|---|
| `CrackProfile` | 72 | 96 | the plans of the blocked FFTs |
| `InterfaceFields` | 128 | 152 | holds `CrackProfile`s |
| `RateAndStateLaw` | 352 | 376 | the state variables of the step being computed, committed once every element succeeded |
| `SpectralModel` | 704 | 696 | two convolution engines and the mode directions in place of upstream's convolution managers and nine convolution arrays |

`CohesiveLaw` and `CohesiveLawViscoelastic` have three more virtual functions, so their vtables differ: code that derives from them still compiles, and a binary built against the upstream header must be rebuilt. `CohesiveFormulation` and the formulations are unchanged.

Exported symbols. Of upstream's exports, `SpectralModel::~SpectralModel()` is now a strong symbol instead of a weak one, the private `initConvolutionManagers(bool)` is now `initConvolutionEngines(bool)`, and four are no longer emitted: the private template `SpectralModel::computeConvolutions<2>`, the weak symbol of the inline `CohesiveLaw::computeShearVelocities`, one standard library template instance, and `Interfacer<_linear_coupled_cohesive>::createIncohIntfc()`, a specialization defined in a header and now `inline` so that two source files can include it. The 67 symbols that only the fork exports belong to the convolution engine, the kernel table, the new methods and template instances.

## Installed package

`cmake --install` gives the same 40 files for both builds: 29 headers, the library, the Python module, `cRackletConfig.cmake`, the target files, `cRackletSimulationMacros.cmake`, `cRackletTests.cmake`, `cRackletTools.cmake` and the find modules. The package differs in how OpenMP reaches downstream targets:

| | Upstream | Fork |
|---|---|---|
| `cRackletConfig.cmake` | no dependency | `find_dependency(OpenMP COMPONENTS CXX)` in a multi-threaded build |
| link interface of `cRacklet` | `-fopenmp` and `libfftw3_omp` | `OpenMP::OpenMP_CXX`, no `libfftw3_omp` |
| compile interface of `cRacklet` | nothing | the OpenMP compile flags, through `OpenMP::OpenMP_CXX` |

`find_dependency` asks for the C++ component only, so a downstream project that enables C or Fortran does not need OpenMP for them; it needs CMake to find OpenMP for C++. The compile definitions `CRACKLET_USE_OPENMP` and `CRACKLET_SINGLE_PRECISION_HISTORY` are not exported. `CRACKLET_USE_OPENMP` is defined for the targets of cRacklet's own build tree, as upstream does, and no header uses it.

A downstream project with `find_package(cRacklet)` and `add_cracklet_simulation()` builds against the install tree and the build tree; with `NU_TOP` only against the build tree, with both codes, because the kernel files are never installed.

## Build system

- Build type. A new build directory configured without `CMAKE_BUILD_TYPE` (on the command line, or in the environment with CMake 3.22 and newer) builds Release and says so, when cRacklet is the top-level project and the generator has one configuration. Upstream's plain `cmake ..` built without optimisation, with results that differ at roundoff level.
- Flags. The Release flags are upstream's `-O3 -DNDEBUG -DAKANTU_NDEBUG` plus `-fno-math-errno` with GCC and Clang, which lets the compiler vectorise loops that call `sqrt` or `exp` and changes no result (cRacklet never reads `errno`). A value given in `CMAKE_CXX_FLAGS_RELEASE` replaces cRacklet's flags, with `-fno-math-errno` appended. The flags are no longer forced into the cache, so a parent project that adds cRacklet with `add_subdirectory` keeps its own.
- The file of the convolution engine is compiled with `-fopenmp-simd` where the compiler accepts it, so its `omp simd` loop is vectorised also without OpenMP threads.
- The main loop of the convolutions is compiled for baseline x86-64 and for x86-64-v3 (AVX2 and FMA) with `target_clones`, where a configure check (`CRACKLET_HAVE_TARGET_CLONES`) finds that the compiler and the linker accept it: on x86-64 ELF systems, with GCC 12 and newer but not GCC 11. The configure step says which versions are built. `-DCRACKLET_HAVE_TARGET_CLONES=OFF` builds the baseline version only. ThreadSanitizer builds need it, because the resolver that picks the version crashes at load under the sanitizer.
- Options. `CRACKLET_SINGLE_PRECISION_HISTORY` (default `OFF`, see [Single-precision history](#single-precision-history)); `CRACKLET_BENCHMARKS` (default `OFF`) builds the benchmark cases of `benchmarks/`; `CRACKLET_COMPATIBILITY_GUARDS` (default `ON` with the tests) registers the guards of `tests/compat/`. `-DFORCE_COLORED_OUTPUT=ON` configures; upstream called an undefined `add_flags`.
- CMake minimum: 3.11, where upstream declared 3.10, which drops a source property cRacklet uses without a word. The project that downloads pybind11 when none is installed declares 3.11 too; upstream's declared 3.1, which CMake 4 rejects. The fork's unit tests need CMake 3.18 and GoogleTest 1.10 or newer, installed or downloaded once from its release archive with a hash check.
- Release information in `Simulation_Summary.cra`. Commit messages with double quotes build, and the remote URL has no user name or password. The information is regenerated at every build, so it names the current commit; a new commit or an edit of a tracked file recompiles `release.cc` and relinks the library. Outside a git checkout of cRacklet the block holds no git information. Still written to every output folder, as upstream does: the host and path of the remote URL, the last commit with the names and email addresses of its author and committer, and `git status -uno`.
- Test driver. `cmake/diff.sh` fails a test on a non-zero exit status as well as on an output difference, and a test without a reference file must exit with 0; upstream only compared standard output. Two upstream tests that write the same file share a ctest `RESOURCE_LOCK`.

## OpenMP flags reach user code

Upstream added `-fopenmp` to the compile flags of the library sources only, and to the link flags of everything that links it. Code that included the cRacklet headers, the examples and downstream projects, was compiled without OpenMP: `_OPENMP` was not defined and `#pragma omp` lines were ignored. The fork links `OpenMP::OpenMP_CXX` publicly, so these targets are compiled with OpenMP.

Upstream's `examples/003_3d_asperity/single_asp_3d.cc` uses an undeclared variable `max_num_threads` inside `#if defined (_OPENMP)` blocks, which upstream never compiled; with the fork, the unchanged file fails to compile. The fork's copy declares the variable, so its 2D phase runs on one thread and its 3D phase on all, as the example intends; upstream ran both on `OMP_NUM_THREADS` threads.

Any user program with code under `#ifdef _OPENMP` or with OpenMP pragmas behaves the same way. The guard `compat_openmp_flags_reach_user_code` fails if the flags stop reaching user code.

Why public: so that code built from cRacklet's headers gets the library's OpenMP setting, and a future OpenMP pragma in an inline function of a header is not compiled out in user code without a warning. No installed header has one today, and a private link of the same target builds with Apple clang and Homebrew's libomp, which upstream's `add_definitions` does not; with it, the library and upstream's C++ tests built and passed on macOS ARM. The choice is the maintainers' ([question 10](upstream-bugs-and-questions.md#10-openmp-reaches-the-library-sources-only)).

## Python module

Every class, method signature, default argument, property and enum value of upstream's module is present with the same pybind11 signature lines, and the `cracklet` package re-exports all of them. Two behaviours differ:

- `CrackProfile.__call__(i)` raises `IndexError` when `i` is outside `[0, size)`, negative indices included, where upstream read outside the profile.
- A model on which `initModel` was never called can be destroyed: upstream's `m = cracklet.SpectralModel(); del m` ended the interpreter with a segmentation fault.

As in upstream, any error of the library, the new checks of list lengths included, ends the interpreter ([question 28](upstream-bugs-and-questions.md#28-every-error-ends-the-process)).

## Restart files

Restart files keep upstream's names, formats and layout. `pauseModel()` creates `restart_files/` under the output directory and writes, in this order:

| Object | Files |
|---|---|
| `DataRegister::restart` | `restart_computers.cra` (energy integrators), `restart_{top,bottom}_{displacements,velocities,loading}.cra` |
| `CohesiveLaw::restart` (also `CohesiveLawViscoelastic`) | `restart_normal_strength.cra`, `restart_shear_strength.cra`, and for `RegularizedCoulombLaw`, through its contact law, `restart_sigma_np1.cra` and `restart_contact_history.cra` |
| `RateAndStateLaw::restart` | `restart_state.cra`, `restart_V0.cra` |
| `ModalConvolutionEngine::writeRestart`, one per side | `restart_U_0.cra`, `restart_U_1.cra`: the convolution history in upstream's layout, then the number of time steps stored. With one engine the top engine writes both, the second as the mirror image of its history |

`restartModel(from_2dto3d)` reads them in the same order. Nothing about the blocks of the engine is written: the engine rebuilds the sums of the current block with the code the uninterrupted run executed, so on one machine a continued run gives the bits of an uninterrupted one.

`tools/compat/cross_restart.py` pauses seven small cases (32 points in 2D, 32 x 8 in 3D) after 60 steps and continues them for 60 more, in the four combinations of pausing with upstream or the fork and continuing with either. It compares the restart files, every registered field and every file the dumpers wrote. The cases cover a bimaterial slip-weakening law with regularized Coulomb contact in 2D, in 3D and paused in 2D then continued in 3D, the viscoelastic law with contact in 2D and 3D, and rate and state friction with identical materials in 2D and 3D.

On 4 December 2026, at 1 and at 2 threads, all 63 checks passed within 1e-12 of the scale of each field or file (`--tolerance 1e-12 --history-tolerance 1e-12`). The largest difference was 4.0e-14 of the largest value of its field or file. In its default bitwise mode the tool reports 435 differing comparisons at one thread, all at that roundoff level.

What the fork checks that upstream did not:

- A convolution restart file that is shorter or longer than the model expects is an error, and so is one that cannot be opened or written. Upstream read a file of the wrong size silently.
- A field restart file that cannot be written, or that is shorter than the model expects, is an error. Upstream left a truncated file without a message, or kept the old values of the rest of the field. A longer file is still accepted, and `restart_computers.cra` is not checked.

One fix: restarting a rate and state model from 2D into 3D gives every 3D row the `V_0` of the 2D model. Upstream gave every row the first half of the 2D row twice; a uniform `V_0` came out right.

As upstream, a 2D-to-3D import assumes the same history length for each imported mode in both models (same `dxmin`, beta, cut-off and number of time steps); a mismatch that keeps the file size cannot be detected. Also as upstream, the step counter after `restartModel()` is one ahead of the uninterrupted run ([bug 27](upstream-bugs-and-questions.md#27-the-step-counter-after-a-restart-is-one-ahead)).

## Output files

- Every dumper writes the same format with the same characters. Text values are formatted with `std::to_chars` and collected in a buffer; the dumpers fall back to the stream when it has non-default flags or a locale other than the classic one.
- Binary files are flushed after every dump, like text files, so a file read during a run holds every finished dump.
- A points dumper writes every value of every field at each point on any grid. Upstream counted the values per point with a floating-point product that truncates to one less on some numbers of points (below 200: 49, 98, 103, 107, 161, 187, 196 and 197), and then left scalar fields out or dropped a component of vector fields. Only on those grid sizes do the files differ from upstream's.
- `initModel(beta, true)` prints the memory the convolutions need in upstream's line of text. The number is that of the fork's engines and kernel table, for two engines, and differs from upstream's, which counted its convolution managers; on small models it is larger.
- A restarted model prints the two "Restarting convolution" lines of upstream, also with one engine.
- The viscoelastic law prints upstream's diagnostics before a failed Newton solve stops the program. When points on two threads fail in the same step, their lines can interleave or come from another failing point than with one thread.

## Results

- Results differ from upstream's at roundoff level, because the engine sums the same terms in another order: about 1e-12 of a field's largest value after many thousands of steps. The largest difference of the benchmark run is on [results.md](../results.md#same-results). Crack positions and the printed output of upstream's tests are the same. The maintainers accept differences of this size (question 2, answered).
- Results do not depend on the number of threads, at any grid size. Upstream's did on grids whose sides are not powers of two, through FFTW's threaded plans ([bug 21](upstream-bugs-and-questions.md#21-upstreams-results-depend-on-the-thread-count-on-small-grids)).
- `computeStress()` called inside a parallel region of the caller gives the stress of a serial call.
- Results depend on the x86 instruction set at roundoff level. The main loop of the convolutions is compiled for baseline x86-64 and for AVX2 with FMA, and the library picks one when it loads; AVX-512 machines run the AVX2 version. A run paused on one kind of machine and continued on the other therefore gives other bits than an uninterrupted run, where upstream gave the same bits on every x86-64 machine ([question 7](upstream-bugs-and-questions.md#7-do-runs-continue-on-a-different-kind-of-node)). A build with `-DCRACKLET_HAVE_TARGET_CLONES=OFF`, and every GCC 11 build, runs the baseline version. ARM results differ from x86 at roundoff level, as upstream's do.
- The FFTs of lines and of planes below 2^16 points use upstream's plan. On larger planes the blocked transforms give upstream's bits on most grids; with FFTW 3.3.10, wide grids with few rows differed by at most 3e-16 of the largest value when they were introduced.
- In 2D, and on the modes whose wavevector lies along an axis, the traction is computed in a rotated basis whose terms include `0 * u`, so an infinite or NaN displacement component reaches the other traction components, where upstream kept it out. This matters only once a run has already gone non-finite.

## Single-precision history

The option `CRACKLET_SINGLE_PRECISION_HISTORY` (default `OFF`) stores the convolution history as `float`. With it off nothing is compiled differently. With it on:

- A run needs about 0.58 of the memory of the default build with two engines.
- Results differ from the default build by up to about 1e-6 of a field's largest value: 1e-11 to 1e-9 with rate and state, 1e-8 to 1e-6 with the cohesive laws, level over the run on a propagating crack.
- With identical materials and a slip-weakening (cohesive) law, broken points can be flagged in contact (crack state 3) instead of open (state 2): the normal opening is zero in exact arithmetic, and upstream's contact test compares it with -2.2e-16 m ([bug 55](upstream-bugs-and-questions.md#55-the-contact-test-compares-an-opening-in-metres-with-machine-epsilon)). That changes `getCrackTipPosition`, `getNbBrokenNodes`, the energy integrator's tip window and `SimulationDriver::launchCrack`; upstream's 2D example `mode_II_slip_weakening.cc` then arrests its crack. With a normal load of exactly zero the flags are those of the default build. Rate-and-state runs are not affected.
- Results do not depend on the number of threads, and a paused run continues bit for bit.
- Restart files keep upstream's format (doubles). The file holds the stored values, and a file of the default build or of upstream is rounded as it is read, so restarts work in all directions.
- The configure step and `Simulation_Summary.cra` say that the option is on.
- Some upstream test programs print a different last digit and fail against their unchanged `.verified` files.

The API, the Python module and the output formats are those of the default build. Whether the option suits the maintainers' science is [question 54](upstream-bugs-and-questions.md#54-is-a-single-precision-history-acceptable-for-your-science).

## One engine for identical materials

A model whose two sides have the same kernels (the same Poisson ratio, shear modulus, modal numbers and history lengths) builds one kernel table and no convolution engine for its bottom side. At each step the library checks whether the bottom displacement spectrum is the mirror image of the top one, value by value with +0 and -0 counted equal: the displacements along the interface with the opposite sign, the normal displacement the same. While it is, the bottom traction comes from the top convolutions. Negation commutes with rounding, so the results are those of two engines.

- The rate and state law keeps the mirror for the whole run. A homogeneous 3D rate-and-state model uses about 0.54 of the memory of a two-engine run, and a step takes 0.72 to 0.89 of the time.
- With a cohesive law, and in any program whose sides stop mirroring each other, the bottom side gets its own engine at the first step where they stop, usually the first time step. The allocation falls in that step instead of in `initModel`, so the peak memory is reached during the run, never above that of two engines. The library prints nothing, and a job sized for one engine runs out of memory there. Size a job for two engines unless the program is known to keep the mirror.
- The bottom history file `restart_U_1.cra` written by a one-engine model can differ from a two-engine model's in the signs of a few exact zeros. Every other value is the same, either kind of model continues from the other's files, and no result changes.
- A restarted model keeps one engine if the bottom history file is the mirror image of the top one, value by value, and creates the bottom engine otherwise.

## Interface laws and user code

- Threads. The point loops of `CohesiveLaw` and `SpectralModel` use the OpenMP threads from 4096 interface points on, `CohesiveLawViscoelastic` from 512 points and `RateAndStateLaw` from 256 elements, on any team of two threads or more, and never inside a parallel region of the caller. Results, warnings and error messages are those of the serial loop. When a rate-and-state step fails, the warning or error is that of the failing element of lowest index, the one the serial loop stops at.
- User code runs on one thread. A user subclass of `CohesiveLaw` or `CohesiveLawViscoelastic`, a user formulation, or a contact law of a user type (a subclass of a built-in class included) keeps the whole update on the calling thread and runs upstream's code in upstream's order, so it sees what it saw with upstream. The rate-and-state formulations and state laws can only be built-in ones.
- The built-in contact laws read only their own point and are called in memory order, on threads above the threshold.
- With `preventSurfaceOverlapping(nullptr)` a closed point has a shear strength of zero, frictionless contact, which the maintainers confirmed is intended (question 1, answered). Upstream left the value uninitialised. `CohesiveLawViscoelastic` on the same path no longer dereferences a null pointer.
- `RateAndStateLaw::setV0` sets the two shear components of `V_0` on every element from the first two values of its argument. Upstream looped over three directions, wrote one value past the end of `V_0`, and on a 3D grid gave the first element of every row after the first x = `v_0[2]`; every other element gets the value it got before.

## FFTW and the host program

- `CrackProfile` sets up FFTW, where upstream's `DataRegister` did. `fftw_cleanup` runs when the last profile with an FFT set-up releases it, through `finalizeFFT`, an assignment, `SetGridSize` or its destructor. Destroying one model no longer invalidates the plans of another; upstream called `fftw_cleanup` in every model destructor ([bug 19](upstream-bugs-and-questions.md#19-destroying-a-model-invalidates-the-fft-plans-of-every-other-model)). A host program that keeps FFTW plans of its own still loses them when the last cRacklet profile with FFTs goes, a standalone `CrackProfile` included.
- `initFFT` on a profile that already has a set-up replaces it without calling `fftw_cleanup`. `SetGridSize` releases the set-up made for the old grid, so `initFFT` must be called again. A copy of a `CrackProfile` gets no FFT set-up, a move takes it, and an assignment releases the target's.
- The library no longer calls `fftw_init_threads` and no longer links `libfftw3_omp`. A host program that makes multi-threaded FFTW plans of its own calls `fftw_init_threads` itself, as FFTW requires. A build with Clang and libomp no longer loads GCC's libgomp through FFTW.
- The blocked transforms use the threads available at each call, and one thread inside a parallel region of the caller.
- After `computeStress()` the spectrum buffer of a stress profile, reachable through `getSpectrum()`, holds a destroyed transform input. `SpectralModel` no longer allocates upstream's private buffer `F_k`.

## Inputs that now stop with an error

Upstream accepted these with undefined behaviour, a crash or wrong results. The fork stops with a message through `cRacklet::error`, which ends the process.

| Input | Message |
|---|---|
| `DataDumper::dump(name)` with a name no dumper writes to (upstream: segmentation fault) | `No dumper writing to <name> !` |
| A kernel cut-off that leaves a mode no history, or an unbounded one with an unknown number of time steps (upstream: division by zero, or an allocation of 2^32 entries per mode) | `The kernel cut-off time ... keeps no history ...`, `... keeps an unbounded history ...` |
| A quotient `time_cut/(dx*modal_number)` that is NaN, infinite or negative (upstream: undefined conversion) | `The kernel cut-off time ... gives ... time steps of history: this must be a finite non-negative number` |
| A history that needs the kernel beyond the last sample of its file, for the built-in `KernelFunctor` (upstream: read past the samples) | `The kernel cut-off time is longer than the kernel file covers ...` |
| A restart file of the wrong size, or one that cannot be opened or written | `The restart file ... is shorter than this model expects`, `... is longer ...`, `Writing the restart file ... failed`, `Unable to open the restart file for convolutions ...` |
| `RateAndStateLaw::setV0` with fewer than two values (upstream: out-of-bounds read or write) | `RateAndStateLaw::setV0 needs a vector of at least 2 values ...` |
| A vector shorter than what the setter reads, given to `SpectralModel::setLoadingShape` (after `initModel`), `setLoadingFromVector`, `perturbLoadingFromVector`, `setDisplacements`, `setVelocities`, `RateAndStateLaw::setVelocityPredictor` or `perturbState(std::vector<Real>)`, from C++ or Python (upstream: read past the end). A longer vector is accepted as before. | `<Class>::<setter> needs a vector of at least N values (...), but got a vector of size M` |
| `CrackProfile::stridedFFT` or either `backwardFFT` before `initFFT` | `CrackProfile::... called before initFFT(...)` |

With the shipped kernel files (last sample at tau = 100) the kernel check affects only runs with a cut-off time above 100 and enough time steps to reach past the file. User subclasses of `KernelFunctor`, and the legacy `loadKernel` paths of the convolution managers, are not checked.

## Other upstream bugs the fork fixes

Each fix changes behaviour only where the bug did. [upstream-bugs-and-questions.md](upstream-bugs-and-questions.md#fixed-in-the-fork) lists every upstream bug found, fixed or not.

| Where | Upstream | Fork |
|---|---|---|
| `DataRegister::getCrackTipPosition`, `getCohesiveTipPosition` with every point up to `x_end = nx` broken or cohesive | read past the row, or past the array | stop at `x_end`, same positions |
| Destroying a `SpectralModel` on which `initModel` was never called | crash, from C++ and from Python | destroyed cleanly |
| Two materials whose bottom Poisson ratio prints fewer digits than the top one (0.35 and 0.05) | asked for the files of a wrong ratio (`nu_.55_h11b.dat`) and stopped | reads `nu_.5_h11b.dat`; other models read the same files |
| `CohesiveLawViscoelastic::initPowerLawFormulation` | a `memcpy` of `lim_velocity` onto itself, undefined behaviour without effect | removed |
| `spectral_convolution_manager.hh` included twice | compile error | include guard |
| Points dumper on some grid sizes | dropped values | see [Output files](#output-files) |
| Python `CrackProfile.__call__(i)` outside `[0, size)` | read outside the profile | `IndexError` |
| Build system | see [Build system](#build-system) | |

## Upstream tests and examples

The fork carries upstream's tests with their sources and `.verified` reference files unchanged, and CI runs them on every pull request with the stricter test driver above. Each test that has a reference passes with the same printed output.

`tools/compat/run_examples.sh` ran every example of both builds on 4 December 2026, on one thread, for at most 90 seconds each. The fork's build uses its own copy of `single_asp_3d.cc`. The machine had no matplotlib.

| Examples | Result |
|---|---|
| `cst_speed_fracture`, `cst_speed_fracture_2d_3d`, `single_asp_3d`, the six slip-weakening examples of `005_friction`, `travelling_pulse`, `onset_of_sliding`, `printKernels`; Python: the five scripts of `004-mode-III-slip-weakening`, and `hybrid.py` up to its plots | finish with both; files identical or within roundoff |
| `alu_homa`, `rate_and_state_hybrid`, `rate_and_state_hybrid_symplectic`, `viscoelastic` | finish with the fork, still running after 90 s with upstream; not compared |
| `andrews_transition` | still running after 90 s with both |
| `mode_II_rate_and_state`, `mode_III_rate_and_state` | abort at the same point with both, with the same output |
| `size_checking` | prints a different memory estimate (see [Output files](#output-files)) |
| Python: `modeI.py`, `modeI_increasing_load.py`, `modeI_viscoelastic.py`, `mode_III_RAS_3D.py` | stop at `import matplotlib` with both |
| Python: `bimaterial.py` | fails the same way with both: `initPointsDumper()` rejects the NumPy integer array it is given |

Where text files differ, some values differ in their last printed digit (the dumpers print ten significant digits), by at most 5e-10 of the file's largest value. Binary field files differ by at most 2e-15 of their largest value.

## Environment variables and run-time settings

Upstream reads no environment variable of its own. The fork reads one, `CRACKLET_HUGE_PAGES`, when the first convolution engine is built. On Linux the engine advises the kernel to back its large arrays with transparent huge pages, unless the variable is `0`. A long run gains in every step where huge pages are available; on a machine with fragmented memory the advice costs time once, at set-up, so turn it off for short runs there. Results and files never depend on it. The library reads no OpenMP variable for its own decisions.

Settings the library does not read but that matter on many-core nodes, from measurements made on 2 December 2026, before the code was slimmed, on one socket of a 96-core AMD server with four NUMA nodes ([many-threads-epyc9654.md](../../benchmarks/results/many-threads-epyc9654.md)):

- `OMP_NUM_THREADS` equal to the number of cores of the job, one thread per core.
- `OMP_PROC_BIND=close` and `OMP_PLACES=cores`. Unbound threads were slower, and many times slower when other jobs shared some cores, because every barrier waits for the slowest thread.
- `numactl --interleave=all` (or the list of the threads' NUMA nodes) gained at 32 and 64 threads on that server. On a two-socket node of the maintainers' cluster it made the fork 1.2x to 1.4x faster at 16, 32 and 64 threads on 8 December 2026, one run per point on a node the job had to itself ([measurements](measurements.md#default-job)); not yet confirmed with repetitions, so compare one run with it and one without on each kind of machine. `benchmarks/cluster/bench_node.sh` makes that comparison.
