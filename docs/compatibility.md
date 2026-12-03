# Compatibility with upstream cRacklet

This document is for the maintainers of [cRacklet](https://gitlab.com/cracklet/cracklet).
It compares cracklet-fast `main` with upstream commit
`64520a3cec59c8c3db0bd5d5636395d969005c71` and lists every difference we
found that a user can observe, compatible or not, with the pull request that
introduced it.

The topic sections below describe the current behaviour, each complete on
its own. The last section, "Observable differences, by pull request", is
the history: one entry per pull request, written when it merged. The first
audit covered pull requests #1 to #10 (`main` at `70800bc`); every later
pull request added its entry and kept the guards of `tests/compat/` passing.
The counts in the sections on the C++ API, the ABI and the installed package
were recomputed on 3 December 2026 for `main` at `e10ed3a` (pull requests up
to #52), on x86-64 Linux (Ubuntu 24.04, GCC 13.3, Release, OpenMP), with the
tools named under "How it was checked". The macOS ARM build (Apple clang,
Homebrew libomp and pybind11 3) served as a second platform for the API
checks of the first audit.

## Summary

| Area | Result on `main` |
|---|---|
| C++ API, source level | Compatible. All 523 public entities of the upstream headers are present with the same signatures, default arguments, virtual specifiers and access. 57 additions. |
| C++ ABI | Not compatible. Nine classes changed size, `CohesiveFormulation` and the cohesive laws have new virtual functions, and a few exported symbols changed. Code compiled against upstream must be recompiled. |
| Installed package | One more installed header (`point_threads.hh`). The CMake package carries OpenMP as a dependency and as compile flags for downstream targets. |
| Build | A configure without a build type builds Release; user flags are kept; the release information holds no credentials and follows new commits. |
| Python module | Identical: every class, method signature, default argument, property and enum value. NumPy views of registered fields behave the same. `CrackProfile.__call__` raises `IndexError` outside the profile (#61). |
| Restart files | Same format, readable in both directions, 2D, 3D and 2D into 3D, for cohesive with contact, viscoelastic and rate and state laws. Byte-identical up to #12; since #16 the values differ from upstream at roundoff level. Short or unwritable files are now errors. |
| Output files | Same formats for every dumper kind, text and binary. Byte-identical up to #12; since #16 the values differ at roundoff level, while the printed output of the upstream tests is unchanged. On some grid sizes (49 points, 98, 103, ...) a points dumper writes values upstream dropped (#61). |
| Results | Equal to upstream's up to roundoff (about 1e-12 of the field scale after 20 000 steps), independent of the number of threads, dependent at roundoff level on whether the x86 CPU has AVX2. |
| Memory and speed | Less memory and time than upstream in every case. Since [#67](https://github.com/thomas0903/cracklet-fast/pull/67) a model with the same material on both sides keeps one convolution engine while the bottom side moves as the mirror image of the top side, as homogeneous rate-and-state models always do: about half the memory of `main` and 0.72 to 0.89 of its time per step in 3D, with the same results; restart files may differ in the signs of some exact zeros. Cohesive models build their bottom engine at the first time step instead of in `initModel`. |
| Upstream tests | All 28 upstream tests pass against the fork, with upstream's test sources unchanged. |
| Upstream examples | All compile against the fork except `examples/003_3d_asperity/single_asp_3d.cc` in an OpenMP build, the one source incompatibility we found. Every example that finishes writes identical files with both. |

## How it was checked

Everything below was done by scripts in `tools/compat/`, so it can be repeated
on any later state of the fork. `tests/compat/README.md` describes them and the
ctest guards built on them.

- C++ API: `tools/compat/cpp_api.py` parses all headers of the installed list
  (`CRACKLET_LIBRARY_PUBLIC_HDRS` in `src/CMakeLists.txt`) with libclang and
  writes one line per class, base, method, constructor, destructor, data
  member, enumerator, typedef, free function, global constant and macro, with
  access, `virtual`, `static`, `const`, default arguments and canonical types.
  Private members are left out, except a private virtual function that
  overrides nothing, which a subclass can still override. A private override
  of a base class function is left out: users cannot call it, and a subclass
  overrides the base class's function. `cpp_api.py diff` compares the dump of
  `main` with the upstream snapshot `tests/compat/upstream_cpp_api.txt` entry
  by entry. The upstream dump made on Linux (libclang 18, libstdc++) and the
  one made on macOS (Apple libclang, libc++) are identical.
- C++ ABI: `nm -C -D --defined-only` on both `libcRacklet.so`, and the size and
  alignment of every class of the upstream snapshot, printed by the program
  that `cpp_api.py sizes` generates, compiled against each tree.
- Installed package: `cmake --install` of both builds, and
  `tools/compat/check_installed_package.sh`, which builds a downstream
  project with `find_package(cRacklet)` and `add_cracklet_simulation()`
  against the install tree and the build tree.
- Python: `tools/compat/python_api.py` imports the module and records every
  name with its pybind11 signature lines; `tools/compat/python_buffers.py`
  takes NumPy views of all registered fields and checks them after 20 time
  steps.
- Restart and output files: `tools/compat/cross_restart.py` builds a small
  driver program against both builds and runs seven cases in the four
  combinations pause with A and restart with B, for A and B in {upstream,
  fork}. It compares the restart files, all registered fields at the pause and
  after 60 more steps, and every file the dumpers wrote.
- Tests and examples: a tree made of the fork's `src/`, `python/` and `cmake/`
  with upstream's `tests/` and `examples/`, built with all example switches on;
  ctest on it, and `tools/compat/run_examples.sh`, which runs every example of
  that build and of the upstream build side by side and compares their files.
- Completeness of this page: every commit of `git log 64520a3..main -- src
  python cmake CMakeLists.txt get_release_info.sh` belongs to a pull request
  with an entry in the history below.

## C++ API

Nothing was removed and no signature changed. The upstream snapshot has 33
classes, 2 class templates (`RingBuffer<T>`, `Interfacer<FractureLawType>`),
242 methods, 46 constructors, 28 destructors, 59 data members, 11 member
templates with 7 explicit specializations and 6 conversion operators, 6 enums
with 53 enumerators, 3 typedefs, 6 free functions and templates, 5 global
constants and 16 macros (all include guards). The libclang comparison finds the
same default values, the same `virtual`, `static` and `const` qualifiers and
the same access for all of them.

Additions (57 entries in the output of `cpp_api.py diff`, which counts every
member of a new struct and every override on its own):

| Added | Pull request |
|---|---|
| `struct CohesiveFields` (global namespace, 12 members): pointers to the per-point fields of a cohesive interface | #7 |
| `virtual void CohesiveFormulation::updateInterfaceStrength(const CohesiveFields &)`, overridden by the five built-in formulations | #7 |
| `template<class Formulation> void updateCohesivePoints(Formulation &, const CohesiveFields &)` (global namespace) | #7 |
| `void CrackProfile::backwardFFT()` and `Real * CrackProfile::getSpectrum()` | #6 |
| `namespace cRacklet::text_output`: `formatValue` (two overloads), `streamMatchesFormatValue`, `max_value_chars` | #9 |
| Protected in `Dumper`: `forFieldData`, nested class `ChunkWriter` (constructor, `reserve`, `commit`, `finish`), `output_chunk_size` | #9 |
| Protected virtual in `CohesiveLaw`, overridden in `CohesiveLawViscoelastic`: `updateStrengthOfPoints`, `computeVelocitiesOfPoints`, `canUpdatePointsConcurrently`; protected `hasBuiltInContactLaw` | #12 |
| Protected static in `InterfaceLaw`: `min_points_for_threads`, `getPointBlockOfThisThread` (both removed again in #23; never in upstream) | #12 |
| `UInt CrackProfile::getFFTThreads() const`; user-declared copy and move constructors and assignments of `CrackProfile` | #15 |
| Installed header `point_threads.hh` (include guard `__POINT_THREADS__`): `struct cRacklet::ThreadThreshold`, `cRacklet::point_loop_threshold`; protected virtual `CohesiveLaw::pointLoopThreshold()`, overridden in `CohesiveLawViscoelastic`. The protected statics of #23 moved into the `.cc` files again: `CohesiveLawViscoelastic::viscoelastic_point_threshold` in #37, `RateAndStateLaw::element_loop_threshold`, `min_elements_for_threads` and `min_elements_for_small_teams` in #52; never in upstream | #23 |
| Include guard `__SPECTRAL_CONVOLUTION_MANAGER__` in `spectral_convolution_manager.hh` | #32 |
| `bool KernelFunctor::coversTau(Real) const`, `Real KernelFunctor::getLastSampleTau() const`, `const std::string & KernelFunctor::getFileName() const` (in `ConvolutionManager`) | #44 |

Additions are source compatible, except in a few unlikely cases:

- `CohesiveFields` and `updateCohesivePoints` are new names in the global
  namespace. User code that defines the same names would no longer compile.
- A user formulation that already declared a method
  `void updateInterfaceStrength(const CohesiveFields &)` would now override the
  new virtual function. The type is new, so no upstream-era code can have it.
- A user subclass of `Dumper` that declares members named `forFieldData`,
  `ChunkWriter` or `output_chunk_size` would hide the new ones.
- A user subclass of `CohesiveLaw` or `InterfaceLaw` that declares members
  with the names added in #12 or #23 would hide or override them. A user
  subclass of `CohesiveLaw` that defines `pointLoopThreshold()` changes
  nothing: user subclasses always update their points on one thread.
- Code that defines the macros `__POINT_THREADS__` or
  `__SPECTRAL_CONVOLUTION_MANAGER__` would skip those headers.

User formulations keep working as before. `CohesiveFormulation::updateInterfaceStrength`
calls the per-point method `updateStrengthAndIdCrack` through a virtual call
unless the object is exactly one of the built-in types, so a subclass of a
built-in formulation, or of the abstract base, still has its own per-point
method called for every point that has opened or broken. The guard
`compat_downstream_user_runs` checks this.

The headers of the fork's new classes, `modal_convolution_engine.hh` (#16)
and `preintegrated_kernels.hh` (#4), and `point_threads_internal.hh` (#23)
are not in the installed list, and no installed header includes them.

## C++ ABI

Not required, but user code compiled against upstream headers cannot be
linked against the fork's library without recompiling. Classes of the
upstream snapshot whose size changed (x86-64, GCC 13.3; the alignment of
every class is unchanged):

| Class | Upstream size (bytes) | Fork size | Cause |
|---|---|---|---|
| `Dumper` | 552 | 576 | output buffer of the chunked writer (#9) |
| `IntegratorsDumper` | 576 | 600 | derives from `Dumper` |
| `PointsDumper` | 600 | 736 | staging arrays (#9) |
| `RateAndStateLaw` | 352 | 376 | an array of state variables for a step that may be retried (#7), since #12 the new state variables of a step, copied into the state once every element succeeded |
| `CrackProfile` | 72 | 112 | FFT method, plans per component and thread count (#15, #18) |
| `InterfaceFields` | 128 | 168 | holds `CrackProfile`s |
| `SpectralModel` | 704 | 712 | holds a `CrackProfile`; the two convolution engines and the mode directions in place of upstream's convolution managers and nine convolution arrays (#16) |
| `ConvolutionManager::KernelFunctor` | 40 | 72 | kernel file name (#44) |
| `ConvolutionManager::H_33` | 40 | 72 | derives from `KernelFunctor` |

The other 26 of the 35 classes and template instances measured keep their
size. `CohesiveFormulation` and the five built-in formulations have one more
virtual function (#7), so their vtables differ. `CohesiveLaw` and
`CohesiveLawViscoelastic` have four more virtual functions (three in #12,
`pointLoopThreshold` in #23): source code that derives from them still
compiles, but a user binary built against an earlier header must be rebuilt.

Exported symbols. `nm` lists 7 symbols that upstream's library exports and the
fork's does not, and 85 that only the fork's exports. Of the 7:

- two changed, both private: `DataDumper::printTime(std::string)` is now
  `DataDumper::printTime(const std::string &)` (#9), and
  `SpectralModel::initConvolutionManagers(bool)` is now
  `SpectralModel::initConvolutionEngines(bool)` (#50);
- `SpectralModel::~SpectralModel()` is defined in the library instead of
  emitted as a weak symbol from a header (#16); it is still exported;
- no longer emitted: the weak symbols of the inline
  `CohesiveLaw::computeShearVelocities`, of upstream's private member template
  `SpectralModel::computeConvolutions<2>` (removed in #16), of a standard
  library template instance, and the definition of
  `Interfacer<_linear_coupled_cohesive>::createIncohIntfc()`, an explicit
  specialization defined in a header and `inline` since #12 so that two
  source files can include it. Callers compiled against either header carry
  their own copy of each.

The 85 added symbols are the classes of the engine and the kernel table, the
new methods of `CohesiveLaw`, `CohesiveLawViscoelastic`, the formulations,
`CrackProfile`, `KernelFunctor`, `PointsDumper`, `DataDumper` and
`SpectralModel`, three static settings of the engine, and weak symbols of
inline functions and template instances (standard containers, the
`shared_ptr` of the kernel table, the rate and state solver, the check of
idle threads).

## Installed package

Upstream installs 40 files (29 headers, the library, the Python module,
`cRackletConfig.cmake`, the target files, `cRackletSimulationMacros.cmake`,
`cRackletTests.cmake`, `cRackletTools.cmake` and the find modules). The fork
installs the same files and the header `point_threads.hh` (#23), which
`cohesive_law.hh` includes because `CohesiveLaw::pointLoopThreshold()` returns
a `cRacklet::ThreadThreshold`. The package files differ in how OpenMP reaches
downstream targets:

| | Upstream | Fork |
|---|---|---|
| `cRackletConfig.cmake` | no dependency | `find_dependency(OpenMP COMPONENTS CXX)` when built with `CRACKLET_MULTI_THREADED` (#5, #8) |
| link interface of `cRacklet` | `-fopenmp` and `libfftw3_omp` | `OpenMP::OpenMP_CXX` (#5); no `libfftw3_omp` (#18) |
| compile interface of `cRacklet` | nothing | `CRACKLET_USE_OPENMP` and the OpenMP compile flags (#5) |

A downstream project with `find_package(cRacklet)` and
`add_cracklet_simulation(name source.cc)` configures and builds against the
install tree and against the build tree, with upstream and with the fork.
With `NU_TOP 35` (kernel file copying) it builds against the build tree with
both. Against the install tree it fails with both, because upstream never
installs the kernel files and `cRackletConfig.cmake` sets `KERNELS_DIR` only in
the build tree. That is an upstream limitation the fork kept as it was.

The compile interface is the source of the one incompatibility below.

## Build system

- Build type. A new build directory configured without `CMAKE_BUILD_TYPE`
  (and without the `CMAKE_BUILD_TYPE` environment variable that CMake 3.22
  and newer read) builds Release and says so (#42). Upstream's README says to
  run a plain `cmake ..`, which built without optimisation flags; results of
  such a build differ from a Release build at roundoff level. The Fortran
  kernel tool gets `-O3` too in that case.
- Flags. The Release flags are `-O3 -DNDEBUG -DAKANTU_NDEBUG`, as upstream,
  plus `-fno-math-errno` with GCC and Clang (#15), which changes no result. A
  value given in `CMAKE_CXX_FLAGS_RELEASE` replaces cRacklet's flags and gets
  `-fno-math-errno` appended unless it contains `-fmath-errno` (#42); a
  `-fmath-errno` given through `CXXFLAGS` or `CMAKE_CXX_FLAGS` is still
  overridden, since the Release flags come later on the command line. The
  flags are set for cRacklet's own directory, so a parent project that adds
  cRacklet with `add_subdirectory` keeps its own (#42; upstream forced them
  into the cache). `CRACKLET_CXX_FLAGS_<CONFIG>` records the flags cRacklet
  compiles with.
- Options. `CRACKLET_OPTIMIZE_FOR_HOST_CPU` (#15, default `OFF`) adds
  `-march=native` (`-mcpu=native` on ARM) and changes results at roundoff
  level. `CRACKLET_SWEEP_VERSIONS` (#39, default `ON`) builds the sweep of
  the convolutions for baseline x86-64 and for AVX2 with FMA; `OFF` builds
  the baseline version only (see "Results" below).
  `CRACKLET_SINGLE_PRECISION_HISTORY` (default `OFF`) stores the convolution
  history in single precision (see "Results" below). `-DFORCE_COLORED_OUTPUT=ON`
  configures (#42; upstream called an undefined `add_flags`).
- CMake minimum: 3.11, and 3.18 with the unit tests (#42; upstream declared
  3.10, which drops a source property cRacklet uses without a word). The unit
  tests take an installed GoogleTest, or download its release archive once
  with a hash check, and stop with a message that names the alternatives
  when neither works (#42; upstream cloned it at every configure). The
  project that downloads pybind11 when none is installed declares 3.11 too
  (#61; upstream declared 3.1, which CMake 4 rejects, so the Python interface
  did not configure with CMake 4 and no installed pybind11).
- Release information in `Simulation_Summary.cra` (#3, #42). Commit messages
  with double quotes build. The remote URL has no user name or password. The
  information is regenerated at every build, so it names the current commit
  and local changes; a new commit or an edit of any tracked file recompiles
  `release.cc` and relinks the library and the programs linked to it.
  Outside a git checkout of cRacklet the block says so and holds no git
  information. Still compiled into the library and written to every output
  folder: the host and path of the remote URL, the hash, dates, message and
  the names and email addresses of the author and committer of the last
  commit (and of the last commit of `origin/master` in a clone that has that
  branch), and `git status -uno` (branch name and the names of modified
  files). The full diff of the working tree is compiled into the library (into
  every executable with `BUILD_SHARED_LIBS=OFF`) but not written to output
  files.
- Test driver. `cmake/diff.sh` fails a test on a non-zero exit status as well
  as on an output difference, and a test without a reference file runs and
  must exit 0 (#5). Two upstream tests that write the same file share a ctest
  `RESOURCE_LOCK` (#29).

## The source incompatibility: OpenMP flags reach user code

Upstream added `-fopenmp` to the compile flags of the library sources only, and
to the link flags of everything linking it. Code that included the cRacklet
headers, the examples and downstream projects included, was compiled without
OpenMP: `_OPENMP` was not defined and `#pragma omp` lines were ignored. Since
#5 the fork links `OpenMP::OpenMP_CXX` publicly, so these targets are compiled
with OpenMP.

Upstream's `examples/003_3d_asperity/single_asp_3d.cc` (at commit 64520a3)
uses a variable `max_num_threads` inside `#if defined (_OPENMP)` blocks
without declaring it. Upstream never compiled those blocks. With the fork the unchanged upstream file fails with
`'max_num_threads' was not declared in this scope`. The fork's copy of the
example declares the variable (#5), and as a consequence its 2D phase now runs
on one thread and its 3D phase on all, as the example intends; upstream ran
both phases on `OMP_NUM_THREADS` threads.

Any user program with code under `#ifdef _OPENMP`, or with OpenMP pragmas,
behaves the same way: that code is now compiled, and pragmas take effect. The
test `compat_openmp_flags_reach_user_code` records it: it compiles a file
that includes `spectral_model.hh` and fails with `#error` when `_OPENMP` is
not defined, so it starts failing when the flags stop reaching user code.

Restoring the upstream behaviour would mean linking OpenMP privately again.
That brings back what #5 fixed: an OpenMP pragma in an inline function of a
header would be compiled out in user code without a warning, and Apple clang
with Homebrew libomp could not build the OpenMP configuration, because the
raw flags did not carry the libomp include directory. We think the fork's
behaviour is the better default, but it is the maintainers' call.

## Python module

The module exports 19 classes, 6 enums with 46 values, 163 methods, 13
properties and 35 module-level constants (the enum values exported with
`export_values`). Every one is present in the fork with the same pybind11
signature lines: argument names, types and default values. The `cracklet`
package re-exports all of them. The Python sources are unchanged.

Fields registered in the `DataRegister` are reachable as NumPy arrays through
the buffer protocol of `DataTypes` (`np.asarray(DataRegister.readData(field))`).
Measured with `tools/compat/python_buffers.py` on both builds, 2D (256
elements) and 3D (64 x 16), 20 steps after taking the views:

| Field kind | Shape | dtype | Writable | View still valid after 20 steps |
|---|---|---|---|---|
| displacements, velocities, stresses, loads, tractions | (nx, nz, 3) | float64 | yes | yes |
| displacement and velocity jumps | (nx, nz, 1) | float64 | yes | yes |
| strengths, critical openings | (nx·nz,) | float64 | yes | yes |
| `_id_crack` | (nx·nz,) | uint32 | yes | yes |

The results are identical for upstream and for the fork, field by field.

Pull request #6 states that upstream moved the jump-field arrays to new memory
on every step and that the fork keeps them in place. Upstream did not move
them: `CrackProfile` declares a destructor, so it has no implicit move
assignment, and `delta_fields[0] = ...` copy-assigns into the existing
`std::vector` storage, so the arrays kept their address from the first step
on. What #6 changed is internal: the temporaries are gone.

In both versions a jump field has no shape before the first time step, and
taking a NumPy view of it then crashes the interpreter.

Since #41 a model on which `initModel` was never called can be destroyed:
upstream's `m = cracklet.SpectralModel(); del m` ended the interpreter with a
segmentation fault. As in upstream, any error of the library ends the
interpreter, because `cRacklet::error` terminates the process (question 28 in
[questions-for-maintainers.md](questions-for-maintainers.md)).

Since #61 `CrackProfile.__call__(i)` raises `IndexError` when `i` is outside
`[0, size)`, negative indices included. Upstream read outside the profile and
returned whatever was there, or crashed. Indices in range return the same
values. The setters that take a list (see "Inputs that now stop with an
error") end the interpreter with a message when the list is too short.

## Restart and output files

Restart files keep upstream's names, formats and layout and load in both
directions, in 2D, in 3D and from 2D into 3D (`restartModel(true)`).
[architecture.md](architecture.md#restart) lists which object writes which
file.

`tools/compat/cross_restart.py` pauses seven small cases after 60 steps and
continues them for 60 more, in the four combinations of pausing with
upstream or the fork and restarting with either. The cases are small (32
points in 2D, 32 x 8 in 3D) and the dynamics are not trivial: in the cohesive
cases the whole interface breaks, and the rate and state cases evolve the
state variable.

| Case | Laws |
|---|---|
| `cohesive_contact_2d`, `cohesive_contact_3d` | bimaterial, linear slip weakening, regularized Coulomb contact |
| `cohesive_2d_to_3d` | the same, paused as a 2D run and continued as a 3D run (`restartModel(true)`, as `tests/bima_fract_3d/test_alu_homa3d_restart.cc`) |
| `viscoelastic_2d`, `viscoelastic_3d` | viscoelastic cohesive law with contact |
| `rate_state_2d`, `rate_state_3d` | rate and state friction, PMMA parameters of `tests/friction` |

It compares the restart files written by both builds (`restart_U_0.cra`,
`restart_U_1.cra`, displacements, velocities, loads, strengths, contact
history, state variable, computers), every registered field at the pause and
after continuing, and every file written by the dumpers (whole fields in text
and binary, strided fields, vector components, points, energy integrators,
their timer and info files, `Parameters.cra` and `Simulation_Summary.cra`
without its date and git block). Run on 3 December 2026 for `main` at
`e10ed3a`, at 1 and at 2 OpenMP threads, x86-64 Linux, GCC 13.3:

- Against upstream, every check passes within 1e-12 of the scale of its field
  or file (`--tolerance 1e-12 --history-tolerance 1e-12`, 63 checks). In its
  default bitwise mode the tool reports 435 differences at one thread and 441
  at two, all at roundoff level: the largest is 4.0e-14 of the largest value
  of its field or file. The fork's results have differed from upstream's at
  roundoff level since #16 (see "Results"), and so do the values in its
  restart and output files.
- Against `main` as it was after #43, before the restart and FFT changes of
  #44, #46, #49 and #50, every comparison is bitwise equal.
- Before #16 (at #10 and #12) all 1445 comparisons against upstream were
  bitwise equal at 1 and 2 threads; the case `cohesive_2d_to_3d` then read a
  file of a 3D model, which #17 corrected (see #17 below).

What the fork checks that upstream did not, and the one fix:

- A convolution restart file that is shorter or longer than the model
  expects is an error, and so is a convolution restart file that cannot be
  opened or written (#16). Upstream read a file of the wrong size silently.
- A field restart file (displacements, velocities, loads, strengths, state
  variable, `V_0`, `sigma_np1`, contact history) that cannot be written, or
  that is shorter than the model expects, is an error (#44). Upstream left a
  truncated file without a message, or kept the old values of the rest of the
  field. A longer field file is still accepted, as upstream does.
  `restart_computers.cra` is still written and read without these checks.
- Restarting a rate and state model from 2D into 3D gives every 3D row the
  `V_0` of the 2D row (#46). Upstream gave every row the first half of the 2D
  row twice; a uniform `V_0` came out right.

As upstream, importing a 2D restart into a 3D model assumes that each
imported mode `(k, 0)` keeps the same history length in both models, which
holds when `dxmin`, beta, the kernel cut-off and the number of time steps are
the same. The fork rejects a convolution file whose size does not match, but
a mismatch that keeps the total size the same cannot be detected. Also as
upstream, the step counter after `restartModel()` is one ahead of the
uninterrupted run (question 27 in
[questions-for-maintainers.md](questions-for-maintainers.md)). On one
machine, continuing a paused run is bitwise identical to not pausing; between
x86 machines with and without AVX2 it is not (see "Results").

Output files: every dumper writes the same format with the same characters
(#9; `test_data_dumper_output` compares the files with bytes made by
upstream's dumper code, #10). Binary files are flushed after every dump, like
text files, so a file read while the simulation runs holds only complete
dumps.

Since #61 a points dumper writes every value of every field at each point on
any grid. Upstream counted the values per point with a floating-point
product that truncates to one less on some numbers of points (below 200: 49,
98, 103, 107, 161, 187, 196 and 197), so it left scalar fields out and, on
all of these but 161 and 187, dropped a component of each vector field and
read the rest with the wrong stride. On
those grid sizes the files now differ from upstream's: each line holds the
values the format promises. On every other grid size, powers of two
included, the files are byte-identical to those of `main` before #61.

## Results

- Results differ from upstream's at roundoff level since #16: the engine sums
  the same terms in a different order. On the upstream tests the largest
  difference is 4.1e-13 of the field scale; on the benchmark cases it is
  about 4e-12 after 20 000 steps
  ([benchmarks.md](benchmarks.md#correctness-tolerances-and-measured-differences)).
  Crack positions are the same, and the printed output of the upstream tests
  is unchanged. The maintainers accept differences of this size (question 2).
- Results do not depend on the number of threads, at any grid size
  ([design/threading.md](design/threading.md#results-do-not-depend-on-the-thread-count)).
  Upstream's did on grids whose sides are not powers of two, through FFTW's
  threaded plans (bug 21 in [upstream-bugs.md](upstream-bugs.md#21-upstreams-results-depend-on-the-thread-count-on-small-grids)). `computeStress()` called by one thread of a
  parallel region of the caller gives the stress of a call from serial code
  (#41).
- Results depend on the x86 instruction set at roundoff level. The sweep of
  the convolutions is compiled for baseline x86-64 and for AVX2 with FMA, and
  the library picks one at load time (#16, #27, #30); AVX-512 machines run the
  AVX2 version. After 600 steps of a 256x64 case the two versions differ by up
  to 1.1e-13 of the field scale. Continuing a paused run on a machine of the
  other kind therefore gives other bits than an uninterrupted run; upstream
  gave the same bits on every x86-64 machine (question 7).
  `-DCRACKLET_SWEEP_VERSIONS=OFF` builds the baseline version only, and so do
  ThreadSanitizer builds that CMake recognises (#23). GCC 11 builds have the
  AVX2 version since #30. ARM results differ from x86 at roundoff level, as
  upstream's do.
- The FFTs of lines and small grids use upstream's plan. On planes of 2^16
  points or more the blocked transforms (#18) give upstream's bits on most
  grids and differ by at most 3e-16 of the largest value on wide grids with few
  rows.
- Since #16, every pull request kept the results of the `main` it started
  from bit for bit, except where its entry below says otherwise.
- The option `CRACKLET_SINGLE_PRECISION_HISTORY` (default `OFF`) stores the
  convolution history as `float`. With it off nothing is compiled
  differently. With it on:
  - Results differ from the default build by up to about 1e-6 of the field
    scale: 1e-11 to 1e-9 with rate and state, 1e-8 to 1e-6 with the cohesive
    laws, level over the run on a propagating crack. Value by value, up to
    about 1e-4 for values above a thousandth of their field's maximum.
  - With identical materials and a slip-weakening (cohesive) law, broken
    points can be flagged in contact (crack state 3) instead of open (state
    2): the normal opening is zero in exact arithmetic, and upstream's
    contact test compares it with -2.2e-16 m (bug 55 in
    [upstream-bugs.md](upstream-bugs.md#55-the-contact-test-compares-an-opening-in-metres-with-machine-epsilon)).
    That changes `getCrackTipPosition`, `getNbBrokenNodes`, the tip window
    of the energy `Integrator` and `SimulationDriver::launchCrack`, so that
    upstream's 2D example `mode_II_slip_weakening.cc` arrests its crack.
    Interface tractions at such points are tiny instead of exactly zero.
    With a normal load of exactly zero (question 8) the flags are those of
    the default build. Rate-and-state runs are not affected. The option is
    not for homogeneous slip-weakening runs that use the crack state or the
    tip position unless their normal load is exactly zero.
  - Results do not depend on the number of threads, and a paused run
    continues bit for bit.
  - Restart files keep upstream's format and layout (doubles); the file
    holds the stored values, and a file of the default build or of upstream
    is rounded as it is read, so restarts load and run in all directions
    between the two builds and upstream.
  - `Simulation_Summary.cra` says that the option is on, in its block of
    build information.
  - Five upstream test programs (seven with the baseline sweep only) print a
    different last digit and fail against their unchanged `.verified` files.

  Nothing else changes: API, Python module and output formats are those of
  the default build
  ([design/convolution-engine.md](design/convolution-engine.md#single-precision-history),
  question 54 in [questions-for-maintainers.md](questions-for-maintainers.md#54-is-a-single-precision-history-acceptable-for-your-science)).

## Interface laws and user code

- Threads. The point loops of `CohesiveLaw`, `CohesiveLawViscoelastic` and
  `RateAndStateLaw` run on the OpenMP threads above size thresholds (#12,
  #23; [design/threading.md](design/threading.md#thresholds)). Results,
  warnings and error messages are those of the serial loop, with one
  exception: if the Newton solver of `CohesiveLawViscoelastic` fails at points
  handled by different threads in the same step, the diagnostic lines printed
  before the error can belong to another failing point than with the serial
  loop. They are printed one point at a time, never interleaved.
- User code runs on one thread. A user subclass of `CohesiveLaw` or
  `CohesiveLawViscoelastic`, a user formulation (a subclass of a built-in one
  included) or a contact law of a user type (a subclass of `CoulombLaw` or
  `RegularizedCoulombLaw` included) keeps the whole update on the calling
  thread, so user code is never called from several threads at once (#12).
- Formulations are called as upstream calls them: in index order, for every
  point that has opened or is broken, before any velocity is updated.
- Contact laws of a user type are called as upstream calls them (#40): after
  the stuck velocities of every point are set, with the x index in the outer
  loop and the z index in the inner loop. The built-in contact laws, which
  read only their own point, are called in memory order (x fastest), on
  threads above the threshold (#7, #12). One difference from upstream
  remains: if a user contact law writes the velocities or the dynamic
  stresses of a point not yet visited, the visit of that point computes its
  stuck velocities again from its stresses, so a written velocity is lost and
  a written stress is used. Upstream kept a written velocity in the
  components where the point stayed stuck and ignored a written stress.
  `src/contact_law.hh` and the comment above
  `CohesiveLaw::updateInterfaceConditions` in `src/cohesive_law.cc` state what
  each hook sees.
- With `preventSurfaceOverlapping(nullptr)` a closed point has a shear
  strength of zero, frictionless contact, which the maintainers confirmed is
  intended (#7, question 1). Upstream left the value uninitialised.
  `CohesiveLawViscoelastic` on the same path no longer dereferences a null
  pointer.
- `RateAndStateLaw::setV0` takes exactly two values, the x and z components
  of `V_0`, as its Python documentation says, and sets them on every element
  (#46). Upstream looped over three directions: every call read `v_0[2]` and
  wrote one value past the end of `V_0`, and on a 3D grid the first element
  of every row after the first got x = `v_0[2]`. The other elements get the
  values they got before.

## FFTW and the host program

- `CrackProfile` sets up FFTW, not `DataRegister` (#15). `fftw_cleanup` runs
  when the last profile with an FFT set-up releases it: through
  `finalizeFFT`, an assignment or, since #49, its destructor. Destroying one
  model no longer invalidates the plans of another; upstream called
  `fftw_cleanup` in every model destructor (bug 19 in
  [upstream-bugs.md](upstream-bugs.md#19-destroying-a-model-invalidates-the-fft-plans-of-every-other-model)). A host program that
  keeps FFTW plans of its own still loses them when the last cRacklet profile
  with FFTs goes, as with upstream, and since #49 that includes a standalone
  `CrackProfile` that goes out of scope without `finalizeFFT`. `initFFT` on a
  profile that already has a set-up replaces it without calling
  `fftw_cleanup` (#49).
- A copy of a `CrackProfile` gets no FFT set-up, a move takes it, and an
  assignment releases the target's (#15). Upstream's implicit copy shared the
  buffer and plans of the original.
- The library no longer calls `fftw_init_threads` and no longer links
  `libfftw3_omp` (#18). A host program that makes multi-threaded FFTW plans
  of its own calls `fftw_init_threads` itself, as FFTW requires.
- `initFFT` fixes the number of threads of the blocked transforms from
  `omp_get_max_threads()` at that moment, so raising the thread count after
  `SpectralModel::initModel` gives those transforms no more threads; a lower
  count takes effect. Speed only.
- After `computeStress()` the spectrum buffer of a stress profile, reachable
  only through `getSpectrum()` (new in #6), holds a destroyed transform input.
  `SpectralModel` no longer allocates upstream's private buffer `F_k`.

## Inputs that now stop with an error

Upstream accepted these with undefined behaviour, a crash or silently wrong
results. The fork stops with a message through `cRacklet::error`, which, as
in upstream, ends the process (question 28):

| Input | Message | Since |
|---|---|---|
| `DataDumper::dump(name)` with a name no dumper writes to (upstream: segmentation fault) | `No dumper writing to <name>` | #9 |
| A kernel cut-off that leaves a mode a history length of 0, or an unbounded one with an unknown number of time steps (upstream: division by zero, or an allocation of 2^32 entries per mode) | `The kernel cut-off time ... is too short for the mode with modal number ...` | #16 |
| A quotient `time_cut/(dx*modal_number)` that is NaN, infinite or negative, or of 2^32 or more with an unknown number of time steps (upstream: undefined conversion) | `The kernel cut-off time ... gives ... time steps of history ...`, `... keeps more time steps of history than ...` | #43 |
| A history that needs a kernel beyond the last sample of its kernel file, for the built-in `KernelFunctor` (upstream: read past the samples) | `The kernel cut-off time is longer than the kernel file ... covers` | #44 |
| A restart file of the wrong size, or one that cannot be written | see "Restart and output files" | #16, #44 |
| `RateAndStateLaw::setV0` with other than two values (upstream: out-of-bounds read or write) | `setV0 takes the two shear components (x, z) of the steady-state velocity, but got a vector of size N` | #46 |
| `CrackProfile::stridedFFT` or `backwardFFT()` before `initFFT` | `CrackProfile::... called before initFFT(...)` | #6, #18 |
| A vector shorter than what the setter reads, given to `SpectralModel::setLoadingShape` (after `initModel`), `setLoadingFromVector`, `perturbLoadingFromVector`, `setDisplacements`, `setVelocities`, `RateAndStateLaw::setVelocityPredictor` or `perturbState(std::vector<Real>)`, from C++ or Python (upstream: read past the end of the vector). A longer vector is accepted as before. | `<Class>::<setter> needs a vector of at least N values (...), but got a vector of size M` | #61 |

With the shipped kernel files (last sample at tau = 100) the kernel check
affects only runs with a cut-off time above 100 whose number of time steps
does not keep every history inside the file; a cut-off of 100 or less is
never affected, and user subclasses of `KernelFunctor` are not checked. The
legacy paths `ConvolutionManager::loadKernel(std::string)` and
`SpectralConvolutionManager::loadKernel` are still public and still
unchecked; `SpectralModel` no longer uses them.

## Other upstream bugs the fork fixes

Each changes behaviour only where the bug did. [upstream-bugs.md](upstream-bugs.md)
lists every upstream bug found, fixed or not, with the commit of each fix.

| Where | Upstream | Fork | Since |
|---|---|---|---|
| `DataRegister::getCrackTipPosition`, `getCohesiveTipPosition` with every point up to `x_end = nx` broken or cohesive | read the first point of the next row, or past the end of the array on the last row | stop at `x_end`; the returned positions are unchanged | #44 |
| Destroying a `SpectralModel` on which `initModel` was never called | crash, from C++ and from Python (`m = cracklet.SpectralModel(); del m`) | destroyed cleanly | #41 |
| A model with two materials whose bottom Poisson ratio prints fewer digits than the top one (top 0.35, bottom 0.05) | asked for the bottom kernel files of a wrong ratio (`nu_.55_h11b.dat`) and stopped | reads the files of its own ratio (`nu_.5_h11b.dat`); every other model reads the same files in the same order with the same output | #50 |
| `CohesiveLawViscoelastic::initPowerLawFormulation` | a `memcpy` of `lim_velocity` onto itself, undefined behaviour without effect | removed | #32 |
| `spectral_convolution_manager.hh` included twice | compile error | include guard | #32 |
| A points dumper on 49, 98, 103, 107, 161, 187, 196 or 197 points (below 200) | left scalar fields out and, on all but 161 and 187, a component of vector fields | writes every value; other grid sizes unchanged | #61 |
| Python `CrackProfile.__call__(i)` with `i` outside `[0, size)` | read outside the profile | `IndexError` | #61 |
| Build system | see "Build system" | | #3, #5, #42, #61 |

## Upstream tests and examples

Upstream's `tests/` and `examples/` directories, unchanged, were built against
the fork's sources. All 28 upstream tests pass (`ctest`, 1 thread). The fork's
`cmake/diff.sh` was used, which fails a test on a non-zero exit status as well
as on an output difference, so this is stricter than upstream's own harness.

All upstream C++ examples compile against the fork except `single_asp_3d.cc`
(see above). `tools/compat/run_examples.sh` then ran each example of that
build and of the upstream build, with small arguments, one thread and a limit
of 90 seconds, and compared stdout and every file written:

| Examples | Result |
|---|---|
| `cst_speed_fracture`, `cst_speed_fracture_2d_3d`, the six slip-weakening examples of `005_friction`, `travelling_pulse`, `onset_of_sliding` (200 steps), `printKernels`, `size_checking` | finish with both, all files identical |
| `alu_homa`, `andrews_transition`, `rate_and_state_hybrid`, `rate_and_state_hybrid_symplectic`, `viscoelastic` | still running after 90 s with both; outputs not compared |
| `mode_III_rate_and_state`, `mode_II_rate_and_state` | stop with the same input error with both, identical output up to that point: the default input file `input_PMMA.dat` is not in the repository, and the shipped `input_rate_and_state.cra` has no parameter `k` |
| Python: the five scripts of `004-mode-III-slip-weakening`, `mode_III_RAS_3D.py` | finish with both, all files identical |
| Python: `modeI.py`, `modeI_increasing_load.py`, `modeI_viscoelastic.py`, `hybrid.py` | still running after 90 s with both |
| Python: `bimaterial.py` | fails the same way with both: `initPointsDumper()` rejects the NumPy integer array it is given |

`onset_of_sliding` ran one build at a time: two copies side by side did not fit
in the 8 GB of the test machine.

## Environment variables and run-time settings

Upstream reads no environment variable of its own. The fork reads four, and
none of them changes results, restart files or output files; they change which
thread does which work, or how memory is backed.

| Variable | Read since | Effect |
|---|---|---|
| `OMP_WAIT_POLICY` | #23 | `passive` tells the library that idle OpenMP threads sleep. On a team of four threads or more, the point loops of `SpectralModel` and `CohesiveLaw` and the transforms of the two sides then need 512 interface points per thread before they use threads, and the rate and state law 64 elements per thread; `CohesiveLawViscoelastic` has no per-thread minimum ([design/threading.md](design/threading.md#thresholds)). Anything else, or nothing, gives the rule for spinning threads. |
| `GOMP_SPINCOUNT` | #23 | `0` means the same as `OMP_WAIT_POLICY=passive` (GCC's runtime). An empty value makes libgomp print a warning; unset the variable instead. |
| `KMP_BLOCKTIME` | #23 | `0` (also `0ms`, `0us`, `0s`) means the same (LLVM's runtime). |
| `CRACKLET_HUGE_PAGES` | #30 | `0` stops the engine from advising the kernel to back its arrays with transparent huge pages. Any other value, or none, keeps the hint. Read once, when the first engine is built. Turn it off for short runs on machines whose memory is fragmented, where the hint made set-up take more than ten seconds longer; leave it on for long runs ([design/convolution-engine.md](design/convolution-engine.md#known-limits)). |

The three OpenMP variables are read once, with case and surrounding blanks
ignored, at the first point loop that needs them: a loop on a team of four
threads or more, on an interface at or above the base threshold of its loop.
That can be before the first time step (the jump fields at initialisation, a
load setter), or never on a small model. A variable changed after that read is
not seen ([design/threading.md](design/threading.md#idle-threads-that-sleep)).

Settings the library does not read but that matter on many-core nodes, from
measurements on a 96-core single-socket server with four NUMA nodes
([../benchmarks/results/many-threads-epyc9654.md](../benchmarks/results/many-threads-epyc9654.md)):

- `OMP_NUM_THREADS` equal to the number of cores the job has, one thread per core.
- `OMP_PROC_BIND=close` and `OMP_PLACES=cores`. Unbound threads were 10% slower
  on idle cores and many times slower when other jobs shared some of the cores,
  because every barrier waits for the slowest thread. GCC's runtime does not bind
  threads by default, and SLURM confines a job to its cores without ordering the
  threads within them.
- `numactl --interleave=all` (or the list of the threads' NUMA nodes) gained
  about an eighth at 32 and 64 threads on that server. On a two-socket node it
  may help less or lose; compare one run with it and one without on each kind
  of machine. `benchmarks/cluster/bench_node.sh` does that comparison.

The build options that change which code runs, `CRACKLET_OPTIMIZE_FOR_HOST_CPU`
and `CRACKLET_SWEEP_VERSIONS`, are described under "Build system".

## Observable differences, by pull request

The history: every difference we found between upstream and `main`, under
the pull request that introduced it, as written when it merged. A later
entry can change an earlier one; the topic sections above give the current
behaviour. Each entry was checked in the code, and where possible by running
it.

#2 CI. Adds `.github/workflows/ci.yml`. No effect on the library. The unit
tests link `stdc++fs` only for GCC older than 9, so they link with Apple clang
and recent GCC.

#3 Release info. `get_release_info.sh` escapes double quotes in commit
messages. Upstream fails to build a checkout whose last commit message
contains `"`; the fork builds it and prints the message, quotes included, in
the git block of `Simulation_Summary.cra`. `get_release_info.sh` still
replaces backslashes by the letters `bed`, as upstream does.

#4 Kernel table. Adds the class `PreintegratedKernels` (`src/preintegrated_kernels.*`),
compiled into the library and exported, but not installed and not used by any
code path on `main` yet. No observable effect apart from the new symbols.

#5 Test harness and OpenMP linking.
- Targets that link `cRacklet` are compiled with OpenMP and get
  `CRACKLET_USE_OPENMP` (see the incompatibility above). Upstream defined
  `CRACKLET_USE_OPENMP` with `add_definitions` for its own build tree only;
  no header uses it.
- `examples/003_3d_asperity/single_asp_3d.cc` declares `max_num_threads`, so it
  compiles with OpenMP, and its 2D phase runs on one thread.
- `cmake/diff.sh` fails a test when the program exits with a non-zero status;
  upstream only compared stdout. Tests without a reference output now run and
  must exit with 0 (`test_rate_and_state_refinement` had never run before).
- The Python test scripts exit with the status of pytest.

#6 Spatial fields.
- New `CrackProfile::backwardFFT()` and `CrackProfile::getSpectrum()`.
  `backwardFFT()` reports an error if called before `initFFT`.
- The jump fields are allocated at the first step and reused. As explained
  above, this changes nothing a user can observe.
- `SpectralModel` no longer allocates its private buffer `F_k`; the stress
  spectrum is written into the FFT buffer of the stress profile, so after
  `computeStress()` that buffer (reachable only through the new
  `getSpectrum()`) holds a destroyed transform input.
- Results are bitwise identical on x86-64. The loops keep each product and sum
  in a separate statement, so clang does not contract them; GCC may still
  fuse them into multiply-adds on a target with FMA (for example with
  `-march=native`), and results then differ at roundoff level.

#7 Interface laws.
- When `preventSurfaceOverlapping(nullptr)` is used, as in six of the
  `005_friction` examples, `single_asp_3d` and the five Python slip-weakening
  examples, a closed crack point has a shear strength of zero (frictionless
  contact). Upstream left this value uninitialized, so it was whatever was on
  the stack. The upstream tests give byte-identical output with the fork, so
  none of them depends on that value.
- `CohesiveLawViscoelastic` with overlap prevention and no contact law used to
  dereference a null pointer; it now behaves like `CohesiveLaw` (strength
  zero).
- In 3D, `computeVelocities` visited the interface points in memory order
  (x fastest) instead of z fastest, and called the contact law in this
  order; `contact_law.hh` said that the order is unspecified. Since #40 this
  holds only for the built-in contact laws, which read only their own point
  (`RegularizedCoulombLaw` stores its history per point): a contact law of a
  user type is called in upstream's order again (see #40).
- New virtual `CohesiveFormulation::updateInterfaceStrength` and the
  `CohesiveFields` struct (see the API section).
- `RateAndStateLaw`: when a time step is retried with a finer internal step,
  only the state variable is restored to its value before the step. Upstream
  also restored the friction coefficient and the frictional strength, but the
  retry overwrites both for every element, so the results are the same.

#8 Package config. `find_dependency(OpenMP COMPONENTS CXX)` asks for the C++
component only, so a downstream project that also enables C or Fortran does
not need OpenMP for those languages. A downstream project now needs CMake to
find OpenMP for C++ when cRacklet was built with OpenMP; with upstream it
needed only a compiler that accepts `-fopenmp` at link time.

#9 Dumpers.
- Binary files are flushed after every dump, like text files already were, so
  a file read while the simulation runs holds only complete dumps. The final
  contents are unchanged.
- `DataDumper::dump(name)` with a name that no dumper writes to prints
  `!!! cRacklet Error !!! No dumper writing to <name> !` and aborts, like
  every `cRacklet::error`. Upstream inserted a null dumper into its map and
  died with a segmentation fault (and a later `dumpAll()` would crash on the
  same entry). Both checked with a small program.
- `PointsDumper::dump` reads each field once and no longer changes the
  protected members `start` and `field_name` of the dumper as a side effect.
  A user subclass reading them after a dump would see the constructor values
  instead of the last point and field.
- `Dumper::dump<Bed>()` no longer checks with `dynamic_cast` whether the
  object is a `PointsDumper`; `PointsDumper` writes through its own `dump()`.
- Text values are formatted with `std::to_chars` instead of the stream; the
  characters are the same (unit test `test_text_output_format`), and the
  dumpers fall back to the stream when it has non-default flags or a locale
  other than the classic one.

#10 Tests only (dumper output against upstream bytes).

#12 Interface laws on several threads.
- The point loops of `CohesiveLaw`, `CohesiveLawViscoelastic` and
  `RateAndStateLaw` run on the OpenMP threads: the cohesive laws on teams of four threads or
  more from 4096 interface points on, the rate and state law from 256
  elements on teams of four or more and from 1024 elements on teams of two or
  three. #23 changed these thresholds (see there). Smaller interfaces and teams run serially as before. Results,
  output files, warnings and error messages are bitwise identical to the serial
  code at every thread count.
- A law that involves user code keeps its update on one thread: a user
  subclass of `CohesiveLaw` or `CohesiveLawViscoelastic`, a user formulation
  (including a subclass of a built-in one) or a user `ContactLaw`. User code
  therefore never runs on several threads at once.
- If the Newton solver of `CohesiveLawViscoelastic` fails at points handled by
  different threads in the same step, the diagnostic lines printed before the
  error can belong to another failing point than with the serial loop. They
  are printed one point at a time, never interleaved.
- `RateAndStateLaw`: the private member `phi_at_step_start` became
  `phi_after_step` (the new state variables of a step, copied into `phi` once
  every element succeeded). The class size is unchanged.

#15 FFT threads and compiler flags.
- The Release flags gain `-fno-math-errno` with GCC and Clang; no result
  changes. New option `CRACKLET_OPTIMIZE_FOR_HOST_CPU` (default OFF).
- `CrackProfile` sets up FFTW itself instead of `DataRegister`.
  `fftw_cleanup` runs when the last profile with FFTs is finalized, so
  destroying one model no longer invalidates the plans of another.
- A copy of a `CrackProfile` no longer shares the FFT buffer and plans of the
  original; assignment finalizes the target's FFTs; `initFFT` on a profile
  that already has FFTs replaces them instead of leaking them.
- Upstream ran every FFT on all OpenMP threads, and on grids whose sides are
  not powers of two its results depended on the thread count
  (`test_asperity_restart` differs in nine restart files between 1 and 16
  threads). The fork's FFT results do not depend on the thread count.

#16 Block convolution engine. `SpectralModel` computes its history
convolutions with `ModalConvolutionEngine` (`src/modal_convolution_engine.*`,
not installed) and the kernel table of #4; `ConvolutionManager`,
`SpectralConvolutionManager` and `RingBuffer` are unchanged and no longer used
by `SpectralModel`.
- Results differ from upstream at roundoff level: the same terms are summed in
  a different order. On the upstream tests the largest difference is 4.1e-13 of
  the field scale (restart files of `test_bima_fract_restart` after 2001
  steps); on a 20001-step rate and state run, 1.3e-12. Crack positions are the
  same and the printed test output is unchanged.
- Results do not depend on the number of threads. They depend on the x86
  instruction set the main sweep runs on: the library compiles that loop for
  the baseline and x86-64-v3 (AVX2, FMA) and picks one at load time (#16
  also had an x86-64-v4 AVX-512 clone, removed in #27, see below), while
  the rest of the engine is compiled for the baseline. The same binary
  therefore gives roundoff-level differences between AVX2 and
  older x86 nodes: a build restricted to the baseline clone differs from the
  AVX2 clone by up to 1.1e-13 of the field scale in the velocities after 600
  steps of the 256x64 asperity case (6e-16 in the histories). Continuing a
  paused run on a node of the other kind is no longer bitwise identical to the
  uninterrupted run. Upstream gave the same bits on every x86-64 machine. On
  one node, continuation after a restart is bitwise identical. #27 removed
  the AVX-512 clone: it gave the same bits as the AVX2 clone, but was 7 to
  10% slower on whole runs on an Intel Ice Lake server CPU at 1 to 8 threads,
  and tied it when limited to 256-bit vectors. AVX-512 machines run the AVX2
  clone.
- `initModel(beta, true)` prints the memory of the new engine and kernel table
  in the same line of text: 220.7 MB instead of 298.2 MB at 256x64 with 600
  steps.
- A history length of 0 or `UINT_MAX` (time cut shorter than two steps,
  respectively shorter than one step with an unknown number of steps) stops
  with an error message; upstream divided by zero on the first step,
  respectively tried to allocate 2^32 entries per mode.
- A convolution restart file that is shorter or longer than the model expects
  is an error; upstream read it silently. Writing a restart file that cannot be
  opened or written is an error. Importing a 2D restart into a 3D model
  requires, as with upstream, the same history lengths for the imported modes
  (see Restart and output files).
- In 2D and on the k = 0 and m = 0 modes the traction is computed in a rotated
  basis whose terms include `0 * u`; an infinite or NaN displacement component
  therefore reaches the other traction components, where upstream kept it out.
  This only matters once a run has already gone non-finite.

#18 Blocked row and column FFTs.
- On planes of at least 2^16 points the 2D FFTs are computed as 1D
  transforms over fixed blocks of rows and of columns, on all threads. With
  FFTW 3.3.10 the results are bitwise those of upstream's serial plan on most
  grids; on wide grids with few rows (512x128, 768x128, 1024x64, 4096x64)
  some values differ, by at most 3e-16 of the largest value. Lines and
  smaller grids, which include every upstream test, use upstream's plan.
- FFTW's multi-threaded plans are no longer used, and cRacklet no longer
  calls `fftw_init_threads`. A host program that makes multi-threaded FFTW
  plans of its own has to call it itself, as FFTW requires.
- On one thread, a plane of at least 2^16 points costs a little more than
  with upstream's plan: the FFTs alone take 2.5% longer on 512x128, 1.3% on
  1000x1000 and 0.9% on 1024x1024 (0.1 to 0.3% of the run time). This was
  accepted: using upstream's plan when only one thread is available would
  make results depend on the thread count on the wide grids where the two
  methods differ in bits.
- The library no longer links `libfftw3_omp` (nothing calls it any more), so
  the exported package needs FFTW3 without its OpenMP library, and a build
  with clang and libomp no longer loads GCC's libgomp through FFTW.

#19 Threads for the rest of the time step. No observable difference: the
displacement update, jump fields, normalisation and load setters run on
threads above a size threshold, with results bitwise those of the serial code.

#17 Block buffer. The samples of the current block are kept in a buffer laid
out mode after mode (engines of at least 4097 modes), the partial sums are
laid out lane by lane, the sweep reads each tile in three passes, and the
engine arrays get transparent huge pages on Linux (since #30,
`CRACKLET_HUGE_PAGES=0` turns them off). Results, restart files and output
files are bitwise those of #16; the engine of a 3D model needs 5% more
memory (4.32 instead of 4.11 GB at 512x512 in the production configuration,
still 27% below upstream).
- `tools/compat/cross_restart.py`, case `cohesive_2d_to_3d`: the driver
  paused that case with a 3D model, because the case name ends with `_3d`, so
  the 2D-into-3D import read a file of a 3D model. Upstream reads such a file
  without complaint, taking the step count from the wrong bytes; since the
  restart checks of #16 the fork rejects it ("longer than this model
  expects"), which is how the driver error came to light. The earlier
  bitwise results for this case (all 1445 comparisons above) compared two
  builds reading the same wrong bytes. The driver now pauses a 2D model, and
  the case checks the import it was meant to check.

#23 One threading rule for the laws and the time step.
- The point loops of `SpectralModel` and of `CohesiveLaw` use threads from
  8192 interface points on teams of two or three threads and from 4096
  points on teams of four or more (`cRacklet::point_loop_threshold` in
  `point_threads.hh`). `CohesiveLawViscoelastic` uses threads from 512
  points on any team of two or more; `RateAndStateLaw` keeps 1024 elements on
  two or three threads and 256 on four or more. Results are bitwise those of
  the serial code at every thread count, as before.
- When idle OpenMP threads sleep, a team of four threads or more also needs
  512 points per thread for the cohesive and model loops and 64 elements per
  thread for the rate and state law. The library reads this from the
  environment, once, at the first loop that needs to know, with case and
  surrounding blanks ignored: `OMP_WAIT_POLICY=passive`, `GOMP_SPINCOUNT=0`
  (GCC's runtime), or `KMP_BLOCKTIME=0`, also written `0ms`, `0us` or `0s`
  (LLVM's runtime). It was then the only setting the library reads from the
  environment for its own decisions (#30 adds `CRACKLET_HUGE_PAGES`). It
  changes which thread computes which point, so it changes the speed, never
  the results.
- Not detected: a program that calls `kmp_set_blocktime()`, a variable
  changed after the library read it (at the first point loop on four or more
  threads at or above its base threshold, which can come before the first
  time step, or never on a small model), the shorter spinning of GCC's runtime
  when there are more threads than CPUs, and threads that fall asleep after
  spinning for a while because a program leaves long gaps between time
  steps. Such runs get the rule for spinning threads, which costs speed only.
  To get the other rule on purpose, set `OMP_WAIT_POLICY` before the program
  starts: `passive` gives the rule for sleeping threads, anything else (or
  nothing) the rule for spinning ones. The variable changes the OpenMP
  runtime's behaviour as well, which is what the rule follows.
- With sleeping threads on 16 threads, skipping the per-thread minimum made
  every step of the 4096-point asperity case about a quarter of a millisecond
  slower, because all the threads are woken in four more regions; the
  measurements, and an earlier figure from the pull request that should not
  be used, are in
  [design/threading.md](design/threading.md#measured-per-thread-minimum).
- Not installed: `point_threads_internal.hh` with the decision and the block
  split (`cRacklet::internal`). The protected `InterfaceLaw::useThreadsFor`
  and `getPointBlockOfThisThread`, and the constants `min_points_for_threads`
  and `min_points_for_small_teams` of #12, are removed; no upstream code had
  them.
- `CrackProfile::stridedFFT` on planes of 2^16 points or more copies the
  spectrum on the threads of the transform; the bytes are the same.
- ThreadSanitizer builds (`-fsanitize=thread` in the C++ flags) no longer
  compile the instruction-set clones of the convolution sweep, whose
  resolver crashed at load under the sanitizer; such builds run the baseline
  clone, whose results differ from the AVX2 clone at roundoff level (see #16).

#24 Engine on one thread. The sweep skips the convolutions of an input that
has been exactly zero in every sample so far (u3 in an in-plane 2D run, u2
with the rate and state law), and its uT pass covers all lanes of a block at
once. Results, restart and output files are bitwise those of `main` with #23
and #27.

#30 Switch for huge pages; AVX2 sweep with GCC 11. Results, restart files and
output files are bitwise those of `main`.
- New environment variable `CRACKLET_HUGE_PAGES`: when it is `0` the engine
  no longer advises the kernel to use transparent huge pages for its arrays
  (read once, when the first engine is built; any other value, or none,
  keeps the hint, as before #30). Speed only: on a server with fragmented
  memory the hint cost 13 to 16 s of set-up per run; where huge pages are
  available it gains 4 to 22% in the time loop (see
  design/convolution-engine.md, Known limits).
- A GCC 11 build now has the AVX2 sweep (a `target("avx2,fma")` version),
  with the bits of the `x86-64-v3` clone of newer compilers, where it had
  only the baseline sweep. A GCC 11 build's results on AVX2 machines
  therefore change at roundoff level, to those of GCC 12 and newer builds.
  The configure step says which sweep versions are built. To turn the
  versions off (ThreadSanitizer builds that CMake does not recognise), set
  `CRACKLET_SWEEP_VERSIONS=OFF`.

#27 AVX-512 clone removed. The convolution sweep is compiled for baseline
x86-64 and `x86-64-v3` only, so AVX-512 machines run the AVX2 clone (see #16
above). The removed clone gave the same bits, so results on those machines are
unchanged. `tools/compat/cross_restart.py` gains `--upstream-launcher` and
`--fork-launcher`, which put a command such as an emulator in front of the runs
of each build.

#29 Tests only. Upstream's `test_constant_speed_writing_time_ctrl` and
`test_constant_speed_writing_space_ctrl` share a ctest `RESOURCE_LOCK`,
because both write and read `./test_time_loading_file.txt`.

#32 Readability and two upstream one-liners. Results, output files and the
API are unchanged.
- `CohesiveLawViscoelastic::initPowerLawFormulation` no longer copies
  `lim_velocity` onto itself with `memcpy`, which did nothing and is
  undefined behaviour for overlapping ranges.
- `spectral_convolution_manager.hh` has an include guard
  (`__SPECTRAL_CONVOLUTION_MANAGER__`), so including it twice compiles.
- `interface_law.hh` no longer includes `<limits>` and `<omp.h>` itself; the
  headers it includes first bring both, and the file is again upstream's.

#35 Engine readability. The compiler sees the same sweep, and results,
restart files and output files are bitwise those of `main`. The error for a
convolution restart file that cannot be opened names the file.

#37 Threading rule documented. The protected static
`CohesiveLawViscoelastic::viscoelastic_point_threshold` of #23 (never in
upstream) is a constant in `cohesive_law_viscoelastic.cc`, where
`pointLoopThreshold()` is now defined; the call was already virtual. Results
are bitwise those of `main`.

#39 Option `CRACKLET_SWEEP_VERSIONS`, default `ON`. `OFF` skips the compile
probes and builds the baseline sweep only, as setting the probe results
`CRACKLET_HAVE_TARGET_CLONES=OFF` and `CRACKLET_HAVE_SWEEP_AVX2_FMA=OFF` did
before (that still works). The detection moved into
`cmake/cRackletSweepVersions.cmake`, with the same cache variables, messages
and flags.

#40 User contact laws see this step's velocities. With a contact law whose
exact type is not `CoulombLaw` or `RegularizedCoulombLaw` (a class derived
from one of them included), `CohesiveLaw` and `CohesiveLawViscoelastic` again
set the stuck velocities of every point before the first call of the contact
law, and call it with the x index in the outer loop and the z index in the
inner loop, as upstream did. From #7 to #40 such a contact law read the
previous step's velocities at the points not visited yet, and in 3D was
called in memory order. One difference from upstream remains: if a contact
law writes the velocities or the dynamic stresses of a point not yet
visited, the visit of that point computes its stuck velocities again from its
stresses, so a written velocity is lost and a written stress is used.
`contact_law.hh` documents the order and what a user contact law sees,
including the calls from `initInterfaceConditions` and from the first step,
both with step number 0. Results with no contact law or a built-in one are
unchanged, bit for bit.

#41 Two fixes in `SpectralModel`.
- `computeStress()` called by one thread of a parallel region of the caller
  (inside `omp single`, say) gives the stress of a call from serial code.
  From #19 to #41 it wrote only that thread's share of the traction spectrum
  on grids of fewer than 2000 modes, or when the calling thread allowed one
  thread to the regions it opens, and every stress value was wrong. Upstream
  computes the whole spectrum there. Calls from serial code, as in the
  repository's programs and the Python module, give the same bits as before.
- A model on which `initModel` was never called (default-constructed, or
  constructed with its parameters only) can be destroyed. Upstream crashes
  there, from C++ and from Python (`m = cracklet.SpectralModel(); del m`).

#42 Build system (details under "Build system" above). A plain `cmake ..`
without a build type builds Release, where upstream's default build had no
optimisation flags, so results differ from such a build at roundoff level.
Release flags given in `CMAKE_CXX_FLAGS_RELEASE` are honoured, with
`-fno-math-errno` appended unless they contain `-fmath-errno`; a
`-fmath-errno` given through `CXXFLAGS` or `CMAKE_CXX_FLAGS` is still
overridden, as before. A parent project that adds cRacklet with
`add_subdirectory` keeps its own flags. The URL in `Simulation_Summary.cra`
has no user name or password, and the commit shown is the current one, also
after rebuilds; outside a git checkout of cRacklet the block says so and holds
no git information. GoogleTest comes from an installed package or from its
release archive. The CMake minimum is 3.11, and 3.18 with the unit tests.
`-DFORCE_COLORED_OUTPUT=ON` configures. For users of a private fork: still
compiled into the library and written to every output folder are the remote
URL's host and path, the name and email of the author and committer of the
last commit (and of the last commit of `origin/master` in a clone that has
it), with hash, dates and message, and `git status -uno` (branch name and the
names of modified files). The full working-tree diff is compiled into the
library binary (into every executable with `BUILD_SHARED_LIBS=OFF`) but not
written to output files.

#43 History lengths of very long cuts. `ModalConvolutionEngine::historyLengths`
bounds the length by the number of time steps before converting it to
`UInt`. Results, restart files and output files are bitwise those of `main`.
- A quotient `time_cut/(dx*modal_number)` of 2^32 or more gives the number of
  time steps, or stops with an error message when the number of time steps is
  unknown. Upstream's conversion was undefined behaviour there.
- A quotient that is NaN, infinite or negative stops with an error message.
  Upstream's conversion was undefined behaviour for NaN, infinity and -1 or
  less; a quotient between -1 and 0 acted as a cut shorter than one step.
- Every other input gives upstream's history lengths.

#44 Kernel file bound, tip search, field restart files. Fixes of three
upstream defects. Results, restart files and output files are bitwise those
of `main`.
- A model whose convolution history needs the kernel beyond the last sample
  of a kernel file stops at set-up with "The kernel cut-off time is longer
  than the kernel file ... covers". The message gives the largest cut-off the
  file allows and says that a smaller number of time steps also works.
  Upstream read past the end of the samples without a message. With the
  shipped files (last sample at tau = 100) this affects runs with a cut-off
  time above 100 whose number of time steps does not keep every history
  inside the file; a run with an unknown number of steps (0) counts as long.
  A cut-off of 100 or less is never affected, and user subclasses of
  `KernelFunctor` are not checked. The legacy paths
  `ConvolutionManager::loadKernel(std::string)` and
  `SpectralConvolutionManager::loadKernel` are still public and still
  unchecked; `SpectralModel` no longer uses them.
- `ConvolutionManager::KernelFunctor` gains the public methods `coversTau`,
  `getLastSampleTau` and `getFileName` and a `std::string` member. It and
  `ConvolutionManager::H_33`, which derives from it, grow from 40 to 72 bytes
  (x86-64, GCC 13.3). The library exports three new symbols: `coversTau`,
  `getLastSampleTau` and the private `PreintegratedKernels::checkFileCoversRows`.
- `DataRegister::getCrackTipPosition` and `getCohesiveTipPosition` no longer
  read the point after `x_end`. Upstream read past the row, and on the last
  row past the array, when the whole row up to `x_end = nx` was broken or
  cohesive. The returned positions are unchanged.
- `DataRegister::restartData` stops with "Writing the restart file ...
  failed" when writing a restart file fails or the file cannot be created,
  and with "The restart file ... is shorter than this model expects" when a
  file is too short. Upstream left a truncated file, or none, without a
  message, and kept the old values of the rest of a field read from a short
  file. This covers the displacement, velocity, load, strength, state, `V_0`,
  `sigma_np1` and contact history files, not `restart_computers.cra`. Files
  written and files read are unchanged, and a longer file is still accepted.

#46 Rate and state fixes (upstream bugs).
- `RateAndStateLaw::setV0` takes exactly two values, the x and z
  components of `V_0`, as its Python documentation says, and sets them on
  every element. Upstream looped over three directions: every call read
  `v_0[2]` and wrote one value past the end of `V_0`, and on a 3D grid the
  first element of every row after the first got x = `v_0[2]`. The other
  elements get the values they got before. An argument of any other length
  now stops with an error; upstream accepted it.
- Restarting a rate and state model from 2D into 3D (`restartModel(true)`)
  gives every 3D row the `V_0` of the 2D model. Upstream gave every row the
  first half of the 2D row twice, so each element in the second half of a
  row took the `V_0` of the element half a row before it; a uniform `V_0`
  came out right. The restart files are unchanged, and restarts between
  models of the same dimension behave as before.

#47 and #48 Benchmark harness only (`benchmarks/`). No effect on the library.
`run.py --resume` keeps failed runs on record and refuses a resume with
another tier or another `libcRacklet`. `run.py` records the SHA-256 of the
`libcRacklet` the cases loaded and the `CRACKLET_*` variables. `compare.py`
now refuses (exit 2) a result set whose cases loaded a `libcRacklet` other
than their build's through `LD_LIBRARY_PATH` or `LD_PRELOAD`, fails a dump
when any run of it failed (also when a rerun succeeded), reports a field file
of the wrong size or an unreadable observable file as a failure instead of
stopping with a traceback, and exits 2 when `results.json` is missing. It
notes, without refusing, differing `CRACKLET_*` variables and two sets that
loaded the same library. A thread count given twice to `run.py` runs once
(#48).

#49 Dumper and FFT set-up fixes.
- A `PointsDumper` whose last field has no values (a jump field before the
  first computation of the jumps) no longer forms an address one past its
  staged values. Builds with standard library bounds checks
  (`_GLIBCXX_ASSERTIONS`, `_LIBCPP_HARDENING_MODE`) stopped there. The files
  written are unchanged.
- The destructor of `CrackProfile` releases the FFT set-up, as `finalizeFFT`
  does. A profile set up with `initFFT` and destroyed without `finalizeFFT`
  leaked its buffer and plans, and `fftw_cleanup` never ran again in that
  process. Calling `finalizeFFT` before destruction still works, and so does
  calling it twice.
- Destroying the last profile that has an FFT set-up now calls
  `fftw_cleanup`, as `finalizeFFT` does; before, a profile destroyed without
  `finalizeFFT` left FFTW untouched. A host program that keeps FFTW plans of
  its own and lets a standalone `CrackProfile` with FFTs go out of scope
  loses those plans.
- `initFFT` on a profile that already has an FFT set-up releases the old one
  without calling `fftw_cleanup`, also when it is the only live set-up. From
  #15 to #49 it ran `fftw_cleanup` in that case, which left the host program's
  own FFTW plans undefined; upstream's `initFFT` never called it.
- Documented, unchanged: `initFFT` fixes the number of threads of the
  transforms from `omp_get_max_threads()` at that moment. Raising the number
  of threads after `SpectralModel::initModel` does not give the FFTs of planes
  of 2^16 points or more more threads. Results are unchanged.

#50 SpectralModel readability. Results, restart files and output files are
bitwise those of `main`. One change of behaviour: the bottom side of a model
with two materials reads the kernel files of its own Poisson ratio also when
that ratio prints fewer digits than the top one. Before, top 0.35 and bottom
0.05 asked for `nu_.55_h11b.dat` instead of `nu_.5_h11b.dat`, and the run
stopped at the missing file or at the check of nu. Such a run now starts;
every other model reads the same files, in the same order, with the same
output. Upstream has the same bug. The private
`SpectralModel::initConvolutionManagers(bool)`, an exported symbol, is now
`SpectralModel::initConvolutionEngines(bool)`; no user code can call it.

#52 Rate and state law readability. Results, restart files and output files
are bitwise those of `main`, and the error messages are unchanged word for
word. The protected statics `element_loop_threshold`,
`min_elements_for_threads` and `min_elements_for_small_teams` of #23 (never
in upstream) are constants in `rate_and_state_law.cc`.

#61 Four upstream bug fixes. Results, restart files and the output of every
test and benchmark case are bitwise those of `main`. A points dumper on some
grid sizes (49, 98, 103, 107, 161, 187, 196 and 197 below 200 points) writes
the values upstream dropped; on every other grid size its files are
unchanged. The setters `SpectralModel::setLoadingShape`,
`setLoadingFromVector`, `perturbLoadingFromVector`, `setDisplacements`,
`setVelocities`, `RateAndStateLaw::setVelocityPredictor` and
`perturbState(std::vector<Real>)` stop with a message when their vector is
too short, from C++ and from Python; a vector of the right size or longer
sets the same values as before, and `setLoadingShape` takes any size before
`initModel`. Python `CrackProfile.__call__` raises `IndexError` for an index
outside the profile, negative ones included. The Python interface configures
with CMake 4 when pybind11 has to be downloaded.

#55 Viscoelastic law readability. Results unchanged. The diagnostics that
`CohesiveLawViscoelastic` prints to standard output before a failed Newton
solve stops the program no longer include the line `Error s : 1`, a value
that was never updated.

#66 Option `CRACKLET_SINGLE_PRECISION_HISTORY` (default `OFF`). With it off,
results, restart files, output files and the engine's machine code are those
of `main`. With it on, the convolution history is stored as `float`: results
differ from the default build by up to about 1e-6 of the field scale, and
with identical materials and a slip-weakening law broken points can be
flagged in contact (crack state 3), which `getCrackTipPosition`,
`getNbBrokenNodes`, the energy integrator's tip window and `launchCrack` see,
unless the normal load is exactly zero (see "Results"). Restart files keep
their format and load in all directions; `Simulation_Summary.cra` says that
the option is on. API, Python module and output formats are unchanged.

#26, #28 and #45 Benchmarks only (`benchmarks/`). No effect on the library.

Pull requests #11, #13, #14, #21, #22, #25, #31, #33, #34, #36, #38, #51 and
#54 changed tests, tools, CI or documentation only, and #20 was closed without
merging.

[#67](https://github.com/thomas0903/cracklet-fast/pull/67) One engine for identical materials. Results, test outputs and field
dumps are bitwise those of `main`, and restart files load in both directions
with upstream's and `main`'s files as before. A model whose two sides share the kernel table
(same Poisson ratio, shear modulus, wave speed and history lengths) has no
convolution engine for its bottom side while the bottom displacement spectrum
is the mirror image of the top one, value by value with +0 and -0 counted equal (displacements along the
interface with the opposite sign, the normal displacement the same). The rate
and state law keeps it so for the whole run, so a homogeneous rate-and-state
model uses about half the memory of `main` (0.54 at 256x256, 512x512 and
1024x1024 in 3D) and a 3D step takes 0.72 to 0.89 of the time of `main`.
What a user can observe besides memory and speed:
- The bottom history file `restart_U_1.cra` written by a model with one
  engine, and the bottom history after a switch, can differ from those of
  `main` in the signs of some exact zeros: 4 values in the runs measured
  (FFTW 3.3.10 on x86-64, the centred patch of `mode2_rate_state_3d` at
  256x256 and at 512x512: imaginary parts of u1 in four modes, all in the
  sample of the eighth step), none in the test programs and in the restart
  checks of `tools/compat`. Every other value and file is the same, either
  build continues from the other's files, and every result is the same.
- Models with a cohesive law, and any program whose two sides stop being
  mirror images, get their bottom engine at the first push where they stop,
  usually the first time step. Its allocation and first touch then fall in
  that step instead of in `initModel`: the same work at another time, which
  shows as a longer first step (seconds at large sizes when huge pages meet
  fragmented memory) and a peak memory reached during the run instead of at
  set-up. The peak never exceeds that of `main`. A switch after the first
  step adds about half the run's memory at that step, and after the first 16
  steps it prints one line on the standard error (the step and the bytes
  added), which is the only new output of the library: a job sized for one
  engine ends there, where `main` would have failed at set-up. Size a job for
  two engines unless the program is known to keep the mirror for the whole
  run.
- `initModel(beta, true)` still prints the memory of two engines, upstream's
  line.
- `SpectralModel` declares a friend class, `SpectralModelTestAccess`, which
  the unit tests define. Its size and its other members are unchanged. The
  private member template `assembleTractionSpectrum<dim>` became
  `assembleTractionSpectrum<dim, mirror_of_top>`, which changes exported
  symbols no user code can call.

#53 (rate and state law, open when this page was last revised): entry to come.

## Upstream issues found on the way

[upstream-bugs.md](upstream-bugs.md) lists every upstream bug found while
building the fork, fixed or not, with what the fork does about each and the
commit of each fix. The questions they raise for the maintainers, and the other
open questions, are in [questions-for-maintainers.md](questions-for-maintainers.md).
