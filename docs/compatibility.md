# Compatibility with upstream cRacklet

This document is for the maintainers of [cRacklet](https://gitlab.com/cracklet/cracklet).
It compares cracklet-fast `main` with upstream commit
`64520a3cec59c8c3db0bd5d5636395d969005c71` and lists every difference we
found, compatible or not, with the pull request that introduced it.

State audited: `main` at `70800bc` (pull requests #1 to #10). Every later
pull request through #30 added its own entry under "Observable differences, by
pull request" and kept the guards of `tests/compat/` passing, so the document
describes `main` at `23fa345`. Checks ran on 1 and 2 December 2026, on x86-64 Linux (Ubuntu 24.04, GCC 13.3, Release, OpenMP) unless noted,
with the macOS ARM build (Apple clang 21, Homebrew libomp and pybind11 3) as a
second platform for the API checks.

## Summary

| Area | Result on `main` |
|---|---|
| C++ API, source level | Compatible. All 523 public entities of the upstream headers are present with the same signatures, default arguments, virtual specifiers and access. 33 additions. |
| C++ ABI | Not compatible. Four classes changed size and `CohesiveFormulation` has a new virtual function. Code compiled against upstream must be recompiled. |
| Installed package | Same installed files. The CMake package now carries OpenMP as a dependency and as compile flags for downstream targets. |
| Python module | Identical: every class, method signature, default argument, property and enum value. NumPy views of registered fields behave the same. |
| Restart files | Same format, readable in both directions, 2D, 3D and 2D into 3D, for cohesive with contact, viscoelastic and rate and state laws. Byte-identical up to #12; since #16 the values differ from upstream at roundoff level (see #16 below). |
| Output files | Same formats for every dumper kind, text and binary. Byte-identical up to #12; since #16 the values differ at roundoff level, while the printed output of the upstream tests is unchanged. |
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
  overrides the base class's function. Dumps of upstream and of `main` were compared
  entry by entry. The upstream dump made on Linux (libclang 18, libstdc++) and
  the one made on macOS (Apple libclang, libc++) are identical.
- C++ ABI: `nm -C -D --defined-only` on both `libcRacklet.so`, and the size and
  alignment of every class printed by a program that `cpp_api.py sizes`
  generates.
- Installed package: `tools/compat/check_installed_package.sh` installs a build
  and builds a downstream project with `find_package(cRacklet)` and
  `add_cracklet_simulation()` against the install tree and the build tree.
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

## C++ API

Nothing was removed and no signature changed. The upstream snapshot has 33
classes, 2 class templates (`RingBuffer<T>`, `Interfacer<FractureLawType>`),
242 methods, 46 constructors, 28 destructors, 59 data members, 11 member
templates with 7 explicit specializations and 6 conversion operators, 6 enums
with 53 enumerators, 3 typedefs, 6 free functions and templates, 5 global
constants and 16 macros (all include guards). The libclang comparison finds the
same default values, the same `virtual`, `static` and `const` qualifiers and
the same access for all of them.

Additions:

| Added | Pull request |
|---|---|
| `struct CohesiveFields` (global namespace): pointers to the per-point fields of a cohesive interface | #7 |
| `virtual void CohesiveFormulation::updateInterfaceStrength(const CohesiveFields &)`, overridden by the five built-in formulations | #7 |
| `template<class Formulation> void updateCohesivePoints(Formulation &, const CohesiveFields &)` (global namespace) | #7 |
| `void CrackProfile::backwardFFT()` and `Real * CrackProfile::getSpectrum()` | #6 |
| `namespace cRacklet::text_output`: `formatValue` (two overloads), `streamMatchesFormatValue`, `max_value_chars` | #9 |
| Protected in `Dumper`: `forFieldData`, `dumpValues`, nested class `ChunkWriter`, `output_chunk_size` | #9 |
| Protected virtual in `CohesiveLaw`, overridden in `CohesiveLawViscoelastic`: `updateStrengthOfPoints`, `computeVelocitiesOfPoints`, `canUpdatePointsConcurrently`; protected `hasBuiltInContactLaw` | #12 |
| Protected static in `InterfaceLaw`: `min_points_for_threads`, `getPointBlockOfThisThread` (both removed again in #23; never in upstream) | #12 |
| `UInt CrackProfile::getFFTThreads() const`; user-declared copy and move constructors and assignments of `CrackProfile` | #15 |
| Installed header `point_threads.hh`: `struct cRacklet::ThreadThreshold`, `cRacklet::point_loop_threshold`; protected virtual `CohesiveLaw::pointLoopThreshold()`, overridden in `CohesiveLawViscoelastic`; protected static `RateAndStateLaw::element_loop_threshold`. The protected static `CohesiveLawViscoelastic::viscoelastic_point_threshold` of #23 was removed again in PRNUM; never in upstream | #23 |

Additions are source compatible, except in three unlikely cases:

- `CohesiveFields` and `updateCohesivePoints` are new names in the global
  namespace. User code that defines the same names would no longer compile.
- A user formulation that already declared a method
  `void updateInterfaceStrength(const CohesiveFields &)` would now override the
  new virtual function. The type is new, so no upstream-era code can have it.
- A user subclass of `Dumper` that declares members named `forFieldData`,
  `dumpValues`, `ChunkWriter` or `output_chunk_size` would hide the new ones.
- A user subclass of `CohesiveLaw` or `InterfaceLaw` that declares members
  with the names added in #12 or #23 would hide or override them. A user
  subclass of `CohesiveLaw` that defines `pointLoopThreshold()` changes
  nothing: user subclasses always update their points on one thread.

User formulations keep working as before. `CohesiveFormulation::updateInterfaceStrength`
calls the per-point method `updateStrengthAndIdCrack` through a virtual call
unless the object is exactly one of the built-in types, so a subclass of a
built-in formulation, or of the abstract base, still has its own per-point
method called for every point that has opened or broken. The guard
`compat_downstream_user_runs` checks this.

`preintegrated_kernels.hh` (#4) is not in the installed list and no installed
header includes it.

## C++ ABI

Not required, but user code compiled against upstream headers cannot be
linked against the fork's library without recompiling:

| Class | Upstream size (bytes) | Fork size | Cause |
|---|---|---|---|
| `Dumper` | 552 | 576 | output buffer of the chunked writer (#9) |
| `IntegratorsDumper` | 576 | 600 | derives from `Dumper` |
| `PointsDumper` | 600 | 736 | staging arrays (#9) |
| `RateAndStateLaw` | 352 | 376 | `phi_at_step_start` (#7) |

The other 31 classes keep their size and alignment (x86-64, GCC 13.3).
`CohesiveFormulation` and the five built-in formulations have one more virtual
function (#7), so their vtables differ. `CohesiveLaw` and
`CohesiveLawViscoelastic` have three more virtual functions (#12): source code
that derives from them still compiles, but a user binary built against an
earlier header must be rebuilt.

Exported symbols: one changed, `DataDumper::printTime(std::string)` became
`DataDumper::printTime(const std::string &)` (private, #9). The weak symbol of
the inline `CohesiveLaw::computeShearVelocities` is no longer emitted, which
does not matter because callers have their own copy. 33 symbols were added,
mostly `PreintegratedKernels` (#4), the new methods of `CrackProfile`,
`PointsDumper` and `DataDumper`, and the new virtual function of the
formulations.

## Installed package

Both trees install the same 40 files (29 headers, the library, the Python
module, `cRackletConfig.cmake`, the target files, `cRackletSimulationMacros.cmake`,
`cRackletTests.cmake`, `cRackletTools.cmake` and the find modules). The
package files differ in how OpenMP reaches downstream targets:

| | Upstream | Fork |
|---|---|---|
| `cRackletConfig.cmake` | no dependency | `find_dependency(OpenMP COMPONENTS CXX)` when built with `CRACKLET_MULTI_THREADED` (#5, #8) |
| link interface of `cRacklet` | `-fopenmp` as a link flag | `OpenMP::OpenMP_CXX` (#5) |
| compile interface of `cRacklet` | nothing | `CRACKLET_USE_OPENMP` and the OpenMP compile flags (#5) |

A downstream project with `find_package(cRacklet)` and
`add_cracklet_simulation(name source.cc)` configures and builds against the
install tree and against the build tree, with upstream and with the fork.
With `NU_TOP 35` (kernel file copying) it builds against the build tree with
both. Against the install tree it fails with both, because upstream never
installs the kernel files and `cRackletConfig.cmake` sets `KERNELS_DIR` only in
the build tree. That is an upstream limitation the fork kept as it was.

The compile interface is the source of the one incompatibility below.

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

## Restart and output files

`tools/compat/cross_restart.py` was run against the upstream build and the
`main` build, with 1 and with 2 OpenMP threads. Each case pauses after 60
steps and continues for 60 more. The cases are small (32 points in 2D, 32 x 8
in 3D) and the dynamics are not trivial: in the cohesive cases the whole
interface breaks, and the rate and state cases evolve the state variable.

| Case | Laws |
|---|---|
| `cohesive_contact_2d`, `cohesive_contact_3d` | bimaterial, linear slip weakening, regularized Coulomb contact |
| `cohesive_2d_to_3d` | the same, paused as a 2D run and continued as a 3D run (`restartModel(true)`, as `tests/bima_fract_3d/test_alu_homa3d_restart.cc`) |
| `viscoelastic_2d`, `viscoelastic_3d` | viscoelastic cohesive law with contact |
| `rate_state_2d`, `rate_state_3d` | rate and state friction, PMMA parameters of `tests/friction` |

With each thread count, all 1445 comparisons over the seven cases were
bitwise equal:

- the restart files written by upstream and by the fork (`restart_U_0.cra`,
  `restart_U_1.cra`, displacements, velocities, loads, strengths, contact
  history, state variable, computers), byte for byte;
- every registered field at the pause and after continuing, in the four
  combinations upstream into upstream, upstream into fork, fork into upstream
  and fork into fork;
- every file written by the dumpers: whole fields in text and binary, strided
  fields, vector components, points (text and binary), energy integrators,
  their timer and info files, `Parameters.cra` and `Simulation_Summary.cra`
  (without its date and git block).

Importing a 2D restart into a 3D model (`restartModel(true)`) assumes, as
upstream does, that each imported mode `(k, 0)` keeps the same history length
in both models, which holds when `dxmin`, beta, the kernel cut-off and the
number of time steps are the same. Upstream reads a mismatched file silently,
with the data shifted. The block convolution engine rejects a convolution
restart file whose size does not match the model (shorter or longer), but a
mismatch that keeps the total size the same cannot be detected.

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
| `OMP_WAIT_POLICY` | #23 | `passive` tells the library that idle OpenMP threads sleep; a team of four threads or more then needs 512 interface points per thread before a cohesive or model point loop uses threads, and 64 elements per thread for the rate and state law. Anything else, or nothing, gives the rule for spinning threads. |
| `GOMP_SPINCOUNT` | #23 | `0` means the same as `OMP_WAIT_POLICY=passive` (GCC's runtime). An empty value makes libgomp print a warning; unset the variable instead. |
| `KMP_BLOCKTIME` | #23 | `0` (also `0ms`, `0us`, `0s`) means the same (LLVM's runtime). |
| `CRACKLET_HUGE_PAGES` | #30 | `0` stops the engine from advising the kernel to back its arrays with transparent huge pages. Any other value, or none, keeps the hint. Read once, when the first engine is built. Turn it off for short runs on machines whose memory is fragmented, where the hint made set-up take 13 to 16 s longer; leave it on for long runs ([design/convolution-engine.md](design/convolution-engine.md#known-limits)). |

The three OpenMP variables are read once, at the first point loop that needs
them, with case and surrounding blanks ignored (details under #23 below).

Settings the library does not read but that matter on many-core nodes, from
measurements on a 96-core single-socket server with four NUMA nodes
([../benchmarks/results/many-threads-epyc9654.md](../benchmarks/results/many-threads-epyc9654.md)):

- `OMP_NUM_THREADS` equal to the number of cores the job has, one thread per core.
- `OMP_PROC_BIND=close` and `OMP_PLACES=cores`. Unbound threads were 10% slower
  on idle cores and many times slower when other jobs shared some of the cores,
  because every barrier waits for the slowest thread. GCC's runtime does not bind
  threads by default, and SLURM confines a job to its cores without ordering the
  threads within them.
- `numactl --interleave=all` (or the list of the threads' NUMA nodes) gained 12%
  at 32 threads and 14% at 64 on that server. On a two-socket node it may help less
  or lose; compare one run with it and one without on each kind of machine.
  `benchmarks/cluster/bench_node.sh` does that comparison.

Build options that change which code runs: `CRACKLET_OPTIMIZE_FOR_HOST_CPU`
(#15, default off, adds `-march=native` and changes results at roundoff level),
`CRACKLET_HAVE_TARGET_CLONES` and `CRACKLET_HAVE_SWEEP_AVX2_FMA` (#16, #30,
set by configure probes; both off gives the baseline sweep on every machine).

## Observable differences, by pull request

Every difference we found between upstream and `main`. Each was checked in
the code, and where possible by running it.

#2 CI. Adds `.github/workflows/ci.yml`. No effect on the library.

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
- `tests/unit` links `stdc++fs` only for GCC older than 9, so the unit tests
  link with Apple clang and recent GCC.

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
- In 3D, `computeVelocities` visits the interface points in memory order
  (x fastest) instead of z fastest. The contact law is called in this order,
  so a user `ContactLaw` that keeps state not indexed by the point number
  would see its calls in a different order. `contact_law.hh` now documents
  that the order is unspecified. `RegularizedCoulombLaw` stores its history
  per point and is unaffected.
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
  environment for its own decisions (#30 adds `CRACKLET_HUGE_PAGES`). It changes which thread computes which
  point, so it changes the speed, never the results.
- Not detected: a program that calls `kmp_set_blocktime()`, a variable
  changed after the first time step, the shorter spinning of GCC's runtime
  when there are more threads than CPUs, and threads that fall asleep after
  spinning for a while because a program leaves long gaps between time
  steps. Such runs get the rule for spinning threads, which costs speed only.
  To get the other rule on purpose, set `OMP_WAIT_POLICY` before the program
  starts: `passive` gives the rule for sleeping threads, anything else (or
  nothing) the rule for spinning ones. The variable changes the OpenMP
  runtime's behaviour as well, which is what the rule follows.
- The measurement behind the per-thread minimum, on 16 threads, 16-core AMD
  EPYC Milan, GCC 13.3. The PR's author, 3D asperity case at 128x32 (4096
  points), median of five runs, per-step median and whole time loop, with
  the minimum / without it: with sleeping threads 0.76 / 1.04 ms per step
  over 400 steps and 0.85 / 1.04 ms over 2000 steps, whole loop 2.09 / 2.36 s
  over 2000 steps; with spinning threads the minimum does not apply and both
  give 0.29 ms per step. The reviewer's spot check, solve time in s, the rule
  as it is / the other choice: `asperity_3d` 128x32 with spinning threads
  1.20 against 1.76 with the minimum forced, with sleeping threads 3.13
  against 3.32 with the minimum skipped; `rate_state_2d` 1.35 against 1.62
  with spinning threads, 2.62 against 5.21 with sleeping threads.
- The two measurements of the minimum with sleeping threads agree once the
  run length is taken into account. Skipping the minimum adds 0.2 to 0.3 ms
  to every step: all the threads are woken in four more regions (stage
  timers: +0.08 ms in the displacement update, +0.13 ms in the law with the
  velocity jumps, +0.09 ms in the end-of-step jump fields). The block sweep of the convolution engine every 16
  steps grows with the histories and makes longer runs slower per step on
  average, so the same extra cost weighs less: the median step of a short
  run goes from 0.76 to 1.04 ms (+37%), a 2000-step loop from 2.09 to 2.36 s
  (+13%), and the reviewer's longer solve from 3.13 to 3.32 s (+6%). The
  numbers above are the ones to use. An earlier figure from the PR,
  1.13 against 0.77 ms per step, came from an intermediate build that also
  ran the energy integrators in the jump-field region (one more barrier,
  removed before the PR was finished) and should not be used.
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
  both `CRACKLET_HAVE_TARGET_CLONES=OFF` and `CRACKLET_HAVE_SWEEP_AVX2_FMA=OFF`.

#27 AVX-512 clone removed. The convolution sweep is compiled for baseline
x86-64 and `x86-64-v3` only, so AVX-512 machines run the AVX2 clone (see #16
above). The removed clone gave the same bits, so results on those machines are
unchanged. `tools/compat/cross_restart.py` gains `--upstream-launcher` and
`--fork-launcher`, which put a command such as an emulator in front of the runs
of each build.

#29 Tests only. Upstream's `test_constant_speed_writing_time_ctrl` and
`test_constant_speed_writing_space_ctrl` share a ctest `RESOURCE_LOCK`,
because both write and read `./test_time_loading_file.txt`.

#26 and #28 Benchmarks only (`benchmarks/`). No effect on the library.

Pull requests #11, #13, #14, #21, #22 and #25 changed tests, tools, CI or
documentation only, and #20 was closed without merging.

## Upstream issues found on the way

They behave the same in upstream and in the fork.

- `spectral_convolution_manager.hh` has no include guard; including it twice
  is an error.
- `DataDumper::initPointsDumper(filename, points, format)` and
  `initPointsDumper(filename, start, end, nb_points, format)` ignore `format`
  and always write text.
- A NumPy view of a jump field taken before the first time step crashes.
- From an install tree, `add_cracklet_simulation(... NU_TOP ...)` fails: the
  kernel files are not installed and `KERNELS_DIR` is not set.
- `single_asp_3d.cc` uses an undeclared variable in its OpenMP blocks (fixed
  in the fork, see above).
- `mode_III_rate_and_state` and `mode_II_rate_and_state` read `input_PMMA.dat`
  by default, which is not in the repository (question 4 in
  [questions-for-maintainers.md](questions-for-maintainers.md)).
- `examples/python/002-bimaterial/bimaterial.py` passes a NumPy integer array
  to `initPointsDumper`, which the binding does not accept.
