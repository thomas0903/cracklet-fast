# Compatibility with upstream cRacklet

This document is for the maintainers of [cRacklet](https://gitlab.com/cracklet/cracklet).
It compares cracklet-fast `main` with upstream commit
`64520a3cec59c8c3db0bd5d5636395d969005c71` and lists every difference we
found, compatible or not, with the pull request that introduced it.

State audited: `main` at `70800bc` (pull requests #1 to #10). Pull request #11,
merged afterwards, added documentation only. Checks ran on 1 and 2 December
2026, on x86-64 Linux (Ubuntu 24.04, GCC 13.3, Release, OpenMP) unless noted,
with the macOS ARM build (Apple clang 21, Homebrew libomp and pybind11 3) as a
second platform for the API checks.

## Summary

| Area | Result on `main` |
|---|---|
| C++ API, source level | Compatible. All 524 public entities of the upstream headers are present with the same signatures, default arguments, virtual specifiers and access. 33 additions. |
| C++ ABI | Not compatible. Four classes changed size and `CohesiveFormulation` has a new virtual function. Code compiled against upstream must be recompiled. |
| Installed package | Same installed files. The CMake package now carries OpenMP as a dependency and as compile flags for downstream targets. |
| Python module | Identical: every class, method signature, default argument, property and enum value. NumPy views of registered fields behave the same. |
| Restart files | Byte-identical in both directions, 2D, 3D and 2D into 3D, for cohesive with contact, viscoelastic and rate and state laws. |
| Output files | Byte-identical for every dumper kind, text and binary. |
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
  Private members are left out, except private virtual functions, which a
  subclass can still override. Dumps of upstream and of `main` were compared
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
243 methods, 46 constructors, 28 destructors, 59 data members, 11 member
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

Additions are source compatible, with three caveats worth knowing:

- `CohesiveFields` and `updateCohesivePoints` are new names in the global
  namespace. User code that defines the same names would no longer compile.
- A user formulation that already declared a method
  `void updateInterfaceStrength(const CohesiveFields &)` would now override the
  new virtual function. The type is new, so no upstream-era code can have it.
- A user subclass of `Dumper` that declares members named `forFieldData`,
  `dumpValues`, `ChunkWriter` or `output_chunk_size` would hide the new ones.

User formulations keep working as before. `CohesiveFormulation::updateInterfaceStrength`
calls the per-point method `updateStrengthAndIdCrack` through a virtual call
unless the object is exactly one of the built-in types, so a subclass of a
built-in formulation, or of the abstract base, still has its own per-point
method called for every point that has opened or broken. The guard `compat_downstream_user_runs` checks
this.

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
function (#7), so their vtables differ.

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

`examples/003_3d_asperity/single_asp_3d.cc` uses a variable `max_num_threads`
inside `#if defined (_OPENMP)` blocks without declaring it. Upstream never
compiled those blocks. With the fork the unchanged upstream file fails with
`'max_num_threads' was not declared in this scope`. The fork's copy of the
example declares the variable (#5), and as a consequence its 2D phase now runs
on one thread and its 3D phase on all, as the example intends; upstream ran
both phases on `OMP_NUM_THREADS` threads.

Any user program with code under `#ifdef _OPENMP`, or with OpenMP pragmas,
behaves the same way: that code is now compiled, and pragmas take effect. The
test `compat_known_break_single_asp_3d` keeps this visible: it compiles the
upstream file and passes only while the compiler reports this error.

Restoring the upstream behaviour would mean linking OpenMP privately again,
which brings back the problem #5 fixed (downstream links failing without the
OpenMP runtime). We think the fork's behaviour is the better default, but it is
the maintainers' call.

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

The results are identical for upstream and for the fork, field by field. Two
remarks:

- Pull request #6 states that upstream moved the jump-field arrays to new memory
  on every step and that the fork keeps them in place. The second half is true
  but the first is not: `CrackProfile` declares a destructor, so it has no
  implicit move assignment, and `delta_fields[0] = ...` copy-assigns into the
  existing `std::vector` storage. Upstream's arrays also stayed at the same
  address from the first step on. What #6 changed is internal: the
  temporaries are gone.
- In both versions a jump field has no shape before the first time step, and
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

For every case, with both thread counts, all 1445 comparisons were bitwise
equal:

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
| `mode_III_rate_and_state`, `mode_II_rate_and_state` | stop with the same input-file error with both (upstream does not ship the default input file `input_PMMA.dat`), identical output up to that point |
| Python: the five scripts of `004-mode-III-slip-weakening`, `mode_III_RAS_3D.py` | finish with both, all files identical |
| Python: `modeI.py`, `modeI_increasing_load.py`, `modeI_viscoelastic.py`, `hybrid.py` | still running after 90 s with both |
| Python: `bimaterial.py` | fails the same way with both: `initPointsDumper()` rejects the NumPy integer array it is given |

`onset_of_sliding` ran one build at a time: two copies side by side did not fit
in the 8 GB of the test machine.

## Observable differences, by pull request

Every difference we found between upstream and `main`, however small. Each was
checked in the code, and where possible by running it.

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

## Upstream issues found on the way

These behave the same in upstream and in the fork. They are listed because
they came up during the audit and the maintainers may want to know.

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
  by default, which is not in the repository.
- `examples/python/002-bimaterial/bimaterial.py` passes a NumPy integer array
  to `initPointsDumper`, which the binding does not accept.

## The convolution engine branch, for information

`perf-convolution-engine` (at `afdc155`, work in progress) was run through the
same checks on 2 December 2026:

- C++ API: compatible (0 removed, 0 changed; adds the macro
  `CRACKLET_TARGET_CLONES`).
- Python module: identical.
- Restart files: the convolution history files `restart_U_<side>.cra` have the
  same size and layout as upstream's, and both directions load: upstream
  continues from the branch's files and the branch from upstream's. They are
  not byte-identical. The stored values differ from upstream's by at most
  5e-16 relative to the largest value in the file, because the displacements
  they store differ at roundoff level. A layout change would show differences
  of the order of the values themselves.
- Fields and output files differ from upstream by at most 4e-14 relative to
  the largest value of the field, in all seven cases and four combinations;
  with `--tolerance 1e-12 --history-tolerance 1e-12` every comparison passes.

The claim that `restart_U_<side>.cra` stays identical because storage stays
Cartesian holds for the format. It does not hold byte for byte once the
results differ at roundoff level.
