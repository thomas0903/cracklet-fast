# Upstream bugs

Every bug found in upstream cRacklet while building this fork, fixed or not. Locations refer to upstream at commit [`64520a3`](https://gitlab.com/cracklet/cracklet/-/tree/64520a3cec59c8c3db0bd5d5636395d969005c71) and link to it; "Fork" says what cracklet-fast `main` does. Each bug is in one of three states: fixed in the fork, with the pull request and the commit or function to take; left as it is, with the fix in a sentence; or left because the fix changes upstream's behaviour and needs your decision.

The numbers are fixed identifiers, shared with [questions-for-maintainers.md](questions-for-maintainers.md): code comments and other pages refer to them, and where a bug needs a decision, the question there has the same number. [compatibility.md](compatibility.md) describes how the fixes change what a user sees.

## Overview

Fifty-three bugs: ten need your decision, thirteen are left as they are, and thirty are fixed in the fork. Kinds: wrong results or output, results that vary with the thread count, a crash or undefined behaviour (UB), a run that stops with an error, a weak or flaky test, build or tooling, and minor.

### Not fixed: the fix changes behaviour and needs your decision

| # | Bug | What goes wrong | Kind | Question |
|---|---|---|---|---|
| [27](#27-the-step-counter-after-a-restart-is-one-ahead) | Step counter after a restart | A restarted run is one step ahead of an uninterrupted one; with `RegularizedCoulombLaw` its fields differ | wrong results | [27](questions-for-maintainers.md#27-the-step-counter-after-a-restart-is-one-ahead) |
| [28](#28-every-error-ends-the-process) | `cRacklet::error` | Every error ends the process, and Python cannot catch any | crash | [28](questions-for-maintainers.md#28-every-error-ends-the-process) |
| [20](#20-two-models-cannot-exist-at-the-same-time) | One model per process | A second live model has an empty register; destroying any model clears the others | wrong results | [20](questions-for-maintainers.md#20-two-models-cannot-exist-at-the-same-time) |
| [24](#24-initpointsdumper-ignores-its-format-argument) | `initPointsDumper` format | Two overloads always write text | wrong output | [24](questions-for-maintainers.md#24-initpointsdumper-ignores-its-format-argument) |
| [29](#29-the-power-law-viscoelastic-formulation-on-the-viscoelastic-tests-input) | Power-law viscoelastic formulation | The Newton solver fails on the viscoelastic test's own input | run stops | [29](questions-for-maintainers.md#29-the-power-law-viscoelastic-formulation-on-the-viscoelastic-tests-input) |
| [13](#13-onset_of_slidingcc-runs-half-its-steps-and-divides-by-zero-below-100-steps) | `onset_of_sliding.cc` | Runs half its steps; divides by zero below 100 steps | wrong results | [13](questions-for-maintainers.md#13-onset_of_slidingcc-runs-half-its-steps-and-divides-by-zero-below-100-steps) |
| [14](#14-test_asperity_restart-restarts-from-3d-not-from-2d) | `test_asperity_restart` | Described as a restart from 2D, restarts from 3D | weak test | [14](questions-for-maintainers.md#14-test_asperity_restart-restarts-from-3d-not-from-2d) |
| [51](#51-wrong-samples-in-the-k12-kernel-files) | K12 kernel files | Seven samples are off by 0.4 to 1.1% of the kernel's maximum; the inversion program never reports a failure | wrong results | [51](questions-for-maintainers.md#51-should-the-k12-kernel-files-be-repaired) |
| [52](#52-broken-points-in-contact-slide-without-friction-in-the-viscoelastic-law) | `CohesiveLawViscoelastic` in contact | A broken point in contact slides with zero shear traction, whatever the friction law | wrong results | [52](questions-for-maintainers.md#52-should-broken-points-in-contact-feel-friction-in-the-viscoelastic-law) |
| [55](#55-the-contact-test-compares-an-opening-in-metres-with-machine-epsilon) | Contact test of the cohesive laws | An opening in metres is compared with machine epsilon, so roundoff decides whether a broken point with zero opening is open or in contact | wrong results | [55](questions-for-maintainers.md#55-should-the-contact-test-use-a-tolerance-in-metres) |

### Not fixed: left as they are

| # | Bug | What goes wrong | Kind |
|---|---|---|---|
| [22](#22-32-bit-mode-offsets) | Mode offsets of `SpectralConvolutionManager` | 32-bit offsets wrap past $2^{32}$ history entries | crash or UB |
| [32](#32-a-cohesive-law-updated-before-the-first-displacement-update) | Cohesive law updated too early | Reads an empty field | crash or UB |
| [33](#33-dumpkernel-past-the-file-and-the-computers-restart-file) | `dumpKernel`, computers' restart file | Reads past the kernel samples; a restart file is not checked | crash or UB |
| [39](#39-crackprofile-transforms-without-a-matching-buffer) | `CrackProfile` transforms | Two calls write outside the spectrum buffer | crash or UB |
| [41](#41-the-test-driver-ignores-white-space) | Test driver, `diff -w` | Output that differs only in white space passes, such as `1.5 2` against `1.52` | weak test |
| [42](#smaller-defects) | Test driver, other | Python tests use the first `python3` on the path; a path with spaces breaks every test | build or tooling |
| [43](#smaller-defects) | Build-tree package files | A useless registry entry; a misplaced targets file in a subproject build | build or tooling |
| [44](#smaller-defects) | NumPy view of a jump field | Crashes the interpreter before the first step | crash |
| [45](#smaller-defects) | Install tree | `add_cracklet_simulation(... NU_TOP ...)` fails | build or tooling |
| [46](#smaller-defects) | Rate-and-state examples | The shipped input lacks `k`; `v_25` is read before it is set | crash or UB |
| [47](#smaller-defects) | `bimaterial.py` | Passes an array the binding rejects | run stops |
| [48](#smaller-defects) | `insertCircularGaussianPerturbation` | Its default argument is in the `.cc` file only | minor |
| [49](#smaller-defects) | `DataRegister::getParameter` | Returns an uninitialised value on its error path | minor |

### Fixed in the fork

| # | Bug | What goes wrong | Kind | Fixed in |
|---|---|---|---|---|
| [1](#1-the-contact-strength-without-a-contact-law) | Contact strength without a contact law | Closed points use an uninitialised strength; the viscoelastic law dereferences null | wrong results | [#7](https://github.com/thomas0903/cracklet-fast/pull/7) |
| [9](#9-two-tests-share-one-file) | Two tests share one file | Random failures under `ctest -j` | flaky test | [#29](https://github.com/thomas0903/cracklet-fast/pull/29) |
| [10](#10-openmp-reaches-the-library-sources-only) | OpenMP for the library sources only | The OpenMP build fails with Apple clang and libomp; pragmas in headers vanish in user code | build or tooling | [#5](https://github.com/thomas0903/cracklet-fast/pull/5), see question 10 |
| [12](#12-single_asp_3dcc-uses-an-undeclared-variable) | `single_asp_3d.cc` | Uses an undeclared variable in OpenMP code | build or tooling | [#5](https://github.com/thomas0903/cracklet-fast/pull/5) |
| [15](#15-test_rate_and_state_refinement-never-ran) | `test_rate_and_state_refinement` | Never ran, always passed | weak test | [#5](https://github.com/thomas0903/cracklet-fast/pull/5) |
| [16](#16-tests-that-could-not-fail) | Test driver exit status | A test that crashes after correct output passes | weak test | [#5](https://github.com/thomas0903/cracklet-fast/pull/5) |
| [17](#17-the-python-tests-always-exit-0) | Python tests | Always exit 0 | weak test | [#5](https://github.com/thomas0903/cracklet-fast/pull/5) |
| [18](#18-get_release_infosh-and-quotes-in-commit-messages) | Quotes in commit messages | A `"` in the last commit message breaks the build | build or tooling | [#3](https://github.com/thomas0903/cracklet-fast/pull/3) |
| [19](#19-destroying-a-model-invalidates-the-fft-plans-of-every-other-model) | `fftw_cleanup` in the model destructor | Destroying a model invalidates every other model's FFT plans | crash or UB | [#15](https://github.com/thomas0903/cracklet-fast/pull/15) |
| [21](#21-upstreams-results-depend-on-the-thread-count-on-small-grids) | Threaded FFT plans | Results depend on the thread count on some grids | results vary with threads | [#15](https://github.com/thomas0903/cracklet-fast/pull/15), [#18](https://github.com/thomas0903/cracklet-fast/pull/18) |
| [23](#23-division-by-zero-for-very-short-cut-offs) | Very short cut-offs | Division by zero, or an allocation of $2^{32}$ entries per mode | crash | [#16](https://github.com/thomas0903/cracklet-fast/pull/16) |
| [25](#25-missing-include-guard) | Include guard | `spectral_convolution_manager.hh` cannot be included twice | build or tooling | [#32](https://github.com/thomas0903/cracklet-fast/pull/32) |
| [26](#26-datadumperdump-with-an-unknown-name) | `DataDumper::dump` with an unknown name | Segmentation fault | crash | [#9](https://github.com/thomas0903/cracklet-fast/pull/9) |
| [31](#31-setters-do-not-check-the-size-of-their-vectors) | Setters | A short vector is read past its end | crash or UB | [#61](https://github.com/thomas0903/cracklet-fast/pull/61) |
| [34a](#34a-destroying-a-model-before-initmodel-crashes) | Model destroyed before `initModel` | Crash, from C++ and Python | crash | [#41](https://github.com/thomas0903/cracklet-fast/pull/41) |
| [34b](#34b-the-history-length-conversion-is-undefined-for-some-inputs) | History length conversion | Undefined for very long cuts, NaN and negative quotients | crash or UB | [#43](https://github.com/thomas0903/cracklet-fast/pull/43) |
| [34c](#34c-a-cut-off-beyond-the-kernel-files-reads-past-them) | Cut-off beyond the kernel files | Reads past the kernel samples | crash or UB | [#44](https://github.com/thomas0903/cracklet-fast/pull/44) |
| [34d](#34d-the-tip-searches-read-past-the-row) | Tip searches | Read one point past the row | crash or UB | [#44](https://github.com/thomas0903/cracklet-fast/pull/44) |
| [34e](#34e-field-restart-files-are-not-checked) | Field restart files | A full disk or a short file goes unnoticed | wrong results | [#44](https://github.com/thomas0903/cracklet-fast/pull/44) |
| [34f](#34f-setv0-writes-past-v_0) | `RateAndStateLaw::setV0` | Writes past `V_0`; wrong `V_0` in 3D | crash or UB | [#46](https://github.com/thomas0903/cracklet-fast/pull/46) |
| [34g](#34g-a-2d-to-3d-restart-scrambles-v_0) | 2D-to-3D restart of `V_0` | Every 3D row gets the first half of the 2D row twice | wrong results | [#46](https://github.com/thomas0903/cracklet-fast/pull/46) |
| [34h](#34h-kernel-file-names-of-a-bimaterial-model) | Kernel file names | The bottom side can ask for another ratio's files | run stops | [#50](https://github.com/thomas0903/cracklet-fast/pull/50) |
| [34i](#34i-a-memcpy-of-lim_velocity-onto-itself) | `initPowerLawFormulation` | `memcpy` onto itself | crash or UB | [#32](https://github.com/thomas0903/cracklet-fast/pull/32) |
| [34j](#34j-build-system) | Build system | Five configure and flag problems | build or tooling | [#42](https://github.com/thomas0903/cracklet-fast/pull/42) |
| [34k](#34k-release-information-credentials-and-staleness) | Release information | Credentials compiled into the library and written to every output folder; stale | build or tooling | [#42](https://github.com/thomas0903/cracklet-fast/pull/42) |
| [36](#36-a-points-dumper-loses-values-on-some-grid-sizes) | Points dumper | On some grid sizes (49, 98, 103 points, ...) it writes wrong or missing values | wrong output | [#61](https://github.com/thomas0903/cracklet-fast/pull/61) |
| [37](#37-convolution-restart-files-are-not-checked) | Convolution restart files | A short or wrong file is read without a message | wrong results | [#16](https://github.com/thomas0903/cracklet-fast/pull/16) |
| [38](#38-crackprofile-and-its-fft-set-up) | `CrackProfile` FFT set-up | Copies share it, a second `initFFT` leaks it, destruction does not free it | crash or UB | [#15](https://github.com/thomas0903/cracklet-fast/pull/15), [#49](https://github.com/thomas0903/cracklet-fast/pull/49) |
| [40](#40-python-crackprofile__call__-with-a-negative-index) | Python `CrackProfile.__call__` | A negative index reads outside the profile | crash or UB | [#61](https://github.com/thomas0903/cracklet-fast/pull/61) |
| [50](#50-the-pybind11-download-project-declares-cmake-31) | pybind11 download project | Declares CMake 3.1, which CMake 4 rejects | build or tooling | [#61](https://github.com/thomas0903/cracklet-fast/pull/61) |

## Not fixed: the fix needs your decision

### 27. The step counter after a restart is one ahead

Where: [`src/spectral_model.cc:305`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_model.cc#L305), `it = step_top+1` in `restartModel`.

Observed: the number of pushes stored in the convolution restart files equals `it` when `pauseModel()` is called after `increaseTimeStep()`, as every test and example does. Setting `it` to one more puts the restarted run one step ahead of an uninterrupted one: after 37 steps `getCurrentTimeStep()` gives 37, and after `pauseModel()` and `restartModel()` it gives 38, with `getTime()` one time step later (measured with the fork on Linux and macOS; the line is upstream's). `it` feeds `getTime()` (the timer files of the dumpers and the time given to the energy integrators, which integrate one extra interval at the first step after a restart), `getCurrentTimeStep()` and the step number passed to `ContactLaw::computeFricStrength`. `RegularizedCoulombLaw` compares that number with its contact history to decide whether a point stayed in contact. On a 64x16 cohesive interface in shear and compression, paused at step 100 of 200 with 512 points in contact, the restarted run gave other velocities than the uninterrupted one with `RegularizedCoulombLaw`, and bitwise the same with `CoulombLaw`. With `it = step_top` in a scratch copy, the restarted `RegularizedCoulombLaw` run matched the uninterrupted one bitwise.

Fork: unchanged. The fix changes upstream's behaviour, and probably the reference output of `test_asperity_restart`, which prints energies after its restart.

Fix: `it = step_top`, with new reference files for the restart tests that print after the restart. Question 27 asks whether the offset is intended.

### 28. Every error ends the process

Where: [`src/cRacklet_common.hh:58`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cRacklet_common.hh#L58), `cRacklet::error`.

Observed: `cRacklet::error` prints its message and runs `throw;` with no active exception, which calls `std::terminate`. Every error, including the input checks the fork added, therefore ends the process, from inside an OpenMP region too, and Python cannot catch any of them: the interpreter aborts. `test_rate_and_state_bindings.py::test_nonfinite_state_guard_aborts` checks this behaviour.

Fork: unchanged.

Fix: an exception type that C++ and Python can catch. It changes what every error does, so question 28 leaves it to you.

### 20. Two models cannot exist at the same time

Where: [`src/data_register.cc:60`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_register.cc#L60) (called from the model constructor) and [`src/data_register.cc:111-113`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_register.cc#L111-113) (from the destructor).

Observed: the constructor resets `DataRegister::restart_dir`, and the destructor clears the global register, parameters and computers. Creating a second model before destroying the first leaves the new one with an empty register; a program that pauses and restarts in one process has to destroy the old model first and set `restart_dir` after constructing the new one. It also means unit tests of models need one process per model.

The same holds for a model that was only constructed: since [#41](https://github.com/thomas0903/cracklet-fast/pull/41) a model on which `initModel` was never called can be destroyed ([34a](#34a-destroying-a-model-before-initmodel-crashes)), but its destructor still calls `data_finalize()`, which clears the registered fields of any other live model and closes its summary file.

Fork: unchanged (the register is static and part of the public API). [architecture.md](architecture.md#the-objects-and-who-owns-what) states the consequence: one model per process at a time.

Fix: a register per model, which changes the public API. Question 20 asks whether one is planned.

### 24. `initPointsDumper` ignores its format argument

Where: [`src/data_dumper.cc:135-153`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_dumper.cc#L135-153).

Observed: the overloads `initPointsDumper(filename, points, format)` and `initPointsDumper(filename, start, end, nb_points, format)` do not pass `format` on, so they always write text.

Fork: unchanged, for byte-identical output; a test records the behaviour.

Fix: pass `format` on. Programs that ask for binary from these overloads would then get binary files, so question 24 asks first.

### 29. The power-law viscoelastic formulation on the viscoelastic test's input

Where: [`src/cohesive_law_viscoelastic_formulations.hh:72-100`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law_viscoelastic_formulations.hh#L72-100), `ViscoelasticPowerLawFormulation`.

Observed: the strength at slip rate v is `strength_v0^(1/(1-|v|/v_lim))`. With strengths in pascals (9e6 in `tests/cohesive_law_viscoelastic/input_viscoelastic.cra`) this power grows very fast as |v| approaches `v_lim`. `test_cohesive_viscoelastic.cc` with `initPowerLawFormulation()` in place of `initLinearFormulation()` stops with "Solution has not been found" in the Newton solver, with upstream and with the fork (checked on 3 December 2026). With the test's other input, `input_high_vlim.cra`, the same program ran 10 000 steps and the crack propagated. No test or example uses the power-law formulation.

Fork: unchanged, except that `initPowerLawFormulation` no longer copies an array onto itself ([34i](#34i-a-memcpy-of-lim_velocity-onto-itself)).

Fix: not known without the units and parameters the formulation is meant for, which question 29 asks for. A test with such an input would guard it.

### 13. `onset_of_sliding.cc` runs half its steps and divides by zero below 100 steps

Where: [`examples/007_rough_surfaces/onset_of_sliding.cc:154`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/examples/007_rough_surfaces/onset_of_sliding.cc#L154), `:159` and `:175`.

Observed: `t` is incremented in the `for` header and again at the end of the body, so the program runs `nb_time_steps/2` solver steps; the progress printout computes `t % (UInt)(0.01*nb_time_steps)`, a division by zero below 100 steps. `createSineLoading` (line 54) assumes a square grid.

Fork: the example is unchanged. The benchmark case built from it runs one solver step per iteration and documents the difference (load ramp and dump interval adjusted accordingly).

Fix: drop the second `++t` and guard the printout interval. That doubles the steps of the example, so question 13 asks whether published results depend on the halved count.

### 14. `test_asperity_restart` restarts from 3D, not from 2D

Where: [`tests/asperity_3d/CMakeLists.txt:38`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/tests/asperity_3d/CMakeLists.txt#L38), [`tests/asperity_3d/test_asperity_restart.cc:169`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/tests/asperity_3d/test_asperity_restart.cc#L169).

Observed: the test is registered as "3D fracture with a circular asperity with restart from 2D", but it pauses and restarts a 3D model (`restartModel()` without `from_2dto3d`). Among the tests only `test_alu_homa3d_restart.cc` restarts 3D from 2D.

Fork: unchanged. The benchmark case `asperity_restart_3d` covers both kinds of restart.

Fix: correct the description, or make the test restart from 2D, which needs a new reference file. Question 14 asks which.

### 51. Wrong samples in the K12 kernel files

Where: [`pre-computed-kernels/nu_.33_k12.dat`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/pre-computed-kernels/nu_.33_k12.dat) and [`nu_.35_k12.dat`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/pre-computed-kernels/nu_.35_k12.dat), the shipped tables of the kernel K12; the program that made them, [`pre-computed-kernels/invert_serial.f`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/pre-computed-kernels/invert_serial.f), subroutine `outputres` ([lines 167-193](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/pre-computed-kernels/invert_serial.f#L167-193)) and the tolerance of K12 ([line 56](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/pre-computed-kernels/invert_serial.f#L56)). The fork ships the same files.

Observed: each file holds the kernel at τ = 0, 0.05, ..., 100. Seven samples of the two K12 files lie off the smooth curve through their neighbours. Measured against a polynomial of degree 7 fitted to the other samples of a window about 2.5 wide in τ around each of them (the fit follows those samples to about 1e-6 of the kernel's maximum), as a fraction of the largest value of the kernel in the file:

| file | τ | error |
|---|---|---|
| `nu_.33_k12.dat` | 61.75 | −1.09e-2 |
| | 85.75 | +8.1e-3 |
| | 98.80 | +5.3e-3 |
| | 98.85 | +4.8e-3 |
| | 99.60 | −4.0e-3 |
| `nu_.35_k12.dat` | 86.50 | −7.3e-3 |
| | 92.25 | −6.6e-3 |

The four H11 and H22 files have no such sample: against a cubic through two neighbours on each side, every sample lies within 7e-6 of its kernel's maximum.

Cause, from the Fortran source: `outputres` reports a failed inversion by testing `ier(i)`, but `i` is never set in that subroutine and the test is not inside a loop over the samples, so a failed sample is never reported; `inverse` also sets `ier` only when a sample fails and never clears it. K12 is inverted with a relative tolerance of 1e-5, H11 and H22 with 1e-6. The bad samples look like inversions that failed silently. (The same program inverts H22 up to the K12 cut-off `k12cut` instead of `h22cut`; the shipped input gives both the same value, so the files are not affected.)

Which runs it affects: only the convolutions with K12, which couple the sliding along a mode with the opening (H12 times the sliding displacement in the normal traction, H12 times the opening displacement in the shear traction), in every 3D run and every in-plane 2D run that reads these files. The interpolation spreads each bad sample over 0.1 in τ, and with the cut-off of 100 every mode's history reaches these τ. With the rate and state law the opening displacement stays exactly zero and the law reads only the shear components of the top traction, so the bad samples reach only the normal traction written to the output, not the solution (read in the code, not run). For slip weakening and the other cohesive laws they reach the solution. A desk study reasoned that with identical materials the K12 contributions of the two sides largely cancel in the interface conditions, so the effect on such runs may be small, while in bimaterial runs they do not cancel; this was not measured. The size of the effect on the fields is not known.

Fork: unchanged. Repairing the files changes the results of every run that uses them.

Fix: regenerate the K12 files with the error report repaired (test `ier` for every sample, and clear it before each one) and a tighter tolerance or more iterations for K12, then check every sample against its neighbours; or, as a stopgap, replace the seven samples by an interpolation of their neighbours. A test that every shipped sample lies within, say, 1e-4 of the kernel's maximum from a smooth local fit would guard the files. Rerunning a bimaterial case and a slip-weakening production case with the repaired files would show how much the results move. Question 51 asks whether to do it.

### 52. Broken points in contact slide without friction in the viscoelastic law

Where: [`src/cohesive_law_viscoelastic_inline_impl.hh`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law_viscoelastic_inline_impl.hh), `CohesiveLawViscoelastic::computeContactVelocities` ([lines 199-201](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law_viscoelastic_inline_impl.hh#L199-201)) and `computeIndepShearVelocities` ([lines 229-387](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law_viscoelastic_inline_impl.hh#L229-387)).

Observed: in contact, `computeContactVelocities` gets the friction strength from the contact law (`computeFricStrength`) and passes it through `computeShearVelocities` to `computeIndepShearVelocities`. That function ignores its `strength` argument: it takes the strength from the viscoelastic formulation at `max_shr_strength*(1-op_eq)` (lines 247 and 287), which every formulation scales to zero once the point is broken. So in contact the friction law decides only whether a point slips, by the comparison in `computeShearVelocities`; a broken point that slips has zero shear traction whatever the friction coefficient, while the field `_frictional_strength` reports the friction coefficient times the pressure. `CohesiveLaw` uses the friction strength. Measured by an independent review on 3 December 2026 (2D, interface broken everywhere from the start, normal stress −1.73 MPa, shear stress 1 MPa, `CoulombLaw`, 400 steps): with `CohesiveLaw` the shear traction is the friction coefficient times the pressure (1.73e5 Pa for a coefficient of 0.1, 8.66e5 Pa for 0.5) and the slip rate depends on it (1.06 against 0.17 m/s); with `CohesiveLawViscoelastic` the shear traction is 0 and the slip rate 1.2868 m/s for both coefficients. Upstream's own build gives the same numbers as the fork.

Fork: unchanged. A fix changes the results of every viscoelastic run with broken points in contact.

Fix: in contact, use the friction strength in the shear solve of a broken point (for example the larger of the friction strength and the viscoelastic strength, or the friction strength alone once the point is broken), as `CohesiveLaw` does. Question 52 asks whether frictionless sliding is intended.

### 55. The contact test compares an opening in metres with machine epsilon

Where: [`src/cohesive_law_inline_impl.hh:52`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law_inline_impl.hh#L52), `CohesiveLaw::computeIndepNormalVelocities`, which calls `cRacklet::is_negative(delta_overlap)`; the `in_contact` tests of the formulations in [`src/cohesive_law_formulations.hh`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law_formulations.hh); the same tests in `CohesiveLawViscoelastic` ([`src/cohesive_law_viscoelastic_inline_impl.hh`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law_viscoelastic_inline_impl.hh) and [`src/cohesive_law_viscoelastic.cc`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law_viscoelastic.cc)); `is_negative` itself in [`src/cRacklet_common.hh`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cRacklet_common.hh).

Observed: `is_negative(x)` is true when `x < -epsilon`, with `epsilon` the machine epsilon of `double`, 2.2e-16, a pure number. The law applies it to the predicted normal opening in metres. A point whose opening is below -2.2e-16 m is treated as closed: it gets contact velocities and crack state 3 instead of 2. With identical materials under shear the opening of a broken point is zero in exact arithmetic, so roundoff decides. In the default build that roundoff is 1e-25 to 3e-19 m at broken points and never crosses the threshold. Measured by the independent review of [#66](https://github.com/thomas0903/cracklet-fast/pull/66): a perturbation of 1e-15 m in the opening of the default build flips half the broken points to state 3 while the fields change by 2e-14 of their scale. Storing the history in single precision (#66) raises the roundoff to about 1e-13 m, and then `getCrackTipPosition`, `getNbBrokenNodes`, the tip window of the energy integrator and `SimulationDriver::launchCrack`, which all look for state 2, see points in contact inside the crack; in the 2D slip-weakening case the launch ends early and the crack arrests. The opening is not exactly zero in the default build only because of the normal load of `cos(M_PI/2)` times the load ([question 8](questions-for-maintainers.md#8-the-small-load-component-from-cosm_pi2)); with an exactly zero normal load the two sides stay exact mirror images and the opening is exactly zero in both builds.

Fork: unchanged.

Fix: compare the opening with a tolerance in metres, for example a small fraction of the critical opening. The review of #66 measured that such a tolerance changes `bimaterial_2d` by 1.8e-3 of the field scale, because there the opening is not zero and points near closing switch, so it is a change of the model. Question 55 asks for it.

## Not fixed: left as they are

None of these is on the path of the production runs. Most were found by the audits at the end of the work; the rest are in examples, tooling or a class the fork no longer uses. Each fix is small.

### 22. 32-bit mode offsets

Where: [`src/spectral_convolution_manager.hh:106-108`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_convolution_manager.hh#L106-108), assigned at [`src/spectral_convolution_manager.cc:72`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_convolution_manager.cc#L72).

Observed: the per-mode offsets `k_start` are `UInt` while the total size is `Idx`, so they wrap once a field holds more than $2^{32}$ history entries. The 4096x4096 production configuration holds about $2.3 \cdot 10^9$ per field (from upstream's 375 GB), below the limit; a larger grid or a longer cut-off would cross it.

Fork: the new engine and kernel table use 64-bit offsets throughout; the legacy class is unchanged and no longer used by `SpectralModel`.

Fix: make `mod_cut` and `k_start` `Idx`. Only users of `SpectralConvolutionManager` itself would hit the bug.

### 32. A cohesive law updated before the first displacement update

Where: the strength update of `CohesiveLaw` (upstream [`src/cohesive_law.cc`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law.cc), `updateCohesiveLaw`; in the fork `CohesiveLaw::updateStrengthOfPoints`).

Observed: the strength update reads the normal displacement jump of every point. That field is empty until the jumps are first computed (by `updateDisplacements`, or by `restartModel`), so a law updated before then indexes an empty vector and reads past it. The fork takes `&nor_opening[0]` there; upstream's loop read the field the same way. No program of the repository does this, and the sanitizer jobs of CI, which abort on such an index, pass.

Fork: unchanged.

Fix: allocate the jump fields at `initModel`, if such a call order should be supported.

### 33. `dumpKernel` past the file, and the computers' restart file

Where: [`src/convolution_manager.cc:154`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/convolution_manager.cc#L154), `ConvolutionManager::dumpKernel`; [`src/data_register.cc:246`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_register.cc#L246), `DataRegister::restartComputer`.

Observed: `dumpKernel(filename, from, to, nb_points)` evaluates the kernel at the times the user chooses, and the file interpolation reads past its samples for times beyond the end of the file. `restart_computers.cra`, which every energy integrator reads and writes through `Computer::restart`, is written and read without checking the stream.

Fork: unchanged. Since [#44](https://github.com/thomas0903/cracklet-fast/pull/44) the kernel table checks at set-up that the files cover every history, and the other field restart files stop on a failed write or a short read ([34c](#34c-a-cut-off-beyond-the-kernel-files-reads-past-them), [34e](#34e-field-restart-files-are-not-checked)).

Fix: the same checks would fit both.

### 39. `CrackProfile` transforms without a matching buffer

Where: [`src/crack_profile.cc:71`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/crack_profile.cc#L71) (`initFFT`), [`:100-102`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/crack_profile.cc#L100-102) (`stridedFFT`) and [`:118-124`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/crack_profile.cc#L118-124) (`backwardFFT`).

Observed: `initFFT(forward_fft, dim)` allocates the spectrum for three components and plans a transform of `dim` components, so `dim` above 3 writes past the buffer. Before `initFFT`, `stridedFFT` executes a plan that was never made, and `backwardFFT(input, dim)` copies into a null buffer. `SpectralModel` always calls `initFFT` with 3 before any transform; found by reading the code.

Fork: `stridedFFT` and the new `backwardFFT()` stop with a message before `initFFT` (since [#18](https://github.com/thomas0903/cracklet-fast/pull/18) and [#6](https://github.com/thomas0903/cracklet-fast/pull/6)). `backwardFFT(input, dim)` still copies before that check, and `initFFT` still allocates three components.

Fix: check `data_fft` first in `backwardFFT(input, dim)`, and reject `dim` above 3 in `initFFT`.

### 41. The test driver ignores white space

Where: [`cmake/diff.sh:54`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/cmake/diff.sh#L54).

Observed: the output of a test is compared with its `.verified` file by `diff -w`, which ignores all white space, so `1.5 2` and `1.52` compare equal. The tests print about six significant digits, so a relative change below about 1e-6 cannot fail them in any case.

Fork: unchanged.

Fix: compare without `-w`.

### Smaller defects

Found on the way and left as they are in upstream and in the fork.

| # | Where | Observed |
|---|---|---|
| 42 | [`cmake/diff.sh`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/cmake/diff.sh) | Python tests run through their `#!/usr/bin/env python3` line, so with two Pythons on a machine they can import a module built for another interpreter or miss pytest. The variables are unquoted, so a build path with spaces breaks every C++ test. An unknown option calls `show_help`, which is not defined. |
| 43 | [`src/CMakeLists.txt:149-151`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/CMakeLists.txt#L149-151) | `export(PACKAGE cRacklet)` registers `<build>/src`, which holds no `cRackletConfig.cmake`, so every configure adds a registry entry that never helps `find_package`. The build-tree targets file goes to `CMAKE_BINARY_DIR`, while `cRackletConfig.cmake` looks for it next to itself in `PROJECT_BINARY_DIR`; in a build that adds cRacklet as a subproject the two differ. |
| 44 | Python, jump fields | A NumPy view of a jump field taken before the first time step crashes the interpreter (the field has no shape yet). |
| 45 | [`cmake/cRackletConfig.cmake.in:48`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/cmake/cRackletConfig.cmake.in#L48) | From an install tree, `add_cracklet_simulation(... NU_TOP ...)` fails: the kernel files are not installed and `KERNELS_DIR` is set only in the build tree. |
| 46 | [`examples/005_friction/mode_II_rate_and_state.cc:142`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/examples/005_friction/mode_II_rate_and_state.cc#L142), `mode_III_rate_and_state.cc:148` | The shipped `input_rate_and_state.cra` has no parameter `k`. `v_25` is read before it is set. The missing `input_PMMA.dat` is question 4. |
| 47 | [`examples/python/002-bimaterial/bimaterial.py:118`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/examples/python/002-bimaterial/bimaterial.py#L118) | Passes a NumPy integer array to `initPointsDumper`, which the binding rejects. |
| 48 | [`src/rate_and_state_law.cc:690`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/rate_and_state_law.cc#L690) | `insertCircularGaussianPerturbation` has its default `rel_locs = {0.5, 0.5}` in the `.cc` file only, so C++ callers must pass it. |
| 49 | [`src/data_register_inline_impl.hh:65`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_register_inline_impl.hh#L65) | `getParameter` returns `val` uninitialised on the error path (after `cRacklet::error`, which ends the process). |

## Fixed in the fork

Each fix is a commit of its own that upstream can take; the links name it, or the function to look at where the fix came with a larger change. A fix changes behaviour only where the bug did. Nothing is needed from you unless a section says otherwise.

### 1. The contact strength without a contact law

Where: [`src/cohesive_law_inline_impl.hh:70-96`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law_inline_impl.hh#L70-96), `CohesiveLaw::computeVelocities` for closed points.

Observed: `Real strength;` is declared without a value and set only `if (contact_law != nullptr)`; it is then passed to `computeShearVelocities` and stored in `fric_strength`. With `preventSurfaceOverlapping(nullptr)` a closed point therefore used whatever was on the stack (about 1e-323 in one upstream run, about 5e-310 in another build). Six `005_friction` examples, `single_asp_3d.cc` and five Python slip-weakening examples take this path. `CohesiveLawViscoelastic` on the same path dereferences the null pointer.

Fork: sets `strength = 0` there (frictionless contact), and the viscoelastic law does the same instead of crashing ([#7](https://github.com/thomas0903/cracklet-fast/pull/7), commit [c95f0ca](https://github.com/thomas0903/cracklet-fast/commit/c95f0ca)). The maintainers confirmed that frictionless contact is intended (question 1).

### 9. Two tests share one file

Where: [`tests/cst_speed/`](https://gitlab.com/cracklet/cracklet/-/tree/64520a3cec59c8c3db0bd5d5636395d969005c71/tests/cst_speed), `test_constant_speed_writing_time_ctrl` and `test_constant_speed_writing_space_ctrl`.

Observed: both tests write and then read `./test_time_loading_file.txt` in the same build directory, with different load angles. Under parallel ctest one can read the file the other wrote and then fails against its reference; this happened once in CI on #24.

Fork: the two tests share a ctest `RESOURCE_LOCK`, so ctest never runs them at the same time ([#29](https://github.com/thomas0903/cracklet-fast/pull/29), commit [70be19f](https://github.com/thomas0903/cracklet-fast/commit/70be19f)); the test sources are unchanged.

Needed: a file name per test, if you prefer that to the lock.

### 10. OpenMP reaches the library sources only

Where: [`src/CMakeLists.txt:100-101`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/CMakeLists.txt#L100-101).

Observed: upstream adds `${OpenMP_CXX_FLAGS}` with `add_definitions` for `src/` only and passes it on the link line. Tests, examples and downstream projects are compiled without OpenMP: `_OPENMP` is undefined and pragmas are ignored there, also those of inline functions in the headers. With Apple clang and Homebrew libomp the OpenMP build does not compile at all (`omp.h` not found).

Fork: links `OpenMP::OpenMP_CXX` publicly ([#5](https://github.com/thomas0903/cracklet-fast/pull/5), commit [5d3f707](https://github.com/thomas0903/cracklet-fast/commit/5d3f707)), so code that includes the cRacklet headers is compiled with OpenMP. This is the one source incompatibility found: user code under `#ifdef _OPENMP` now compiles, which exposed bug [12](#12-single_asp_3dcc-uses-an-undeclared-variable). The guard `compat_openmp_flags_reach_user_code` records the choice.

Needed: whether to keep the public linking, which is question 10.

### 12. `single_asp_3d.cc` uses an undeclared variable

Where: [`examples/003_3d_asperity/single_asp_3d.cc:144`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/examples/003_3d_asperity/single_asp_3d.cc#L144) and `:155`.

Observed: `max_num_threads` is assigned and read inside `#if defined (_OPENMP)` but never declared. It compiles only because examples are built without OpenMP (bug [10](#10-openmp-reaches-the-library-sources-only)), so the intended single-threaded 2D phase never happens.

Fork: declares the variable ([#5](https://github.com/thomas0903/cracklet-fast/pull/5)); the 2D phase now runs on one thread and the 3D phase on all.

Needed: confirm that this is what the example intends.

### 15. `test_rate_and_state_refinement` never ran

Where: [`cmake/cRackletTests.cmake:45-46`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/cmake/cRackletTests.cmake#L45-46).

Observed: a C++ test without a `.verified` file gets neither `-e` nor `-r`, so `diff.sh` never runs the program and the test always passes. This affects `test_rate_and_state_refinement` only.

Fork: such a test runs and must exit 0 ([#5](https://github.com/thomas0903/cracklet-fast/pull/5), commit [cb2485d](https://github.com/thomas0903/cracklet-fast/commit/cb2485d)). It passes (0.1 s), with upstream's code as well.

Needed: nothing, unless the test was meant to have a reference file.

### 16. Tests that could not fail

Where: [`cmake/diff.sh:54`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/cmake/diff.sh#L54).

Observed: the script's exit status is that of `diff` on stdout alone. A test that prints its full correct output and then returns 1, aborts or crashes passes.

Fork: fails a test on a non-zero exit status, an abort or a crash, and prints the program's stderr ([#5](https://github.com/thomas0903/cracklet-fast/pull/5), commit [cc2a7d0](https://github.com/thomas0903/cracklet-fast/commit/cc2a7d0)). Four injected failures that upstream's harness passed now fail; all upstream tests pass.

### 17. The Python tests always exit 0

Where: [`tests/python_interface/test_pybind_2d.py:74`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/tests/python_interface/test_pybind_2d.py#L74), `test_pybind_3d.py:59`, `test_rate_and_state_bindings.py:295`.

Observed: the scripts call `pytest.main(sys.argv)` and drop its return value, so ctest sees success even when an assertion fails.

Fork: `sys.exit(pytest.main(sys.argv))` ([#5](https://github.com/thomas0903/cracklet-fast/pull/5), commit [88b8553](https://github.com/thomas0903/cracklet-fast/commit/88b8553)).

### 18. `get_release_info.sh` and quotes in commit messages

Where: [`get_release_info.sh:7`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/get_release_info.sh#L7) and `:10`.

Observed: the output of `git log` is pasted into a C++ string literal without escaping double quotes, so a checkout whose last commit message contains `"` does not build. Line 7 also runs `git log origin/master`, which fails with a harmless `fatal:` line in clones without that branch. Backslashes are replaced by the letters `bed`.

Fork: escapes quotes in both `git log` lines ([#3](https://github.com/thomas0903/cracklet-fast/pull/3), commit [202e252](https://github.com/thomas0903/cracklet-fast/commit/202e252)); the rest unchanged. The other defects of this script are [34k](#34k-release-information-credentials-and-staleness).

### 19. Destroying a model invalidates the FFT plans of every other model

Where: [`src/data_register.cc:101-118`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_register.cc#L101-118), called from `~SpectralModel` ([`src/spectral_model_inline_impl.hh:313`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_model_inline_impl.hh#L313)).

Observed: `data_finalize` calls `fftw_cleanup()`, which invalidates every FFTW plan in the process. A Python script that assigns a new model to a variable destroys the old model after building the new one, so the new model's plans are gone.

Fork: FFTW set-up and clean-up live in `CrackProfile`; FFTW is cleaned up when the last profile with plans is finalized ([#15](https://github.com/thomas0903/cracklet-fast/pull/15)). Since [#49](https://github.com/thomas0903/cracklet-fast/pull/49) the destructor of a profile releases its set-up too, so a profile that is never finalized no longer leaks its plans or keeps `fftw_cleanup` from running. That clean-up still discards plans and wisdom the host program made itself, as upstream's did. To take: `CrackProfile::initFFT`, `finalizeFFT` and the count of live set-ups in `src/crack_profile.cc`.

### 21. Upstream's results depend on the thread count on small grids

Where: [`src/data_register.cc:93-95`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_register.cc#L93-95).

Observed: every FFTW plan is made with all OpenMP threads. FFTW splits the interleaved three-component plan over the components only (at most 3 threads), the threaded plans are slower than serial on small grids, and on grids whose sides are not powers of two they give other bits. `test_asperity_restart` (64x16) differs in nine restart files between 1 and 16 threads; the benchmark smoke cases differ by up to 6e-13 between thread counts.

Fork: results do not depend on the thread count at any size: serial plans on small grids and lines, fixed blocks of rows and columns on planes of at least $2^{16}$ points ([#15](https://github.com/thomas0903/cracklet-fast/pull/15), [#18](https://github.com/thomas0903/cracklet-fast/pull/18), [design/fft.md](design/fft.md)). The smallest upstream change is to make every plan serial, as the fork does below $2^{16}$ points.

### 23. Division by zero for very short cut-offs

Where: [`src/spectral_convolution_manager.cc:71`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_convolution_manager.cc#L71), [`src/ring_buffer_inline_impl.hh:64`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/ring_buffer_inline_impl.hh#L64).

Observed: `mod_cut = min(nb_time, (UInt)(cut/(dx*alpha)) - 1)` is 0 when the cut-off is shorter than two steps for the highest modes, and the first push computes `n % 0` (SIGFPE; seen with `tcut = 2` at 4096x4096). When the cut-off is shorter than one step and the number of steps is unknown, the unsigned subtraction wraps to `UINT_MAX` and the manager tries to allocate $2^{32}$ entries per mode.

Fork: both cases stop with an error message that names the cut-off and the mode ([#16](https://github.com/thomas0903/cracklet-fast/pull/16); `ModalConvolutionEngine::historyLengths`).

Needed: should such cut-offs be rejected, as the fork does, or clamped to one step?

### 25. Missing include guard

Where: [`src/spectral_convolution_manager.hh`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_convolution_manager.hh).

Observed: the header has no include guard; including it twice is an error.

Fork: adds an include guard in the style of the other headers ([#32](https://github.com/thomas0903/cracklet-fast/pull/32), commit [78432b8](https://github.com/thomas0903/cracklet-fast/commit/78432b8)). The class is unchanged.

### 26. `DataDumper::dump` with an unknown name

Where: [`src/data_dumper.cc:60`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_dumper.cc#L60), `DataDumper::dump(filename)`.

Observed: a name no dumper writes to inserts a null dumper into the map and the program crashes with a segmentation fault (a later `dumpAll()` would crash on the same entry).

Fork: stops with `No dumper writing to <name>` ([#9](https://github.com/thomas0903/cracklet-fast/pull/9); `DataDumper::dump`). The process still ends, as with every `cRacklet::error`.

### 31. Setters do not check the size of their vectors

Where: `SpectralModel::setLoadingShape` ([`src/spectral_model.cc:348`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_model.cc#L348)), `setLoadingFromVector` (`:379`), `perturbLoadingFromVector` (`:393`), `setDisplacements` (`:457`), `setVelocities` (`:469`); `RateAndStateLaw::setVelocityPredictor` ([`src/rate_and_state_law.cc:96`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/rate_and_state_law.cc#L96)) and `perturbState(std::vector<Real>)` (`:563`).

Observed: each reads its vector at every index the model needs without checking the vector's size (`setLoadingShape` stores it, and the next load update reads it), so a short list passed from Python or C++ is read past its end. Found by reading the code; before the fix, every setter took the short vectors of its new test without a message.

Fork: each setter stops with a message that names it, the size needed and the size given, when the vector is too short: three values per element for the loads, displacements and velocities, one per element for the loading shape and the state perturbation, and one per component for the velocity predictor ([#61](https://github.com/thomas0903/cracklet-fast/pull/61), commit [9b87984](https://github.com/thomas0903/cracklet-fast/commit/9b87984); `checkVectorSize` in `spectral_model.cc`). A longer vector is accepted, as upstream did, and `setLoadingShape` takes any size before `initModel`, which pads the shape with ones. The same applies from Python. `RateAndStateLaw::setV0`, which also wrote past its array, has checked its argument since [#46](https://github.com/thomas0903/cracklet-fast/pull/46) ([34f](#34f-setv0-writes-past-v_0)).

### 34a. Destroying a model before `initModel` crashes

Where: `SpectralModel::~SpectralModel` ([`src/spectral_model_inline_impl.hh:306`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_model_inline_impl.hh#L306)).

Observed: destroying a model on which `initModel` was never called finalized empty vectors and deleted uninitialised pointers: a crash from C++, and from Python (`m = cracklet.SpectralModel(); del m`).

Fork: pointers start as `NULL`, only existing profiles are finalized ([#41](https://github.com/thomas0903/cracklet-fast/pull/41), commit [85cf2de](https://github.com/thomas0903/cracklet-fast/commit/85cf2de)).

### 34b. The history length conversion is undefined for some inputs

Where: `SpectralConvolutionManager::init` ([`src/spectral_convolution_manager.cc:71`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_convolution_manager.cc#L71)), copied into the fork's `ModalConvolutionEngine::historyLengths`.

Observed: `(UInt)(time_cut/(dx*modal_number))` is undefined for a quotient of $2^{32}$ or more, NaN, or -1 or less (an elongated domain, a tiny beta, a domain of size zero); clang's float-cast-overflow sanitizer reports it.

Fork: bounded before the conversion; NaN, infinite and negative quotients stop with a message ([#43](https://github.com/thomas0903/cracklet-fast/pull/43), commit [6b900c4](https://github.com/thomas0903/cracklet-fast/commit/6b900c4)). `SpectralConvolutionManager` itself is unchanged.

### 34c. A cut-off beyond the kernel files reads past them

Where: `ConvolutionManager::KernelFunctor::operator()` ([`src/convolution_manager.cc:46-49`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/convolution_manager.cc#L46-49)).

Observed: no bound check: a cut-off above 100 (the end of the shipped kernel files) read past the samples; AddressSanitizer reports a heap-buffer-overflow with `tcut = 150`.

Fork: the kernel table checks at set-up that each file covers its rows and stops with a message ([#44](https://github.com/thomas0903/cracklet-fast/pull/44), commit [0d0ccbf](https://github.com/thomas0903/cracklet-fast/commit/0d0ccbf)). The legacy `loadKernel` paths are still unchecked.

### 34d. The tip searches read past the row

Where: `DataRegister::getCrackTipPosition`, `getCohesiveTipPosition` ([`src/data_register.cc:356`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_register.cc#L356), [`:371`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_register.cc#L371)).

Observed: both read the crack index before testing `x_tip < x_end`: one point past the row, or past the array on the last row and always in 2D, when the row is broken up to `x_end = nx`.

Fork: the two tests swapped; positions unchanged ([#44](https://github.com/thomas0903/cracklet-fast/pull/44), commit [b5b44be](https://github.com/thomas0903/cracklet-fast/commit/b5b44be)).

### 34e. Field restart files are not checked

Where: `DataRegister::restartData` ([`src/data_register.cc:293`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_register.cc#L293)).

Observed: writes and reads are unchecked: a full disk left truncated restart files without a message, and a short file left the rest of the field as it was.

Fork: stops with a message on a failed write or a short read ([#44](https://github.com/thomas0903/cracklet-fast/pull/44), commit [01bd309](https://github.com/thomas0903/cracklet-fast/commit/01bd309)). `restart_computers.cra` is not covered ([33](#33-dumpkernel-past-the-file-and-the-computers-restart-file)).

### 34f. `setV0` writes past `V_0`

Where: `RateAndStateLaw::setV0` ([`src/rate_and_state_law.cc:109`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/rate_and_state_law.cc#L109)).

Observed: it looped over three directions into an array of two values per element: it read `v_0[2]`, wrote one value past `V_0`, and on a 3D grid gave the first element of every row after the first x = `v_0[2]`.

Fork: takes exactly two values and sets them on every element ([#46](https://github.com/thomas0903/cracklet-fast/pull/46), commit [dd7c6e7](https://github.com/thomas0903/cracklet-fast/commit/dd7c6e7)).

### 34g. A 2D-to-3D restart scrambles `V_0`

Where: `RateAndStateLaw::restart` ([`src/rate_and_state_law.cc:902`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/rate_and_state_law.cc#L902)).

Observed: a 2D-to-3D restart passed the element count of a row for `V_0`, which holds two values per element: every 3D row got the first half of the 2D row twice. A uniform `V_0` came out right.

Fork: passes twice the count ([#46](https://github.com/thomas0903/cracklet-fast/pull/46), commit [0bf4ce0](https://github.com/thomas0903/cracklet-fast/commit/0bf4ce0)).

### 34h. Kernel file names of a bimaterial model

Where: `SpectralModel::initConvolutionManagers` ([`src/spectral_model.cc:257`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_model.cc#L257)).

Observed: both sides' names were built in one stream rewound with `seekp`: with top 0.35 and bottom 0.05 the bottom side asked for `nu_.55_h11b.dat` and the run stopped.

Fork: a fresh name per file ([#50](https://github.com/thomas0903/cracklet-fast/pull/50), commit [8de7c04](https://github.com/thomas0903/cracklet-fast/commit/8de7c04); `kernelFileName` in `src/spectral_model.cc`).

### 34i. A `memcpy` of `lim_velocity` onto itself

Where: `CohesiveLawViscoelastic::initPowerLawFormulation` ([`src/cohesive_law_viscoelastic.cc:78`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law_viscoelastic.cc#L78)).

Observed: a `memcpy` of `lim_velocity` onto itself: no effect, undefined behaviour.

Fork: removed ([#32](https://github.com/thomas0903/cracklet-fast/pull/32), commit [3e7351b](https://github.com/thomas0903/cracklet-fast/commit/3e7351b)).

### 34j. Build system

Where: `CMakeLists.txt`, `cmake/`, `tests/unit/CMakeLists.txt`.

Observed:
- `-DFORCE_COLORED_OUTPUT=ON` called an undefined `add_flags` and stopped the configure.
- The per-configuration flags were forced into the cache, replacing a user's or a parent project's.
- A plain `cmake ..`, as upstream's README says, built without optimisation.
- CMake 3.10 was declared, while the unit tests need 3.18.
- GoogleTest was fetched from GitHub at configure time, which fails on nodes without internet, and the unit tests linked `stdc++fs`, which Apple clang does not have.

Fork: fixed in [#42](https://github.com/thomas0903/cracklet-fast/pull/42), one commit each: [4030b60](https://github.com/thomas0903/cracklet-fast/commit/4030b60), [17ff07a](https://github.com/thomas0903/cracklet-fast/commit/17ff07a), [c936c18](https://github.com/thomas0903/cracklet-fast/commit/c936c18), [2a4c6a4](https://github.com/thomas0903/cracklet-fast/commit/2a4c6a4), [af7a5ae](https://github.com/thomas0903/cracklet-fast/commit/af7a5ae); `stdc++fs` is linked only for GCC older than 9 since [#2](https://github.com/thomas0903/cracklet-fast/pull/2). "Build system" in [compatibility.md](compatibility.md#build-system) has the current behaviour.

### 34k. Release information: credentials and staleness

Where: [`get_release_info.sh`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/get_release_info.sh) and its custom command in `CMakeLists.txt`.

Observed: a remote URL with a user name and token was compiled into the library and written into every `Simulation_Summary.cra`. The information was generated once per build directory and went stale, and in a copy of cRacklet inside another git repository it described that repository.

Fork: credentials removed; regenerated at each build; no git information outside a checkout of cRacklet ([#42](https://github.com/thomas0903/cracklet-fast/pull/42), commits [0c075ea](https://github.com/thomas0903/cracklet-fast/commit/0c075ea), [3ea7943](https://github.com/thomas0903/cracklet-fast/commit/3ea7943), [e8b444e](https://github.com/thomas0903/cracklet-fast/commit/e8b444e)). The names and email addresses of the last commit are still written, as upstream does.

### 36. A points dumper loses values on some grid sizes

Where: [`src/data_dumper.hh:153`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_dumper.hh#L153) and [`src/data_dumper_inline_impl.hh:122`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_dumper_inline_impl.hh#L122).

Observed: a `PointsDumper` finds the number of values per point as `(UInt)(ratio*data.size())` with `ratio = 1.0/n` for n interface points. For some n the product rounds to just below the exact count and the conversion truncates it: below 200 points, 49, 98, 103, 107, 196 and 197 lose a component of a three-component field, and these and 161 and 187 drop a scalar field altogether. The dumper then writes too few values per point, read with the wrong stride. With the fork, whose line is upstream's, a 2D model of 49 points dumping `{_top_velocities, _id_crack}` at two points wrote 4 values per line instead of 8; 48 and 50 points wrote 8. Powers of two are not affected.

Fork: the dumper keeps n and divides in integers, `data.size()/n` ([#61](https://github.com/thomas0903/cracklet-fast/pull/61), commit [c45f404](https://github.com/thomas0903/cracklet-fast/commit/c45f404); `PointsDumper::dump`). On the affected grid sizes a points dumper now writes every value of every field; on every other grid size its files hold the same bytes as before. A test covers 1 to 260 points and a few larger grids.

### 37. Convolution restart files are not checked

Where: `SpectralConvolutionManager::restart` ([`src/spectral_convolution_manager.cc:186-210`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_convolution_manager.cc#L186-210)).

Observed: the history files are written and read without checking the stream or the size. A file that is too short, or one of a 3D model read as a 2D one for a 2D-to-3D restart, is read without a message, and the step count comes from whatever bytes are at the expected place.

Fork: a convolution restart file shorter or longer than the model expects stops with a message, and so does a file that cannot be opened or written ([#16](https://github.com/thomas0903/cracklet-fast/pull/16); `ModalConvolutionEngine::readRestart` and `writeRestart`).

### 38. `CrackProfile` and its FFT set-up

Where: [`src/crack_profile.hh:55`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/crack_profile.hh#L55) (an empty destructor), [`src/crack_profile.cc:58-89`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/crack_profile.cc#L58-89) (`initFFT`, `finalizeFFT`).

Observed: the spectrum buffer and plan are raw resources with no owner. The implicit copy of a profile shares them, and `finalizeFFT` does not reset the pointer, so finalizing two copies, or one profile twice, frees them twice. A second `initFFT` leaks the first set-up, and a profile destroyed without `finalizeFFT` leaks its own. `SpectralModel` finalizes its four profiles once, so only other users of `CrackProfile` meet this.

Fork: a copy gets no set-up, a move takes it, an assignment releases the target's, and `finalizeFFT` can be called twice ([#15](https://github.com/thomas0903/cracklet-fast/pull/15)). Since [#49](https://github.com/thomas0903/cracklet-fast/pull/49) the destructor releases the set-up (commit [d930b77](https://github.com/thomas0903/cracklet-fast/commit/d930b77)) and `initFFT` replaces one without cleaning up FFTW (commit [7a46d1c](https://github.com/thomas0903/cracklet-fast/commit/7a46d1c)).

### 40. Python `CrackProfile.__call__` with a negative index

Where: [`python/py_crack_profile.cc:41`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/python/py_crack_profile.cc#L41).

Observed: `CrackProfile.__call__(int i)` passes a negative index on to `operator[]`, which takes it as a huge unsigned index and reads far outside the profile. An index at or past the end reads past it too.

Fork: an index outside `[0, size)` raises `IndexError` ([#61](https://github.com/thomas0903/cracklet-fast/pull/61), commit [c08e09b](https://github.com/thomas0903/cracklet-fast/commit/c08e09b)). A negative index raises as well, instead of counting from the end as Python lists do: no program can rely on what it did before, the array overload of `__call__` and `operator[]` take unsigned indices only, and on a periodic interface an index of -1 that wrapped to the last point would hide an off-by-one error.

### 50. The pybind11 download project declares CMake 3.1

Where: [`cmake/cRackletTools.cmake:107`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/cmake/cRackletTools.cmake#L107), `download_external_project`.

Observed: the `CMakeLists.txt` written for the project that downloads pybind11 declares `cmake_minimum_required(VERSION 3.1)`. CMake 4 rejects any minimum below 3.5, so with CMake 4 and no installed pybind11 the Python interface cannot be configured ("Compatibility with CMake < 3.5 has been removed from CMake").

Fork: the download project declares 3.11, the minimum the project itself declares ([#61](https://github.com/thomas0903/cracklet-fast/pull/61), commit [d2abf47](https://github.com/thomas0903/cracklet-fast/commit/d2abf47)). Checked with CMake 4.1 and pybind11 hidden from `find_package`: the download and the build of the Python module succeed.
