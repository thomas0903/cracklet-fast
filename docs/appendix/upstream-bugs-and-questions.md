# Upstream bugs and questions for the maintainers

Every bug found in upstream cRacklet while building this fork, and every question for the maintainers. The numbers are identifiers shared by bugs and questions: where a bug needs a decision, its question is part of the same entry. Other pages and a few comments cite these numbers, so they never change and some are missing. Locations are in upstream at commit [`64520a3`](https://gitlab.com/cracklet/cracklet/-/tree/64520a3cec59c8c3db0bd5d5636395d969005c71); "Fork" says what `main` of this repository does. [What changes for a user](../changes.md#upstream-bugs-you-may-notice) lists the fixes a user may notice.

## Decisions needed

Most important first:

1. Should a load along one axis put exactly nothing on the others? `cos(M_PI/2)` is not zero, so every load at 90 degrees has a tiny normal part. With an exactly zero normal load, homogeneous slip-weakening runs would keep one convolution engine, as rate-and-state runs do (about half the memory), and the single-precision option would become safe for them. Results move at roundoff level and one reference file changes. [Question 8](#8-the-small-load-component-from-cosm_pi2).
2. Is the step counter after a restart meant to be one step ahead? A paused and continued run is one step later in time than an uninterrupted one, and with `RegularizedCoulombLaw` its fields differ. [Question 27](#27-the-step-counter-after-a-restart-is-one-ahead).
3. Are seven significant digits in the stored history acceptable for your science? That is the opt-in single-precision option, which brings a 4096x4096 run under a 32-core request; for homogeneous slip weakening only with an exactly zero normal load (decision 1). [Question 54](#54-is-a-single-precision-history-acceptable-for-your-science), with [question 55](#55-the-contact-test-compares-an-opening-in-metres-with-machine-epsilon) on the contact test it trips over.
4. Do your rate-and-state runs ever treat the two sides differently? If they never do, they keep one engine for the whole run and fit a 32-core request at 4096x4096. [Question 56](#56-do-your-rate-and-state-runs-ever-treat-the-two-sides-differently), with the cheap check of [question 57](#57-does-fftw-on-your-nodes-keep-the-mirror-image).
5. Would you run the cluster job on one of your nodes? Nothing has been measured on a two-socket node, at 32 or 64 threads on a quiet machine, or at 4096x4096. [Question 6](#6-would-you-run-bench_nodesh-on-one-node).

The other open questions are smaller: whether upstream wants OpenMP linked publicly, as the fork does ([10](#10-openmp-reaches-the-library-sources-only)), repairing the K12 kernel files ([51](#51-wrong-samples-in-the-k12-kernel-files)), and those listed under [open questions](#open-questions).

## Overview

Fifty-three bugs. Kinds: wrong results or output, results that vary with the thread count, a crash or undefined behaviour, a run that stops, a weak test, build or tooling.

| State | Count | Numbers |
|---|---:|---|
| Not fixed: the fix changes behaviour and needs your decision | 10 | [27](#27-the-step-counter-after-a-restart-is-one-ahead), [28](#28-every-error-ends-the-process), [20](#20-two-models-cannot-exist-at-the-same-time), [24](#24-initpointsdumper-ignores-its-format-argument), [29](#29-the-power-law-viscoelastic-formulation-on-the-viscoelastic-tests-input), [13](#13-onset_of_slidingcc-runs-half-its-steps-and-divides-by-zero-below-100-steps), [14](#14-test_asperity_restart-restarts-from-3d-not-from-2d), [51](#51-wrong-samples-in-the-k12-kernel-files), [52](#52-broken-points-in-contact-slide-without-friction-in-the-viscoelastic-law), [55](#55-the-contact-test-compares-an-opening-in-metres-with-machine-epsilon) |
| [Left as they are](#left-as-they-are): small, off the production path | 13 | 22, 32, 33, 39 (half fixed), 41, 42 to 49 |
| [Fixed in the fork](#fixed-in-the-fork), each in a commit of its own | 30 | 1, 9, 10, 12, 15 to 19, 21, 23, 25, 26, 31, 34a to 34k, 36, 37, 38, 40, 50 |

Of the thirty fixed, 19 are crashes, undefined behaviour or wrong results in the library (1, 19, 21, 23, 26, 31, 34a to 34i, 36, 37, 38, 40; unchecked files counted as wrong results) and 11 are faults of the build, the tests or an example (9, 10, 12, 15 to 18, 25, 34j, 34k, 50). Bug 10 is fixed in the fork; whether upstream wants the fix is question 10.

Questions that are not about a bug: 4, 5, 6, 7, 8, 11, 53, 54, 56, 57. [Answered or closed](#answered): 1, 2, 3, 30 and 35.

## Open questions

### 8. The small load component from `cos(M_PI/2)`

Where: [`src/spectral_model.cc:473`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_model.cc#L473), `setLoadingCase`.

What goes wrong: the loading angles go through `cos(M_PI/2)`, which is 6.1e-17, so a load meant to lie on one axis puts a little on another. Physically this is negligible. But at a broken point of a homogeneous slip-weakening run that normal part opens the interface by about 6e-17 of the motion, and the two sides stop being exact mirror images. In anti-plane runs it also keeps a displacement component of about 1e-20 that the engine would otherwise skip as exactly zero.

What exact angles would give, tested in the fork with a normal load of exactly zero:

- Slip-weakening runs keep one convolution engine for the whole run, with results bit for bit those of two engines (2D with `launchCrack`, and 3D). The memory saving is then that of rate and state, about half of the engine's. The speed of slip weakening with one engine was not measured.
- The single-precision option keeps the crack states of the default build (question 54): identical crack states and a completed `launchCrack` in 2D and 3D, with field differences of 3e-8 to 3e-7.

The price: results change at roundoff level (at most 6e-13 of a field's maximum measured, same crack states), and `test_constant_speed_writing_time_ctrl` would print 0 where its reference file has 1.83697e-10.

Fork: the library's load is unchanged. A program can have the zero load today by setting its load with `setLoadingFromVector`, or by setting `getUniformLoading()[1]` to zero after `setLoadingCase`, before `initInterfaceFields`; the fork's test of the one engine does the first.

Needed: is the small component intended, or would exact angles be preferred?

### 27. The step counter after a restart is one ahead

Where: [`src/spectral_model.cc:305`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_model.cc#L305), `it = step_top+1` in `restartModel`.

What goes wrong: the restart files store the number of pushes, which equals `it` when `pauseModel()` follows `increaseTimeStep()`, as in every test and example. Adding one puts the continued run a step ahead: 37 steps, pause, restart, and `getCurrentTimeStep()` gives 38. `it` feeds `getTime()` (timer files, energy integrators), `getCurrentTimeStep()` and the step passed to `ContactLaw::computeFricStrength`. `RegularizedCoulombLaw` uses that step to decide whether a point stayed in contact, so on a 64x16 cohesive interface in compression the continued run gave other velocities than the uninterrupted one; with `CoulombLaw` they were bitwise equal. With `it = step_top` the two matched bitwise.

Fork: unchanged.

Fix: `it = step_top`, with new reference files for the restart tests that print after the restart.

Needed: is the offset intended? Restart is on the production path: with the production laws the fields are unaffected, but timer files and everything computed from the time shift by one step.

### 54. Is a single-precision history acceptable for your science?

The build option `CRACKLET_SINGLE_PRECISION_HISTORY`, off by default, stores the displacement history, about 80% of a production run's memory, as `float`: seven significant digits instead of sixteen. Measured against the default build:

- Slip, slip rate and stresses differ by 1e-11 to 1e-9 of the field's largest value with rate and state and 1e-8 to 1e-6 with the cohesive laws, against about 1e-12 between the default build and upstream.
- In homogeneous slip weakening, broken points can read crack state 3 (in contact) instead of 2 (open), because of the contact test of bug 55. Everything that looks for state 2 then changes (`getCrackTipPosition`, `getNbBrokenNodes`, the energy integrator's tip window, `launchCrack`), and the 2D example `mode_II_slip_weakening.cc` arrests its crack. With an exactly zero normal load (question 8) the flags are those of the default build.
- A run needs about 0.58 of the memory: at 4096x4096 about 163 GB instead of about 283 GB (extrapolated from 1024x1024), which fits the 235 GB of a 32-core request for both production laws. Speed was the same at 1 and 4 threads and 10 to 20% higher at 16 threads on a 16-core machine (measured before the code was reduced).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../figures/single-precision-history-dark.svg">
  <img alt="Largest difference between the single-precision and the default build against the steps run, five cases: the rate-and-state cases between 3e-11 and 3e-9, the cohesive cases between about 1e-8 and 1e-6, all above the default build's difference from upstream" src="../figures/single-precision-history-light.svg">
</picture>

Fork: with the option off nothing is compiled differently.

Needed: are differences of this size acceptable for your runs, and would you use the option for homogeneous slip weakening only with a zero normal load, or after question 55 is settled?

### 55. The contact test compares an opening in metres with machine epsilon

Where: [`src/cohesive_law_inline_impl.hh:52`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law_inline_impl.hh#L52), `CohesiveLaw::computeIndepNormalVelocities`, which calls `cRacklet::is_negative`; the `in_contact` tests of the formulations, and the same tests in `CohesiveLawViscoelastic`.

What goes wrong: `is_negative(x)` is `x < -epsilon`, with the machine epsilon of `double`, 2.2e-16, a pure number. The laws apply it to an opening in metres. With identical materials under shear the opening of a broken point is zero in exact arithmetic, so roundoff decides between crack state 2 and 3. The default build's roundoff stays three orders of magnitude below the threshold; a perturbation of 1e-15 m, or the single-precision history, crosses it.

Fork: unchanged.

Fix: a tolerance in metres, for example a small fraction of the critical opening. It changes `bimaterial_2d` by 1.8e-3 of the field scale, since points near closing switch there, so it is a change of the model.

Needed: a tolerance in metres, or the test as it is?

### 56. Do your rate-and-state runs ever treat the two sides differently?

A model with the same material on both sides keeps one convolution engine while the bottom side moves as the mirror image of the top side, which the rate and state law always does. The rate-and-state production case then needs about 0.54 of the memory, about 153 GB at 4096x4096, inside a 32-core request, and a 3D step takes 0.72 to 0.89 of the time on a 16-core machine. Results are unchanged.

A program that treats the two sides differently (`setVelocities` or `setDisplacements` on one side, a load written into the bottom load field, restart files whose two histories are not mirror images) gets the second engine at the first step where the bottom side is no longer the mirror image. Its results are the same; its memory is that of two engines from then on, added at that step. Nothing is printed when it happens, so a job should be sized for two engines unless the program is known to keep the mirror.

Needed: do your production programs do any of these? If not, they keep one engine for the whole run, and a 4096x4096 rate-and-state run needs 32 cores instead of 64.

### 57. Does FFTW on your nodes keep the mirror image?

One engine needs the forward FFT to turn the mirror image of the top field into the mirror image of the top spectrum, bit for bit (signs of exact zeros aside). That holds with FFTW 3.3.10 of Ubuntu 24.04 on x86-64 and with Homebrew's on ARM. Another FFTW build could round the two sides differently; results would stay the same, but the run would switch to two engines at the first step and lose the gain.

Needed: the peak memory of one short run on one of your nodes, for example `/usr/bin/time -v ./bench_mode2_rate_state --nx 512 --nz 512 --steps 50` from the benchmark build with 16 threads. About 2.3 GB means FFTW keeps the mirror there, about 4.3 GB that it does not (measured on our machines).

### 6. Would you run `bench_node.sh` on one node?

`benchmarks/cluster/bench_node.sh` is written for your cluster from its public documentation. It builds both codes on the node, runs the two 3D production cases at 16, 32 and 64 threads with several thread and memory placements, and writes one report. It has never run under SLURM. The [cluster README](../../benchmarks/cluster/README.md) downloads it from the tag `cluster-run-1`, which pins the commit it measures.

Needed: `bash bench_node.sh submit-check` (debug QOS, free) and, if it passes, `bash bench_node.sh submit` (a whole node for about 6.8 hours, about 490 core-hours by the script's estimate), then the archive that `bash bench_node.sh pack` writes. The 4096x4096 runs are one job per case, about 1000 core-hours each by an uncalibrated estimate, to run only after the default job has calibrated it ([cost table](../../benchmarks/cluster/README.md#run-time-memory-and-cost)).

It would give the speedup on your hardware, whether interleaving memory over the two sockets helps, whether the huge-page default suits your nodes, and whether memory placement needs work on two sockets ([further work](further-work.md#memory-on-the-socket-that-uses-it)).

### 51. Wrong samples in the K12 kernel files

Where: [`pre-computed-kernels/nu_.33_k12.dat`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/pre-computed-kernels/nu_.33_k12.dat) and `nu_.35_k12.dat`; the program that made them, [`pre-computed-kernels/invert_serial.f`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/pre-computed-kernels/invert_serial.f), subroutine `outputres`.

What goes wrong: seven samples of the two K12 files lie off the smooth curve through their neighbours, by 0.4 to 1.1% of the kernel's maximum:

| file | τ |
|---|---|
| `nu_.33_k12.dat` | 61.75, 85.75, 98.80, 98.85, 99.60 |
| `nu_.35_k12.dat` | 86.50, 92.25 |

The H11 and H22 files are clean to 7e-6. In `outputres` the test of `ier(i)` uses an `i` that is never set and is not inside a loop, so a failed inversion is never reported, and `inverse` never clears `ier`. K12 is inverted with a tolerance of 1e-5, the others with 1e-6. The bad samples look like failures that went unreported.

Which runs it reaches: the K12 convolutions, which couple sliding and opening, in every 3D and in-plane 2D run that reads these files. With the rate and state law the opening stays exactly zero, so the samples reach only the normal traction written to the output. With slip weakening they reach the solution; with identical materials the two sides' K12 terms may largely cancel, in bimaterial runs they do not. The size of the effect was not measured.

Fork: unchanged; repaired files change the results of every run that uses them.

Fix: regenerate the K12 files with the error report repaired and a tighter tolerance, or replace the seven samples by an interpolation of their neighbours; a test that every shipped sample lies close to a smooth local fit would guard the files.

Needed: whether to repair them, and whether your published results used these files.

### 10. OpenMP reaches the library sources only

Where: [`src/CMakeLists.txt:100-101`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/CMakeLists.txt#L100-101).

What goes wrong: upstream adds the OpenMP flags to `src/` only, through `add_definitions`, without the include directory of the OpenMP target, so with Apple clang and Homebrew libomp the OpenMP build does not compile (`omp.h` not found). Tests, examples and downstream projects are compiled without OpenMP.

Fork: this is a change the fork made. In a multi-threaded build `src/CMakeLists.txt` links `OpenMP::OpenMP_CXX` publicly (commit [5d3f707](https://github.com/thomas0903/cracklet-fast/commit/5d3f707)), so code that links cRacklet in CMake is compiled with OpenMP. This is the one source incompatibility found: user code under `#ifdef _OPENMP` now compiles and runs, which exposed bug 12. The fork's own compile definitions are private and do not reach user code. The guard `compat_openmp_flags_reach_user_code` records the choice.

Public is a choice, not a need: no installed header contains an OpenMP pragma or depends on `_OPENMP` beyond including `omp.h`. With the link made `PRIVATE`, the library, upstream's C++ tests and the example `single_asp_3d.cc` built with Apple clang and Homebrew libomp, and the tests passed (macOS ARM, 4 December 2026); only the fork's unit tests, which include `omp.h` themselves, failed to build, and the guard above failed. A public link keeps a future OpenMP pragma in an inline header function working in user code.

Needed: does upstream want the public link, a private link of the same target, which also fixes the Apple clang build, or its own behaviour? Related: class sizes changed, so code compiled against upstream must be recompiled ([what changes for your programs](../changes.md#your-programs)); is that acceptable?

### 20. Two models cannot exist at the same time

Where: [`src/data_register.cc:60`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_register.cc#L60) (from the model constructor) and [`:111-113`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_register.cc#L111-113) (from the destructor).

What goes wrong: the register of fields, parameters and computers is static. A second model built while the first lives has an empty register, and destroying any model, even one never initialised, clears the register of the others and closes their summary file.

Fork: unchanged; one model per process at a time.

Needed: is a register per model planned? It would change the public API and make multi-model Python scripts safe.

### 28. Every error ends the process

Where: [`src/cRacklet_common.hh:58`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cRacklet_common.hh#L58), `cRacklet::error`.

What goes wrong: it prints the message and runs `throw;` with no active exception, which calls `std::terminate`. Every error, the fork's new input checks included, ends the process, and Python cannot catch any: an interactive session loses its state on an input error.

Fork: unchanged; a test records the behaviour.

Needed: should errors become an exception type that C++ and Python can catch? It changes what every error does.

### 24. `initPointsDumper` ignores its format argument

Where: [`src/data_dumper.cc:135-153`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_dumper.cc#L135-153).

What goes wrong: two overloads do not pass `format` on and always write text.

Fork: unchanged, for byte-identical output.

Needed: should `format` be honoured? Programs that ask these overloads for binary would then get binary files.

### 29. The power-law viscoelastic formulation on the viscoelastic test's input

Where: [`src/cohesive_law_viscoelastic_formulations.hh:72-100`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law_viscoelastic_formulations.hh#L72-100), `ViscoelasticPowerLawFormulation`.

What goes wrong: the strength at slip rate v is `strength_v0^(1/(1-|v|/v_lim))`, which grows very fast with strengths in pascals. The viscoelastic test with this formulation stops with "Solution has not been found" on `input_viscoelastic.cra`, with upstream and the fork, and runs 10 000 steps on `input_high_vlim.cra`. No test or example uses the formulation.

Fork: unchanged, apart from bug 34i.

Needed: for which units and parameters is it meant? A test with such an input would guard it.

### 52. Broken points in contact slide without friction in the viscoelastic law

Where: [`src/cohesive_law_viscoelastic_inline_impl.hh`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law_viscoelastic_inline_impl.hh), `computeContactVelocities` (lines 199-201) and `computeIndepShearVelocities` (lines 229-387).

What goes wrong: in contact, the friction strength from the contact law reaches `computeIndepShearVelocities`, which ignores it and takes the strength from the viscoelastic formulation, zero once the point is broken. The friction law then decides only whether a broken point slips; if it slips, its shear traction is zero whatever the friction coefficient, while `_frictional_strength` reports the coefficient times the pressure. `CohesiveLaw` applies the friction strength. In a 2D test with `CoulombLaw`, coefficients 0.1 and 0.5 gave different tractions and slip rates with `CohesiveLaw` and zero traction and the same slip rate with `CohesiveLawViscoelastic`, in upstream and in the fork.

Fork: unchanged; a fix changes every viscoelastic run with broken points in contact.

Needed: is frictionless sliding of broken points intended in the viscoelastic law?

### 13. `onset_of_sliding.cc` runs half its steps and divides by zero below 100 steps

Where: [`examples/007_rough_surfaces/onset_of_sliding.cc:154`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/examples/007_rough_surfaces/onset_of_sliding.cc#L154), `:159` and `:175`.

What goes wrong: `t` is incremented in the `for` header and again in the body, so the program runs half its steps, and its progress printout divides by zero below 100 steps. `createSineLoading` assumes a square grid.

Fork: the example is unchanged; the benchmark case built from it runs one solver step per iteration.

Needed: which is intended, and do published results depend on the halved count?

### 14. `test_asperity_restart` restarts from 3D, not from 2D

Where: [`tests/asperity_3d/CMakeLists.txt:38`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/tests/asperity_3d/CMakeLists.txt#L38).

What goes wrong: the test is described as a restart from 2D but pauses and restarts a 3D model. Only `test_alu_homa3d_restart.cc` restarts 3D from 2D.

Fork: unchanged; the benchmark case `asperity_restart_3d` covers both kinds of restart.

Needed: correct the description, or make the test restart from 2D with a new reference file?

### 4. The rate-and-state input file that is not in the repository

`examples/005_friction/mode_II_rate_and_state.cc` and `mode_III_rate_and_state.cc` read `input_PMMA.dat`, which upstream does not ship. The benchmark cases use the PMMA values of `input_pulse_PMMA.dat` from the same directory (D 5e-7 m, f0 0.28, a 0.005, b 0.075, v* 1e-7 m/s, phi* 3.3e-4 s, sigma0 1 MPa) and k = 1; `tests/friction/test_rate_and_state_PMMA.cc` uses the same values with f0 0.285.

Needed: the file you run with, or confirmation that these values are close. The cost per point does not depend on them, but the regime does.

### 5. Is production the 3D equivalent of the two named 2D programs?

Both named programs are 2D. The 3D production cases are this project's constructions: one material, full histories, tcut 100, beta 0.2 and the examples' law set-up, with a nucleation of its own, a square domain and no output ([differences from the upstream programs](../../benchmarks/README.md#differences-from-the-upstream-programs)).

Needed: whether your 3D runs look like this, or a 3D input to time instead. Output and loading change how much of a step the convolution takes, and so the speedup.

### 7. Do runs continue on a different kind of node?

The fork's results depend on the x86 instruction set at roundoff level (question 2). A run paused and continued on machines of the same kind gives the bits of an uninterrupted run; paused on a machine with AVX2 and continued on one without, or the other way, it does not. Upstream gave the same bits on every x86-64 machine.

Needed: do you continue runs on nodes without AVX2 and FMA? If so, a build configured with `-DCRACKLET_HAVE_TARGET_CLONES=OFF` runs the baseline sweep everywhere, at about 7 to 22% more time in the time loop. Every AVX2 machine, Ice Lake included, gives the same bits.

### 11. `long double` in the rate and state law

Where: [`src/rate_and_state_formulations.hh:92-93`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/rate_and_state_formulations.hh#L92-93) and [`src/rate_and_state_law.cc:401`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/rate_and_state_law.cc#L401).

Two intermediate quantities and the updated state variable are `long double`: 80-bit x87 on x86-64, the same as `double` on macOS ARM, 128-bit software arithmetic on Linux ARM. The law therefore computes differently per platform, and the x87 path cannot be vectorised.

Fork: unchanged; both Newton solvers of the law are upstream's text.

Needed: is the extra precision needed, and on which platforms was the law validated?

### 53. Two strengths in the viscoelastic law's Newton solvers

Where: [`src/cohesive_law_viscoelastic_inline_impl.hh`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law_viscoelastic_inline_impl.hh), lines 154 and 169 (normal), 287 and 383-384 (shear).

After the normal solve the traction is the strength at the converged rate; after the shear solve it is the strength from the start of the last iteration. They differ within the solver's tolerance, about 2e-13 relative, in upstream and in the fork.

Needed: only whether this is intended; making them the same changes results at that level.

## Left as they are

None of these is on the path of the production runs, and each fix is small.

### 22. 32-bit mode offsets

`SpectralConvolutionManager` ([`src/spectral_convolution_manager.hh:106-108`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_convolution_manager.hh#L106-108)) keeps per-mode offsets as `UInt`, which wrap past 2^32 history entries per field; a 4096x4096 production run holds about 2.3e9. The fork's engine uses 64-bit offsets, and `SpectralModel` no longer uses the old class. Fix: make `mod_cut` and `k_start` `Idx`.

### 32. A cohesive law updated before the first displacement update

The strength update of `CohesiveLaw` reads the normal displacement jumps, which are empty until `updateDisplacements` or `restartModel` first fills them, so a law updated earlier reads past an empty vector. No program does this. Fork: unchanged. Fix: allocate the jump fields at `initModel`, if that call order should work.

### 33. `dumpKernel` past the file, and the computers' restart file

`ConvolutionManager::dumpKernel` ([`src/convolution_manager.cc:154`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/convolution_manager.cc#L154)) reads past the kernel samples for times beyond the file, and `restart_computers.cra` ([`src/data_register.cc:246`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_register.cc#L246)) is written and read unchecked. Fork: unchanged; the kernel table and the field restart files have the checks of 34c and 34e, which would fit here too.

### 39. `CrackProfile` transforms without a matching buffer

`initFFT(forward_fft, dim)` ([`src/crack_profile.cc:71`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/crack_profile.cc#L71)) allocates three components and plans `dim`, so `dim` above 3 writes past the buffer; before `initFFT`, `stridedFFT` and `backwardFFT` used a plan or buffer that did not exist. Fork: every transform before `initFFT` stops with a message; `initFFT` still allocates three components. Fix: reject `dim` above 3.

### 41. The test driver ignores white space

[`cmake/diff.sh:54`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/cmake/diff.sh#L54) compares with `diff -w`, so `1.5 2` and `1.52` compare equal. Fork: unchanged. Fix: drop `-w`.

### Smaller defects

| # | Where | What goes wrong |
|---|---|---|
| 42 | `cmake/diff.sh` | Python tests run through `#!/usr/bin/env python3`, which can be another interpreter; unquoted variables break every test on a path with spaces; an unknown option calls an undefined `show_help`. |
| 43 | `src/CMakeLists.txt:149-151` | `export(PACKAGE cRacklet)` registers a directory without `cRackletConfig.cmake`; in a subproject build the targets file is not where the config file looks. |
| 44 | Python, jump fields | A NumPy view of a jump field taken before the first step crashes the interpreter. |
| 45 | `cmake/cRackletConfig.cmake.in:48` | From an install tree, `add_cracklet_simulation(... NU_TOP ...)` fails: kernel files are not installed. |
| 46 | `examples/005_friction/mode_II_rate_and_state.cc:142`, `mode_III_rate_and_state.cc:148` | The shipped input has no `k`; `v_25` is read before it is set. |
| 47 | `examples/python/002-bimaterial/bimaterial.py:118` | Passes a NumPy integer array that the binding rejects. |
| 48 | `src/rate_and_state_law.cc:690` | The default `rel_locs` of `insertCircularGaussianPerturbation` is in the `.cc` file only. |
| 49 | `src/data_register_inline_impl.hh:65` | `getParameter` returns an uninitialised value on its error path. |

## Fixed in the fork

Each fix changes behaviour only where the bug did. A named commit is the one that made the fix; a named function is where the fix is on `main`. Nothing is needed from you unless an entry says so. Bug 10 is described under [open questions](#10-openmp-reaches-the-library-sources-only).

### 1. The contact strength without a contact law

With `preventSurfaceOverlapping(nullptr)`, `CohesiveLaw::computeContactVelocities` used an uninitialised strength for closed points, and `CohesiveLawViscoelastic` dereferenced the null pointer. Fork: the strength is 0 (frictionless contact) in both laws (commit [c95f0ca](https://github.com/thomas0903/cracklet-fast/commit/c95f0ca)). The maintainers confirmed this is intended (question 1).

### 9. Two tests share one file

`test_constant_speed_writing_time_ctrl` and `..._space_ctrl` write and read the same file, so parallel ctest fails at random. Fork: a ctest `RESOURCE_LOCK` keeps them apart (commit [70be19f](https://github.com/thomas0903/cracklet-fast/commit/70be19f)). Needed: a file name per test, if you prefer that.

### 12. `single_asp_3d.cc` uses an undeclared variable

`max_num_threads` was used under `#if defined (_OPENMP)` without a declaration, which compiled only because examples were built without OpenMP (bug 10). Fork: declared; the 2D phase now runs on one thread and the 3D phase on all. Needed: confirm that the example intends this.

### 15. `test_rate_and_state_refinement` never ran

A C++ test without a reference file was never run and always passed. Fork: such a test runs and must exit 0 (commit [cb2485d](https://github.com/thomas0903/cracklet-fast/commit/cb2485d)); it passes with upstream's code too.

### 16. Tests that could not fail

`diff.sh` returned the status of `diff` alone, so a test that printed the right output and then crashed passed. Fork: a non-zero exit, an abort or a crash fails the test, and stderr is printed (commit [cc2a7d0](https://github.com/thomas0903/cracklet-fast/commit/cc2a7d0)).

### 17. The Python tests always exit 0

Fork: `sys.exit(pytest.main(sys.argv))` (commit [88b8553](https://github.com/thomas0903/cracklet-fast/commit/88b8553)).

### 18. `get_release_info.sh` and quotes in commit messages

A `"` in the last commit message broke the build. Fork: quotes escaped (commit [202e252](https://github.com/thomas0903/cracklet-fast/commit/202e252)).

### 19. Destroying a model invalidates the FFT plans of every other model

`data_finalize` called `fftw_cleanup()`, which invalidates every plan in the process, for instance when a Python script replaces a model. Fork: `CrackProfile` owns its FFT set-up, and FFTW is cleaned up when the last profile with plans is released (`initFFT`, `finalizeFFT` and the count of live set-ups in `src/crack_profile.cc`). That clean-up still discards plans the host program made itself, as upstream's did.

### 21. Upstream's results depend on the thread count on small grids

Every FFTW plan used all threads; threaded plans gave other bits on grids whose sides are not powers of two (`test_asperity_restart` differed in nine restart files between 1 and 16 threads). Fork: serial plans on lines and small planes, fixed blocks of rows and columns on planes of 2^16 points or more, so results do not depend on the thread count. The smallest upstream fix is to make every plan serial.

### 23. Division by zero for very short cut-offs

A cut-off shorter than two steps for the highest modes gave `n % 0`, and shorter than one step an allocation of 2^32 entries per mode. Fork: both stop with a message naming the cut-off and the mode (`ModalConvolutionEngine::historyLengths`). Needed: should such cut-offs be rejected, as here, or clamped to one step?

### 25. Missing include guard

`spectral_convolution_manager.hh` could not be included twice. Fork: guard added (commit [78432b8](https://github.com/thomas0903/cracklet-fast/commit/78432b8)).

### 26. `DataDumper::dump` with an unknown name

A segmentation fault. Fork: stops with `No dumper writing to <name>` (`DataDumper::dump`).

### 31. Setters do not check the size of their vectors

`setLoadingShape`, `setLoadingFromVector`, `perturbLoadingFromVector`, `setDisplacements`, `setVelocities`, `RateAndStateLaw::setVelocityPredictor` and `perturbState` read a short vector past its end. Fork: each stops with a message naming the setter and both sizes; a longer vector is accepted, as before (commit [9b87984](https://github.com/thomas0903/cracklet-fast/commit/9b87984), `checkVectorSize`).

### 34a. Destroying a model before `initModel` crashes

Fork: pointers start as `NULL` and only existing profiles are finalized (commit [85cf2de](https://github.com/thomas0903/cracklet-fast/commit/85cf2de)).

### 34b. The history length conversion is undefined for some inputs

`(UInt)(time_cut/(dx*modal_number))` is undefined for huge, NaN or negative quotients. Fork: bounded first; NaN, infinite and negative values stop with a message (commit [6b900c4](https://github.com/thomas0903/cracklet-fast/commit/6b900c4)).

### 34c. A cut-off beyond the kernel files reads past them

Fork: the kernel table checks at set-up that each file covers its rows (`KernelFunctor::coversTau`). The old `loadKernel` paths stay unchecked.

### 34d. The tip searches read past the row

Fork: the two tests of each loop swapped (commit [b5b44be](https://github.com/thomas0903/cracklet-fast/commit/b5b44be)).

### 34e. Field restart files are not checked

A full disk or a short file went unnoticed. Fork: `DataRegister::restartData` stops on a failed write or a short read (commit [01bd309](https://github.com/thomas0903/cracklet-fast/commit/01bd309)). `restart_computers.cra` is not covered (bug 33).

### 34f. `setV0` writes past `V_0`

It looped over three directions into two values per element and wrote one value past `V_0`. Fork: `RateAndStateLaw::setV0` needs at least two values and sets the first two, the shear components, on every element.

### 34g. A 2D-to-3D restart scrambles `V_0`

Every 3D row got the first half of the 2D row twice. Fork: twice the element count is passed (commit [0bf4ce0](https://github.com/thomas0903/cracklet-fast/commit/0bf4ce0)).

### 34h. Kernel file names of a bimaterial model

Both names were built in one rewound stream, so the bottom side could ask for another ratio's file. Fork: a fresh name per file (commit [8de7c04](https://github.com/thomas0903/cracklet-fast/commit/8de7c04), `kernelFileName`).

### 34i. A `memcpy` of `lim_velocity` onto itself

Fork: removed (commit [3e7351b](https://github.com/thomas0903/cracklet-fast/commit/3e7351b)).

### 34j. Build system

Five problems, one commit each: `FORCE_COLORED_OUTPUT` stopped the configure ([4030b60](https://github.com/thomas0903/cracklet-fast/commit/4030b60)); per-configuration flags were forced into the cache ([17ff07a](https://github.com/thomas0903/cracklet-fast/commit/17ff07a)); a plain `cmake ..` built without optimisation ([c936c18](https://github.com/thomas0903/cracklet-fast/commit/c936c18)); the declared CMake minimum was below what the build needs ([2a4c6a4](https://github.com/thomas0903/cracklet-fast/commit/2a4c6a4)); GoogleTest was always fetched from GitHub at configure time, which fails on nodes without internet, and `stdc++fs` was linked where it does not exist ([af7a5ae](https://github.com/thomas0903/cracklet-fast/commit/af7a5ae)).

### 34k. Release information: credentials and staleness

A remote URL with a user name and token was compiled into the library and written into every `Simulation_Summary.cra`; the information went stale and described the wrong repository inside another checkout. Fork: credentials removed, regenerated at each build, nothing written outside a checkout of cRacklet (commits [0c075ea](https://github.com/thomas0903/cracklet-fast/commit/0c075ea), [3ea7943](https://github.com/thomas0903/cracklet-fast/commit/3ea7943), [e8b444e](https://github.com/thomas0903/cracklet-fast/commit/e8b444e)).

### 36. A points dumper loses values on some grid sizes

The number of values per point, `(UInt)(ratio*data.size())` with `ratio = 1.0/n`, truncates to one less for some n (49, 98, 103, 107, 161, 187, 196, 197 below 200), so a points dumper wrote too few values with the wrong stride. Fork: `Dumper::dump` rounds that product to the nearest integer for a points dumper; other dumpers and other grid sizes write the same bytes. A test covers 1 to 260 points.

### 37. Convolution restart files are not checked

A short or wrong history file was read without a message. Fork: a file of the wrong size, or one that cannot be opened or written, stops with a message (`ModalConvolutionEngine::readRestart` and `writeRestart`).

### 38. `CrackProfile` and its FFT set-up

Copies shared the spectrum and plan, a second `initFFT` leaked them, destruction did not free them. Fork: a copy gets no set-up, a move takes it, the destructor releases it, a second `initFFT` replaces it, and `finalizeFFT` may be called twice.

### 40. Python `CrackProfile.__call__` with a negative index

A negative index became a huge unsigned one. Fork: an index outside `[0, size)` raises `IndexError` (commit [c08e09b](https://github.com/thomas0903/cracklet-fast/commit/c08e09b)).

### 50. The pybind11 download project declares CMake 3.1

CMake 4 rejects it. Fork: 3.11, the project's own minimum (commit [d2abf47](https://github.com/thomas0903/cracklet-fast/commit/d2abf47)).

## Answered

The maintainers answered questions 1 to 3 on 2 December 2026; questions 30 and 35 were closed in the fork.

### 1. Frictionless contact when overlap is prevented without a contact law

The fork sets the strength of a closed point to zero when there is no contact law (bug 1). Answer: frictionless contact is intended. Nothing changed.

### 2. Roundoff-level and CPU-dependent differences

The engine sums upstream's terms in another order: results differ from upstream by about 1e-12 of the field scale, with the same printed test output and crack states, and on x86 by roundoff between machines with and without AVX2. Answer: differences of about 1e-12 relative, with identical verification outputs, are accepted. The harness tolerances stay as they were. A sweep built for AVX-512 gave the AVX2 bits and ran slower, so it was removed and Ice Lake nodes run the AVX2 version.

### 3. What a production run looks like

Answer: the rate-and-state and slip-weakening laws, with `examples/005_friction/mode_II_rate_and_state.cc` (its `while` condition replaced by a step limit) and `mode_II_slip_weakening.cc` as representative, tcut 100, beta 0.2. Grids are powers of two, typically 4096x4096, and 20 000 steps is the lower bound. Their nodes have two Intel Xeon Platinum 8360Y (Ice Lake, 36 cores each) and up to 512 GB; one task per node with 16, 32 or 64 OpenMP threads, at most 7 GB per requested core (7000 MiB in SLURM: 117, 235 or 470 GB for 16, 32 or 64 cores), `OMP_NUM_THREADS` equal to the cores requested.

This led to the production benchmark cases, the removal of the AVX-512 sweep, tests above 16 threads, and the cluster job of question 6.

### 30. A user contact law that writes the fields of other points

This was a question while the fork computed velocities differently for a contact law of a user type. It no longer does: with such a law `CohesiveLaw::computeVelocities` runs upstream's two passes unchanged, so the law sees exactly what upstream gave it. The built-in laws take a one-pass path, which gives the same results because they read and write only their own point. Nothing is needed.

### 35. Less memory at 4096x4096 for slower runs at low thread counts

Closed without a decision from you: the variant that stored the normal-displacement history only where it is not zero was dropped, since the one-engine mode already brings rate and state under the 32-core request without slowing any run ([further work](further-work.md#not-worth-it)).
