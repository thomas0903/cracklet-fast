# Questions for the cRacklet maintainers

The questions that need an answer or a decision from you, and those you answered. The upstream bugs found while building the fork, fixed or not, are on [upstream-bugs.md](upstream-bugs.md); where a bug needs your decision, its question is here under the same number, with a link to the description. Locations are in upstream at commit [`64520a3`](https://gitlab.com/cracklet/cracklet/-/tree/64520a3cec59c8c3db0bd5d5636395d969005c71) and link to it.

The numbers are fixed identifiers, not the reading order: code comments and other pages refer to them. [compatibility.md](compatibility.md) has the full list of behaviour differences between upstream and the fork.

## Contents

- [Questions that need an answer](#questions-that-need-an-answer): 27, 6, 35, 54, 55, 56, 57, 51, 4, 5, 7, 10, 11, 20, 28, 29, 52, 53, 30, 8, 13, 14, 24
- [Notes on the examples and the set-up](#notes-on-the-examples-and-the-set-up)
- [Answered](#answered): 1, 2, 3

## Questions that need an answer

### 27. The step counter after a restart is one ahead

After `restartModel()` the step counter, and with it `getTime()`, is one step ahead of an uninterrupted run, and a run with `RegularizedCoulombLaw` continues differently from one that was not paused ([bug 27](upstream-bugs.md#27-the-step-counter-after-a-restart-is-one-ahead)). The fork leaves upstream's line as it is.

Needed: is the offset intended? If not, the fix is `it = step_top`, with new reference files for the restart tests that print after the restart.

Why it matters: restart is on the production path. With the production laws the fields after a restart are unaffected, but timer files and everything computed from the time are shifted by one step.

### 6. Would you run `bench_node.sh` on one node?

Observed: nothing has run on a two-socket node, at 32 or 64 threads on a quiet machine, or at 4096x4096. `benchmarks/cluster/bench_node.sh` is written for Jed from the SCITAS documentation; it builds both codes on the node, runs the two 3D production cases at 16, 32 and 64 threads with several thread and memory placements, and writes one report ([../benchmarks/cluster/README.md](../benchmarks/cluster/README.md)). It has never run under SLURM. The README downloads it from the tag `cluster-run-1`, which pins the fork's commit it measures.

Needed: one run of `bash bench_node.sh submit-check` (debug QOS, free of charge, within a 45-minute limit) and, if that passes, `bash bench_node.sh submit` (a whole node for about 7 hours, about 500 core-hours by the script's estimate), then the archive that `bash bench_node.sh pack` writes (report, failure record, logs and results without field dumps). At 4096x4096 each production case is a job of its own, of about 14 to 15 hours and about 1000 core-hours by the uncalibrated estimate, to be run only after the default job, whose upstream rows calibrate the estimate ([../benchmarks/cluster/README.md](../benchmarks/cluster/README.md#run-time-memory-and-cost) has the table).

Why it matters: it gives the speedup on the hardware you use, says whether interleaving memory over the two sockets helps or hurts, whether the huge-page default is right on your nodes, and whether the fork's first-touch placement needs work on two sockets.

### 35. Less memory at 4096x4096 for slower runs at low thread counts

Observed: a variant of the convolution engine stores the history of the normal displacement only for the modes where it is not exactly +0. With the rate and state law that displacement is +0 in every mode, so at 4096x4096 the rate-and-state production case needs about 208 GB (194 GiB) instead of about 283 GB. That fits the 235 GB (219 GiB) of a 32-core request on your cluster instead of a 64-core one. Results and restart files are byte-identical. The cost: in the cases where the normal displacement is not zero (slip weakening, the rough surface), runs are about 3 to 4% slower at 1 to 4 threads; at 16 threads the difference is within the noise of our machine. The slip-weakening case gains no memory, since its histories alone take about 225 GB. Rate-and-state runs are as fast or up to 5% faster. Nothing was measured at 32 or 64 threads or on two sockets. [design/convolution-engine.md](design/convolution-engine.md#tried-and-rejected) describes the trade, and the draft pull request has every measurement. [Measuring another commit of the fork](../benchmarks/cluster/README.md#measuring-another-commit-of-the-fork) gives the three `bench_node.sh` jobs that measure it on your nodes, the third optional.

Fork: not merged, since the rules of this work forbid a slower step. The variant is kept ready as draft pull request [#62](https://github.com/thomas0903/cracklet-fast/pull/62): rebased on `main`, with byte-identical results, test outputs, field dumps and restart files, and all checks passing. Since [#67](https://github.com/thomas0903/cracklet-fast/pull/67) the rate-and-state case fits the 32-core request without it (about 152 GB, question 56); with both, about 115 GB, against 117 GB for 16 cores, too close to count on from a projection.

Needed: whether you want it, to be decided after the cluster run of question 6, which measures the fork at 32 and 64 threads on your nodes.

### 54. Is a single-precision history acceptable for your science?

Observed: the build option `CRACKLET_SINGLE_PRECISION_HISTORY` ([#66](https://github.com/thomas0903/cracklet-fast/pull/66)) stores the displacement history of the convolutions, about 80% of the memory of a production run, with seven significant digits instead of sixteen. Measured against the default build on the benchmark cases:

- Slip, slip rate and stresses agree to about seven digits: the largest difference over a field is 1e-11 to 1e-9 of the field's largest value with rate and state and 1e-8 to 1e-6 with the cohesive laws, against about 1e-12 between the default build and upstream. It falls as rate-and-state and rough-surface runs go on, and stays level on a propagating slip-weakening crack.
- In homogeneous slip weakening the crack-state flag differs: broken points can read 3 (in contact) instead of 2 (open), because the contact test compares an opening that is zero in exact arithmetic with a threshold in the wrong units ([bug 55](upstream-bugs.md#55-the-contact-test-compares-an-opening-in-metres-with-machine-epsilon)). Everything that looks for state 2 then changes: `getCrackTipPosition`, `getNbBrokenNodes`, the tip window of the energy integrator and `launchCrack`, so the 2D example `mode_II_slip_weakening.cc` arrests its crack. With a normal load that is exactly zero, the two sides stay exact mirror images, the opening stays exactly zero and the flags are identical to the default build's (question 8 would make that the default).
- At 4096x4096 a run needs about 164 GB instead of about 283 GB (extrapolated from 1024x1024), which fits the 235 GB of a 32-core request at 7000 MiB per core, for both production laws. Speed is the same at 1 and 4 threads and 10 to 20% higher at 16 threads on our 16-core machine.

Fork: the option is off by default, and with it off nothing is compiled differently. [further-improvements.md](further-improvements.md) lists other ways to the same memory, exact or not, such as one engine for identical materials.

Needed: whether differences of this size in slip, slip rate and stress are acceptable for your runs, and whether you would use the option for homogeneous slip weakening only with an exactly zero normal load, or after bug 55 is settled (question 55).

Why it matters: it is one of the ways to run 4096x4096 on a 32-core request, and the one that is ready.

### 55. Should the contact test use a tolerance in metres?

The cohesive laws call a point closed when its predicted opening is below the machine epsilon of `double`, 2.2e-16, read as metres ([bug 55](upstream-bugs.md#55-the-contact-test-compares-an-opening-in-metres-with-machine-epsilon)). Where the opening is zero in exact arithmetic (identical materials under shear), roundoff then decides between crack state 2 and 3. The default build stays under the threshold by three orders of magnitude; a perturbation of 1e-15 m, or the single-precision history of question 54, crosses it.

Needed: whether the test should use a tolerance in metres, for example a fraction of the critical opening, which changes `bimaterial_2d` by 1.8e-3 of the field scale, or stay as it is.

Why it matters: the crack tip, the broken-node count and `launchCrack` depend on the flag, so a run whose openings are zero in exact arithmetic depends on roundoff for them.

### 56. Do your rate-and-state runs ever treat the two sides differently?

Observed: since [#67](https://github.com/thomas0903/cracklet-fast/pull/67) a model with the same material on both sides keeps one convolution engine while the bottom side moves as the mirror image of the top side, which the rate and state law always does. That halves the engine's memory, so the rate-and-state production case needs about 152 GB (142 GiB) at 4096x4096 instead of about 283 GB and fits a 32-core request (219 GiB), and a 3D step takes 0.72 to 0.89 of its time on our 16-core machine. Results are unchanged. A program that treats the two sides differently, for example with `setVelocities` or `setDisplacements` on one side, a load written into the bottom load field, or restart files whose two histories are not mirror images, gets the second engine at the first step where the bottom side stops being the mirror image, with the same results and the memory of before. Such a late switch adds about half the run's memory at that step, and after the first 16 steps the library prints one line on the standard error when it happens: size a job for two engines unless the program is known to keep the mirror for the whole run.

Needed: whether your production programs do any of these. If not, they keep one engine for the whole run.

Why it matters: it decides whether your 4096x4096 rate-and-state runs need 32 or 64 cores.

### 57. Does FFTW on your nodes keep the mirror image?

Observed: one engine relies on the forward FFT giving the bottom field, the mirror image of the top field, the mirror image of the top spectrum, bit for bit (apart from the signs of a few exact zeros, which change nothing). That holds with the FFTW 3.3.10 of Ubuntu 24.04 on our x86-64 and with Homebrew's on ARM. Another FFTW build (AVX-512 code, other alignments of the two sides' arrays) could round the two sides differently. Results stay the same either way; only the memory and speed gains would be lost, from the first step.

Needed: the peak memory of one short run on one of your nodes, for example `/usr/bin/time -v ./bench_mode2_rate_state --nx 512 --nz 512 --steps 50` from the benchmark build with 16 threads: about 2.3 GB means FFTW there keeps the mirror, about 4.3 GB that it does not.

Why it matters: it is the cheapest check that the 32-core request of question 56 applies on your nodes.

### 51. Should the K12 kernel files be repaired?

Observed: seven samples of the shipped files `nu_.33_k12.dat` and `nu_.35_k12.dat` are off by 0.4 to 1.1% of the kernel's maximum, apparently inversions that failed without a message, because `invert_serial.f` never reports a failed sample ([bug 51](upstream-bugs.md#51-wrong-samples-in-the-k12-kernel-files)). The H11 and H22 files are clean.

Needed: whether to regenerate the K12 files (or patch the seven samples), and whether your published results were made with these files.

Why it matters: the K12 convolutions enter every slip-weakening and bimaterial run; repaired files change their results by an amount nobody has measured yet. With the rate and state law they reach only the normal traction written to the output.

### 4. The rate-and-state input file that is not in the repository

Where: [`examples/005_friction/mode_II_rate_and_state.cc`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/examples/005_friction/mode_II_rate_and_state.cc) reads `input_PMMA.dat` by default; `mode_III_rate_and_state.cc` too.

Observed: the file is not in the upstream repository. The benchmark cases use the PMMA values of `input_pulse_PMMA.dat` from the same directory (D 5e-7 m, f0 0.28, a 0.005, b 0.075, v* 1e-7 m/s, phi* 3.3e-4 s, sigma0 1 MPa, velocity predictor 1e-7 m/s) and k = 1. `tests/friction/test_rate_and_state_PMMA.cc` uses the same D, a, b, v*, phi* and k, with f0 0.285.

Needed: the `input_PMMA.dat` you run with, or confirmation that these values are close.

Why it matters: the production rate-and-state cases rest on these values. The cost per element of the law does not depend on them, but the regime does (how fast the instability develops, and whether the interface ends in uniform sliding as the 2D case does from about step 6000).

### 5. Is production the 3D equivalent of the two named 2D programs?

Observed: both named programs are 2D. The 3D production cases are this project's constructions: single material, full histories, tcut 100, beta 0.2 and the examples' law set-up, but a nucleation of our own (a broken circular patch for slip weakening, a Gaussian dip of the state variable for rate and state), a square domain and no output. [../benchmarks/README.md](../benchmarks/README.md#differences-from-the-upstream-programs) lists every choice.

Needed: whether your 3D runs look like this, and if not, a 3D input or program we could time instead (loading, nucleation, output frequency, restarts).

Why it matters: the speedups at 512x512 and above depend on how much of each step is the convolution, and output or a different law set-up changes that. A program of yours would replace a guess.

### 7. Do runs continue on a different kind of node?

Observed: the fork's results depend on the x86 instruction set at roundoff level (question 2): continuing a paused run on a machine with AVX2 is bitwise identical to not pausing, and so is continuing on a machine without it, but pausing on one kind and continuing on the other is not. Upstream gave the same bits on every x86-64 machine.

Needed: whether you restart runs on nodes of another generation, without AVX2 and FMA.

Why it matters: if you do, the fork can be built without the instruction-set versions (`-DCRACKLET_SWEEP_VERSIONS=OFF`) at about 7% to 22% more time in the time loop; if not, nothing needs to change. Every AVX2 machine, Ice Lake included, gives the same bits.

### 10. OpenMP flags now reach user code

Upstream compiled only the library sources with OpenMP, so user code never saw `_OPENMP`, and the OpenMP build failed with Apple clang and Homebrew libomp ([bug 10](upstream-bugs.md#10-openmp-reaches-the-library-sources-only)). The fork links `OpenMP::OpenMP_CXX` publicly ([#5](https://github.com/thomas0903/cracklet-fast/pull/5)), so code that includes the cRacklet headers is compiled with OpenMP. This is the one source incompatibility found: user code under `#ifdef _OPENMP` now compiles, which exposed [bug 12](upstream-bugs.md#12-single_asp_3dcc-uses-an-undeclared-variable). The guard `compat_openmp_flags_reach_user_code` records the choice.

Needed: keep the public linking, or go back to upstream's behaviour? Related: the ABI changed (class sizes and vtables, listed in [compatibility.md](compatibility.md)), so code compiled against upstream has to be recompiled; is that acceptable?

Why it matters: going back would break the OpenMP build with Apple clang and Homebrew libomp again, and keeping it means that dormant `#ifdef _OPENMP` blocks in user programs now compile and run.

### 11. `long double` in the rate and state law

Where: [`src/rate_and_state_formulations.hh:92-93`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/rate_and_state_formulations.hh#L92-93) and [`src/rate_and_state_law.cc:401`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/rate_and_state_law.cc#L401).

Observed: two intermediate quantities and the updated state variable are `long double`. That type is 80-bit x87 on x86-64, 64-bit (the same as `double`) on macOS ARM and 128-bit software arithmetic on Linux ARM, so the law computes differently per platform, and the x87 path cannot be vectorised.

Fork: unchanged. Since [#52](https://github.com/thomas0903/cracklet-fast/pull/52) the two Newton solvers of the law are one function template on the type of the state, instantiated for `Real` in the predictor and for `long double` in the interface update, so each keeps the precision upstream gave it.

Needed: is the extra precision needed, and on which platforms was the law validated?

Why it matters: before #24 the law took 22% of a one-thread 3D rate-and-state run of the fork (#26), and the x87 path keeps it scalar.

### 20. Two models cannot exist at the same time

The register of fields, parameters and computers is static: a second model built while the first is alive has an empty register, and destroying any model clears the register of the others ([bug 20](upstream-bugs.md#20-two-models-cannot-exist-at-the-same-time)). The fork keeps this, and [architecture.md](architecture.md#the-objects-and-who-owns-what) states the consequence: one model per process at a time.

Needed: is a per-model register planned? It would also make multi-model Python scripts safe.

### 28. Every error ends the process

`cRacklet::error` runs `throw;` with no active exception, so every error ends the process, and Python cannot catch any of them ([bug 28](upstream-bugs.md#28-every-error-ends-the-process)).

Needed: should errors become an exception type that C++ and Python can catch? It changes what every error does, so it is your decision.

Why it matters: an interactive Python session loses its state on any input error.

### 29. The power-law viscoelastic formulation on the viscoelastic test's input

`ViscoelasticPowerLawFormulation` stops in its Newton solver on the input of the viscoelastic test, whose strengths are in pascals, and runs on the test's other input ([bug 29](upstream-bugs.md#29-the-power-law-viscoelastic-formulation-on-the-viscoelastic-tests-input)). No test or example uses the formulation.

Needed: for which units and parameters is the formulation meant? A test with such an input would guard it.

### 52. Should broken points in contact feel friction in the viscoelastic law?

In `CohesiveLawViscoelastic`, a broken point in contact slides with zero shear traction whatever the friction coefficient: the friction strength from the contact law decides only whether the point slips, and the shear solve takes its strength from the viscoelastic formulation, which is zero once the point is broken ([bug 52](upstream-bugs.md#52-broken-points-in-contact-slide-without-friction-in-the-viscoelastic-law)). `CohesiveLaw` applies the friction strength, and the field `_frictional_strength` reports it in both laws.

Needed: is frictionless sliding of broken points intended in the viscoelastic law? If not, the fix changes the results of viscoelastic runs with broken points in contact.

### 53. Two strengths in the viscoelastic law's Newton solvers

Where: upstream [`src/cohesive_law_viscoelastic_inline_impl.hh`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law_viscoelastic_inline_impl.hh), lines 154 and 169 (normal) and 287 and 383-384 (shear).

Observed: after the normal solve, the traction is the strength evaluated at the converged rate; after the shear solve, it is the strength from the start of the last iteration, before the last update of the rate. The two differ within the solver's tolerance, about 2e-13 relative. Upstream and the fork behave the same.

Needed: only whether the difference is intended. Making them the same would change results at that level.

### 30. A user contact law that writes the fields of other points

Where: upstream [`src/cohesive_law_inline_impl.hh`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law_inline_impl.hh), `CohesiveLaw::computeVelocities`; the fork's `CohesiveLaw::computeVelocities` in `src/cohesive_law.cc`.

Observed: upstream sets the stuck velocities of every point in a first pass, then visits the points and calls the contact law where the interface is closed. Since [#40](https://github.com/thomas0903/cracklet-fast/pull/40) the fork does the same for a contact law of a user type, with one difference: the visit of a point computes its stuck velocities again from its stresses. A contact law that writes the velocities or the dynamic stresses of a point it has not visited yet gets a different result: upstream keeps a written velocity in the components where that point stays stuck and ignores a written stress, the fork loses a written velocity and uses a written stress. The built-in contact laws read and write only their own point.

Fork: documented in `src/contact_law.hh` and in the comment above `CohesiveLaw::updateInterfaceConditions`.

Needed: whether a contact law of yours writes the fields of points other than its own. Only such a law sees the difference.

### 8. The small load component from `cos(M_PI/2)`

Where: [`src/spectral_model.cc:473`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_model.cc#L473), `setLoadingCase`.

Observed: the loading angles go through `cos(M_PI/2)`, which is 6.1e-17, not 0, so a load meant to lie on one axis puts a little on another: with `load = 0.36e6` and `psi = phi = 90` (the anti-plane rate-and-state cases) about 2.2e-11 Pa along x. In the 2D rate-and-state benchmark the displacement along x is then about 1e-20 next to 1.8e-4 along z.

Fork: unchanged.

Needed: is the small component intended, or would exact angles (0 at 90 degrees) be preferred?

Why it matters: physically it is negligible. But since [#24](https://github.com/thomas0903/cracklet-fast/pull/24) the fork skips the convolutions of a displacement component that is exactly zero, and this component never is, so anti-plane runs pay for a convolution of values around 1e-20.

It also decides two things for homogeneous slip-weakening runs. At a broken point the normal load opens the interface, the two sides move apart by about 6e-17 of their motion, and they stop being exact mirror images. With a normal load of exactly zero:

- Slip-weakening runs would keep one convolution engine, as rate-and-state runs do since [#67](https://github.com/thomas0903/cracklet-fast/pull/67) (question 56). Tested in the fork: in 2D with `launchCrack` and in 3D, the model keeps one engine for the whole run and its results are bit for bit those of the same run with two engines. The memory saving is then that of rate and state, about half of the engine's, an estimated 152 GB instead of 283 GB at 4096x4096; the speed of slip weakening with one engine was not measured.
- The single-precision option of question 54 keeps the crack states of the default build: [#66](https://github.com/thomas0903/cracklet-fast/pull/66) measured identical crack states and a completed `launchCrack` in 2D at 1024 points and in 3D at 256x256 and 512x512, with field differences of 3e-8 to 3e-7.

The price: results change. #66 measured at most 4.5e-14 of a field's maximum on its cases, and our earlier measurement up to 6e-13 on a 3D slip-weakening run, both with the same crack states. One upstream reference file changes too: `test_constant_speed_writing_time_ctrl` prints the far-field normal load, 1.83697e-10 in its `.verified` file, which would print 0. The fork changes neither the library's load nor any reference file; that is your decision. A program can have the zero load today without any change to the library, by setting its load as a vector whose normal component is exactly zero (`setLoadingFromVector`), or by setting `getUniformLoading()[1]` to zero after `setLoadingCase`, in both cases before `initInterfaceFields`; the fork's test of the one engine uses the first.

### 13. `onset_of_sliding.cc` runs half its steps and divides by zero below 100 steps

The example increments its step counter twice per iteration and divides by zero in its progress printout below 100 steps ([bug 13](upstream-bugs.md#13-onset_of_slidingcc-runs-half-its-steps-and-divides-by-zero-below-100-steps)). The fork leaves the example as it is; the benchmark case built from it runs one solver step per iteration.

Needed: which is intended, and do published results depend on the halved step count?

### 14. `test_asperity_restart` restarts from 3D, not from 2D

The test is registered as a restart from 2D but restarts a 3D model ([bug 14](upstream-bugs.md#14-test_asperity_restart-restarts-from-3d-not-from-2d)).

Needed: fix the description, or the test?

### 24. `initPointsDumper` ignores its format argument

Two overloads of `initPointsDumper` do not pass `format` on and always write text ([bug 24](upstream-bugs.md#24-initpointsdumper-ignores-its-format-argument)). The fork keeps this for byte-identical output.

Needed: should `format` be honoured?

## Notes on the examples and the set-up

Found on the way, the same in upstream and in the fork, and not bugs. The upstream bugs found in the examples are on [upstream-bugs.md](upstream-bugs.md).

| where | observed |
|---|---|
| `examples/005_friction/mode_II_slip_weakening.cc` | `launchCrack(L/2, 1.75 G/2, 0.075, false)` grows the seed crack to 0.875 Griffith lengths, below the critical length at the example's load; with upstream at 1024 elements the crack stops when the launch ends. You may run it with other arguments. |
| rate-and-state cases on a periodic interface | Under a uniform load the interface has no stiffness against uniform slip, so steady sliding on the velocity-weakening branch goes unstable over the whole interface after about 1 ms of simulated time (16 x nx steps for a 0.5 m domain), whatever the perturbation. A localised nucleation needs a patch near the domain size. |

## Answered

The owner sent the maintainers five questions early on 2 December 2026 and relayed their answers the same morning.

### 1. Frictionless contact when overlap is prevented without a contact law

With `preventSurfaceOverlapping(nullptr)` upstream left the shear strength of a closed point uninitialised, and `CohesiveLawViscoelastic` dereferenced the null pointer ([bug 1](upstream-bugs.md#1-the-contact-strength-without-a-contact-law)). The fork sets the strength to zero there, frictionless contact, in both laws ([#7](https://github.com/thomas0903/cracklet-fast/pull/7)).

Answer: frictionless contact is the intended behaviour.

What it changed: nothing in the code. The fork's choice stands, and [compatibility.md](compatibility.md) records it as a fix of an uninitialised value.

### 2. Roundoff-level and CPU-dependent differences

Observed: the convolution engine sums upstream's terms in a different order. Results differ from upstream by up to 4.1e-13 of the field scale on the upstream tests and 4.17e-12 on a 20 000-step rate-and-state run; the printed test output and crack states are unchanged. On x86 one binary also gives roundoff-level differences between machines with and without AVX2 (1.1e-13 after 600 steps of a 256x64 case), because the sweep is compiled for both and picked at load time. Upstream gave the same bits on every x86-64 machine. Both are explained in [design/convolution-engine.md](design/convolution-engine.md).

Answer: differences of about 1e-12 relative, with identical verification outputs, are accepted.

What it changed: the harness tolerances (1e-9 of the field maximum, 1e-10 in relative L2) stay as they are. When AVX-512 came into question, the fork kept one set of bits for AVX2 and AVX-512 machines: [#27](https://github.com/thomas0903/cracklet-fast/pull/27) removed the AVX-512 clone, which gave the same bits but ran slower, so the maintainers' Ice Lake nodes run the AVX2 clone. Whether runs move between kinds of node is question 7.

### 3. What a production run looks like

Answer: the rate-and-state and slip-weakening laws, with `examples/005_friction/mode_II_rate_and_state.cc` (its `while` condition at line 143 replaced by a step limit) and `mode_II_slip_weakening.cc` as representative, tcut 100, beta 0.2. Grids are always powers of two, typically 4096x4096 (larger if they could), and 20 000 steps is the lower bound. They run on Jed at EPFL: nodes with two Intel Xeon Platinum 8360Y (Ice Lake, AVX-512, 36 cores each) and up to 512 GB, one task per node with 16, 32 or 64 OpenMP threads, at most 7 GB per requested core, `OMP_NUM_THREADS` equal to the cores requested.

What it changed:

- The benchmarks. [#26](https://github.com/thomas0903/cracklet-fast/pull/26) added the two programs as cases in 2D and as 3D analogues with full histories (`mode2_slip_weakening_*`, `mode2_rate_state_*`), their upstream baseline, a last-fifth column for long runs and a memory projection to 4096x4096; [benchmarks.md](benchmarks.md) now leads with them. Every 3D row passes 10x.
- The instruction set. The nodes would have run the sweep's AVX-512 clone, which nothing had executed. #27 ran it under Intel SDE and on a 4-core Ice Lake cloud machine, found the same bits and 7 to 10% less speed, and removed it.
- Thread counts above 16. #27 checked 24 to 72 threads for bitwise results and races; [#28](https://github.com/thomas0903/cracklet-fast/pull/28) measured 16, 32 and 64 threads on a 96-core single-socket server, which led to the advice to bind threads and to the huge-page switch of [#30](https://github.com/thomas0903/cracklet-fast/pull/30).
- Memory. At 4096x4096 upstream needs about 380 GB and the fork about 283 GB (extrapolated from 1024x1024), so both need the 64-core request; the fork lowers the memory but not the request.
- The cluster. `benchmarks/cluster/bench_node.sh` measures both codes on one of these nodes (question 6).
