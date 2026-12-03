# Questions for the cRacklet maintainers

The one list of the questions for the maintainers and of the upstream bugs and oddities found while building the fork. Locations are in upstream at commit [`64520a3`](https://gitlab.com/cracklet/cracklet/-/tree/64520a3cec59c8c3db0bd5d5636395d969005c71) and link to it. Each item says where, what was observed, what the fork does, and what we need from you.

The order: first the questions that need an answer from you, then the upstream bugs that the fork leaves as they are, then the upstream bugs the fork fixed, which only need a look at upstream, then smaller oddities, and last the questions you answered on 2 December 2026. The numbers are fixed identifiers, not the reading order: code comments and older pages refer to them. [compatibility.md](compatibility.md) has the full list of behaviour differences between upstream and the fork.

## Contents

- [Questions that need an answer](#questions-that-need-an-answer): 27, 6, 4, 5, 7, 10, 11, 20, 28, 29, 30, 8, 13, 14, 24, 9
- [Upstream bugs the fork leaves as they are](#upstream-bugs-the-fork-leaves-as-they-are): 22, 31, 32, 33
- [Upstream bugs the fork fixed](#upstream-bugs-the-fork-fixed): 34, 12, 15, 16, 17, 18, 19, 21, 23, 25, 26
- [Smaller oddities](#smaller-oddities)
- [Answered](#answered): 1, 2, 3

## Questions that need an answer

### 27. The step counter after a restart is one ahead

Where: [`src/spectral_model.cc:305`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_model.cc#L305), `it = step_top+1` in `restartModel`.

Observed: the number of pushes stored in the convolution restart files equals `it` when `pauseModel()` is called after `increaseTimeStep()`, as every test and example does. Setting `it` to one more puts the restarted run one step ahead of an uninterrupted one: after 37 steps `getCurrentTimeStep()` gives 37, and after `pauseModel()` and `restartModel()` it gives 38, with `getTime()` one time step later (measured with the fork on Linux and macOS; the line is upstream's). `it` feeds `getTime()` (the timer files of the dumpers and the time given to the energy integrators, which integrate one extra interval at the first step after a restart), `getCurrentTimeStep()` and the step number passed to `ContactLaw::computeFricStrength`. `RegularizedCoulombLaw` compares that number with its contact history to decide whether a point stayed in contact. On a 64x16 cohesive interface in shear and compression, paused at step 100 of 200 with 512 points in contact, the restarted run gave other velocities than the uninterrupted one with `RegularizedCoulombLaw`, and bitwise the same with `CoulombLaw`. With `it = step_top` in a scratch copy, the restarted `RegularizedCoulombLaw` run matched the uninterrupted one bitwise.

Fork: unchanged. The fix changes upstream's behaviour, and probably the reference output of `test_asperity_restart`, which prints energies after its restart.

Needed: is the offset intended? If not, the fix is `it = step_top`, with new reference files for the restart tests that print after the restart.

Why it matters: restart is on the production path. With the production laws the fields after a restart are unaffected, but timer files and everything computed from the time are shifted by one step, and runs with regularized Coulomb contact continue differently from runs that were not paused.

### 6. Would you run `bench_node.sh` on one node?

Observed: nothing has run on a two-socket node, at 32 or 64 threads on a quiet machine, or at 4096x4096. `benchmarks/cluster/bench_node.sh` is written for Jed from the SCITAS documentation; it builds both codes on the node, runs the two 3D production cases at 16, 32 and 64 threads with several thread and memory placements, and writes one report ([../benchmarks/cluster/README.md](../benchmarks/cluster/README.md)). It has never run under SLURM. The README downloads it from the tag `cluster-run-1`, which pins the fork's commit it measures.

Needed: one run of `bash bench_node.sh submit-check` (debug QOS, free of charge, within a 45-minute limit) and, if that passes, `bash bench_node.sh submit` (a whole node for about 7 hours, about 500 core-hours by the script's estimate), then the archive that `bash bench_node.sh pack` writes (report, failure record, logs and results without field dumps). At 4096x4096 each production case is a job of its own, of about 14 to 15 hours and about 1000 core-hours by the uncalibrated estimate, to be run only after the default job, whose upstream rows calibrate the estimate ([../benchmarks/cluster/README.md](../benchmarks/cluster/README.md#run-time-memory-and-cost) has the table).

Why it matters: it gives the speedup on the hardware you use, says whether interleaving memory over the two sockets helps or hurts, whether the huge-page default is right on your nodes, and whether the fork's first-touch placement needs work on two sockets.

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

Where: [`src/CMakeLists.txt:100-101`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/CMakeLists.txt#L100-101).

Observed: upstream adds `${OpenMP_CXX_FLAGS}` with `add_definitions` for `src/` only and passes it on the link line. Tests, examples and downstream projects are compiled without OpenMP: `_OPENMP` is undefined and pragmas are ignored there. With Apple clang and Homebrew libomp the OpenMP build does not compile at all (`omp.h` not found).

Fork: links `OpenMP::OpenMP_CXX` publicly ([#5](https://github.com/thomas0903/cracklet-fast/pull/5)), so code that includes the cRacklet headers is compiled with OpenMP. This is the one source incompatibility found: user code under `#ifdef _OPENMP` now compiles, which exposed the bug in item 12. The guard `compat_openmp_flags_reach_user_code` records the choice.

Needed: keep the public linking, or go back to upstream's behaviour? Related: the ABI changed (class sizes and vtables, listed in [compatibility.md](compatibility.md)), so code compiled against upstream has to be recompiled; is that acceptable?

Why it matters: going back would break the OpenMP build with Apple clang and Homebrew libomp again, and keeping it means that dormant `#ifdef _OPENMP` blocks in user programs now compile and run.

### 11. `long double` in the rate and state law

Where: [`src/rate_and_state_formulations.hh:92-93`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/rate_and_state_formulations.hh#L92-93) and [`src/rate_and_state_law.cc:401`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/rate_and_state_law.cc#L401).

Observed: two intermediate quantities and the updated state variable are `long double`. That type is 80-bit x87 on x86-64, 64-bit (the same as `double`) on macOS ARM and 128-bit software arithmetic on Linux ARM, so the law computes differently per platform, and the x87 path cannot be vectorised.

Fork: unchanged. Since [#52](https://github.com/thomas0903/cracklet-fast/pull/52) the two Newton solvers of the law are one function template on the type of the state, instantiated for `Real` in the predictor and for `long double` in the interface update, so each keeps the precision upstream gave it.

Needed: is the extra precision needed, and on which platforms was the law validated?

Why it matters: before #24 the law took 22% of a one-thread 3D rate-and-state run of the fork (#26), and the x87 path keeps it scalar.

### 20. Two models cannot exist at the same time

Where: [`src/data_register.cc:60`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_register.cc#L60) (called from the model constructor) and [`src/data_register.cc:111-113`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_register.cc#L111-113) (from the destructor).

Observed: the constructor resets `DataRegister::restart_dir`, and the destructor clears the global register, parameters and computers. Creating a second model before destroying the first leaves the new one with an empty register; a program that pauses and restarts in one process has to destroy the old model first and set `restart_dir` after constructing the new one. It also means unit tests of models need one process per model.

The same holds for a model that was only constructed: since [#41](https://github.com/thomas0903/cracklet-fast/pull/41) a model on which `initModel` was never called can be destroyed (item 34), but its destructor still calls `data_finalize()`, which clears the registered fields of any other live model and closes its summary file.

Fork: unchanged (the register is static and part of the public API). [architecture.md](architecture.md#the-objects-and-who-owns-what) states the consequence: one model per process at a time.

Needed: is a per-model register planned? It would also make multi-model Python scripts safe.

### 28. Every error ends the process

Where: [`src/cRacklet_common.hh:58`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cRacklet_common.hh#L58), `cRacklet::error`.

Observed: `cRacklet::error` prints its message and runs `throw;` with no active exception, which calls `std::terminate`. Every error, including the input checks the fork added, therefore ends the process, from inside an OpenMP region too, and Python cannot catch any of them: the interpreter aborts. `test_rate_and_state_bindings.py::test_nonfinite_state_guard_aborts` checks this behaviour.

Fork: unchanged.

Needed: should errors become an exception type that C++ and Python can catch? It changes what every error does, so it is your decision.

Why it matters: an interactive Python session loses its state on any input error.

### 29. The power-law viscoelastic formulation on the viscoelastic test's input

Where: [`src/cohesive_law_viscoelastic_formulations.hh:72-100`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law_viscoelastic_formulations.hh#L72-100), `ViscoelasticPowerLawFormulation`.

Observed: the strength at slip rate v is `strength_v0^(1/(1-|v|/v_lim))`. With strengths in pascals (9e6 in `tests/cohesive_law_viscoelastic/input_viscoelastic.cra`) this power grows very fast as |v| approaches `v_lim`. `test_cohesive_viscoelastic.cc` with `initPowerLawFormulation()` in place of `initLinearFormulation()` stops with "Solution has not been found" in the Newton solver, with upstream and with the fork (checked on 3 December 2026). With the test's other input, `input_high_vlim.cra`, the same program ran 10 000 steps and the crack propagated. No test or example uses the power-law formulation.

Fork: unchanged, except that `initPowerLawFormulation` no longer copies an array onto itself ([#32](https://github.com/thomas0903/cracklet-fast/pull/32)).

Needed: for which units and parameters is the formulation meant? A test with such an input would guard it.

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

### 13. `onset_of_sliding.cc` runs half its steps and divides by zero below 100 steps

Where: [`examples/007_rough_surfaces/onset_of_sliding.cc:154`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/examples/007_rough_surfaces/onset_of_sliding.cc#L154), `:159` and `:175`.

Observed: `t` is incremented in the `for` header and again at the end of the body, so the program runs `nb_time_steps/2` solver steps; the progress printout computes `t % (UInt)(0.01*nb_time_steps)`, a division by zero below 100 steps. `createSineLoading` (line 54) assumes a square grid.

Fork: the example is unchanged. The benchmark case built from it runs one solver step per iteration and documents the difference (load ramp and dump interval adjusted accordingly).

Needed: which is intended, and do published results depend on the halved step count?

### 14. `test_asperity_restart` restarts from 3D, not from 2D

Where: [`tests/asperity_3d/CMakeLists.txt:38`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/tests/asperity_3d/CMakeLists.txt#L38), [`tests/asperity_3d/test_asperity_restart.cc:169`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/tests/asperity_3d/test_asperity_restart.cc#L169).

Observed: the test is registered as "3D fracture with a circular asperity with restart from 2D", but it pauses and restarts a 3D model (`restartModel()` without `from_2dto3d`). Among the tests only `test_alu_homa3d_restart.cc` restarts 3D from 2D.

Fork: unchanged. The benchmark case `asperity_restart_3d` covers both kinds of restart.

Needed: fix the description, or the test?

### 24. `initPointsDumper` ignores its format argument

Where: [`src/data_dumper.cc:135-153`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_dumper.cc#L135-153).

Observed: the overloads `initPointsDumper(filename, points, format)` and `initPointsDumper(filename, start, end, nb_points, format)` do not pass `format` on, so they always write text.

Fork: unchanged, for byte-identical output; a test records the behaviour.

Needed: should `format` be honoured?

### 9. Two upstream tests share one file

Where: [`tests/cst_speed/`](https://gitlab.com/cracklet/cracklet/-/tree/64520a3cec59c8c3db0bd5d5636395d969005c71/tests/cst_speed), `test_constant_speed_writing_time_ctrl` and `test_constant_speed_writing_space_ctrl`.

Observed: both tests write and then read `./test_time_loading_file.txt` in the same build directory, with different load angles. Under parallel ctest one can read the file the other wrote and then fails against its reference; this happened once in CI on #24.

Fork: the two tests share a ctest `RESOURCE_LOCK`, so ctest never runs them at the same time ([#29](https://github.com/thomas0903/cracklet-fast/pull/29)); the test sources are unchanged.

Needed: a file name per test, if you prefer that to the lock.

Why it matters: `ctest -j` gives random failures without one of the two.

## Upstream bugs the fork leaves as they are

### 22. 32-bit mode offsets

Where: [`src/spectral_convolution_manager.hh:106-108`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_convolution_manager.hh#L106-108), assigned at [`src/spectral_convolution_manager.cc:72`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_convolution_manager.cc#L72).

Observed: the per-mode offsets `k_start` are `UInt` while the total size is `Idx`, so they wrap once a field holds more than $2^{32}$ history entries. The 4096x4096 production configuration holds about $2.3 \cdot 10^9$ per field (from upstream's 375 GB), below the limit; a larger grid or a longer cut-off would cross it.

Fork: the new engine and kernel table use 64-bit offsets throughout; the legacy class is unchanged and no longer used by `SpectralModel`.

Needed: nothing for `SpectralModel`; users of `SpectralConvolutionManager` directly would hit it.

### 31. Setters do not check the size of their vectors

Where: `SpectralModel::setLoadingShape` ([`src/spectral_model.cc:348`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_model.cc#L348)), `setLoadingFromVector` (`:379`), `perturbLoadingFromVector` (`:393`), `setDisplacements` (`:457`), `setVelocities` (`:469`); `RateAndStateLaw::setVelocityPredictor` ([`src/rate_and_state_law.cc:96`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/rate_and_state_law.cc#L96)) and `perturbState(std::vector<Real>)` (`:563`).

Observed: each reads its vector at every index the model needs without checking the vector's size, so a short list passed from Python or C++ is read past its end. Found by reading the code; not run.

Fork: unchanged. `RateAndStateLaw::setV0`, which also wrote past its array, checks its argument since [#46](https://github.com/thomas0903/cracklet-fast/pull/46).

Needed: nothing; a size check with a message in each setter is a small change.

### 32. A cohesive law updated before the first displacement update

Where: the strength update of `CohesiveLaw` (upstream [`src/cohesive_law.cc`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law.cc), `updateCohesiveLaw`; in the fork `CohesiveLaw::updateStrengthOfPoints`).

Observed: the strength update reads the normal displacement jump of every point. That field is empty until the jumps are first computed (by `updateDisplacements`, or by `restartModel`), so a law updated before then indexes an empty vector and reads past it. The fork takes `&nor_opening[0]` there; upstream's loop read the field the same way. No program of the repository does this, and the sanitizer jobs of CI, which abort on such an index, pass.

Fork: unchanged.

Needed: nothing, unless such a call order should be supported; then the jumps would need to be allocated at `initModel`.

### 33. `dumpKernel` past the file, and the computers' restart file

Where: [`src/convolution_manager.cc:154`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/convolution_manager.cc#L154), `ConvolutionManager::dumpKernel`; [`src/data_register.cc:246`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_register.cc#L246), `DataRegister::restartComputer`.

Observed: `dumpKernel(filename, from, to, nb_points)` evaluates the kernel at the times the user chooses, and the file interpolation reads past its samples for times beyond the end of the file. `restart_computers.cra`, which every energy integrator reads and writes through `Computer::restart`, is written and read without checking the stream.

Fork: unchanged. Since [#44](https://github.com/thomas0903/cracklet-fast/pull/44) the kernel table checks at set-up that the files cover every history, and the other field restart files stop on a failed write or a short read.

Needed: nothing; the same checks would fit both.

## Upstream bugs the fork fixed

### 34. Upstream bugs fixed in the fork in December 2026

The upstream bugs fixed in this fork's second phase (pull requests #32 to #52), each in its own commit; line numbers are upstream's. They change behaviour only where the bug did ([compatibility.md](compatibility.md#other-upstream-bugs-the-fork-fixes) has the details). Needed for all: nothing, and each is offered upstream.

| Where | Observed | Fork |
|---|---|---|
| `SpectralModel::~SpectralModel` (`src/spectral_model_inline_impl.hh:306`) | Destroying a model on which `initModel` was never called finalized empty vectors and deleted uninitialised pointers: a crash from C++, and from Python (`m = cracklet.SpectralModel(); del m`) | Pointers start as `NULL`, only existing profiles are finalized ([#41](https://github.com/thomas0903/cracklet-fast/pull/41)) |
| `SpectralConvolutionManager::init` (`src/spectral_convolution_manager.cc:71`), copied into the fork's `ModalConvolutionEngine::historyLengths` | `(UInt)(time_cut/(dx*modal_number))` is undefined for a quotient of 2^32 or more, NaN, or -1 or less (an elongated domain, a tiny beta, a domain of size zero); clang's float-cast-overflow sanitizer reports it | Bounded before the conversion; NaN, infinite and negative quotients stop with a message ([#43](https://github.com/thomas0903/cracklet-fast/pull/43)) |
| `ConvolutionManager::KernelFunctor::operator()` (`src/convolution_manager.cc:46-49`) | No bound check: a cut-off above 100 (the end of the shipped kernel files) read past the samples; AddressSanitizer reports a heap-buffer-overflow with `tcut = 150` | The kernel table checks at set-up that each file covers its rows and stops with a message ([#44](https://github.com/thomas0903/cracklet-fast/pull/44)) |
| `DataRegister::getCrackTipPosition`, `getCohesiveTipPosition` (`src/data_register.cc:356`, `:371`) | Read the crack index before testing `x_tip < x_end`: one point past the row, or past the array on the last row and always in 2D, when the row is broken up to `x_end = nx` | The two tests swapped; positions unchanged ([#44](https://github.com/thomas0903/cracklet-fast/pull/44)) |
| `DataRegister::restartData` (`src/data_register.cc:293`) | Writes and reads unchecked: a full disk left truncated restart files without a message, a short file left the rest of the field as it was | Stops with a message on a failed write or a short read ([#44](https://github.com/thomas0903/cracklet-fast/pull/44)) |
| `RateAndStateLaw::setV0` (`src/rate_and_state_law.cc:109`) | Looped over three directions into an array of two values per element: read `v_0[2]`, wrote one value past `V_0`, and on a 3D grid gave the first element of every row after the first x = `v_0[2]` | Takes exactly two values and sets them on every element ([#46](https://github.com/thomas0903/cracklet-fast/pull/46)) |
| `RateAndStateLaw::restart` (`src/rate_and_state_law.cc:902`) | A 2D-to-3D restart passed the element count of a row for `V_0`, which holds two values per element: every 3D row got the first half of the 2D row twice | Passes twice the count ([#46](https://github.com/thomas0903/cracklet-fast/pull/46)) |
| `SpectralModel::initConvolutionManagers` (`src/spectral_model.cc:257`, kernel file names) | Both sides' names were built in one stream rewound with `seekp`: with top 0.35 and bottom 0.05 the bottom side asked for `nu_.55_h11b.dat` and the run stopped | A fresh name per file ([#50](https://github.com/thomas0903/cracklet-fast/pull/50)) |
| `CohesiveLawViscoelastic::initPowerLawFormulation` (`src/cohesive_law_viscoelastic.cc:78`) | `memcpy` of `lim_velocity` onto itself: no effect, undefined behaviour | Removed ([#32](https://github.com/thomas0903/cracklet-fast/pull/32)) |
| `CMakeLists.txt`, `cmake/` | `-DFORCE_COLORED_OUTPUT=ON` called an undefined `add_flags`; the per-configuration flags were forced into the cache, replacing a user's or a parent project's; a plain `cmake ..` built without optimisation; CMake 3.10 was declared and silently drops a source property the build uses; GoogleTest was cloned at every configure, which fails on nodes without internet | Fixed ([#42](https://github.com/thomas0903/cracklet-fast/pull/42); "Build system" in [compatibility.md](compatibility.md#build-system)) |
| `get_release_info.sh` | A remote URL with a user name and token was compiled into the library and written into every `Simulation_Summary.cra`; the information was generated once per build directory and went stale | Credentials removed; regenerated at each build ([#42](https://github.com/thomas0903/cracklet-fast/pull/42)) |

### 12. `single_asp_3d.cc` uses an undeclared variable

Where: [`examples/003_3d_asperity/single_asp_3d.cc:144`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/examples/003_3d_asperity/single_asp_3d.cc#L144) and `:155`.

Observed: `max_num_threads` is assigned and read inside `#if defined (_OPENMP)` but never declared. It compiles only because examples are built without OpenMP (item 10), so the intended single-threaded 2D phase never happens.

Fork: declares the variable ([#5](https://github.com/thomas0903/cracklet-fast/pull/5)); the 2D phase now runs on one thread and the 3D phase on all.

Needed: confirm that this is what the example intends.

### 15. `test_rate_and_state_refinement` never ran

Where: [`cmake/cRackletTests.cmake:45-46`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/cmake/cRackletTests.cmake#L45-46).

Observed: a C++ test without a `.verified` file gets neither `-e` nor `-r`, so `diff.sh` never runs the program and the test always passes. This affects `test_rate_and_state_refinement` only.

Fork: such a test runs and must exit 0 ([#5](https://github.com/thomas0903/cracklet-fast/pull/5)). It passes (0.1 s), with upstream's code as well.

Needed: nothing, unless the test was meant to have a reference file.

### 16. Tests that could not fail

Where: [`cmake/diff.sh:54`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/cmake/diff.sh#L54).

Observed: the script's exit status is that of `diff` on stdout alone. A test that prints its full correct output and then returns 1, aborts or crashes passes.

Fork: fails a test on a non-zero exit status, an abort or a crash, and prints the program's stderr ([#5](https://github.com/thomas0903/cracklet-fast/pull/5)). Four injected failures that upstream's harness passed now fail; all upstream tests pass.

Needed: nothing; offered upstream if wanted.

### 17. The Python tests always exit 0

Where: [`tests/python_interface/test_pybind_2d.py:74`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/tests/python_interface/test_pybind_2d.py#L74), `test_pybind_3d.py:59`, `test_rate_and_state_bindings.py:295`.

Observed: the scripts call `pytest.main(sys.argv)` and drop its return value, so ctest sees success even when an assertion fails.

Fork: `sys.exit(pytest.main(sys.argv))` ([#5](https://github.com/thomas0903/cracklet-fast/pull/5)).

Needed: nothing.

### 18. `get_release_info.sh` and quotes in commit messages

Where: [`get_release_info.sh:7`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/get_release_info.sh#L7) and `:10`.

Observed: the output of `git log` is pasted into a C++ string literal without escaping double quotes, so a checkout whose last commit message contains `"` does not build. Line 7 also runs `git log origin/master`, which fails with a harmless `fatal:` line in clones without that branch. Backslashes are replaced by the letters `bed`.

Fork: escapes quotes in both `git log` lines ([#3](https://github.com/thomas0903/cracklet-fast/pull/3)); the rest unchanged.

Needed: nothing.

### 19. Destroying a model invalidates the FFT plans of every other model

Where: [`src/data_register.cc:101-118`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_register.cc#L101-118), called from `~SpectralModel` ([`src/spectral_model_inline_impl.hh:313`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_model_inline_impl.hh#L313)).

Observed: `data_finalize` calls `fftw_cleanup()`, which invalidates every FFTW plan in the process. A Python script that assigns a new model to a variable destroys the old model after building the new one, so the new model's plans are gone.

Fork: FFTW set-up and clean-up live in `CrackProfile`; FFTW is cleaned up when the last profile with plans is finalized ([#15](https://github.com/thomas0903/cracklet-fast/pull/15)). Since [#49](https://github.com/thomas0903/cracklet-fast/pull/49) the destructor of a profile releases its set-up too, so a profile that is never finalized no longer leaks its plans or keeps `fftw_cleanup` from running. That clean-up still discards plans and wisdom the host program made itself, as upstream's did.

Needed: nothing.

### 21. Upstream's results depend on the thread count on small grids

Where: [`src/data_register.cc:93-95`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_register.cc#L93-95).

Observed: every FFTW plan is made with all OpenMP threads. FFTW splits the interleaved three-component plan over the components only (at most 3 threads), the threaded plans are slower than serial on small grids, and on grids whose sides are not powers of two they give other bits. `test_asperity_restart` (64x16) differs in nine restart files between 1 and 16 threads; the benchmark smoke cases differ by up to 6e-13 between thread counts.

Fork: results do not depend on the thread count at any size: serial plans on small grids and lines, fixed blocks of rows and columns on planes of at least $2^{16}$ points ([#15](https://github.com/thomas0903/cracklet-fast/pull/15), [#18](https://github.com/thomas0903/cracklet-fast/pull/18), [design/fft.md](design/fft.md)).

Needed: nothing.

### 23. Division by zero for very short cut-offs

Where: [`src/spectral_convolution_manager.cc:71`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_convolution_manager.cc#L71), [`src/ring_buffer_inline_impl.hh:64`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/ring_buffer_inline_impl.hh#L64).

Observed: `mod_cut = min(nb_time, (UInt)(cut/(dx*alpha)) - 1)` is 0 when the cut-off is shorter than two steps for the highest modes, and the first push computes `n % 0` (SIGFPE; seen with `tcut = 2` at 4096x4096). When the cut-off is shorter than one step and the number of steps is unknown, the unsigned subtraction wraps to `UINT_MAX` and the manager tries to allocate $2^{32}$ entries per mode.

Fork: both cases stop with an error message that names the cut-off and the mode ([#16](https://github.com/thomas0903/cracklet-fast/pull/16)).

Needed: should such cut-offs be rejected, or clamped to one step?

### 25. Missing include guard

Where: [`src/spectral_convolution_manager.hh`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/spectral_convolution_manager.hh).

Observed: the header has no include guard; including it twice is an error.

Fork: adds an include guard in the style of the other headers. The class is unchanged.

Needed: nothing; a three-line fix upstream.

### 26. `DataDumper::dump` with an unknown name

Where: [`src/data_dumper.cc:60`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/data_dumper.cc#L60), `DataDumper::dump(filename)`.

Observed: a name no dumper writes to inserts a null dumper into the map and the program crashes with a segmentation fault (a later `dumpAll()` would crash on the same entry).

Fork: stops with `No dumper writing to <name>` ([#9](https://github.com/thomas0903/cracklet-fast/pull/9)). The process still ends, as with every `cRacklet::error`.

Needed: nothing.

## Smaller oddities

Found on the way and left as they are in upstream and in the fork.

| where | observed |
|---|---|
| Python, jump fields | A NumPy view of a jump field taken before the first time step crashes the interpreter (the field has no shape yet). |
| `cmake/cRackletConfig.cmake.in` | From an install tree, `add_cracklet_simulation(... NU_TOP ...)` fails: the kernel files are not installed and `KERNELS_DIR` is set only in the build tree. |
| `examples/005_friction/mode_II_rate_and_state.cc`, `mode_III_rate_and_state.cc` | The shipped `input_rate_and_state.cra` has no parameter `k`. `v_25` is read before it is set (`mode_II_rate_and_state.cc:142`, `mode_III_rate_and_state.cc:148`). The missing `input_PMMA.dat` is question 4. |
| `examples/005_friction/mode_II_slip_weakening.cc` | `launchCrack(L/2, 1.75 G/2, 0.075, false)` grows the seed crack to 0.875 Griffith lengths, below the critical length at the example's load; with upstream at 1024 elements the crack stops when the launch ends. You may run it with other arguments. |
| rate-and-state cases on a periodic interface | Under a uniform load the interface has no stiffness against uniform slip, so steady sliding on the velocity-weakening branch goes unstable over the whole interface after about 1 ms of simulated time (16 x nx steps for a 0.5 m domain), whatever the perturbation. A localised nucleation needs a patch near the domain size. |
| `examples/python/002-bimaterial/bimaterial.py` | Passes a NumPy integer array to `initPointsDumper`, which the binding rejects. |
| `src/rate_and_state_law.cc:690` | `insertCircularGaussianPerturbation` has its default `rel_locs = {0.5, 0.5}` in the `.cc` file only, so C++ callers must pass it. |
| `src/data_register_inline_impl.hh:65` | `val` is returned uninitialised on the error path. |
| `cmake/cRackletTools.cmake:107` | Writes `cmake_minimum_required(VERSION 3.1)` into the pybind11 download project, which CMake 4 rejects. |

## Answered

The owner sent the maintainers five questions early on 2 December 2026 and relayed their answers the same morning.

### 1. Frictionless contact when overlap is prevented without a contact law

Where: [`src/cohesive_law_inline_impl.hh:70-96`](https://gitlab.com/cracklet/cracklet/-/blob/64520a3cec59c8c3db0bd5d5636395d969005c71/src/cohesive_law_inline_impl.hh#L70-96), `CohesiveLaw::computeVelocities` for closed points.

Observed: `Real strength;` is declared without a value and set only `if (contact_law != nullptr)`; it is then passed to `computeShearVelocities` and stored in `fric_strength`. With `preventSurfaceOverlapping(nullptr)` a closed point therefore used whatever was on the stack (about 1e-323 in one upstream run, about 5e-310 in another build). Six `005_friction` examples, `single_asp_3d.cc` and five Python slip-weakening examples take this path. `CohesiveLawViscoelastic` on the same path dereferences the null pointer.

Fork: sets `strength = 0` there (frictionless contact), and the viscoelastic law does the same instead of crashing ([#7](https://github.com/thomas0903/cracklet-fast/pull/7)).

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
