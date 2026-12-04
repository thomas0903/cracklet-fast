# Benchmarks

This directory measures how fast a cRacklet build runs and checks that its results match upstream cRacklet at commit [64520a3](https://gitlab.com/cracklet/cracklet/-/commit/64520a3cec59c8c3db0bd5d5636395d969005c71). The benchmark programs use only the public C++ API of that commit, so the same source builds against upstream and against this fork.

- `cases/`: one program per benchmark case, plus `bench_common.hh` with the shared command line, timing, field dump and observable code
- `run.py`: runs a matrix of case, size, thread count and repetition and writes one `results.json`
- `compare.py`: compares two result sets for speed, memory and numerical agreement
- `selftest_compare.py`: checks that `compare.py` catches small perturbations, NaN, missing cases and output files, mismatched result sets and a slow last fifth of the steps, each for the reason the check provokes and no other
- `selftest_run.py`: checks that `run.py` starts a case with all the CPUs it was given when `OMP_PROC_BIND` is set in its own environment, and that a resumed run keeps its failed runs on record
- `build_baseline.sh`: builds upstream at the pinned commit and the cases against it
- `results/`: committed baseline results for upstream
- `cluster/`: a job script that measures upstream against this fork on one cluster node, with or without SLURM (see `cluster/README.md`)

## Quick start

Build this repository with the cases (they are off by default):

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCRACKLET_MULTI_THREADED=ON -DCRACKLET_BENCHMARKS=ON
cmake --build build -j
```

Build the upstream baseline next to it:

```sh
benchmarks/build_baseline.sh ../baseline
```

This clones upstream into `../baseline/cracklet`, builds it Release with OpenMP, and builds the same case sources against it in `../baseline/bench-build`. Set `UPSTREAM_URL` to clone from a mirror and `CMAKE_ARGS` to pass compilers or other CMake options (on macOS with Homebrew, for example, `CMAKE_ARGS="-DCMAKE_CXX_COMPILER=g++-15 -DCMAKE_C_COMPILER=gcc-15 -DCMAKE_Fortran_COMPILER=gfortran-15"`).

Run both in one session and compare:

```sh
python3 benchmarks/run.py --build ../baseline/bench-build --out ../res-upstream --tier standard --label upstream --session s1
python3 benchmarks/run.py --build build --out ../res-fork --tier standard --label fork --session s1
python3 benchmarks/compare.py ../res-upstream ../res-fork --min-speedup 10
```

A speedup verdict needs upstream and the fork timed on the same machine with the same compiler, build type and OpenMP settings, preferably in the same session, that is one after the other without other changes to the machine. `compare.py` refuses result sets that differ in machine, compiler, build type, OpenMP setting, OpenMP environment or tier, and its timing verdict says when the two sets carry different `--session` names. The committed baseline in `results/` serves for orientation and for `--timing-only` checks on the same machine type; it is no substitute for timing upstream next to the candidate.

On a shared machine, give `run.py` a command that makes each run wait for exclusive use, for example `--exclusive-prefix "flock /path/to/lockfile"`. It is put in front of every timing run; `--shared-prefix` does the same for the untimed field dump runs. The measured time starts only when the prefix command lets the run start: `run.py` runs itself under the prefix and measures the case from inside. With a per-run prefix each process holds the machine only while it runs, so other jobs can use it in between.

If a long run gets interrupted, rerun the same command with `--resume` to run what is missing in the output directory: the repetitions and dumps not yet run, and those that failed. A failed run stays in `results.json` after its rerun succeeds, so the summary row still counts it, `run.py` still exits 1, and `compare.py` fails the row or the dump. A crash that happened once is a result too. `--resume` with a higher `--reps` adds repetitions. Every resumed run is recorded as a new session in `results.json`, and `run.py` refuses to resume when the tier, the build (compiler, build type, flags, OpenMP setting, cRacklet commit, the SHA-256 of the `libcRacklet` the cases load) or the machine (CPU model, core counts) differs from the first session.

CI runs the smoke tier of upstream and of the pull request at 1 and at 4 threads, fails when `compare.py --correctness-only` fails, and runs `selftest_compare.py` and `selftest_run.py` (see `.github/workflows/ci.yml`).

`run.py` needs Python 3.8 or newer and nothing else. `compare.py` and `selftest_compare.py` also need numpy.

## Cases

All 3D cases take `--nx` and `--nz`, the 2D cases only `--nx`. Each case keeps the physics of the upstream program it comes from. The differences are listed below and, in more detail, in the comment at the top of each source file.

| case | from upstream | what it exercises |
|---|---|---|
| `asperity_3d` | `tests/asperity_3d/test_asperity.cc` | The headline case. 3D bimaterial interface (two elastic solids with different kernels), coupled linear cohesive law, a tougher circular asperity ahead of a right-propagating crack, regularized Coulomb contact, three energy integrators. |
| `asperity_restart_3d` | `examples/003_3d_asperity/single_asp_3d.cc` and `tests/asperity_3d/test_asperity_restart.cc` | Single-material mode-I fracture towards an asperity. A 2D crack launch (`SimulationDriver::launchCrack`) is paused, a 3D model restarts from the 2D files, runs half of the steps, pauses, and a new 3D model restarts from those 3D files for the second half. Exercises writing and reading restart files in both the 2D-to-3D and the 3D-to-3D form. |
| `asperity_restart_3d_output` | as above | The same program with `--output`: the 3D phases write the example's `DataDumper` files (normal velocity jump and crack state over the whole interface every 10 steps, an observation-point file every other step) and search the crack tip every step, as the example does. This is the case with realistic output. |
| `bimaterial_3d` | `tests/bima_fract_3d/test_alu_homa3d.cc` | 3D aluminium/Homalite mixed-mode fracture from a centred through crack, cohesive law with contact. |
| `rate_state_3d` | `examples/python/003-mode-III-RAS-3D` | 3D mode-III regularized rate-and-state friction with a Gaussian slip-rate perturbation at step 5. |
| `rough_surface_3d` | `examples/007_rough_surfaces/onset_of_sliding.cc` | The production-run case. 3D onset of sliding over a microcontact map, homogeneous material, `ntim = 0` so every mode keeps its full cut-off history, default beta (0.2), non-uniform shear load ramped over time, driven through `SimulationDriver`, binary space-time dumps every 50 steps. |
| `bimaterial_2d` | `tests/bima_fract/test_bima_fract.cc` | 2D aluminium/Homalite fracture with contact and four integrators including radiated energy. |
| `rate_state_2d` | `tests/friction/test_rate_and_state_PMMA.cc` | 2D mode-III rate-and-state friction along PMMA with a state perturbation at step 5. |
| `viscoelastic_2d` | `tests/cohesive_law_viscoelastic/test_cohesive_viscoelastic.cc` | 2D fracture with the viscoelastic cohesive law under a load ramped every step. |
| `mode2_slip_weakening_2d` | `examples/005_friction/mode_II_slip_weakening.cc` | One of the two programs the upstream maintainers run in production, in 2D as they run it: homogeneous PMMA-like solid, linear slip-weakening (cohesive) law in its regular formulation without contact, mode II shear load, a seed crack grown by `SimulationDriver::launchCrack` that then runs to the edge of the domain. |
| `mode2_slip_weakening_3d` | as above | Its 3D analogue at a production grid: single material, `nb_time_steps = 0` (full histories), tcut 100, beta 0.2, the same law set-up, a broken circular patch that grows by itself from the first step. |
| `mode2_rate_state_2d` | `examples/005_friction/mode_II_rate_and_state.cc` | The other production program, in 2D: standard rate-and-state law with the aging state evolution, mode II load, velocity predictor, state perturbation at step 5, a fixed number of steps instead of the example's open-ended loop. |
| `mode2_rate_state_3d` | as above | Its 3D analogue: single material, `nb_time_steps = 0`, tcut 100, beta 0.2, the same law set-up, a Gaussian dip of the state variable in the centre, from which the slip rate grows slowly over a widening region. The closest 3D program upstream is `examples/python/003-mode-III-RAS-3D` (mode III, regularised law; see below). |

The four `mode2_*` cases stand for the production runs of the upstream maintainers, who use the rate-and-state and the slip-weakening law on power-of-two grids, typically 4096x4096 in 3D for 20 000 steps or more with full histories, tcut 100 and beta 0.2, on one cluster node of 2 x 36 Ice Lake cores and up to 512 GB. Each program runs 2D with `nz = 1` and 3D otherwise; `run.py` passes `--nz` only for the 3D entries. The 3D cases also report the wall time of the last fifth of their steps (see "What run.py measures"), which stands for the bulk of a long run better than the whole-run time.

`asperity_3d` and `rough_surface_3d` matter most. The first is the bimaterial case the project started from. The second is the closest program in the repository to the long production runs that need a cluster node (the JOSS paper ran it with 2^24 points on a 512 GiB node), where memory is what limits the problem size. Its microcontact map `microcontacts_profile.txt` is 512x512; for other grids the case resamples it by nearest neighbour (every other row and column at 256, each value repeated 2x2 at 1024). `run.py` always passes it `--output`, so its timing includes the binary dumps a production run writes.

### Differences from the upstream programs

Every case takes its grid and step count from the command line and prints nothing during the run (the upstream programs print progress or values to stdout). Apart from that:

- `asperity_3d`: none. As in the test, the number of steps is passed to `SpectralModel`, which caps every mode history at that length.
- `asperity_restart_3d`: the toughness ratio (3), asperity position (2.25 Griffith lengths) and loading angle (0) are fixed; the 3D phase is split in two by an extra 3D pause and restart; the 3D phases run the requested number of steps instead of stopping when the crack tip reaches 55% of the domain; the 2D phase runs on as many threads as the 3D phases. Without `--output` the case leaves out the example's `DataDumper` output (whole-interface fields every 10 steps, observation points every other step) and its crack tip search every step.
- `asperity_restart_3d_output`: as `asperity_restart_3d`, but with the example's output and tip search. Phase 3 writes its files with the suffix `_after_restart`, since `DataDumper` would overwrite the phase 2 files.
- `bimaterial_3d`: the seed crack stays at 1/8 of the domain length (the test's 2 elements at 16x8) so that refining the grid does not shrink it. The number of steps caps the mode histories, as in the test.
- `rate_state_3d`: C++ instead of Python, input file parameters set in code; the perturbation keeps its 128x128 width of 0.256 m at every grid (the example's width in elements is Nx/500/dx); square elements when nz != nx; the six ASCII `DataDumper` files the example writes every 10 steps are left out. The number of steps caps the mode histories, as in the example.
- `rough_surface_3d`: the example increments `t` twice per loop iteration and so runs `nb_time_steps/2` solver steps; this case runs one solver step per iteration, so its 2000 steps are 2000 solver steps, the example run with `nb_time_steps = 4000`. For the same reason the load ramps from 1e6 to 3e6 here, where the example as written reaches 2e6, and the space-time dumps come every 50 solver steps instead of every 25. The contact map is resampled for grids other than 512x512.
- `bimaterial_2d`: the integrator file `energetics.cra` that the test writes every 1% of the steps is left out. The number of steps caps the mode histories, as in the test.
- `rate_state_2d`: none in the program. The standard tier runs it at 256 elements for the test's 20001 steps; the test uses 512.
- `viscoelastic_2d`: input file parameters set in code; the test's per-step `setLoadingCase` call appends the loading to `Simulation_Summary.cra` and `Parameters.cra` with a flush each time, this case passes `write = false`; the crack-state text dump every 100 steps is left out.
- `mode2_slip_weakening_2d`: the example calls `launchCrack(L/2, 1.75 G/2, 0.075, false)`, which grows the seed crack to 0.875 Griffith lengths G in total. That is below the critical length G at the example's load, and with upstream at 1024 elements the crack stops when the launch ends and the slip rates die away. This case launches it to 1.75 G, and it then runs by itself to the edge of the domain (at 1024 elements its tip reaches 90% of the domain, where the example stops, after about 4860 steps). The example also stops at that point and searches the crack tip every step for it; this case always runs `--steps` steps (the steps of the launch included), so a run never ends at a different step in upstream and in the fork. The four text `DataDumper` files the example writes every 10 steps are left out.
- `mode2_slip_weakening_3d`: square domain of 15 x 15 Griffith lengths for a square grid. `launchCrack` grows a crack through the whole width in z, which would leave the problem uniform in z; this case starts instead from a broken circular patch of radius one Griffith length in the centre (strength set to the residual strength, crack state 2, as `createThroughCrack` does), above the critical size, so the crack grows from the first step as mode II along x and mode III along z. At the end of the runs 55% of the interface is broken at 256x256 after 1000 steps, 6.5% at 512x512 after 500 steps and 2% at 1024x1024 after 400 steps, each with a process zone still moving.
- `mode2_rate_state_2d`: the example reads its law parameters from `input_PMMA.dat`, which is not in the upstream repository. The case uses the PMMA values of `input_pulse_PMMA.dat` from the same directory (D 5e-7 m, f0 0.28, a 0.005, b 0.075, v* 1e-7 m/s, phi* 3.3e-4 s, sigma0 1 MPa, velocity predictor 1e-7 m/s) and k = 1. These are a guess at the maintainers' file; `tests/friction/test_rate_and_state_PMMA.cc` uses the same D, a, b, v*, phi* and k (with f0 0.285). At the example's load of 0.35 MPa they give steady sliding at 6.0e-4 m/s on the velocity-weakening branch. The example's state perturbation of epsilon = 1e-7 s (a relative change of about 1e-4) would need far more steps than a benchmark can afford to leave the quasi-static phase, so the case perturbs the state by 0.99 times its mean at step 5 (`perturbState(epsilon, k)` with k = 1, as before). The slip rate then rises to about 1e-2 m/s over the whole interface between steps 3000 and 6000 at 512 elements, and from about step 6000 on the interface slides uniformly at about 9.9e-3 m/s, held by radiation damping (the domain is periodic and the load fixed). So for about 70% of the run, the last fifth included, the instability is over and the law works on a uniform sliding state; the work per step, one Newton solve per element, is the same as during the transient. The open-ended loop becomes `--steps` steps; the five binary `DataDumper` files every 200 steps and the progress output are left out.
- `mode2_rate_state_3d`: square domain of 0.5 x 0.5 m for a square grid, parameters as in 2D. `perturbState(epsilon, k)` runs along the flattened element index, so in 3D the state is instead lowered in a circular Gaussian patch in the centre (`insertCircularGaussianPerturbationState`, standard deviation 0.1 m, by 99% at the centre) at step 5. The patch slips at about 1 cm/s within a few steps; then the slip rate grows slowly over a widening region, a slow acceleration rather than a dynamic rupture front (at 256x256 after 1000 steps the maximum slip rate is 4.2 mm/s and the mean 2.2 mm/s). The region slipping faster than 2 mm/s (about three times the initial rate) covers at the end of the runs 54% of the interface at 256x256 after 1000 steps, 26% at 512x512 after 500 steps and 20% at 1024x1024 after 400 steps, where it is still about the size of the patch. With a smaller patch (standard deviation 0.05 m) the perturbation decays and the whole periodic interface goes unstable together after about 1 ms of simulated time, which is 16 x nx steps. The closest 3D rate-and-state program upstream, `examples/python/003-mode-III-RAS-3D/mode_III_RAS_3D.py` (the source of `rate_state_3d`), differs in what the maintainers named: it uses mode III, the regularised law, beta 0.1, histories capped at the number of steps, and a Gaussian perturbation of the slip rate (`insertCircularGaussianPerturbation`) instead of the state.

### Command line

Running a case without arguments uses the size of the upstream program it comes from (128x128 and 400 steps for `rough_surface_3d`, whose upstream program has a fixed 512x512 grid). The full command line is

```
bench_<case> [--nx N] [--nz N] [--steps N] [--out DIR] [--dump] [--log-every N] [--output]
```

`--output` is accepted by `rough_surface_3d` and `asperity_restart_3d` only and writes the output files of the upstream program as described above. `--nz` is accepted by the 3D cases and by the `mode2_*` programs, which run 2D without it; their defaults are the 2D sizes of the examples (1024 elements and 4000 steps for slip weakening, 512 elements and 20000 steps for rate and state).

`--out` is where cRacklet writes its summary, parameter and restart files. With `--dump` the case also writes, into the same directory, the final fields and the observable time series described below. Without `--dump` nothing beyond cRacklet's own files and the `--output` files is written, which is how `run.py` makes its timing runs. The kernel `.dat` files and `microcontacts_profile.txt` are read from the working directory; CMake copies them next to the executables and `run.py` starts every case there.

Every case prints one line at exit with the wall time of its phases, for example `[bench] setup_s=0.12 solve_s=23.3 dump_s=0`. `setup_s` covers model construction and kernel loading, `solve_s` the time loop, `dump_s` the field dump. The `mode2_*` cases add `tail_s`, the wall time of the last fifth of the time steps (part of `solve_s`). In `asperity_restart_3d` the 2D phase is reported as `launch_2d_s` and `solve_s` includes both 3D model constructions and the restart file I/O.

## Size tiers

`run.py --tier` picks the sizes. Size labels read `<nx>x<nz>_s<steps>`, with `nz = 1` for 2D.

| case | smoke | standard | large | xlarge |
|---|---|---|---|---|
| `asperity_3d` | 64x16_s100 | 256x64_s600 | 512x128_s600 |  |
| `asperity_restart_3d` | 64x16_s100 | 256x64_s400 |  |  |
| `asperity_restart_3d_output` | 64x16_s100 | 256x64_s400 (1, 4, 16 threads) |  |  |
| `bimaterial_3d` | 32x16_s100 | 128x128_s400 | 256x256_s400 |  |
| `rate_state_3d` | 32x32_s50 | 128x128_s400 | 256x256_s400 |  |
| `rough_surface_3d` | 32x32_s100 | 256x256_s2000 (1, 4, 16 threads) | 512x512_s2000 (4, 16 threads) | 1024x1024_s1000 (16 threads) |
| `bimaterial_2d` | 512x1_s500 | 2048x1_s3500 |  |  |
| `rate_state_2d` | 128x1_s2000 | 256x1_s20001 |  |  |
| `viscoelastic_2d` | 32x1_s2000 | 512x1_s5000 |  |  |
| `mode2_slip_weakening_3d` | 32x32_s100 | 256x256_s1000 | 512x512_s500 (4, 16 threads) | 1024x1024_s400 (16 threads) |
| `mode2_rate_state_3d` | 32x32_s100 | 256x256_s1000 | 512x512_s500 (4, 16 threads) | 1024x1024_s400 (16 threads) |
| `mode2_slip_weakening_2d` | 256x1_s1200 | 1024x1_s5000 |  |  |
| `mode2_rate_state_2d` | 128x1_s2000 | 512x1_s20000 |  |  |

`smoke` takes a few seconds per run and is meant for CI. `standard` gives the headline numbers, with upstream 1-thread runs of 20 to 50 s on a 16 vCPU AMD EPYC Milan. `large` takes a few minutes per upstream 1-thread run and includes the headline case at 512x128. `xlarge` holds the 1024x1024 production-size run, which needs 22.3 GiB with upstream; run it once with `--reps 1`.

`rough_surface_3d` is sized differently. Upstream peaks at 1.4 GiB at 256x256, 5.6 GiB at 512x512 and 22.3 GiB at 1024x1024, and takes 11.5 minutes at 256x256 on one thread, so these entries run only at the thread counts listed in the table.

The `mode2_*` step counts follow from a budget: the upstream baseline for all of them, with the repetitions and field dumps the committed baseline files use, should take about three hours on the benchmark machine. The 2D programs run as the maintainers run them, with the 20 000 steps of a production run for rate and state, and 5000 steps for slip weakening, about where the example stops because the crack reaches the edge of the domain. The 3D cases cost about 0.42 s per step on one thread at 256x256 with full histories in upstream (0.07 to 0.08 s on 16), so 1000 steps at 256x256 at all five thread counts, 500 steps at 512x512 and 400 steps at 1024x1024 are what fits. The baseline took 3.3 hours: 2.4 hours of timed runs and 0.9 hours of dump runs. Their last fifth of steps runs with the convolution histories 92%, 84% and 80% full (next section), against 99.6% in the last fifth of a 20 000-step run at any grid.

`run.py --grid NX,NZ,STEPS --cases A,B` runs the given cases at one size outside the tiers; the results get the tier name `custom`. The cluster script uses it.

Thread counts default to 1, 2, 4, 8 and 16, leaving out counts above the number of usable cores. An entry with its own thread list uses those counts, again capped at the core count and intersected with `--threads` when that is given. `run.py` sets `OMP_NUM_THREADS` for each run and leaves every other OpenMP variable as it finds it.

### How full the convolution histories get

Each Fourier mode keeps a history of up to `floor(tcut / (beta * dxmin * q)) - 1` steps (q the mode's wave number, scaled by the wave speed ratio on the bottom side). The history fills one entry per step, so the convolution, which dominates the run time, costs less at the start of a run than in a long production run. The table gives, from that formula, how full the histories are at the end of each run and the mean convolution cost over the run, both relative to full histories. Cases with low numbers understate the convolution's share of a long run.

| case | size | filled at the end | mean cost |
|---|---|---:|---:|
| `asperity_3d` | 256x64 and 512x128, 600 steps | 87% | 64% |
| `asperity_restart_3d` | 256x64, 400 steps (counted from the start of the 3D phase) | 82% | 55% |
| `bimaterial_3d` | 128x128 and 256x256, 400 steps | 80% | 54% |
| `rate_state_3d` | 128x128 and 256x256, 400 steps | 64% | 35% |
| `rough_surface_3d` | 256x256 and 512x512, 2000 steps | 96% | 85% |
| `rough_surface_3d` | 1024x1024, 1000 steps | 93% | 76% |
| `bimaterial_2d` | 2048, 3500 steps | 55% | 42% |
| `rate_state_2d` | 256, 20001 steps | 99.7% | 85% |
| `viscoelastic_2d` | 512, 5000 steps | 61% | 45% |
| `mode2_slip_weakening_3d`, `mode2_rate_state_3d` | 256x256, 1000 steps | 93% | 76% |
| `mode2_slip_weakening_3d`, `mode2_rate_state_3d` | 512x512, 500 steps | 86% | 61% |
| `mode2_slip_weakening_3d`, `mode2_rate_state_3d` | 1024x1024, 400 steps | 82% | 55% |
| `mode2_slip_weakening_2d` | 1024, 5000 steps | 65% | 51% |
| `mode2_rate_state_2d` | 512, 20000 steps | 92% | 77% |
| 3D production run with full histories | any grid, 20000 steps | 99.6% | 98% |
| smoke tier, 3D cases and `bimaterial_2d` | | 9 to 38% | 5 to 22% |
| smoke tier, `rate_state_2d` and `viscoelastic_2d` | | 73 to 79% | 53 to 55% |

In the cases that pass their step count to `SpectralModel` (`asperity_3d`, `bimaterial_3d`, `rate_state_3d`, `bimaterial_2d`, as their upstream programs do), upstream also caps each history at the step count, so these runs never hold a full history; the percentages are relative to the uncapped length.

## What run.py measures and writes

For each case and size, `run.py` first makes one run with `--dump` at the lowest and the highest thread count (`--dump-threads` changes that). These runs give the fields for `compare.py` and show early whether every case works. Then come the timing runs: `--reps` repetitions (default 3) of every case, size and thread count, and `--reps-top` repetitions (default 5) at the highest thread count of each case and size, where the run-to-run spread is largest. The repetitions are interleaved so that a slow drift of the machine spreads over all configurations instead of hitting one.

For every run it records the wall time of the whole process from start to exit, peak RSS and CPU time from `os.wait4`, the exit code, the start time (UTC), the 1-minute load average just before the run, the machine-wide CPU time stolen by the hypervisor during the run (from `/proc/stat`), the OpenMP environment and the `CRACKLET_*` variables (such as `CRACKLET_HUGE_PAGES`) as the case saw them (inside any prefix command), and the phase times the case printed. It also checks the CPU time against the thread count: more than 1.25 CPU seconds per wall second and thread means `OMP_NUM_THREADS` did not reach the case, and for more than one thread less than max(1.5, 0.3 x threads) means the threads did not run in parallel. A run failing the check gets `cpu_check` set in `results.json` and a warning on the console. The summary gives min, median and max wall time, the largest peak RSS, the median CPU seconds per wall second and the CPU check flags over the repetitions.

`run.py` starts every case with the CPU affinity it had itself at start-up, and reads library versions in a short-lived child process. Loading an OpenMP runtime into `run.py` with `OMP_PROC_BIND` set in its environment would pin it to one CPU, and every case started afterwards would inherit that mask and run all its threads on one core; before this was fixed that happened to any caller that exported the binding variables before starting `run.py`. `selftest_run.py` runs a 4-thread case that way in CI and fails below 1.5 CPU seconds per wall second.

The output directory holds

- `results.json`: the sessions (each with machine, build, harness commit and settings), every run, the summary and the list of dumps. Machine: CPU model, core counts, memory, OS, kernel, transparent huge page and SMT settings. Build: compiler and version, build type and flags, whether OpenMP is on, whether the convolution history is stored in single precision (`CRACKLET_SINGLE_PRECISION_HISTORY`), git commit of the cRacklet sources and whether the tree was dirty, file names and versions of the FFTW, GSL and OpenMP runtime libraries the cases load, and the file name and SHA-256 of the `libcRacklet` they load, with `overridden_by_environment` set when `LD_LIBRARY_PATH` or `LD_PRELOAD` made them load another one than their build's, or none (Linux only; a byte-identical copy, such as an installed library, counts as the build's own). The top-level `machine`, `build`, `harness` and `settings` are those of the first session. The file contains no host names and no absolute paths.
- `summary.md`: the median wall time per thread count and the peak RSS of each case and size as a Markdown table.
- `dumps/<case>/<size>/t<threads>/`: `fields/`, `observables.txt` and `case.json` of each dump run, and `outputs/` with the binary output files of the cases run with `--output`, plus `outputs/dtypes.json` giving each file's value type.
- `logs/`: the standard output of every run.

### Field files

Each field is a raw little-endian float64 file `fields/<name>.f64` with a sidecar `fields/<name>.json`:

```json
{"name": "top_displacements", "description": "Top displacements", "dtype": "<f8", "shape": [64, 256, 3], "dims": ["z", "x", "component"]}
```

Element `(ix, iz)`, component `c` is value number `(iz * nx + ix) * ncomp + c`, which is the order cRacklet stores it in. 2D fields have `nz = 1` and also three components. In Python: `np.fromfile(path, "<f8").reshape(shape)`.

The cohesive cases write top and bottom displacements and velocities, interface tractions, normal and shear strength, and the crack state `id_crack` (0 intact, 1 in the process zone, 2 broken). The rate-and-state cases write displacements, velocities, tractions, frictional strength, the state variable and the friction coefficient.

### Observables

`observables.txt` holds one row every `--log-every` steps (default: steps / 100) and after the last step. The first column is the number of completed steps, the others are printed with 17 significant digits so that a text round trip loses nothing. The header line names the columns. Depending on the case they include simulated time, crack tip position along a grid row (in elements), fracture and friction energy integrals, displacement jumps, strength and traction at a probe element, and the maximum velocity jump over the interface. The rate-and-state cases log the maximum and probe slip rates and the minimum, mean and probe state variable.

### Adding a case or a result field

A new case is a source file in `cases/` listed in `BENCHMARK_CASES` of `cases/CMakeLists.txt`, its name in `CASES` and its sizes in `TIERS` of `run.py`, and, where it needs them, entries in `CASE_ARGS` (extra arguments), `CASE_EXECUTABLE` (when it shares a program with another case) and `CASE_OUTPUTS` (binary files to keep from a dump run). A phase time the case measures itself goes on its `[bench]` line: `parse_bench_phases` reads it and the summary gets its median as `<name>_median`. Anything else measured for every run goes into `measure`, and a property of the machine or the build into `machine_info` or `build_info`. `compare.py` reads `results.json` by key, so a new key changes no verdict until `compare.py` uses it.

## compare.py

```sh
python3 benchmarks/compare.py BASELINE CANDIDATE [--min-speedup X] [--field-tol X] [--l2-tol X] [--obs-tol X]
                              [--cases A,B] [--threads N,M] [--cross-threads] [--skip-field NAME]
                              [--allow-mismatch] [--allow-nonfinite] [--allow-cpu-flags]
                              [--timing-only | --correctness-only] [--markdown FILE] [--json FILE] [--worst N]
```

`BASELINE` and `CANDIDATE` are result directories (or their `results.json`).

The baseline defines what is compared. Every timing row (case, size, thread count) and every dump of the baseline must be present and successful in the candidate; a missing row, a missing dump or a failed repetition on either side fails the comparison. Rows that only the candidate has are listed as warnings. `--cases` and `--threads` restrict the comparison to a subset; the report and the result line then say that the comparison is partial.

First `compare.py` checks that the two sets are comparable. It refuses (exit 2) when CPU model, core counts, compiler version, build type, OpenMP on or off, the OpenMP environment of the timing runs or the tier differ, or when the cases of either set loaded a `libcRacklet` from `LD_LIBRARY_PATH` instead of their build's, unless `--allow-mismatch` is given. Such a set holds results of another library than the build it names. Differences in compiler flags, libraries, kernel, memory, huge page and SMT settings, the storage of the convolution history, and the `CRACKLET_*` variables of the runs, are listed in the report without refusing: these variables change how the fork runs but not its results, upstream ignores them, and the cluster script compares a fork variant with `CRACKLET_HUGE_PAGES=0` against upstream on purpose. When both sets loaded the same `libcRacklet` (same SHA-256), the report says that it compares one library with itself; that is right for a determinism check and a mistake anywhere else. Result sets written before these fields existed compare as before.

Timing: the speedup is baseline median wall time divided by candidate median wall time; a "speedup (min)" column uses the fastest repetition instead. For the cases that report `tail_s`, the column "speedup, last fifth" gives the same ratio for the median wall time of the last fifth of the steps. The RSS ratio is candidate peak RSS divided by baseline peak RSS, so below 1 means the candidate uses less memory. A row passes when its speedup, and its last-fifth speedup where there is one, is at least `--min-speedup` (default 1.0), no repetition failed, and no run failed the CPU time check of `run.py` (`--allow-cpu-flags` turns that last condition off; the check is recomputed for older result files). Fewer than 3 successful repetitions on either side give a warning. When the two sets do not share a session name, the report and the result line say "different sessions".

Correctness is compared for every baseline dump against the candidate dump with the same case, size and thread count. With `--cross-threads` every candidate dump is compared with the baseline dump that used the fewest threads instead, which is how to check that results do not depend on the thread count. For each field, with `a` the baseline and `b` the candidate:

- `max_abs = max |a - b|`, reported only
- `max_rel = max |a - b| / max |a|`, relative to the largest magnitude of the baseline field, must not exceed `--field-tol` (default 1e-9)
- `rel_l2 = ||a - b|| / ||a||`, relative to the Euclidean norm of the baseline field, must not exceed `--l2-tol` (default 1e-10)

`max_rel` and `rel_l2` are relative to the whole field, all points and all components: an error in a small component or in a region of small values counts at the scale of the field's largest value, so "1e-9 relative" holds per field, not per value. Between this fork and upstream on the standard tier (x86-64, GCC 13.3) the worst `max_rel` is 4e-12; measured value by value, the relative difference stays below 1e-10 for values above a thousandth of their field's maximum and reaches 5e-8 when values down to a millionth of the maximum are included.

The binary output files in `outputs/` are compared the same way, one array per file, read with the type recorded in `outputs/dtypes.json`. For each observable column, `max |a - b| / max |a|` over the rows, relative to the largest magnitude of the baseline column, must not exceed `--obs-tol` (default 1e-9), and the rows must have the same steps. Any NaN or infinity in either set fails, even when both sets have it at the same place, unless `--allow-nonfinite` is given. A dump without fields fails. `--skip-field` leaves a field out, for example `--skip-field id_crack` when a crack state flipping in one element is acceptable.

The report is Markdown on standard output: comparability notes, a timing table, a correctness table with the worst field and the worst observable of each dump, a list of the worst offenders, and warnings. The last line gives the overall result. The exit code is 0 when everything passes, 1 when a check fails, and 2 for usage errors and result sets that are not comparable. `--json` writes the same information as JSON.

The default tolerances are set from measured roundoff: up to 6e-13 between thread counts of upstream (next section), 7e-11 between the fork's `main` and upstream on ARM, and bitwise agreement on the CI runners. A change of 1e-8 in every value fails them, which `selftest_compare.py` checks in CI together with a 1e-13 change that must pass. An optimisation that reorders sums may need a looser tolerance; the value and the reason belong in its pull request.

## Self-check and determinism

To check the harness itself, upstream was compared with upstream. On the benchmark machine (AMD EPYC Milan, 16 vCPUs, GCC 13.3), two independent smoke runs of upstream at 1, 2, 4, 8 and 16 threads with 3 repetitions each gave median speedups between 0.88 and 1.33 (the smoke runs last 0.06 to 1 s, so a few milliseconds of noise show) and RSS ratios between 0.99 and 1.01. Every field, space-time dump and observable was bitwise identical at the same thread count.

Upstream is deterministic from run to run at a fixed thread count. Across thread counts, `compare.py res res --cross-threads` on the standard tier found every field, output file and observable of every case bitwise identical between 1, 2, 4, 8 and 16 threads. The large tier is bitwise identical between its lowest and highest thread count too; the 1024x1024 run has only one thread count. At the small smoke sizes some cases are not: compared with 1 thread, `asperity_3d` at 64x16 differs at 16 threads (max_rel 5e-14), `bimaterial_3d` at 32x16 at 16 threads (2e-14), `asperity_restart_3d` at 4, 8 and 16 threads (6e-15), and `rate_state_2d` at 128 elements and `viscoelastic_2d` at 32 elements at every thread count above 1 (4e-13 and 7e-14). These are roundoff differences from a different order of operations; their source in upstream has not been tracked down. A candidate that is bitwise equal to upstream at one thread count therefore need not be at another.

## Baseline results

`results/` holds the upstream numbers from the project's benchmark machine (AMD EPYC Milan, 16 vCPUs, GCC 13.3): the full `results.json` of each tier and its summary table, `upstream-standard.md`, `upstream-large.md` and `upstream-xlarge.md`. `results/README.md` says how they were made. On that machine upstream takes from a few seconds (the 2D cases on 16 threads) to more than 15 minutes (`rough_surface_3d` at 1024x1024 on 16 threads) per run. Its output costs little: on one thread `asperity_restart_3d_output` takes about 1.5% longer than `asperity_restart_3d`. As in the other cases, every field, output and observable of the `mode2_*` runs is bitwise identical across the thread counts of a tier.

The fork's results against these baselines are in [../docs/results.md](../docs/results.md), with the tables in [../docs/appendix/measurements.md](../docs/appendix/measurements.md).

## Upstream behaviour found while building the cases

These came up in upstream 64520a3 while porting its programs. Each item says whether this fork changed it; the bugs among them are also in [../docs/appendix/upstream-bugs-and-questions.md](../docs/appendix/upstream-bugs-and-questions.md).

- `examples/007_rough_surfaces/onset_of_sliding.cc` increments `t` in the `for` header and again at the end of the loop body, so it runs half of the requested steps. Its progress printout computes `t % (UInt)(0.01 * nb_time_steps)`, a division by zero below 100 steps. `createSineLoading` assumes a square grid. The fork leaves the example as it is.
- `examples/003_3d_asperity/single_asp_3d.cc` assigns `max_num_threads` inside `#if defined(_OPENMP)`, but nothing declares it. Upstream compiled the examples without `-fopenmp`, so the block compiled away and the 2D phase never ran on one thread as intended. The fork passes the OpenMP flags to every target that links the library, so the unchanged upstream file no longer compiles in an OpenMP build; the fork's copy declares the variable, and its 2D phase now runs on one thread (see [../docs/changes.md](../docs/changes.md#build)).
- `tests/asperity_3d/test_asperity_restart.cc` is registered as "3D fracture with a circular asperity with restart from 2D", but it pauses and restarts a 3D model. Among the tests, only `tests/bima_fract_3d/test_alu_homa3d_restart.cc` restarts 3D from 2D. Unchanged in the fork.
- The model constructor resets `DataRegister::restart_dir` to `restart_files/`, and the destructor clears the global data register, parameters and computers. Two `SpectralModel` objects therefore cannot overlap in time: creating a new model before destroying the old one leaves the new model with an empty register. A program that pauses and restarts in one process has to destroy the old model first and set `restart_dir` after constructing the new one. Unchanged in the fork.
- `RateAndStateLaw::insertCircularGaussianPerturbation` has its default argument `rel_locs = {0.5, 0.5}` in the `.cc` file only, so C++ callers must pass it. Unchanged in the fork.
- `DataDumper` in `_binary` mode called `write` once per value; the fork buffers its output. Both write each value in its own type, so the crack state comes out as 32-bit integers next to float64 fields, and the fork keeps that format.
- `examples/005_friction/mode_II_slip_weakening.cc` launches its seed crack to 0.875 Griffith lengths, below the critical length at its load, so the crack stops when the launch ends (seen at 1024 elements). `mode_II_rate_and_state.cc` reads `input_PMMA.dat`, which is not in the repository, and its loop condition reads `v_25` before setting it. The fork leaves both examples as they are; the `mode2_*` cases work around these (see "Differences from the upstream programs").
- With a uniform load on the periodic interface, the rate-and-state cases have no stiffness against uniform slip, so steady sliding on the velocity-weakening branch goes unstable over the whole interface after about 1 ms of simulated time (16 x nx steps for the 0.5 m domain), whatever perturbation is applied. This is a property of the set-up and holds for both codes.
- With upstream, the 2D cases gain little or nothing from 8 to 16 threads, yet at 16 threads they use 15.6 to 15.9 CPU seconds per second of wall time, so idle OpenMP threads spin. The fork decides for each loop over the interface whether it runs on threads ([../docs/design.md](../docs/design.md#threads)); its 2D timings are in [../docs/appendix/measurements.md](../docs/appendix/measurements.md#the-2d-cases).
