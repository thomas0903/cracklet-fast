# Benchmarks

This directory measures how fast a cRacklet build runs and checks that its results match upstream cRacklet at commit [64520a3](https://gitlab.com/cracklet/cracklet/-/commit/64520a3cec59c8c3db0bd5d5636395d969005c71). The benchmark programs use only the public C++ API of that commit, so the same source builds against upstream and against this fork.

- `cases/`: one program per benchmark case, plus `bench_common.hh` with the shared command line, timing, field dump and observable code
- `run.py`: runs a matrix of case, size, thread count and repetition and writes one `results.json`
- `compare.py`: compares two result sets for speed, memory and numerical agreement
- `build_baseline.sh`: builds upstream at the pinned commit and the cases against it
- `results/`: committed baseline results for upstream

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

Run both and compare:

```sh
python3 benchmarks/run.py --build ../baseline/bench-build --out ../res-upstream --tier standard --label upstream
python3 benchmarks/run.py --build build --out ../res-fork --tier standard --label fork
python3 benchmarks/compare.py ../res-upstream ../res-fork --min-speedup 10
```

On a shared machine, give `run.py` a command that makes each run wait for exclusive use, for example `--exclusive-prefix "flock /path/to/lockfile"`. It is put in front of every timing run; `--shared-prefix` does the same for the untimed field dump runs. The measured time starts only when the prefix command lets the run start: `run.py` runs itself under the prefix and measures the case from inside. If a long run gets interrupted, rerun the same command with `--resume` to keep the successful runs already in the output directory and run only the rest. `--resume` with a higher `--reps` adds repetitions to an existing result directory, for example `--reps 1`, then `--reps 3 --resume`. With a per-run prefix each process holds the machine only while it runs, so other jobs can use it in between.

CI runs the smoke tier of upstream and of the pull request at 1 and at 4 threads and fails when `compare.py --correctness-only` fails (see `.github/workflows/ci.yml`).

`run.py` needs Python 3.8 or newer and nothing else. `compare.py` also needs numpy.

## Cases

All 3D cases take `--nx` and `--nz`, the 2D cases only `--nx`. Each case keeps the physics of the upstream program it comes from; the differences are listed in the comment at the top of each source file.

| case | from upstream | what it exercises |
|---|---|---|
| `asperity_3d` | `tests/asperity_3d/test_asperity.cc` | The headline case. 3D bimaterial interface (two elastic solids with different kernels), coupled linear cohesive law, a tougher circular asperity ahead of a right-propagating crack, regularized Coulomb contact, three energy integrators. |
| `asperity_restart_3d` | `examples/003_3d_asperity/single_asp_3d.cc` and `tests/asperity_3d/test_asperity_restart.cc` | Single-material mode-I fracture towards an asperity. A 2D crack launch (`SimulationDriver::launchCrack`) is paused, a 3D model restarts from the 2D files, runs half of the steps, pauses, and a new 3D model restarts from those 3D files for the second half. Exercises writing and reading restart files in both the 2D-to-3D and the 3D-to-3D form. |
| `bimaterial_3d` | `tests/bima_fract_3d/test_alu_homa3d.cc` | 3D aluminium/Homalite mixed-mode fracture from a centred through crack, cohesive law with contact. |
| `rate_state_3d` | `examples/python/003-mode-III-RAS-3D` | 3D mode-III regularized rate-and-state friction with a Gaussian slip-rate perturbation at step 5. |
| `rough_surface_3d` | `examples/007_rough_surfaces/onset_of_sliding.cc` | The production-run case. 3D onset of sliding over a microcontact map, homogeneous material, `ntim = 0` so every mode keeps its full cut-off history, default beta (0.2), non-uniform shear load ramped over time, driven through `SimulationDriver`, binary space-time dumps every 50 steps. |
| `bimaterial_2d` | `tests/bima_fract/test_bima_fract.cc` | 2D aluminium/Homalite fracture with contact and four integrators including radiated energy. |
| `rate_state_2d` | `tests/friction/test_rate_and_state_PMMA.cc` | 2D mode-III rate-and-state friction along PMMA with a state perturbation at step 5. |
| `viscoelastic_2d` | `tests/cohesive_law_viscoelastic/test_cohesive_viscoelastic.cc` | 2D fracture with the viscoelastic cohesive law under a load ramped every step. |

`asperity_3d` and `rough_surface_3d` matter most. The first is the bimaterial case the project started from. The second is the closest program in the repository to the long production runs that need a cluster node (the JOSS paper ran it with 2^24 points on a 512 GiB node), where memory is what limits the problem size. Its microcontact map `microcontacts_profile.txt` is 512x512; for other grids the case resamples it by nearest neighbour (every other row and column at 256, each value repeated 2x2 at 1024). Its runs always pass `--st-dumps`, so their timing includes the binary dumps a production run writes.

Running a case without arguments uses the size of the upstream program it comes from (128x128 and 400 steps for `rough_surface_3d`, whose upstream program has a fixed 512x512 grid). The full command line is

```
bench_<case> [--nx N] [--nz N] [--steps N] [--out DIR] [--dump] [--log-every N] [--st-dumps]
```

`--st-dumps` is accepted by `rough_surface_3d` only. It writes the two binary space-time files of the upstream example (`ST_Diagram_shear_velocity_jump.cra` and `ST_Diagram_shear_strength.cra`, one full field every 50 steps once the load ramp has started) through `DataDumper`.

`--out` is where cRacklet writes its summary, parameter and restart files. With `--dump` the case also writes, into the same directory, the final fields and the observable time series described below. Without `--dump` nothing beyond cRacklet's own files is written, which is how `run.py` makes its timing runs. The kernel `.dat` files and `microcontacts_profile.txt` are read from the working directory; CMake copies them next to the executables and `run.py` starts every case there.

Every case prints one line at exit with the wall time of its phases, for example `[bench] setup_s=0.12 solve_s=23.3 dump_s=0`. `setup_s` covers model construction and kernel loading, `solve_s` the time loop, `dump_s` the field dump. In `asperity_restart_3d` the 2D phase is reported as `launch_2d_s` and `solve_s` includes both 3D model constructions and the restart file I/O.

## Size tiers

`run.py --tier` picks the sizes. Size labels read `<nx>x<nz>_s<steps>`, with `nz = 1` for 2D.

| case | smoke | standard | large | xlarge |
|---|---|---|---|---|
| `asperity_3d` | 64x16_s100 | 256x64_s600 | 512x128_s600 |  |
| `asperity_restart_3d` | 64x16_s100 | 256x64_s400 |  |  |
| `bimaterial_3d` | 32x16_s100 | 128x128_s400 | 256x256_s400 |  |
| `rate_state_3d` | 32x32_s50 | 128x128_s400 | 256x256_s400 |  |
| `rough_surface_3d` | 32x32_s100 | 256x256_s2000 (1, 4, 16 threads) | 512x512_s2000 (4, 16 threads) | 1024x1024_s1000 (16 threads) |
| `bimaterial_2d` | 512x1_s500 | 2048x1_s3500 |  |  |
| `rate_state_2d` | 128x1_s2000 | 256x1_s20001 |  |  |
| `viscoelastic_2d` | 32x1_s2000 | 512x1_s5000 |  |  |

`smoke` takes a few seconds per run and is meant for CI. `standard` gives the headline numbers, with upstream 1-thread runs of 20 to 50 s on a 16 vCPU AMD EPYC Milan. `large` takes a few minutes per upstream 1-thread run and includes the headline case at 512x128. `xlarge` holds the 1024x1024 production-size run, which needs 22.3 GiB with upstream; run it once with `--reps 1`.

`rough_surface_3d` is sized differently. Its mode histories fill over the first thousands of steps (the mean history length per mode is about 280 steps at any grid size, the longest about 80 n), so short runs understate the steady-state cost per step. Its tier sizes run 2000 steps (1000 at 1024x1024) so that most histories have filled. Upstream peaks at 1.4 GiB at 256x256, 5.6 GiB at 512x512 and 22.3 GiB at 1024x1024, and takes 11.5 minutes at 256x256 on one thread, so these entries run only at the thread counts listed in the table.

Thread counts default to 1, 2, 4, 8 and 16, leaving out counts above the number of usable cores. An entry with its own thread list uses those counts, again capped at the core count and intersected with `--threads` when that is given. `run.py` sets `OMP_NUM_THREADS` for each run and leaves every other OpenMP variable as it finds it (they are recorded in `results.json`).

## What run.py measures and writes

For each case and size, `run.py` first makes one run with `--dump` at the lowest and the highest thread count (`--dump-threads` changes that). These runs give the fields for `compare.py` and show early whether every case works. Then come the timing runs: `--reps` repetitions (default 3) of every case, size and thread count, with the repetitions interleaved so that a slow drift of the machine spreads over all configurations instead of hitting one.

For every run it records the wall time of the whole process from start to exit, peak RSS and CPU time from `os.wait4`, the exit code, the start time (UTC), the 1-minute load average just before the run, and the phase times the case printed. The summary gives min, median and max wall time and the largest peak RSS over the repetitions.

The output directory holds

- `results.json`: machine (CPU model, core counts, memory, OS, kernel), build (compiler and version, build type and flags, whether OpenMP is on, git commit of the cRacklet sources and whether the tree was dirty), the git commit of the harness, the settings, every run, the summary and the list of dumps. It contains no host names and no absolute paths.
- `summary.md`: the median wall time per thread count and the peak RSS of each case and size as a Markdown table.
- `dumps/<case>/<size>/t<threads>/`: `fields/`, `observables.txt` and `case.json` of each dump run, and `st/` with the binary space-time dumps for `rough_surface_3d`.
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

## compare.py

```sh
python3 benchmarks/compare.py BASELINE CANDIDATE [--min-speedup X] [--field-tol X] [--l2-tol X] [--obs-tol X]
                              [--cross-threads] [--skip-field NAME] [--timing-only | --correctness-only]
                              [--markdown FILE] [--json FILE] [--worst N]
```

`BASELINE` and `CANDIDATE` are result directories (or their `results.json`).

Timing is compared for every case, size and thread count present in both sets. The speedup is baseline median wall time divided by candidate median wall time; a "speedup (min)" column uses the fastest repetition instead. The RSS ratio is candidate peak RSS divided by baseline peak RSS, so below 1 means the candidate uses less memory. A pair passes when its speedup is at least `--min-speedup` (default 1.0).

Correctness is compared for every dump present in both sets with the same case, size and thread count. With `--cross-threads` every candidate dump is compared with the baseline dump that used the fewest threads instead, which is how to check that results do not depend on the thread count. For each field, with `a` the baseline and `b` the candidate:

- `max_abs = max |a - b|`
- `max_rel = max |a - b| / max |a|` must not exceed `--field-tol` (default 1e-6)
- `rel_l2 = ||a - b|| / ||a||` must not exceed `--l2-tol` (default 1e-8)

The binary space-time dumps in `st/` are compared the same way, as one float64 array per file, under the name `st/<file>`. For each observable column, `max |a - b| / max |a|` over the rows must not exceed `--obs-tol` (default 1e-6). The rows must have the same steps. A NaN or infinity fails unless the other side has the same value at the same place. `--skip-field` leaves a field out, for example `--skip-field id_crack` when a crack state flipping in one element is acceptable.

The report is Markdown on standard output: a timing table, a correctness table with the worst field and the worst observable of each dump, and a list of the worst offenders over everything. The last line gives the overall result. The exit code is 0 when everything passes and 1 otherwise. `--json` writes the same information as JSON.

The default tolerances sit several orders of magnitude above the roundoff differences upstream shows between thread counts (below 1e-12, see the next section) and far below the differences a changed formula would give. They are a starting point: an optimisation that reorders sums in the convolution may need a looser `--l2-tol`, and the reason belongs in its pull request.

## Self-check and determinism

To check the harness itself, upstream was compared with upstream. On the benchmark machine (AMD EPYC Milan, 16 vCPUs, GCC 13.3), two independent smoke runs of upstream at 1, 2, 4, 8 and 16 threads with 3 repetitions each, compared with `compare.py res-a res-b --min-speedup 0.8`, gave median speedups between 0.88 and 1.33 (the smoke runs last 0.06 to 1 s, so a few milliseconds of noise show) and RSS ratios between 0.99 and 1.01. Every field, space-time dump and observable was bitwise identical at the same thread count.

Upstream is deterministic from run to run at a fixed thread count. Across thread counts, `compare.py res res --cross-threads` on the standard tier found every field, dump and observable of every case bitwise identical between 1, 2, 4, 8 and 16 threads. The large tier is bitwise identical between its lowest and highest thread count too; the 1024x1024 run has only one thread count. At the small smoke sizes some cases are not: compared with 1 thread, `asperity_3d` at 64x16 differs at 16 threads (max_rel 5e-14), `bimaterial_3d` at 32x16 at 16 threads (2e-14), `asperity_restart_3d` at 4, 8 and 16 threads (6e-15), and `rate_state_2d` at 128 elements and `viscoelastic_2d` at 32 elements at every thread count above 1 (4e-13 and 7e-14). These are roundoff differences from a different order of operations; their source in upstream has not been tracked down. A candidate that is bitwise equal to upstream at one thread count therefore need not be at another, and the default tolerances of `compare.py` leave room for this.

## Baseline results

`results/` holds the upstream numbers from the project's benchmark machine (AMD EPYC Milan, 16 vCPUs, GCC 13.3) with the full `results.json` of each tier and its summary table; `results/README.md` says how they were made. In the standard tier, the headline case `asperity_3d` at 256x64 for 600 steps takes 38.9 s on 1 thread and 9.4 s on 16 threads with a peak RSS of 309 MiB, and the production-run case `rough_surface_3d` at 256x256 for 2000 steps takes 687 s on 1 thread and 135 s on 16 threads with a peak RSS of 1458 MiB. In the large tier `asperity_3d` at 512x128 takes 154 s on 1 thread and 38.7 s on 16 threads (1205 MiB), and `rough_surface_3d` at 512x512 takes 898 s on 4 threads and 469 s on 16 threads (5780 MiB). The single xlarge run of `rough_surface_3d` at 1024x1024 for 1000 steps took 938 s on 16 threads with a peak RSS of 22871 MiB.

## Upstream behaviour found while building the cases

These came up while porting the upstream programs. None of them is fixed here; `src/`, `tests/` and `examples/` are unchanged.

- `examples/007_rough_surfaces/onset_of_sliding.cc` increments `t` in the `for` header and again at the end of the loop body, so it runs half of the requested steps. Its progress printout computes `t % (UInt)(0.01 * nb_time_steps)`, a division by zero below 100 steps. `createSineLoading` assumes a square grid.
- `examples/003_3d_asperity/single_asp_3d.cc` assigns `max_num_threads` inside `#if defined(_OPENMP)`, but no header declares it. The block compiles away because `CRACKLET_MULTI_THREADED` adds `-fopenmp` only to the library sources and the link line, not to examples or tests, so the 2D phase never runs on one thread as intended, and compiling the example with `-fopenmp` fails.
- `tests/asperity_3d/test_asperity_restart.cc` is registered as "3D fracture with a circular asperity with restart from 2D", but it pauses and restarts a 3D model. Among the tests, only `tests/bima_fract_3d/test_alu_homa3d_restart.cc` restarts 3D from 2D.
- The model constructor resets `DataRegister::restart_dir` to `restart_files/`, and the destructor clears the global data register, parameters and computers. Two `SpectralModel` objects therefore cannot overlap in time: creating a new model before destroying the old one leaves the new model with an empty register. A program that pauses and restarts in one process has to destroy the old model first and set `restart_dir` after constructing the new one.
- `RateAndStateLaw::insertCircularGaussianPerturbation` has its default argument `rel_locs = {0.5, 0.5}` in the `.cc` file only, so C++ callers must pass it.
- `DataDumper` in `_binary` mode calls `write` once per value.
- The 2D cases gain little or nothing from 8 to 16 threads, yet at 16 threads they use 15.6 to 15.9 CPU seconds per second of wall time, so idle OpenMP threads spin.
