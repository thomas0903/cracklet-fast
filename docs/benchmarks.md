# Benchmarks

How the speed and correctness numbers of the fork are produced, what they mean, and the results against upstream cRacklet `64520a3`. The mechanics (building, running, file formats, every option) are in [../benchmarks/README.md](../benchmarks/README.md) and are not repeated here.

Status, 2 December 2026. The results below are interim: they come from the first official run of the harness on `main` at `de76b0e`, which has the convolution engine (#16) but not the blocked FFTs (#18), the threads for the rest of the step ([#19](https://github.com/thomas0903/cracklet-fast/pull/19), merged since) or [#17](https://github.com/thomas0903/cracklet-fast/pull/17), still in review. The final numbers will come from one more official run after #17 merges and will replace the blocks marked `FINAL-RESULTS`. Statements that depend on #17 carry "[pending #17]".

## Where the targets stand

The goal is at least 10x shorter end-to-end wall time than upstream at every thread count from 1 to 16.

- Interim official run (`main` at `de76b0e`): 8.5x to 10.3x at one thread and 4.5x to 9.8x at 16 threads. The target is met only by `asperity_restart_3d` and its output variant at one thread (10.1x and 10.3x). It is not met by any case at 2, 4, 8 or 16 threads.
- With #17 [pending #17], measured by its author with the harness against the same upstream baseline: at one thread every 3D case passes 10x (10.05x to 12.1x), and the three 2D cases stay below it (8.8x to 9.7x).
- With #19 (merged), measured by its author against `main` with #18 in one session: 0.80 s for `asperity_3d` at 16 threads, against 9.41 s for upstream in the committed baseline (11.8x, computed here across sessions, so not a harness verdict). #17 and #19 have not been measured together.
- The small 2D cases at 16 threads are the furthest from 10x and may not reach it: upstream itself scales there (`viscoelastic_2d` 24.0 s at one thread, 4.9 s at 16), and the fork's runs there already take about a second. #19 does not change them; [#23](https://github.com/thomas0903/cracklet-fast/pull/23) profiled them and stops there, see the next section.

## The 2D cases at 16 threads

Measured on the branch of [#23](https://github.com/thomas0903/cracklet-fast/pull/23), which becomes `main` with that PR, and on `main` just before it; profiles with `perf` at 4000 samples per second, 16 threads, default wait policy, benchmark machine below. The PR's reviewer repeated the profile and came to the same conclusion.

| case | points | step at 16 threads | CPU samples idle in libgomp | what the main thread does |
|---|---|---|---|---|
| `viscoelastic_2d` | 512 | 228 µs before #23, about 150 µs after | 84% before, 74% after | before: the viscoelastic law, serial, 62%, and the engine's in-block pushes 20%; #23 puts the law on threads (solve 1.06 to 0.75 s with #17), what remains is mostly the in-block pushes |
| `rate_state_2d` | 256 | 70 µs | 77% | the engine's in-block pushes 44%, the bookkeeping of the law's parallel region (`single`, barriers) about 15%, jump fields 6% |
| `bimaterial_2d` | 2048 | 280 µs | 72% | the cohesive law, serial at this size, 26%, jump fields 9%, traction assembly 6%, energy integrators 3% |

The reviewer's profiles found 72 to 82% of the samples idle. The engine's in-block push runs serially because its work (a few hundred modes, about 160 multiply-adds each) is below the engine's work threshold for a parallel loop.

What was tried, all bitwise, on 4, 8 and 16 threads under both wait policies: the point loops and the cohesive law on threads at 256 to 2048 points lost under both policies; lowering the engine's work threshold so that the in-block pushes run on threads (an experiment, not a proposed change) gained only on `rate_state_2d` with spinning threads (1.41 to 1.22 s) and lost on the other two cases and with sleeping threads. A step of 70 to 230 µs over a few hundred modes leaves a few microseconds of work per thread and per parallel region, about what starting the region and the barriers at its end cost, so each further region loses.

Against the committed upstream baseline (same machine type, other session), these cases are at about 6.5x, 6.3x and 9.6x at 16 threads and 8.7x to 9.8x at one thread with #17 and #23. Upstream scales well there (`viscoelastic_2d` 24.0 s on one thread, 4.9 s on 16) because its per-step convolution was expensive enough to share; the fork's is not. Getting closer would take the whole step in one parallel region (convolution push, traction assembly, transforms, law and point loops), with the stages separated by barriers instead of regions. The staged public calls (`updateDisplacements`, `fftOnDisplacements`, `computeStress`, `computeInterfaceFields`, `increaseTimeStep`) cannot share a region, so that needs a new entry point for a whole step, which existing programs do not call; the reviewer estimates the gain at 20 to 30% on these cases, not enough for 10x on `viscoelastic_2d` and `rate_state_2d`. The project stops here for these cases.

## The machine

One virtual machine, used for every timing: AMD EPYC Milan, 16 vCPUs (one thread per core, one socket), 30 GiB, AVX2 and FMA (no AVX-512, so the fork runs its `x86-64-v3` sweep clone), Ubuntu 24.04, Linux 6.8, GCC 13.3, FFTW 3.3.10, GSL 2.7.1, transparent huge pages in `madvise` mode. Release builds with OpenMP, upstream's flags (`-O3 -DNDEBUG -DAKANTU_NDEBUG`), plus `-fno-math-errno` for the fork since #15. Timing runs held the machine alone through an exclusive lock; other jobs ran in between. One exception is recorded below.

Measured memory read bandwidth on this machine: 33 GB/s on one thread, 94 GB/s on four, 110 GB/s on 16.

## The cases

Nine cases from eight programs, each a copy of an upstream test or example that takes its grid size and step count from the command line and uses only upstream's public API, so the same source builds against upstream and the fork. [../benchmarks/README.md](../benchmarks/README.md) lists every difference from the upstream programs.

| case | from upstream | stands for | standard tier |
|---|---|---|---|
| `asperity_3d` | `tests/asperity_3d/test_asperity.cc` | The case the project started from: 3D bimaterial interface, cohesive law, an asperity, regularized Coulomb contact. The 10x target was first stated on it. | 256x64, 600 steps |
| `rough_surface_3d` | `examples/007_rough_surfaces/onset_of_sliding.cc` | The production-like case (below) | 256x256, 2000 steps |
| `asperity_restart_3d` | `single_asp_3d.cc`, `test_asperity_restart.cc` | Restart files: a 2D launch, a 2D-to-3D restart, a 3D pause and a 3D-to-3D restart | 256x64, 400 steps |
| `asperity_restart_3d_output` | as above | The same with the example's output files and per-step crack tip search | 256x64, 400 steps |
| `bimaterial_3d` | `tests/bima_fract_3d/test_alu_homa3d.cc` | 3D mixed-mode fracture between aluminium and Homalite | 128x128, 400 steps |
| `rate_state_3d` | `examples/python/003-mode-III-RAS-3D` (ported to C++) | 3D rate and state friction | 128x128, 400 steps |
| `bimaterial_2d` | `tests/bima_fract/test_bima_fract.cc` | 2D bimaterial fracture with contact | 2048 points, 3500 steps |
| `rate_state_2d` | `tests/friction/test_rate_and_state_PMMA.cc` | 2D rate and state friction, a long run | 256 points, 20001 steps |
| `viscoelastic_2d` | `tests/cohesive_law_viscoelastic/test_cohesive_viscoelastic.cc` | 2D viscoelastic cohesive law | 512 points, 5000 steps |

`rough_surface_3d` is the production-like case. The owner said the long runs they rent a cluster node for matter most, and `onset_of_sliding.cc` is the closest program in the repository: homogeneous material, no step count given to the model (so every mode keeps its full cut-off history, the regime where the convolution dominates and memory limits the problem size), $\beta = 0.2$, a cut-off of 100, binary output during the run. The JOSS paper ran it at 4096x4096. Its histories are 96% full at the end of the standard run and the convolution costs 85% of what it costs with full histories, against 64% for `asperity_3d`, whose step count caps the histories. The large and xlarge tiers run it at 512x512 and 1024x1024.

## What the numbers mean

- Speedup is the wall time of the whole process, from start to exit (set-up, kernel loading, the time loop and output included), of upstream divided by that of the fork, both medians over the repetitions: three, and five at 16 threads. `compare.py` also reports a speedup from the fastest repetitions.
- Upstream was timed on the same machine with the same compiler and settings, from the same benchmark sources. The committed upstream baseline (`benchmarks/results/`) was measured in sessions on 1 December; the interim fork run was measured on 2 December, so `compare.py` labels its timing verdict "different sessions". A verdict from one session would mean timing upstream again next to the fork; upstream's `rough_surface_3d` runs take 2 to 15 minutes each.
- Two sources give slightly different upstream times for the headline case: the project baseline measured with a timing script on 1 December (256x64, 600 steps: 37.6 s at one thread, 9.33 s at 16) and the harness baseline (38.86 s and 9.41 s). Pull request texts that quote 37.6 s use the first; this page uses the second.
- Peak RSS is the largest resident set of the process over the repetitions, from `os.wait4`.

## Correctness tolerances and measured differences

For every case `compare.py` compares the final fields (displacements, velocities, tractions, strengths, crack state, state variable), the binary output files of the cases that write them, and a time series of observables (crack tip position, energies, probe values, maximum velocity jumps) with upstream's. A field passes when its largest difference is at most 1e-9 of the field's largest magnitude and its relative L2 difference at most 1e-10; an observable column passes at 1e-9 of its largest magnitude. Any NaN or infinity fails. The tolerances are about three orders of magnitude above the differences measured between upstream runs at different thread counts on small grids (up to 6e-13), and a 1e-8 change in every value fails them (`selftest_compare.py`, in CI).

Interim measured differences, `main` at `de76b0e` against upstream, same at one and at 16 threads:

| case | worst field | largest difference / field maximum | relative L2 | worst observable |
|---|---|---:|---:|---:|
| `asperity_3d` | top velocities | 8.06e-14 | 8.11e-14 | 2.03e-14 |
| `asperity_restart_3d` | bottom velocities | 4.79e-14 | 6.41e-14 | 1.84e-14 |
| `asperity_restart_3d_output` | normal velocity jump output file | 5.73e-14 | 5.43e-14 | 1.84e-14 |
| `bimaterial_3d` | top velocities | 1.07e-13 | 7.13e-14 | 4.56e-15 |
| `rate_state_3d` | bottom velocities | 5.98e-14 | 9.53e-15 | 1.61e-14 |
| `rough_surface_3d` | top velocities | 2.61e-13 | 1.12e-13 | 1.62e-14 |
| `bimaterial_2d` | top velocities | 4.63e-13 | 4.05e-13 | 3.93e-14 |
| `rate_state_2d` | bottom velocities | 1.31e-12 | 3.96e-13 | 7.03e-13 |
| `viscoelastic_2d` | bottom velocities | 5.34e-13 | 1.46e-13 | 9.48e-14 |

Every field and observable passes. The crack state (`id_crack`) is identical in every case. The verdict line of that comparison reads "correctness: FAIL" for a reason unrelated to the values: the upstream baseline has field dumps at 2, 4 and 8 threads and the fork run dumped only at 1 and 16, and `compare.py` counts a missing dump as a failure. The final run has to dump at every thread count (`--dump-threads all`) or compare with `--threads 1,16`. #17 and #19 are each bitwise identical on every harness field to the `main` they started from [pending #17].

## Results, standard tier

Upstream baseline (committed, `benchmarks/results/upstream-standard.md`), median wall time:

| case | 1 thread | 2 threads | 4 threads | 8 threads | 16 threads | peak RSS |
|---|---:|---:|---:|---:|---:|---:|
| `asperity_3d` | 38.86 s | 23.54 s | 15.15 s | 10.78 s | 9.41 s | 309 MiB |
| `asperity_restart_3d` | 46.23 s | 28.36 s | 18.11 s | 13.00 s | 10.80 s | 376 MiB |
| `asperity_restart_3d_output` | 46.92 s | | 18.32 s | | 10.69 s | 376 MiB |
| `bimaterial_3d` | 23.57 s | 14.59 s | 9.79 s | 7.43 s | 6.68 s | 289 MiB |
| `rate_state_3d` | 34.60 s | 21.82 s | 14.31 s | 11.09 s | 9.97 s | 481 MiB |
| `rough_surface_3d` | 687.48 s | | 238.53 s | | 133.97 s | 1458 MiB |
| `bimaterial_2d` | 37.78 s | 22.21 s | 13.58 s | 9.77 s | 9.63 s | 99 MiB |
| `rate_state_2d` | 33.59 s | 23.73 s | 15.29 s | 10.85 s | 8.88 s | 25 MiB |
| `viscoelastic_2d` | 23.97 s | 14.76 s | 9.75 s | 6.21 s | 4.89 s | 73 MiB |

<!-- FINAL-RESULTS:standard -->
Fork, median wall time and speedup over the upstream baseline above. Interim: `main` at `de76b0e`, before #17, #18 and #19; official harness run of 2 December 2026, 02:24 to 03:23 UTC; a different session from the baseline.

| case | size | 1 thread | 2 threads | 4 threads | 8 threads | 16 threads | peak RSS MiB, upstream / fork |
|---|---|---|---|---|---|---|---|
| `asperity_3d` | 256x64, 600 steps | 4.26 s, 9.1x | 2.51 s, 9.4x | 2.18 s, 7.0x | 1.72 s, 6.3x | 1.54 s, 6.1x | 309 / 249 |
| `asperity_restart_3d` | 256x64, 400 steps | 4.57 s, 10.1x | 3.02 s, 9.4x | 2.34 s, 7.8x | 1.87 s, 7.0x | 1.70 s, 6.4x | 376 / 274 |
| `asperity_restart_3d_output` | 256x64, 400 steps | 4.58 s, 10.3x | | 2.38 s, 7.7x | | 1.70 s, 6.3x | 376 / 274 |
| `bimaterial_3d` | 128x128, 400 steps | 2.57 s, 9.2x | 1.73 s, 8.4x | 1.53 s, 6.4x | 1.28 s, 5.8x | 1.12 s, 6.0x | 289 / 220 |
| `rate_state_3d` | 128x128, 400 steps | 4.01 s, 8.6x | 2.51 s, 8.7x | 1.68 s, 8.5x | 1.26 s, 8.8x | 1.01 s, 9.8x | 481 / 332 |
| `rough_surface_3d` | 256x256, 2000 steps | 73.10 s, 9.4x | | 31.57 s, 7.6x | | 22.96 s, 5.8x | 1458 / 1027 |
| `bimaterial_2d` | 2048, 3500 steps | 4.06 s, 9.3x | 2.64 s, 8.4x | 1.67 s, 8.1x | 1.25 s, 7.8x | 1.01 s, 9.6x | 99 / 101 |
| `rate_state_2d` | 256, 20001 steps | 3.95 s, 8.5x | 2.75 s, 8.6x | 2.11 s, 7.2x | 1.65 s, 6.6x | 1.53 s, 5.8x | 25 / 22 |
| `viscoelastic_2d` | 512, 5000 steps | 2.76 s, 8.7x | 1.89 s, 7.8x | 1.43 s, 6.8x | 1.20 s, 5.2x | 1.09 s, 4.5x | 73 / 64 |

Targets in this run: 10x is met at one thread by `asperity_restart_3d` (10.1x) and `asperity_restart_3d_output` (10.3x) only, and at no other thread count by any case.

Two jobs of another agent ran outside the lock at about 02:50 to 02:54 UTC and slowed some repetitions: `rough_surface_3d` at 16 threads (one repetition 56.7 s) and `bimaterial_2d` at 8 and 16 threads. Those 16-thread numbers are therefore pessimistic. For `rough_surface_3d` at 16 threads, #19's same-session run of `main` with #18 took 15.8 s; part of the difference to 22.96 s is #18 (a 256x256 plane is large enough for the blocked FFTs), part the disturbance, and the split was not measured.
<!-- /FINAL-RESULTS:standard -->

## Results, large tier

Upstream baseline (committed, `benchmarks/results/upstream-large.md`, three repetitions; xlarge measured once):

| case | 1 thread | 2 threads | 4 threads | 8 threads | 16 threads | peak RSS |
|---|---:|---:|---:|---:|---:|---:|
| `asperity_3d` 512x128, 600 steps | 154.29 s | 91.54 s | 58.64 s | 42.57 s | 38.70 s | 1205 MiB |
| `bimaterial_3d` 256x256, 400 steps | 94.07 s | 56.81 s | 37.34 s | 28.16 s | 25.69 s | 1124 MiB |
| `rate_state_3d` 256x256, 400 steps | 138.44 s | 82.48 s | 54.68 s | 41.74 s | 38.66 s | 1886 MiB |
| `rough_surface_3d` 512x512, 2000 steps | | | 897.98 s | | 468.54 s | 5780 MiB |
| `rough_surface_3d` 1024x1024, 1000 steps (xlarge) | | | | | 938.22 s | 22871 MiB |

<!-- FINAL-RESULTS:large -->
Fork: not measured with the harness yet. Interim, no official large-tier run of the fork exists.
<!-- /FINAL-RESULTS:large -->

## Other measurements, not from an official run

These come from pull request texts. They used other sessions, other code states or other programs, and they are listed here only as orientation until the final run.

| what | upstream | fork | code state | source |
|---|---|---|---|---|
| `asperity_3d` 256x64, 1 thread, harness | 38.86 s | 3.44 s (11.3x) | #17 head `c437ef2` | #17 [pending #17] |
| `rough_surface_3d` 256x256, 1 thread, harness | 687.48 s | 58.74 s (11.7x) | #17 head | #17 [pending #17] |
| `asperity_restart_3d` 256x64, 1 thread, harness | 46.23 s | 3.85 s (12.0x) | #17 head | #17 [pending #17] |
| `bimaterial_3d` 128x128, 1 thread, harness | 23.57 s | 2.08 s (11.3x) | #17 head | #17 [pending #17] |
| `rate_state_3d` 128x128, 1 thread, harness | 34.60 s | 3.44 s (10.05x) | #17 head | #17 [pending #17] |
| `bimaterial_2d`, `rate_state_2d`, `viscoelastic_2d`, 1 thread, harness | 37.78 s, 33.59 s, 23.97 s | 3.89 s (9.7x), 3.84 s (8.8x), 2.65 s (9.1x) | #17 head | #17 [pending #17] |
| `asperity_3d` 256x64, 16 threads, harness | 9.41 s (baseline) | 0.80 s | #19 head with #18, without #17 | #19 |
| `bimaterial_3d` 128x128, 16 threads, harness | 6.68 s (baseline) | 0.55 s | #19 head | #19 |
| `rough_surface_3d` 256x256, 16 threads, harness | 133.97 s (baseline) | 9.6 s | #19 head | #19 |
| `onset_of_sliding` 512x512, 800 requested steps (400 solver steps), 16 threads | 101.2 s | 12.6 s (8.0x) | #16 as merged | #16 |
| same, 16 threads | 101.2 s | 11.8 s | #17 with $B = 16$, before the fused sweep | #17 [pending #17] |
| same, peak RSS | 5.80 GB | 4.14 GB (#16), 4.34 GB (#17) | | #16, #17 |

The 16-thread speedups for #19 are not given in the table because the upstream baseline and the fork were timed in different sessions; dividing the numbers gives 11.8x (`asperity_3d`), 12.1x (`bimaterial_3d`) and 14.0x (`rough_surface_3d`).

## Reproducing the numbers

1. Build the fork with `-DCRACKLET_BENCHMARKS=ON` and upstream with `benchmarks/build_baseline.sh` (Release, OpenMP, the same compiler).
2. Time both with `benchmarks/run.py --tier standard` (and `--tier large`) on an otherwise idle machine, ideally in one session (`--session`), with an exclusive lock in front of each run if the machine is shared (`--exclusive-prefix`).
3. Compare with `benchmarks/compare.py <upstream results> <fork results> --min-speedup 10`.

On a different machine the absolute times will differ; the speedups are what the comparison is about, and they hold only for upstream and the fork timed on the same machine.
