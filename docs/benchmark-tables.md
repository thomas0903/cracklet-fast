# Benchmark tables

Reference material for people who want to check the numbers. [benchmarks.md](benchmarks.md) explains the method, what the cases stand for and what the results mean, with figures; this page holds every table behind them. The figures are drawn from the data files in [figures/data/](figures/data/), which hold the same medians as the tables below.

All timings are wall time of the whole process, medians over the repetitions, from the 16-core AMD EPYC Milan benchmark machine unless a section names another machine. An asterisk marks a speedup below 10x.

## Contents

1. [Measured differences against upstream](#measured-differences-against-upstream)
2. [Results, standard tier](#results-standard-tier)
3. [Results, large and xlarge tiers](#results-large-and-xlarge-tiers)
4. [Drift: upstream timed again](#drift-upstream-timed-again)
5. [The production cases, measured in #26](#the-production-cases-measured-in-26)
6. [Intel Ice Lake](#intel-ice-lake)
7. [16 to 64 threads on a 96-core server](#16-to-64-threads-on-a-96-core-server)
8. [Memory per grid point and at 4096x4096](#memory-per-grid-point-and-at-4096x4096)
9. [The 2D cases at 16 threads: profiles](#the-2d-cases-at-16-threads-profiles)
10. [Earlier official runs](#earlier-official-runs)

## Measured differences against upstream

The tolerances are in [benchmarks.md](benchmarks.md#correctness-tolerances-and-measured-differences).

Measured differences of `main` at `23fa345` against upstream in the final run, identical at every thread count of a case and size. They are also bitwise the differences of the second official run and of #26, because every pull request merged after `1381ccb` gave results bitwise identical to the `main` it started from:

| case | worst field | largest difference / field maximum | relative L2 | worst observable |
|---|---|---:|---:|---:|
| `mode2_slip_weakening_3d` | interface tractions at 256x256; bottom velocities at 512x512 and 1024x1024 | 2.25e-14 at 256x256, 1.07e-14 at 512x512, 3.43e-14 at 1024x1024 | 4.65e-15 | 1.87e-14 |
| `mode2_rate_state_3d` | bottom velocities | 4.77e-13 at 256x256, 1.01e-13 at 512x512, 9.67e-14 at 1024x1024 | 2.92e-14 | 5.77e-14 |
| `rough_surface_3d` | top velocities; interface tractions at 1024x1024 | 2.61e-13 at 256x256, 1.64e-13 at 512x512, 4.81e-14 at 1024x1024 | 1.12e-13 | 1.62e-14 |
| `mode2_slip_weakening_2d` | interface tractions | 4.11e-14 | 3.27e-14 | 2.05e-14 |
| `mode2_rate_state_2d` | bottom velocities | 4.17e-12 | 1.68e-12 | 3.21e-12 |
| `asperity_3d` | top velocities | 8.06e-14 at 256x64, 4.85e-13 at 512x128 | 8.11e-14 | 2.03e-14 |
| `asperity_restart_3d` | bottom velocities | 4.79e-14 | 6.41e-14 | 1.84e-14 |
| `asperity_restart_3d_output` | normal velocity jump output file | 5.73e-14 | 5.43e-14 | 1.84e-14 |
| `bimaterial_3d` | top velocities | 1.07e-13 at 128x128, 4.72e-14 at 256x256 | 7.13e-14 | 4.56e-15 |
| `rate_state_3d` | bottom velocities | 5.98e-14 at 128x128, 8.8e-14 at 256x256 | 9.53e-15 | 1.61e-14 |
| `bimaterial_2d` | top velocities | 4.63e-13 | 4.05e-13 | 3.93e-14 |
| `rate_state_2d` | bottom velocities | 1.31e-12 | 3.96e-13 | 7.03e-13 |
| `viscoelastic_2d` | bottom velocities | 5.34e-13 | 1.46e-13 | 9.48e-14 |

Relative L2 and observable columns are those of the standard size. The crack state is identical in every case; #26 counted the elements whose crack state differs in every slip-weakening dump, including 1024x1024, and found none.

## Results, standard tier

Upstream baseline (committed, `benchmarks/results/upstream-standard.md`), median wall time:

| case | 1 thread | 2 threads | 4 threads | 8 threads | 16 threads | peak RSS |
|---|---:|---:|---:|---:|---:|---:|
| `mode2_slip_weakening_3d` 256x256, 1000 steps | 318.80 s | 183.65 s | 112.79 s | 79.47 s | 69.37 s | 1448 MiB |
| `mode2_rate_state_3d` 256x256, 1000 steps | 331.25 s | 189.82 s | 118.69 s | 85.73 s | 73.32 s | 1448 MiB |
| `rough_surface_3d` 256x256, 2000 steps | 687.48 s | | 238.53 s | | 133.97 s | 1458 MiB |
| `mode2_slip_weakening_2d` 1024, 5000 steps | 31.10 s | 18.69 s | 11.92 s | 8.81 s | 6.92 s | 82 MiB |
| `mode2_rate_state_2d` 512, 20 000 steps | 75.27 s | 45.74 s | 31.44 s | 19.94 s | 15.59 s | 45 MiB |
| `asperity_3d` 256x64, 600 steps | 38.86 s | 23.54 s | 15.15 s | 10.78 s | 9.41 s | 309 MiB |
| `asperity_restart_3d` 256x64, 400 steps | 46.23 s | 28.36 s | 18.11 s | 13.00 s | 10.80 s | 376 MiB |
| `asperity_restart_3d_output` 256x64, 400 steps | 46.92 s | | 18.32 s | | 10.69 s | 376 MiB |
| `bimaterial_3d` 128x128, 400 steps | 23.57 s | 14.59 s | 9.79 s | 7.43 s | 6.68 s | 289 MiB |
| `rate_state_3d` 128x128, 400 steps | 34.60 s | 21.82 s | 14.31 s | 11.09 s | 9.97 s | 481 MiB |
| `bimaterial_2d` 2048, 3500 steps | 37.78 s | 22.21 s | 13.58 s | 9.77 s | 9.63 s | 99 MiB |
| `rate_state_2d` 256, 20001 steps | 33.59 s | 23.73 s | 15.29 s | 10.85 s | 8.88 s | 25 MiB |
| `viscoelastic_2d` 512, 5000 steps | 23.97 s | 14.76 s | 9.75 s | 6.21 s | 4.89 s | 73 MiB |

Fork, final official run of `main` at `23fa345` on the benchmark machine with nothing else running, 2 December 2026 from 18:18 UTC: median wall time and speedup over the committed upstream baseline above, three repetitions and five at 16 threads. An asterisk marks a speedup below 10x. "Last fifth" is the speedup of the last fifth of the steps, for the production cases.

| case | size | 1 thread | 2 threads | 4 threads | 8 threads | 16 threads | last fifth, 1 / 2 / 4 / 8 / 16 | peak RSS MiB, upstream / fork |
|---|---|---|---|---|---|---|---|---|
| `mode2_slip_weakening_3d` | 256x256, 1000 steps | 25.45 s, 12.53x | 14.53 s, 12.64x | 7.70 s, 14.65x | 4.52 s, 17.57x | 3.15 s, 22.03x | 12.88x / 13.74x / 14.55x / 16.29x / 20.65x | 1448 / 1076 |
| `mode2_rate_state_3d` | 256x256, 1000 steps | 29.37 s, 11.28x | 15.81 s, 12.01x | 8.84 s, 13.42x | 5.28 s, 16.25x | 3.75 s, 19.56x | 12.18x / 12.79x / 14.39x / 16.44x / 19.82x | 1448 / 1076 |
| `rough_surface_3d` | 256x256, 2000 steps | 55.80 s, 12.32x |  | 16.60 s, 14.37x |  | 6.76 s, 19.83x |  | 1458 / 1077 |
| `mode2_slip_weakening_2d` | 1024, 5000 steps | 2.36 s, 13.18x | 1.64 s, 11.42x | 1.48 s, 8.07x * | 1.17 s, 7.56x * | 0.98 s, 7.05x * | 13.68x / 12.03x / 8.56x / 7.58x / 7.34x | 82 / 72 |
| `mode2_rate_state_2d` | 512, 20 000 steps | 4.66 s, 16.14x | 3.81 s, 12.02x | 3.27 s, 9.61x * | 2.80 s, 7.13x * | 2.39 s, 6.51x * | 18.76x / 13.63x / 10.70x / 7.62x / 6.73x | 45 / 39 |
| `asperity_3d` | 256x64, 600 steps | 3.01 s, 12.89x | 1.89 s, 12.46x | 1.28 s, 11.83x | 0.96 s, 11.18x | 0.77 s, 12.15x |  | 309 / 262 |
| `asperity_restart_3d` | 256x64, 400 steps | 3.63 s, 12.74x | 2.30 s, 12.31x | 1.61 s, 11.22x | 1.31 s, 9.95x * | 1.11 s, 9.69x * |  | 376 / 286 |
| `asperity_restart_3d_output` | 256x64, 400 steps | 3.69 s, 12.72x |  | 1.65 s, 11.07x |  | 1.13 s, 9.44x * |  | 376 / 286 |
| `bimaterial_3d` | 128x128, 400 steps | 2.05 s, 11.49x | 1.26 s, 11.60x | 0.90 s, 10.83x | 0.64 s, 11.59x | 0.52 s, 12.79x |  | 289 / 233 |
| `rate_state_3d` | 128x128, 400 steps | 3.02 s, 11.45x | 1.70 s, 12.80x | 1.11 s, 12.93x | 0.73 s, 15.14x | 0.56 s, 17.78x |  | 481 / 345 |
| `bimaterial_2d` | 2048, 3500 steps | 3.27 s, 11.54x | 2.03 s, 10.96x | 1.47 s, 9.26x * | 1.16 s, 8.41x * | 0.96 s, 10.00x |  | 99 / 101 |
| `rate_state_2d` | 256, 20 001 steps | 2.80 s, 11.98x | 2.23 s, 10.63x | 1.80 s, 8.51x * | 1.46 s, 7.42x * | 1.33 s, 6.66x * |  | 25 / 22 |
| `viscoelastic_2d` | 512, 5000 steps | 2.50 s, 9.59x * | 1.68 s, 8.80x * | 1.20 s, 8.14x * | 0.87 s, 7.16x * | 0.69 s, 7.14x * |  | 73 / 64 |

`compare.py` verdict: correctness PASS on every case at every thread count, timing FAIL on the 19 rows marked, and "different sessions", because the upstream baseline was recorded on 1 and 2 December on the same machine; the next section but one gives upstream timed again in the final session. The field differences are bitwise those of the table under [Correctness tolerances and measured differences](#measured-differences-against-upstream), identical at every thread count of a case; for the two production 2D cases the worst are `mode2_rate_state_2d` bottom velocities 4.17e-12 (relative L2 1.68e-12, worst observable 3.21e-12) and `mode2_slip_weakening_2d` interface tractions 4.11e-14 (3.27e-14, 2.05e-14). Two of the rows below 10x pass when computed from the fastest repetitions (`asperity_restart_3d` at 8 threads 10.20x, `asperity_restart_3d_output` at 16 threads 10.02x).

## Results, large and xlarge tiers

Upstream baseline (committed, `benchmarks/results/upstream-large.md` and `upstream-xlarge.md`; three repetitions, xlarge once):

| case | 1 thread | 2 threads | 4 threads | 8 threads | 16 threads | peak RSS |
|---|---:|---:|---:|---:|---:|---:|
| `mode2_slip_weakening_3d` 512x512, 500 steps | | | 194.00 s | | 129.04 s | 5688 MiB |
| `mode2_rate_state_3d` 512x512, 500 steps | | | 206.08 s | | 140.72 s | 5687 MiB |
| `rough_surface_3d` 512x512, 2000 steps | | | 897.98 s | | 468.54 s | 5780 MiB |
| `asperity_3d` 512x128, 600 steps | 154.29 s | 91.54 s | 58.64 s | 42.57 s | 38.70 s | 1205 MiB |
| `bimaterial_3d` 256x256, 400 steps | 94.07 s | 56.81 s | 37.34 s | 28.16 s | 25.69 s | 1124 MiB |
| `rate_state_3d` 256x256, 400 steps | 138.44 s | 82.48 s | 54.68 s | 41.74 s | 38.66 s | 1886 MiB |
| xlarge: `mode2_slip_weakening_3d` 1024x1024, 400 steps | | | | | 404.26 s | 22609 MiB |
| xlarge: `mode2_rate_state_3d` 1024x1024, 400 steps | | | | | 442.18 s | 22605 MiB |
| xlarge: `rough_surface_3d` 1024x1024, 1000 steps | | | | | 938.22 s | 22871 MiB |

Fork, large tier of the final official run of `main` at `23fa345`, three repetitions, field dumps at the lowest and highest thread count:

| case | size | 1 thread | 2 threads | 4 threads | 8 threads | 16 threads | last fifth | peak RSS MiB, upstream / fork |
|---|---|---|---|---|---|---|---|---|
| `mode2_slip_weakening_3d` | 512x512, 500 steps |  |  | 17.05 s, 11.38x |  | 7.59 s, 17.00x | 11.02x at 4, 15.35x at 16 | 5688 / 4241 |
| `mode2_rate_state_3d` | 512x512, 500 steps |  |  | 20.25 s, 10.18x |  | 9.20 s, 15.29x | 10.77x at 4, 15.39x at 16 | 5687 / 4247 |
| `rough_surface_3d` | 512x512, 2000 steps |  |  | 75.59 s, 11.88x |  | 32.83 s, 14.27x |  | 5780 / 4253 |
| `asperity_3d` | 512x128, 600 steps | 15.54 s, 9.93x * | 8.89 s, 10.30x | 4.93 s, 11.90x | 3.10 s, 13.71x | 2.18 s, 17.74x |  | 1205 / 1010 |
| `bimaterial_3d` | 256x256, 400 steps | 9.48 s, 9.92x * | 5.39 s, 10.54x | 3.06 s, 12.19x | 1.85 s, 15.25x | 1.38 s, 18.63x |  | 1124 / 894 |
| `rate_state_3d` | 256x256, 400 steps | 13.11 s, 10.56x | 7.14 s, 11.55x | 4.00 s, 13.66x | 2.29 s, 18.26x | 1.59 s, 24.37x |  | 1886 / 1342 |

`compare.py` verdict: correctness PASS (worst field 4.85e-13 of its maximum, `asperity_3d` 512x128 top velocities), timing FAIL on the two one-thread rows marked, "different sessions". Both are within 1% of 10x and pass when computed from the fastest repetitions (`asperity_3d` 10.28x, `bimaterial_3d` 10.04x).

Fork, xlarge tier of the final official run, one run per case:

| case | size | 16 threads | last fifth | peak RSS MiB, upstream / fork |
|---|---|---|---|---|
| `mode2_slip_weakening_3d` | 1024x1024, 400 steps | 23.87 s, 16.94x | 15.67x | 22609 / 16855 |
| `mode2_rate_state_3d` | 1024x1024, 400 steps | 28.93 s, 15.29x | 16.95x | 22605 / 16881 |
| `rough_surface_3d` | 1024x1024, 1000 steps | 64.68 s, 14.50x |  | 22871 / 16884 |

`compare.py` verdict: timing PASS ("different sessions"), correctness PASS (worst field 4.81e-14, `rough_surface_3d` interface tractions).

At 16 threads the 3D production speedup fell from 256x256 to 512x512 and stayed level at 1024x1024: slip weakening 22.03x, 17.00x and 16.94x (last fifth 20.65x, 15.35x, 15.67x), rate and state 19.56x, 15.29x and 15.29x (last fifth 19.82x, 15.39x, 16.95x). #26 measured why the speedup falls with the grid: upstream's time per point and step stays flat (1.18, 1.12 and 1.13 µs over the last fifth of slip weakening at 16 threads), while the fork's grows (0.051, 0.068 and 0.077 µs). At 1024x1024 the fork spent 29% of its samples in the engine's lane completion and 22% in the sweep, the work that touches every mode on every step. The speedup at 4096x4096 may therefore be lower than at 1024x1024; only a run on a large node can say.

## Drift: upstream timed again

The committed upstream baseline is from 1 and 2 December. A virtual machine can drift between sessions (other tenants, host changes), so the final session timed upstream once more on the headline rows: `asperity_3d`, `rough_surface_3d`, `mode2_slip_weakening_3d` and `mode2_rate_state_3d` at the standard size, at 1 and 16 threads, one repetition each. A ratio near 1 means the speedups above, computed against the committed baseline, hold for the final session.

| case | size | threads | committed baseline | final session | final / baseline |
|---|---|---:|---:|---:|---:|
| `asperity_3d` | 256x64, 600 steps | 1 | 38.86 s | 37.92 s | 0.98 |
| | | 16 | 9.41 s | 10.19 s | 1.08 |
| `rough_surface_3d` | 256x256, 2000 steps | 1 | 687.48 s | 700.97 s | 1.02 |
| | | 16 | 133.97 s | 148.47 s | 1.11 |
| `mode2_slip_weakening_3d` | 256x256, 1000 steps | 1 | 318.80 s | 318.02 s | 1.00 |
| | | 16 | 69.37 s | 71.84 s | 1.04 |
| `mode2_rate_state_3d` | 256x256, 1000 steps | 1 | 331.25 s | 327.13 s | 0.99 |
| | | 16 | 73.32 s | 77.42 s | 1.06 |

Upstream, one timed run per row, 19:00 to 19:56 UTC, same machine and build as the baseline. At one thread upstream was within 2% of the baseline. At 16 threads it was 4 to 11% slower in the final session, so the speedups above, computed against the committed baseline, are if anything on the low side at 16 threads. One run per row supports no more than that.

## The production cases, measured in #26

#26 timed upstream and the fork in one session (`production-cases`) on the benchmark machine, every run holding the machine alone: upstream `64520a3` against the fork at `c075251`, which is `main` at `b0c427e` (with #24 and #27) plus the branch. `main` at `23fa345` differs from it in the source only by #30, which gives the same bits with the same default. Median wall time over 3 repetitions (5 at 16 threads in the standard tier, one in the xlarge tier); "last fifth" is the wall time of the last fifth of the steps.

| case | size | threads | upstream | fork | speedup | speedup, last fifth | peak RSS MiB, upstream / fork |
|---|---|---:|---:|---:|---:|---:|---:|
| `mode2_slip_weakening_3d` | 256x256, 1000 steps | 1 | 318.8 s | 26.10 s | 12.2x | 12.7x | 1447 / 1076 |
| | | 2 | 183.6 s | 14.06 s | 13.1x | 13.5x | 1447 / 1075 |
| | | 4 | 112.8 s | 7.66 s | 14.7x | 14.6x | 1447 / 1075 |
| | | 8 | 79.5 s | 4.54 s | 17.5x | 16.3x | 1448 / 1075 |
| | | 16 | 69.4 s | 2.91 s | 23.8x | 23.0x | 1448 / 1075 |
| `mode2_rate_state_3d` | 256x256, 1000 steps | 1 | 331.3 s | 29.48 s | 11.2x | 12.2x | 1447 / 1076 |
| | | 2 | 189.8 s | 15.91 s | 11.9x | 12.7x | 1447 / 1076 |
| | | 4 | 118.7 s | 8.80 s | 13.5x | 13.9x | 1448 / 1076 |
| | | 8 | 85.7 s | 5.35 s | 16.0x | 16.4x | 1447 / 1076 |
| | | 16 | 73.3 s | 3.61 s | 20.3x | 20.3x | 1447 / 1076 |
| `mode2_slip_weakening_3d` | 512x512, 500 steps | 4 | 194.0 s | 16.80 s | 11.5x | 11.4x | 5688 / 4241 |
| | | 16 | 129.0 s | 6.91 s | 18.7x | 16.6x | 5688 / 4240 |
| `mode2_rate_state_3d` | 512x512, 500 steps | 4 | 206.1 s | 20.33 s | 10.1x | 10.7x | 5687 / 4247 |
| | | 16 | 140.7 s | 8.55 s | 16.5x | 16.8x | 5687 / 4247 |
| `mode2_slip_weakening_3d` | 1024x1024, 400 steps | 16 | 404.3 s | 25.81 s | 15.7x | 14.6x | 22609 / 16855 |
| `mode2_rate_state_3d` | 1024x1024, 400 steps | 16 | 442.2 s | 30.61 s | 14.4x | 15.7x | 22605 / 16881 |
| `mode2_slip_weakening_2d` | 1024, 5000 steps | 1 | 31.1 s | 2.34 s | 13.3x | 13.8x | 82 / 72 |
| | | 2 | 18.7 s | 1.74 s | 10.8x | 11.8x | 82 / 72 |
| | | 4 | 11.9 s | 1.38 s | 8.7x | 9.2x | 82 / 72 |
| | | 8 | 8.8 s | 1.08 s | 8.2x | 8.3x | 82 / 72 |
| | | 16 | 6.9 s | 1.04 s | 6.7x | 7.0x | 82 / 71 |
| `mode2_rate_state_2d` | 512, 20 000 steps | 1 | 75.3 s | 4.62 s | 16.3x | 19.0x | 45 / 39 |
| | | 2 | 45.7 s | 3.89 s | 11.8x | 13.7x | 45 / 39 |
| | | 4 | 31.4 s | 2.95 s | 10.7x | 11.0x | 45 / 39 |
| | | 8 | 19.9 s | 2.69 s | 7.4x | 7.9x | 45 / 38 |
| | | 16 | 15.6 s | 2.50 s | 6.2x | 6.3x | 45 / 38 |

Every 3D row passes 10x, whole run and last fifth. The 2D rows below 10x are slip weakening at 4, 8 and 16 threads and rate and state at 8 and 16. Before #24 the rate-and-state rows at one thread were below 10x as well (9.8x in 3D, 9.5x in 2D): the law took about 7.5 s of a 33.9 s fork run against about 10 s of a 332 s upstream run, so it was only 1.3x faster while the convolution was about 15x faster. Skipping the two convolutions of the normal displacement lifted them to 11.2x and 16.3x. The review of #26 re-timed upstream in its own session and found 12.3x and 21.0x for 3D slip weakening at 1 and 16 threads, 11.1x and 19.7x for rate and state, and 6.5x for 2D slip weakening at 16 threads.

## Intel Ice Lake

The maintainers' nodes have Intel Xeon Platinum 8360Y (Ice Lake server, AVX-512). The benchmark machine is an AMD EPYC Milan without AVX-512, so on 2 December the project rented a 4-core Intel Ice Lake cloud machine (Xeon Platinum 8375C, 8 hardware threads, 32 GB, Ubuntu 24.04, GCC 13.3) for about 6.4 hours.

The AVX-512 clone. Until [#27](https://github.com/thomas0903/cracklet-fast/pull/27) the sweep was compiled three times, for baseline x86-64, AVX2 (`x86-64-v3`) and AVX-512 (`x86-64-v4`), and the Ice Lake nodes would have run the AVX-512 clone, which no machine of the project had executed. On that machine and under Intel SDE it gave the same bits as the AVX2 clone on every test program (256 files), on field dumps of five cases and across restarts in both directions. It was slower: median solve time over six runs, builds interleaved, AVX2 clone against AVX-512 clone, `asperity_3d` 256x64 4.43 against 4.80 s at one thread, 1.24 against 1.35 s at 4 threads, 1.14 against 1.24 s at 8; `rough_surface_3d` 256x256 73.36 against 80.42 s at one thread and 16.68 against 18.39 s at 8, 7 to 10% at 1 to 8 threads with ranges that never overlapped. The clock measured 3.17 GHz right after 512-bit multiply-adds against 3.36 GHz after 256-bit ones, and the AVX-512 clone limited to 256-bit vectors tied the AVX2 clone. #27 removed the AVX-512 clone, so AVX-512 machines run the AVX2 clone; a CI job runs the library under SDE as a Haswell and as an Ice Lake server and requires the same bits ([design/convolution-engine.md](design/convolution-engine.md#known-limits)).

Upstream against the fork on that machine, standard tier, same session, 2 repetitions, fork with the AVX2 clone (`main` at `5ae6f6c` built without the AVX-512 clone, for the older cases; `c075251` for the production cases):

| case | threads | upstream | fork | speedup | speedup, last fifth |
|---|---:|---:|---:|---:|---:|
| `mode2_slip_weakening_3d` 256x256, 1000 steps | 1 | 393.9 s | 33.9 s | 11.6x | 12.3x |
| | 4 | 132.8 s | 9.03 s | 14.7x | 14.5x |
| | 8 | 99.7 s | 7.85 s | 12.7x | 11.7x |
| `mode2_rate_state_3d` 256x256, 1000 steps | 1 | 396.6 s | 38.4 s | 10.3x | 11.3x |
| | 4 | 133.3 s | 10.2 s | 13.1x | 13.7x |
| | 8 | 102.3 s | 8.45 s | 12.1x | 12.1x |
| `rough_surface_3d` 256x256, 2000 steps | 1 | 878.54 s | 74.59 s | 11.8x | |
| | 4 | 287.35 s | 19.90 s | 14.4x | |
| `asperity_3d` 256x64, 600 steps | 1 | 48.31 s | 4.64 s | 10.4x | |
| | 4 | 17.14 s | 1.30 s | 13.2x | |
| | 8 | 14.09 s | 1.23 s | 11.4x | |
| `rate_state_3d` 128x128, 400 steps | 1 | 43.85 s | 4.29 s | 10.2x | |
| | 4 | 16.31 s | 1.21 s | 13.5x | |
| | 8 | 14.14 s | 1.05 s | 13.4x | |

8 threads means 4 cores with two hardware threads each. Fields passed `compare.py` in every row (worst 4.8e-13, `mode2_rate_state_3d` velocities); peak RSS was 0.74 of upstream on the production cases. Upstream ran 24 to 28% slower at one thread on that machine than on the AMD benchmark machine. With the AVX-512 clone, `main` had been at 9.67x (`asperity_3d`) and 9.61x (`rate_state_3d`) on one thread there.

## 16 to 64 threads on a 96-core server

The benchmark machine has 16 cores. With its owner's permission the project used a shared server with one 96-core AMD EPYC 9654 (Zen 4, AVX-512, four NUMA nodes of 24 cores, 755 GB) for the thread counts the maintainers run. Other users kept 25 to 60 hardware threads busy throughout, and its memory was fragmented. [../benchmarks/results/many-threads-epyc9654.md](../benchmarks/results/many-threads-epyc9654.md) is the full record ([#28](https://github.com/thomas0903/cracklet-fast/pull/28), `main` at `5ae6f6c`); the scripts are in `benchmarks/many_threads/`. Each series ran in a container pinned to cores that were idle when it started, with upstream and the fork alternating.

- Speedup, `rough_surface_3d` 1024x1024, 600 steps, whole process: 11.3x at 16 threads (upstream 626.5 s, fork 55.5 s), 12.2x at 32 (548.0 against 45.0 s) and 11.8x at 64 with bound threads (596.2 against 50.7 s, two repetitions). Upstream got no faster beyond 16 threads. `rate_state_3d` 512x512 at 16 threads: 12.0x. Fields agreed with upstream to 3.4e-14, and the fork's fields at 32 and 64 threads were bitwise those at 16.
- Scaling of the fork's time loop: 326, 183, 98, 60.4, 37.2 and 27.9 s at 1, 2, 4, 8, 16 and 32 threads; 24.5 s at 32 and 22.9 s at 48 with bound threads; 17.7 to 35.8 s at 64, as the load of the other users changed.
- Where the time goes at 16, 32 and 64 threads (perf, whole run): sweep 19.6, 16.6 and 14.5%, in-block pushes 18.6, 17.5 and 18.0%, interface law and point loops 10.3, 8.9 and 5.0%, OpenMP waiting 2.2, 4.7 and 9.9%, kernel page faults 18.2, 25.7 and 28.9%. The sweep and the pushes needed about twice the CPU time at 64 threads as at 16 for the same work while waiting stayed small, which points at memory bandwidth or latency, not at serial code.
- Huge pages. From 32 threads on, set-up took 13 to 16 s of a 40 to 50 s run, nearly all page faults: the engine's `madvise(MADV_HUGEPAGE)` hint made every first write try memory compaction, which failed on that machine. With huge pages disabled for the process the run took 39.6 s instead of 55.1 s at 16 threads and 22.4 s instead of 40.2 s at 64, set-up 1.3 s instead of 16.0 s, and the time loop at 16 threads was the same (37.2 against 37.5 s). On the benchmark machine, where huge pages are available, turning the hint off cost 4 to 22% of the whole run instead, nearly all of it in the time loop. [#30](https://github.com/thomas0903/cracklet-fast/pull/30) kept the hint on by default for long runs and added `CRACKLET_HUGE_PAGES=0` to turn it off ([design/convolution-engine.md](design/convolution-engine.md#known-limits) gives both measurements and how to tell which case a machine is in).
- NUMA placement, `rough_surface_3d` 512x512 for 2000 steps, time loop:

  | placement | 32 threads over 2 nodes | 64 threads over 3 nodes |
  |---|---:|---:|
  | bound threads (`OMP_PROC_BIND=close OMP_PLACES=cores`), first touch | 17.74 s | 11.92 s |
  | unbound threads | 19.43 s (+10%) | 151.0 s (cores shared with other jobs) |
  | all memory on one node | 24.26 s (+37%) | 21.17 s (+78%) |
  | `numactl --interleave` over the threads' nodes | 15.64 s (-12%) | 10.23 s (-14%) |
  | first touch matching the sweep's split (local change) | 17.30 s (-2.5%) | 11.90 s (0%) |
  | the same, and in-block pushes on that split | 18.60 s (+5%) | 12.61 s (+6%) |

  The local first-touch change put each engine's history on the nodes of the threads that sweep it, as an instrumented build had predicted, but gained too little to be committed. The advice for many-core nodes, in [compatibility.md](compatibility.md#environment-variables-and-run-time-settings): bind the threads one per core, and try interleaving per machine.
- Compilers. On Zen 4 the AVX-512 clone, still present in that build, gave the AVX2 clone's bits and speed (57.3 against 57.5 s at 16 threads). GCC 11.4 built and passed all tests but could not dispatch the `arch=x86-64-v3` clone, so its builds ran the baseline sweep, 7 to 8% slower in the time loop at 16 threads. Since #30 GCC 11 builds the AVX2 sweep as well, with the bits of GCC 13's.

Not done there: the 2048x2048 pair (no NUMA node had enough free memory), `rate_state_3d` at 32 and 64 threads, and anything on two sockets.

## Memory per grid point and at 4096x4096

Peak RSS per grid point is nearly constant at fixed tcut and beta. Measured in #26 on both production laws: upstream 22.6, 22.2 and 22.1 KiB per point at 256x256, 512x512 and 1024x1024, the fork 16.8, 16.6 and 16.5 KiB, 0.75 of upstream. Extrapolated linearly from 1024x1024:

| grid | upstream | fork | smallest request on the maintainers' nodes (7 GB per core) |
|---|---:|---:|---|
| 1024x1024 (measured) | 22.1 GiB | 16.5 GiB | 16 cores (112 GB), both |
| 2048x2048 | 88 GiB (95 GB) | 66 GiB (71 GB) | 16 cores (112 GB), both |
| 4096x4096 | 354 GiB (380 GB) | 264 GiB (283 GB) | 64 cores (448 GB), both |

At 4096x4096 neither code fits the 32-core request (224 GB). The fork would need about a fifth less memory to fit it, so the fork does not change the request there: a 4096x4096 run takes the 64-core request with either code, and the fork leaves about 165 GB of it unused instead of about 68 GB. The engines' own memory estimates (`initModel(beta, true)`) agree within a few percent: 349 GiB for upstream and 254 GiB for the fork, about 262 GiB with the fork's interface fields (review of #26). [design/convolution-engine.md](design/convolution-engine.md#memory) explains where the fork's memory goes: the history is the same size as upstream's, the kernel table is shared between modes and between the two sides of a homogeneous model, and the block buffer and partial sums add 4.7%.

`bimaterial_2d` is the one case where the fork uses more memory than upstream (101 against 99 MiB, 2%); the cause was not investigated.

## The 2D cases at 16 threads: profiles

A 2D step of the fork takes 70 to 230 µs at 16 threads over a few hundred modes. Each parallel region leaves a few microseconds of work per thread, about what starting the region and its closing barrier cost, so every further region loses time instead of saving it. Profiles at 16 threads found 72 to 84% of the CPU samples in threads waiting in the OpenMP runtime; on the production 2D cases 51% (slip weakening, 4 threads), 69% (rate and state, 8 threads) and 81 to 83% (both, 16 threads), against 16 to 42% for upstream, whose steps are six to nine times longer. Upstream scales well there (`viscoelastic_2d` 24.0 s on one thread, 4.9 s on 16) because its per-step convolution was expensive enough to share; the fork's is not.

Measured on the branch of [#23](https://github.com/thomas0903/cracklet-fast/pull/23) and on `main` just before it, `perf` at 4000 samples per second, 16 threads, default wait policy; the reviewer of #23 repeated the profiles and came to the same conclusion:

| case | points | step at 16 threads | CPU samples idle in libgomp | what the main thread does |
|---|---|---|---|---|
| `viscoelastic_2d` | 512 | 228 µs before #23, about 150 µs after | 84% before, 74% after | before: the viscoelastic law, serial, 62%, and the engine's in-block pushes 20%; #23 put the law on threads (solve 1.06 to 0.75 s), what remains is mostly the in-block pushes |
| `rate_state_2d` | 256 | 70 µs | 77% | the engine's in-block pushes 44%, the bookkeeping of the law's parallel region about 15%, jump fields 6% |
| `bimaterial_2d` | 2048 | 280 µs | 72% | the cohesive law, serial at this size, 26%, jump fields 9%, traction assembly 6%, energy integrators 3% |

What was tried, all bitwise, on 4, 8 and 16 threads under both wait policies: the point loops and the cohesive law on threads at 256 to 2048 points lost under both policies; lowering the engine's work threshold so that the in-block pushes ran on threads gained only on `rate_state_2d` with spinning threads (1.41 to 1.22 s) and lost elsewhere.

## Earlier official runs

Two earlier official runs of `main` against the committed baseline, standard tier, different sessions:

- `de76b0e` (engine #16, before #17, #18, #19), started on 2 December at 02:24 UTC and compared at 03:46: 8.5x to 10.3x at one thread, 4.5x to 9.8x at 16. Two jobs of an agent ran outside the lock during it and slowed some 16-thread repetitions.
- `1381ccb` (with #17, #18, #19; before #23, #24, #27, #30), compared at 07:51 UTC, field dumps at every thread count, correctness passed everywhere:

| case | 1 thread | 2 threads | 4 threads | 8 threads | 16 threads | peak RSS, fork / upstream |
|---|---|---|---|---|---|---:|
| `asperity_3d` | 3.48 s, 11.2x | 2.15 s, 11.0x | 1.38 s, 11.0x | 1.02 s, 10.5x | 0.79 s, 11.9x | 0.85 |
| `rough_surface_3d` | 59.23 s, 11.6x | | 19.06 s, 12.5x | | 8.32 s, 16.1x | 0.74 |
| `asperity_restart_3d` | 3.95 s, 11.7x | 2.66 s, 10.7x | 1.76 s, 10.3x | 1.33 s, 9.8x | 1.13 s, 9.6x | 0.76 |
| `asperity_restart_3d_output` | 3.91 s, 12.0x | | 1.74 s, 10.5x | | 1.14 s, 9.4x | 0.76 |
| `bimaterial_3d` | 2.07 s, 11.4x | 1.46 s, 10.0x | 0.94 s, 10.4x | 0.69 s, 10.8x | 0.54 s, 12.3x | 0.80 |
| `rate_state_3d` | 3.52 s, 9.8x | 2.27 s, 9.6x | 1.24 s, 11.6x | 0.78 s, 14.2x | 0.59 s, 16.8x | 0.72 |
| `bimaterial_2d` | 3.89 s, 9.7x | 2.36 s, 9.4x | 1.64 s, 8.3x | 1.25 s, 7.8x | 1.05 s, 9.2x | 1.02 |
| `rate_state_2d` | 3.88 s, 8.7x | 2.70 s, 8.8x | 2.05 s, 7.5x | 1.55 s, 7.0x | 1.44 s, 6.2x | 0.87 |
| `viscoelastic_2d` | 2.64 s, 9.1x | 1.88 s, 7.8x | 1.40 s, 7.0x | 1.20 s, 5.2x | 1.07 s, 4.6x | 0.88 |

A preliminary large-tier run of `1381ccb` at 09:49 UTC, on a machine shared with agents through the lock wrappers and so indicative only, gave 9.1x to 9.7x at one and two threads and 10x to 19x from four threads up on `asperity_3d`, `bimaterial_3d` and `rate_state_3d`, and 11.1x and 12.0x on `rough_surface_3d` 512x512 at 4 and 16 threads; peak RSS 0.71 to 0.84 of upstream.
