# Measurements

The numbers behind [results.md](../results.md), each with when and on what code it was taken. The final run on the 16-core machine is that of 4 December 2026, `main` at `5a3b17e`; its wall times and peak memory are in [final-run.csv](../figures/data/final-run.csv). The run on the maintainers' cluster node is that of 8 December 2026 ([below](#the-maintainers-cluster-node)). The pages and tables as they were before the code was slimmed are at the tag [`pre-slim`](https://github.com/thomas0903/cracklet-fast/tree/pre-slim/docs).

## Method

### The machine

The final run uses a cloud machine: AMD EPYC Milan, 16 vCPUs, one socket, 30 GiB, AVX2 without AVX-512, Ubuntu 24.04, GCC 13.3, FFTW 3.3.10, transparent huge pages `madvise`. Both codes are Release builds with OpenMP and upstream's flags (`-O3 -DNDEBUG -DAKANTU_NDEBUG`); the fork adds `-fno-math-errno` and picks its AVX2 sweep at load time. Timing runs held the machine alone.

### The targets

Set by the owner at the start: at least 10x less wall time than upstream for the whole run at every thread count from 1 to 16, 3D first and 2D too; never slower than upstream; memory at or below upstream's; the same results up to roundoff. The maintainers' answers added 32 and 64 threads on their two-socket nodes.

Where each target stands:

| target | where it stands |
|---|---|
| 10x on the production 3D cases | Every row, 11.7x to 27.5x, 256x256 to 1024x1024 |
| 10x on the other 3D cases | 34 of 38 rows; four at 9.7x to 9.998x |
| 10x on the 2D cases | 11 of 25 rows ([why not](#the-2d-cases)) |
| Never slower than upstream | Met: at least 6.3x (`viscoelastic_2d`, 16 threads) |
| Memory at or below upstream's | Every case but `bimaterial_2d` (1.04) |
| Same results up to roundoff | Met: at most 4.2e-12 of a field's largest value |
| Intel Ice Lake | 10.2x to 14.7x, code of 2 December |
| 16, 32 and 64 threads on the maintainers' two-socket node | 17.2x to 38.8x at 1024x1024, cluster run of 8 December |
| 32 and 64 threads elsewhere | 11.3x to 12.2x on a shared server, code of 2 and 3 December |
| 4096x4096 | The fork alone: rate and state fits a 32-core request; upstream not run |

### The cases

The maintainers run the rate-and-state and the slip-weakening law in 3D, with the same material on both sides, on 4096x4096 grids for at least 20 000 steps, with `tcut = 100` and `beta = 0.2`, on nodes with two Intel Ice Lake sockets (Xeon Platinum 8360Y, 36 cores each), 16, 32 or 64 OpenMP threads per job and 7000 MiB per requested core. They named `examples/005_friction/mode_II_slip_weakening.cc` and `mode_II_rate_and_state.cc`. These became the production cases:

| case | from | what it is | standard | large | xlarge |
|---|---|---|---|---|---|
| `mode2_slip_weakening_3d` | `mode_II_slip_weakening.cc` | one material, full histories, a broken circular patch that grows | 256x256, 1000 steps | 512x512, 500 | 1024x1024, 400 |
| `mode2_rate_state_3d` | `mode_II_rate_and_state.cc` | the same, rate and state with aging, a dip of the state variable in the centre | 256x256, 1000 | 512x512, 500 | 1024x1024, 400 |
| `rough_surface_3d` | `examples/007_rough_surfaces/onset_of_sliding.cc` | cohesive interface over a contact map, binary output; the JOSS paper ran it at 4096x4096 | 256x256, 2000 | 512x512, 2000 | 1024x1024, 1000 |
| `mode2_slip_weakening_2d` | `mode_II_slip_weakening.cc` | the named program in 2D | 1024, 5000 | | |
| `mode2_rate_state_2d` | `mode_II_rate_and_state.cc` | the named program in 2D | 512, 20 000 | | |

The 3D cases are this project's constructions, since the examples are 2D and their nucleation does not carry over. The rate-and-state parameters are a guess: the example reads `input_PMMA.dat`, which is not in the upstream repository, so the cases use the PMMA values of `input_pulse_PMMA.dat`. [benchmarks/README.md](../../benchmarks/README.md#differences-from-the-upstream-programs) lists every difference from the named programs.

Eight more cases, copies of upstream tests and examples, cover bimaterial interfaces, contact, restarts, output, the viscoelastic law and the regularised rate-and-state law.

### The last fifth of the steps

A history fills one entry per step, so the convolution costs less early in a run. In the last fifth of a 20 000-step run the histories are 99.6% full, in that of the benchmark runs 80 to 92%. The production cases also time their last fifth of steps, the better estimate for a long run. [benchmarks/README.md](../../benchmarks/README.md#how-full-the-convolution-histories-get) has the fill of every case.

### Tiers and what the numbers mean

The standard tier runs every case at 1, 2, 4, 8 and 16 threads (`rough_surface_3d` and `asperity_restart_3d_output` at 1, 4 and 16), three repetitions, five at 16 threads, field dumps at every thread count. The large tier runs the 3D cases at four times the grid points; the xlarge tier the three production-type cases at 1024x1024 on 16 threads, once.

- Speedup is upstream's wall time of the whole process, set-up and output included, divided by the fork's, both medians over the repetitions.
- Both codes run the same sources, compiler and settings. Upstream's baseline in `benchmarks/results/` was recorded on 1 and 2 December 2026 on an earlier machine of the same type, the fork on 4 December on another, so every speedup compares two sessions on two machines. Upstream timed again on the machine of the final run, on the two production cases at 256x256, was within 2% of the baseline at one thread and 0.89 to 1.08 of it at 16 threads (two slip-weakening runs differed by 19%). The speedups against it, 12.2x and 24.2x for slip weakening at 1 and 16 threads and 15.1x and 29.1x for rate and state, are within 6% of the baseline's.
- How much single runs scatter, from the ten runs of each production row that the fork made in five interleaved rounds on 4 December: 3 to 6% between the fastest and the slowest at 1 and 4 threads; on 16 threads 4 to 7% at 512x512, and at 256x256 8% for rate and state and 20% for slip weakening and the rough surface. Upstream's two runs at 16 threads on the same day differed by 19% (slip weakening) and 4% (rate and state), at one thread by less than 1%. The speedups are ratios of medians, so they move less than single runs; the two re-timed cases moved by at most 6%.
- Peak memory is the largest resident set over the repetitions, from `os.wait4`.

## Tolerances and differences

`compare.py` compares the final fields (displacements, velocities, tractions, strengths, crack state, state variable), the binary output files and a time series of observables (crack tip, energies, probe values) with upstream's. A field passes when its largest difference is at most 1e-9 of the field's largest magnitude and its relative L2 difference at most 1e-10; an observable passes at 1e-9 of its largest magnitude. Any NaN or infinity fails.

The margins: upstream at different thread counts on small grids differs from itself by up to 6e-13, about three orders of magnitude below the tolerance, and a change of 1e-8 in every value fails it (`selftest_compare.py` checks this in CI). In the final run the largest difference between the fork and upstream is 4.2e-12 of the field's maximum (`mode2_rate_state_2d` velocities after 20 000 steps), 240 times below the tolerance, the same value as in the run of 2 December; the slimmed code gives the same bits as the code before it on Linux x86-64.

The tolerance is relative to the whole field on purpose: each value comes out of spectral sums over the whole field, so its roundoff scales with the field's maximum. Value by value, relative differences reach 5e-8 for values a millionth of the maximum.

Every case passes at every thread count, with the same differences at each. The largest difference over the field's maximum is the last column of the tables below; the worst field is a velocity or traction, or for `asperity_restart_3d_output` an output file.

## The maintainers' cluster node

On 8 December 2026 a maintainer ran the three jobs of the [cluster recipe](../../benchmarks/cluster/README.md) on Jed, with upstream at `64520a3` and the fork at the tag `cluster-run-1`. All three completed with no failure. The rows of the default job: [cluster-run.csv](../figures/data/cluster-run.csv).

The node: two Intel Xeon Platinum 8360Y, 72 cores, one thread per core, four NUMA domains of 18 cores (each socket split in two), about 128 GB per domain; transparent huge pages `always`, defrag `madvise`; RHEL 9.4, GCC 13.2.0, CMake 3.27.9, FFTW 3.3.10 (the OpenMP module). The fork's AVX2 sweep ran; the build has no AVX-512 version. A run with N threads used the first N cores: 16 threads one NUMA domain, 32 threads both domains of one socket (18 and 14 cores), 64 threads both sockets.

### Default job

Both laws at 1024x1024, 1000 steps, one run per row, on a node the job had to itself; 5 h 08 in all, against 6.8 h estimated. Wall time of the whole run in seconds, threads bound one per core (`bound`), and the speedup over upstream; `site` is the speedup with threads not bound, as the cluster sets them:

| case | threads | upstream | fork | speedup | last fifth | `site` |
|---|---:|---:|---:|---:|---:|---:|
| `mode2_rate_state_3d` | 16 | 1317.6 | 61.3 | 21.5 | 22.3 | 21.4 |
| `mode2_rate_state_3d` | 32 | 1107.6 | 41.8 | 26.5 | 30.4 | 27.4 |
| `mode2_rate_state_3d` | 64 | 1317.7 | 34.0 | 38.8 | 46.9 | 37.2 |
| `mode2_slip_weakening_3d` | 16 | 1253.1 | 73.0 | 17.2 | 16.2 | 17.1 |
| `mode2_slip_weakening_3d` | 32 | 1106.4 | 48.6 | 22.7 | 23.4 | 22.3 |
| `mode2_slip_weakening_3d` | 64 | 1131.8 | 39.0 | 29.0 | 28.3 | 36.4 |

- Upstream is fastest at 32 threads, 1.13x to 1.19x faster than at 16, and at 64 threads takes 0.90 to 1.00 of its 16-thread time. Its CPU seconds per wall second are about 9 of 16, 14 to 15 of 32 and 28 to 31 of 64. The fork gets 1.5x faster from 16 to 32 threads and 1.2x from 32 to 64.
- Peak memory: upstream 22.76 GiB with either law; the fork 8.98 GiB with rate and state (0.39, one convolution engine for the whole run with the cluster's FFTW) and 16.53 GiB with slip weakening (0.73, two engines).
- Fields against upstream at 64 threads: largest difference 6.06e-13 of the field's maximum with rate and state (velocities), 2.2e-14 with slip weakening. Both pass.

The fork's other variants, wall time in seconds, and the `bound` time divided by the `interleave` time:

| case | threads | `bound` | `interleave` (`numactl --interleave=all`) | `bound` / `interleave` | `nohugepages` |
|---|---:|---:|---:|---:|---:|
| `mode2_rate_state_3d` | 16 | 61.3 | 48.1 | 1.27 | 61.9 |
| `mode2_rate_state_3d` | 32 | 41.8 | 35.5 | 1.18 | 41.7 |
| `mode2_rate_state_3d` | 64 | 34.0 | 25.1 | 1.35 | 34.3 |
| `mode2_slip_weakening_3d` | 16 | 73.0 | 55.2 | 1.32 | 72.8 |
| `mode2_slip_weakening_3d` | 32 | 48.6 | 40.5 | 1.20 | 49.3 |
| `mode2_slip_weakening_3d` | 64 | 39.0 | 27.1 | 1.44 | 39.0 |

- Interleaving: one run per row, on a node the job had to itself, with the dynamic schedule of `cluster-run-1`. Upstream was not run this way, so these ratios are no speedup over upstream; upstream may gain from interleaving too. Not tried: repetitions, the work-balanced split, a shared node, a long run.
- `nohugepages` (`CRACKLET_HUGE_PAGES=0`) is within 1.5% of `bound` in every row: with huge pages set to `always`, the system gives them to every allocation without the hint.

### Job A: the split of modes between threads

The fork's dynamic schedule (`cluster-run-1`) against the work-balanced split (`cluster-run-1-balanced-split`), both laws at 1024x1024, 1000 steps, threads bound, five repetitions in alternating order; 52 minutes, against 1.8 h estimated. Median wall time in seconds:

| case | threads | dynamic | balanced | dynamic / balanced | the same, fastest repetitions |
|---|---:|---:|---:|---:|---:|
| `mode2_rate_state_3d` | 16 | 61.0 | 61.9 | 0.99 | 0.99 |
| `mode2_rate_state_3d` | 32 | 41.1 | 40.8 | 1.01 | 1.01 |
| `mode2_rate_state_3d` | 64 | 33.7 | 31.2 | 1.08 | 1.09 |
| `mode2_slip_weakening_3d` | 16 | 72.1 | 71.5 | 1.01 | 1.01 |
| `mode2_slip_weakening_3d` | 32 | 47.7 | 47.7 | 1.00 | 1.00 |
| `mode2_slip_weakening_3d` | 64 | 38.9 | 34.9 | 1.11 | 1.13 |

Repetitions spread by less than 2%, and the fields of the two commits were bitwise the same. The recipe had set the rule before the run: take the balanced split back if it is about 1.03x faster or more at 32 or 64 threads. It is, at 64 threads with both laws, so `main` took it back on 9 December 2026 (117 lines added and 55 removed in the two engine files).

### Job B: rate and state at 4096x4096

The fork alone, 1000 steps, 32 threads on a 32-core request of a shared node, whose cores were spread over three of the four NUMA domains; 11 minutes, against 0.8 h estimated.

- Whole run 629 s, time loop 623 s, last fifth of the steps 108.4 s: about 0.54 s per step, with histories about nine tenths full. At that rate a 20 000-step run would take about 3 hours; this is an extrapolation.
- Peak memory 142.2 GiB, projected 142.4, against the 218.75 GiB of the request: one engine for the whole run, with about a third of the request to spare.
- Upstream was not run at 4096x4096, so there is no measured speedup at that size, and the separate 4096x4096 jobs of the recipe were not run.

## Standard tier

Upstream: [upstream-standard.md](../../benchmarks/results/upstream-standard.md). Speedup at 1 to 16 threads (last fifth of the steps in brackets), peak memory over upstream's, largest difference:

| case | grid, steps | 1 | 2 | 4 | 8 | 16 | memory | difference |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `mode2_slip_weakening_3d` | 256x256, 1 000 | 12.3 (12.7) | 12.5 (12.9) | 14.6 (14.6) | 18.3 (17.5) | 24.9 (24.4) | 0.74 | 2.3e-14 |
| `mode2_rate_state_3d` | 256x256, 1 000 | 15.4 (17.1) | 15.9 (17.4) | 17.8 (19.3) | 21.7 (23.0) | 27.5 (29.8) | 0.41 | 4.8e-13 |
| `rough_surface_3d` | 256x256, 2 000 | 12.0 |  | 14.6 |  | 23.3 | 0.74 | 2.6e-13 |
| `asperity_3d` | 256x64, 600 | 12.7 | 11.9 | 10.6 | 11.3 | 12.4 | 0.85 | 8.1e-14 |
| `asperity_restart_3d` | 256x64, 400 | 12.8 | 12.2 | 10.8 | 10.3 | 9.994 | 0.77 | 4.8e-14 |
| `asperity_restart_3d_output` | 256x64, 400 | 13.2 |  | 10.8 |  | 9.9 | 0.77 | 5.7e-14 |
| `bimaterial_3d` | 128x128, 400 | 12.0 | 11.1 | 9.998 | 10.8 | 12.5 | 0.80 | 1.1e-13 |
| `rate_state_3d` | 128x128, 400 | 14.5 | 14.8 | 14.4 | 16.8 | 19.5 | 0.40 | 6.0e-14 |
| `mode2_slip_weakening_2d` | 1024, 5 000 | 12.9 (13.6) | 10.9 (11.5) | 8.8 (9.0) | 7.7 (7.9) | 7.0 (7.4) | 0.89 | 4.1e-14 |
| `mode2_rate_state_2d` | 512, 20 000 | 24.0 (29.8) | 15.3 (18.6) | 13.7 (15.8) | 9.9 (10.8) | 8.8 (9.2) | 0.60 | 4.2e-12 |
| `bimaterial_2d` | 2048, 3 500 | 11.3 | 9.9 | 8.8 | 8.5 | 10.1 | 1.04 | 4.6e-13 |
| `rate_state_2d` | 256, 20 001 | 18.1 | 14.1 | 11.5 | 10.1 | 9.2 | 0.91 | 1.3e-12 |
| `viscoelastic_2d` | 512, 5 000 | 9.4 | 8.5 | 7.8 | 6.4 | 6.3 | 0.88 | 5.3e-13 |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../figures/speedup-other-3d-dark.svg">
  <img alt="Speedup against threads for the five 3D cases other than the production cases, on the standard grids and on grids with four times the points, with the 10x line: four points just below it" src="../figures/speedup-other-3d-light.svg">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../figures/speedup-2d-dark.svg">
  <img alt="Speedup against threads for the five 2D cases with the 10x line: 14 of 25 points below it, mostly from four threads up, and viscoelastic_2d at every thread count" src="../figures/speedup-2d-light.svg">
</picture>

## Large and xlarge tiers

Upstream: [upstream-large.md](../../benchmarks/results/upstream-large.md), [upstream-xlarge.md](../../benchmarks/results/upstream-xlarge.md). The fork, as above; the 1024x1024 rows ran once:

| case | grid, steps | 1 | 2 | 4 | 8 | 16 | memory | difference |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `mode2_slip_weakening_3d` | 512x512, 500 |  |  | 11.7 (11.3) |  | 23.2 (21.1) | 0.75 | 1.1e-14 |
| `mode2_slip_weakening_3d` | 1024x1024, 400 |  |  |  |  | 18.4 (17.2) | 0.74 | 3.4e-14 |
| `mode2_rate_state_3d` | 512x512, 500 |  |  | 14.3 (16.1) |  | 26.0 (31.3) | 0.40 | 1.0e-13 |
| `mode2_rate_state_3d` | 1024x1024, 400 |  |  |  |  | 20.4 (24.4) | 0.40 | 9.7e-14 |
| `rough_surface_3d` | 512x512, 2 000 |  |  | 12.0 |  | 20.0 | 0.74 | 1.6e-13 |
| `rough_surface_3d` | 1024x1024, 1 000 |  |  |  |  | 15.5 | 0.74 | 4.8e-14 |
| `asperity_3d` | 512x128, 600 | 10.1 | 10.6 | 12.4 | 15.4 | 22.3 | 0.84 | 4.9e-13 |
| `bimaterial_3d` | 256x256, 400 | 9.7 | 10.3 | 12.4 | 16.0 | 23.4 | 0.80 | 4.7e-14 |
| `rate_state_3d` | 256x256, 400 | 13.3 | 14.2 | 17.7 | 22.6 | 33.1 | 0.39 | 8.8e-14 |

Why the speedup falls with the grid, measured on 2 December 2026 on the code before the slimming (slip weakening, 16 threads, last fifth of the steps): upstream's time per grid point and step stays flat (1.18, 1.12 and 1.13 µs at 256x256, 512x512 and 1024x1024) while the fork's grows (0.051, 0.068 and 0.077 µs). At 1024x1024 the fork spent 29% of its samples completing the lanes of the current block and 22% in the sweep: the work that touches every mode at every step and streams through more memory as the grid grows.

## Memory and the core requests

A core request on the maintainers' cluster gives 7000 MiB per core: 16, 32 and 64 cores are 117, 235 and 470 GB (109.4, 218.75 and 437.5 GiB). GB means 10^9 bytes, GiB 2^30.

Peak memory per grid point is nearly constant at fixed `tcut` and `beta`, so a 4096x4096 run is projected linearly from the 1024x1024 runs of the final run (on the cluster the rate-and-state run peaked at 142.2 GiB against the 142.4 projected): 22.1 KiB per point for upstream, 16.5 for the fork with two engines (slip weakening and the rough surface, 0.74 of upstream) and 8.9 with one engine (rate and state, 0.40). Single precision, measured on 3 December 2026, needs 0.58 of the default build.

| build | at 4096x4096 | smallest request |
|---|---|---|
| upstream | 379 GB (353 GiB) | 64 cores |
| fork, two engines | 283 GB (263 GiB) | 64 cores |
| fork, one engine (rate and state) | 153 GB (142 GiB) | 32 cores |
| fork, single precision, two engines | 163 GB (152 GiB) | 32 cores |

To fit 235 GB with two engines the fork would need about a sixth less. A cohesive law gets its second engine at the first step, so size a slip-weakening job for two. Most of the memory is the convolution history, the same values as upstream's ([accounting](design-details.md#memory)). `bimaterial_2d` is the one case where the fork uses more memory than upstream, 4% (4 MiB), for a reason not investigated.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../figures/memory-ratio-dark.svg">
  <img alt="Peak memory of the fork divided by upstream's for every case at its largest grid, one bar per case, with a line at 1 for upstream: from 0.39 (rate_state_3d) to 1.04 (bimaterial_2d)" src="../figures/memory-ratio-light.svg">
</picture>

## The 2D cases

14 of the 25 2D rows are below 10x, most from four threads up; the two rate-and-state cases stay above it to 4 or 8 threads and `bimaterial_2d` is back above it at 16. `viscoelastic_2d` misses at every thread count, 6.3x to 9.4x: its law runs upstream's Newton solver, gains little over upstream and takes about a quarter of a one-thread run.

A 2D step of the fork lasts a fraction of a millisecond at 16 threads. Each parallel region leaves a few microseconds of work per thread, about what starting the region and its closing barrier cost. Profiles at 16 threads of the code before the slimming (2 December 2026) found 72 to 84% of the CPU samples in threads waiting in the OpenMP runtime, against 16 to 42% for upstream, whose steps are six to nine times longer and worth sharing.

What would be needed is the whole step in one parallel region, with barriers between the stages. The staged public calls cannot share a region, so this needs a new entry point for a whole step. Its gain was estimated at 20 to 30%, not enough for 10x on `viscoelastic_2d`, and the owner's rule was to stop at 10x unless going further costs no readability. Production runs are 3D. Some pieces dropped in the slimming made a few 2D rows slower ([last section](#what-the-reduction-of-the-code-cost)).

## Intel Ice Lake

The maintainers' nodes have Intel Ice Lake CPUs with AVX-512; the benchmark machine has neither. On 2 December 2026 a 4-core Intel Ice Lake cloud machine (Xeon Platinum 8375C, 8 hardware threads, GCC 13.3) timed upstream and the fork in one session, two repetitions, with the code of that day.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../figures/intel-icelake-dark.svg">
  <img alt="Speedup against threads (1, 4 and 8) for five 3D cases on a 4-core Intel Ice Lake machine: every point lies above the 10x line, the lowest at 10.2x" src="../figures/intel-icelake-light.svg">
</picture>

Every row was 10.2x to 14.7x faster than upstream, fields within tolerance; 8 threads means two per core.

On the same machine an AVX-512 version of the sweep gave the same bits as the AVX2 version but ran 7 to 10% slower at 1 to 8 threads (six interleaved runs each); the clock fell from 3.36 to 3.17 GHz after 512-bit multiply-adds. It was removed, so AVX-512 machines run the AVX2 sweep, which a CI job checks under Intel SDE. The slimmed code was not timed there.

## 16 to 64 threads

On 2 and 3 December 2026 one socket of a shared 96-core AMD EPYC 9654 server (Zen 4, four NUMA nodes of 24 cores) timed the maintainers' thread counts, with the code of those days, while other users kept 25 to 60 hardware threads busy. [Full record](../../benchmarks/results/many-threads-epyc9654.md).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../figures/epyc9654-speedup-dark.svg">
  <img alt="Wall time of rough_surface_3d 1024x1024 for 600 steps at 16, 32 and 64 threads on a 96-core server: upstream 626, 548 and 596 s, fork 56, 45 and 51 s" src="../figures/epyc9654-speedup-light.svg">
</picture>

- `rough_surface_3d` 1024x1024: 11.3x at 16 threads, 12.2x at 32, 11.8x at 64 with bound threads. Upstream got no faster beyond 16 threads. Fields agreed with upstream to 3.4e-14, and the fork's at 32 and 64 threads were bitwise those at 16.
- At 64 threads the time loop varied twofold with the other users' load. The sweep and the in-block pushes took about twice the CPU time at 64 threads as at 16 for the same work, with less than 10% waiting in the OpenMP runtime: the memory system limits it.
- Placement (`rough_surface_3d` 512x512, 32 and 64 threads), against threads bound with `OMP_PROC_BIND=close OMP_PLACES=cores`: unbound 10% slower at 32 and many times slower at 64; all memory on one node 37% and 78% slower; `numactl --interleave` 12% and 14% faster.
- GCC 11 builds run the baseline sweep, 7 to 8% slower at 16 threads (the slimmed code dropped the fix).

Two sockets and the slimmed code's dynamic schedule at 32 to 64 threads were measured later, on the maintainers' node ([above](#the-maintainers-cluster-node)): the work-balanced split it had replaced was 1.08x to 1.11x faster at 64 threads and came back.

## Single precision

Measured on 3 December 2026 on the benchmark machine, when the option `CRACKLET_SINGLE_PRECISION_HISTORY` was added.

- Memory: 0.585, 0.581 and 0.578 of the default build for the production cases at 256x256, 512x512 and 1024x1024.
- Speed, builds interleaved: within 1% of the default build at 1 and 4 threads on the 3D cases, 10 to 20% faster at 16 threads, where the sweep is limited by memory traffic. It executes 10 to 13% more instructions (one conversion per value read), so a machine limited by arithmetic could be slower. Not measured on Ice Lake.
- Results: slip, slip rate and stresses within about 1e-6 of their largest value from the default build, below 1e-8 with the rate and state law.

## Thresholds

When a loop runs on threads in the slimmed code:

| loops | threads from | constant |
|---|---|---|
| point loops of `SpectralModel` and `CohesiveLaw` | 4096 points | `point_loop_min_points`, `src/point_threads.hh` |
| FFTs of the two sides side by side, when neither is blocked | 4096 points | the same |
| `CohesiveLawViscoelastic` | 512 points | `CohesiveLawViscoelastic::pointLoopThreshold()` |
| `RateAndStateLaw` | 256 elements | `element_loop_threshold`, `src/rate_and_state_law.cc` |
| a phase of the convolution engine | 200 000 multiply-adds, about 0.1 ms on one thread | `ModalConvolutionEngine::parallel_work_threshold` |
| the blocked FFT | planes of 2^16 points | `min_points_for_rows_then_columns`, `src/crack_profile.cc` |

Each is one number for every team size and wait policy; the older rules are at the tag `pre-slim`.

Measured on 1 and 2 December 2026 on the 16-core machine, when each rule was set, on loops the slimmed code still runs:

- Every point loop gives a thread the same block of points, so a thread mostly reads what it wrote in the loop before. A serial loop after a threaded one loses this: on 16 threads such loops were 3 to 6 times slower than on one thread.
- Point loops from 4096 points: the 3D asperity case at 128x32 took 0.31 ms per step on 16 threads with every point loop on threads, 0.62 ms with only the law. The point loops and the viscoelastic law on threads took `rough_surface_3d` 256x256 from 8.52 to 6.01 s at 16 threads.
- The two sides side by side: the asperity step at 256x64 went from 1.42 to 0.92 ms on 16 threads.
- Viscoelastic law from 512 points (about 220 ns each), rate and state law from 256 elements (about 100 ns each): at 256 elements on 16 threads the law took 0.020 ms against 0.040 ms serial.
- Full teams: with `num_threads(2)` on the two sides' FFTs the push after them was 0.6 ms slower per step on 16 threads, because GCC's runtime ends the threads a smaller team leaves out and starts new ones.

## FFTs

On planes of 2^16 points or more each 2D FFT runs as 1D FFTs over fixed blocks of rows, then of columns, shared by the threads; smaller planes and lines keep upstream's plan for the whole grid. Measured on 1 December 2026 on the 16-core machine: time per step of the four transforms of the 3D asperity case. The code before used FFTW's whole-grid plan, multi-threaded on grids of at least 2^18 points whose sides are powers of two. Before / rows then columns:

| grid | 1 thread | 4 threads | 16 threads |
|---|---|---|---|
| 1000x1000 | 74.4 / 74.6 ms | 74.2 / 21.5 ms | 72.9 / 10.2 ms |
| 1024x1024 | 70.4 / 72.6 ms | 23.0 / 21.2 ms | 10.6 / 9.7 ms |
| 2048x2048 | 369 / 368 ms | 121 / 104 ms | 57.3 / 50.3 ms |

At 4096x4096 on 16 threads, once: 254 against 324 ms. Peak memory does not change.

Below 2^16 points rows then columns was 6 to 10% slower on one thread and lost badly with sleeping threads. On some grids the two methods give different bits, so the choice depends on the grid only, never on the threads; on one thread the blocked FFTs add 0.1 to 0.3% to the run time.

## Huge pages

On Linux the engine asks for transparent huge pages for its history, partial sums and block buffer, unless `CRACKLET_HUGE_PAGES=0`. Results do not depend on it. Two measurements on the code before the slimming, which has the same hint, and one on the cluster:

- On the benchmark machine, where huge pages are available, turning the hint off cost 4 to 22% of the whole run, most at 16 threads on larger grids.
- On the 96-core server, whose memory was fragmented, every first write in an advised range tried to compact memory and nearly always failed: `rough_surface_3d` 1024x1024 took 55.1 s with the hint and 39.6 s without at 16 threads, all of it in set-up (16.0 against 1.3 s).
- On the maintainers' node, where transparent huge pages are set to `always`, the runs without the hint were within 1.5% of those with it, set-up included ([cluster node](#default-job)).

The hint stays on because the maintainers' runs are long: the cost is paid once, the gain in every step. Not measured: a long run on fragmented memory. [design-details.md](design-details.md#known-limits) says how to tell which case a machine is in.

## What the reduction of the code cost

To make the fork small enough to review, the library dropped pieces that gave less than about 2% on the production cases. Each was timed alone when it was dropped; [design-details.md](design-details.md#dropped-in-the-reduction) lists them with those numbers. On Linux x86-64 the results stayed bitwise the same; on macOS ARM one restart test moved by 3e-14 of a field's maximum.

The sum was measured as a whole on 4 December 2026: the slimmed `main` against `pre-slim`, built on the same machine, five rounds of runs in the order A B B A, standard tier at 1, 4 and 16 threads and the large production cases at 16. Where a piece's own number says otherwise, these measured sums hold.

- The production 3D cases are as fast or 2 to 6% faster, most at 16 threads. Peak memory moved by less than 2% in every case.
- `viscoelastic_2d` is 4% slower at 1 thread, 7% at 4 and 9% at 16, more than the Newton solver and the short-history path showed alone.
- `rate_state_3d`, the regularised rate-and-state case at 128x128, is 3% slower at 1 thread, 6% at 4 and 4% at 16, which no single change had shown. It executes 14% more instructions: with upstream's formulations the friction law's state term is computed again in every Newton iteration. The other rate-and-state cases execute 6 to 7% more and lose no time.
- `bimaterial_3d` is about 5% slower at 4 threads (rounds spread widely), `bimaterial_2d` 3%.
- With `OMP_WAIT_POLICY=passive` the two small 2D rate-and-state cases are 1.4x to 1.9x slower at 8 to 16 threads (`mode2_rate_state_2d` only at 16), while `bimaterial_2d` and `mode2_slip_weakening_2d` are 7 to 14% faster and `viscoelastic_2d` within 2%.

Kept after measuring: threads in the viscoelastic law, the two sides side by side on medium grids, the skipping of exactly-zero inputs, the buffered output, huge pages, the AVX2 sweep and the blocked FFTs.

## Speed after each branch

Branches 01 to 14 of the [upstream series](../upstream-series.md) timed on 4 December 2026 on the 16-core cloud machine in one session: the three production cases at 256x256, the library of upstream and of each branch with the benchmark cases of `main`, wall time of the whole run, median of 3 to 5 repetitions, neighbours timed in A B B A order. Medians per branch: [series-speed.csv](../figures/data/series-speed.csv). Upstream's own 16-thread runs drifted by about 10% over the session, so the 16-thread ratios of upstream to 05 carry that much (with upstream's fastest runs the top is about 22x on slip weakening instead of 26x); the one-thread column spreads below 1%. 01 and 02 were not timed on their own, 03, 05 and 14 only at 16 threads.

Speedup over upstream after each branch:

| after | 1 thread: slip weakening | rate and state | rough surface | 16 threads: slip weakening | rate and state | rough surface |
|---|---:|---:|---:|---:|---:|---:|
| upstream | 321 s | 330 s | 701 s | 72.2 s | 77.4 s | 142.5 s |
| 03 | | | | 1.14 | 1.09 | 1.13 |
| 04 | 1.02 | 1.00 | 1.02 | 1.06 | 0.97 | 1.09 |
| 05 | | | | 1.19 | 1.09 | 1.22 |
| 06 | 9.18 | 7.21 | 9.26 | 7.26 | 3.65 | 6.27 |
| 07 | 12.57 | 9.06 | 12.50 | 7.82 | 3.81 | 6.78 |
| 08 | 12.27 | 9.77 | 12.30 | 7.55 | 3.80 | 6.52 |
| 09 | 12.30 | 9.79 | 12.26 | 11.40 | 4.48 | 9.01 |
| 10 | 12.43 | 9.77 | 12.33 | 24.89 | 4.54 | 22.86 |
| 11 | 12.31 | 11.34 | 12.30 | 25.96 | 23.51 | 23.70 |
| 12 | 12.37 | 15.57 | 12.25 | 23.97 | 28.45 | 22.95 |
| 13 | 12.38 | 15.51 | 12.28 | 26.11 | 29.91 | 24.09 |
| 14 | | | | 26.24 | 28.74 | 24.82 |

Each branch against the branch below (above 1: faster; a star: the ranges of the repetitions do not overlap), with the peak memory. At one thread 04 is compared with upstream and 06 with 04.

| branch | 1 thread: slip weakening | rate and state | rough surface | 16 threads: slip weakening | rate and state | rough surface | memory, this/below |
|---|---:|---:|---:|---:|---:|---:|---|
| 03 | | | | 1.14* | 1.09 | 1.13* | 1.00 |
| 04 | 1.016* | 0.997 | 1.018* | 0.93* | 0.90* | 0.96 | 1.00 |
| 05 | | | | 1.12* | 1.12* | 1.12* | 1.00 |
| 06 | 9.04* | 7.23* | 9.09* | 6.11* | 3.35* | 5.15* | 0.75 |
| 07 | 1.37* | 1.26* | 1.35* | 1.08 | 1.05 | 1.08* | 1.00 |
| 08 | 0.976 | 1.079* | 0.984* | 0.97 | 1.00 | 0.96 | 1.00 |
| 09 | 1.002 | 1.002 | 0.996 | 1.51* | 1.18* | 1.38* | 1.00 |
| 10 | 1.010 | 0.998 | 1.006 | 2.18* | 1.01 | 2.54* | 1.00 |
| 11 | 0.991 | 1.160* | 0.997 | 1.04 | 5.18* | 1.04 | 1.00 |
| 12 | 1.004 | 1.374* | 0.996 | 0.92 | 1.21* | 0.97 | 1.00, 0.55 for rate and state |
| 13 | 1.001 | 0.996 | 1.002 | 1.09 | 1.05 | 1.05 | 1.00 |
| 14 | | | | 1.01 | 0.96 | 1.03 | 1.00; 0.58 to 0.62 with the single-precision history |

The starred 16-thread ratios of 03, 04 and 05 are the machine's drift, not effects of those branches: 05 adds only a class that nothing calls, and a second batch gave 04 and 05 the same time. Peak memory is 1447 MiB for upstream to 05, 1075 MiB from 06 on and 586 MiB for rate and state from 12 on. Two smaller timings on the same machine, 5 interleaved runs each: 08 makes the 2D cases faster on one thread (`mode2_rate_state_2d` 1.57x, `mode2_slip_weakening_2d` 1.16x, `bimaterial_2d` 1.11x, standard grids) and changes nothing measurable on 16 threads; 13 makes one dump of a field of 65,536 values 3.5x faster as text (13.6 to 14.0 ms down to 3.9 ms) and 3.6x to 4.4x as binary (1.10 to 1.36 ms down to 0.31 ms), medians of 200 dumps, while the output case `asperity_restart_3d_output` stays within 2%.

Branch 15 came later and was timed only on the maintainers' node, since that cloud machine no longer exists, so the figure of the series keeps fourteen points. It is the split that [job A](#job-a-the-split-of-modes-between-threads) timed against 14's dynamic schedule at 1024x1024: the same time at 16 and 32 threads, 1.08x faster with rate and state and 1.11x with slip weakening at 64 threads, the same peak memory and the same bits.
