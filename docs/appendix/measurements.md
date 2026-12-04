# Measurements

The numbers behind [results.md](../results.md), each with when and on what code it was taken. The tables of the final run are placeholders until the run is in; each names the file of the run that fills it. The pages and tables as they were before the code was slimmed are at the tag [`pre-slim`](https://github.com/thomas0903/cracklet-fast/tree/pre-slim/docs).

## Method

### The machine

The final run uses one cloud machine: AMD EPYC Milan, 16 vCPUs, one socket, 30 GiB, AVX2 without AVX-512, Ubuntu 24.04, GCC 13.3, FFTW 3.3.10, transparent huge pages in `madvise` mode. Both codes are Release builds with OpenMP and upstream's flags (`-O3 -DNDEBUG -DAKANTU_NDEBUG`); the fork adds `-fno-math-errno` and picks its AVX2 sweep at load time. Timing runs held the machine alone.

### The targets

Set by the owner at the start: at least 10x less wall time than upstream for the whole run at every thread count from 1 to 16, 3D first and 2D too; never slower than upstream; memory at or below upstream's; the same results up to roundoff. The maintainers' answers added 32 and 64 threads on their two-socket nodes.

Where each target stands: {{TARGETS_TABLE}} (filled from `compare-standard.md`, `compare-large.md` and `compare-xlarge.md` of the run; the rows for Intel, 32 and 64 threads and two sockets come from the sections below).

### The cases

The maintainers run the rate-and-state and the slip-weakening law in 3D, with the same material on both sides, on 4096x4096 grids for at least 20 000 steps, with `tcut = 100` and `beta = 0.2`, on nodes with two Intel Ice Lake sockets (Xeon Platinum 8360Y, 36 cores each), 16, 32 or 64 OpenMP threads per job and 7000 MiB per requested core. They named `examples/005_friction/mode_II_slip_weakening.cc` and `mode_II_rate_and_state.cc` as representative. These became the production cases:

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

A history fills one entry per step, so the convolution, which dominates a step, costs less early in a run. In the last fifth of a 20 000-step run the histories are 99.6% full; in the last fifth of the benchmark runs 92% (256x256), 84% (512x512) and 80% (1024x1024). The production cases also time their last fifth of steps, and `compare.py` gives a speedup for it, the better estimate for a long run. [benchmarks/README.md](../../benchmarks/README.md#how-full-the-convolution-histories-get) has the fill of every case.

### Tiers and what the numbers mean

The standard tier runs every case at 1, 2, 4, 8 and 16 threads (`rough_surface_3d` and `asperity_restart_3d_output` at 1, 4 and 16), three repetitions, five at 16 threads, field dumps at every thread count. The large tier runs the 3D cases at four times the grid points; the xlarge tier the three production-type cases at 1024x1024 on 16 threads, once.

- Speedup is upstream's wall time of the whole process, set-up and output included, divided by the fork's, both medians over the repetitions.
- Both codes run the same sources, compiler and settings. Upstream's baseline in `benchmarks/results/` was recorded on 1 and 2 December 2026 on a machine of the same type, so every speedup compares two sessions, and `compare.py` says "different sessions". On 2 December upstream timed again next to the fork was within 2% of the baseline at one thread and 4 to 11% slower at 16 threads, so the 16-thread speedups, if anything, err low.
- Peak memory is the largest resident set over the repetitions, from `os.wait4`.

## Tolerances and differences

`compare.py` compares the final fields (displacements, velocities, tractions, strengths, crack state, state variable), the binary output files and a time series of observables (crack tip, energies, probe values) with upstream's. A field passes when its largest difference is at most 1e-9 of the field's largest magnitude and its relative L2 difference at most 1e-10; an observable passes at 1e-9 of its largest magnitude. Any NaN or infinity fails.

The margins: upstream at different thread counts on small grids differs from itself by up to 6e-13, about three orders of magnitude below the tolerance, and a change of 1e-8 in every value fails it (`selftest_compare.py` checks this in CI). In the run of 2 December the largest difference between the fork and upstream was about 4e-12 of the field's maximum (`mode2_rate_state_2d` velocities after 20 000 steps), 250 times below the tolerance. The slimmed code gives the same bits as that code on Linux x86-64.

The tolerance is relative to the whole field on purpose: each value comes out of spectral sums over the whole field, so its roundoff scales with the field's maximum. Value by value, relative differences reach 5e-8 for values a millionth of the maximum.

Largest difference per case in the final run: {{TABLE_DIFFERENCES}} (filled from the correctness tables of `compare-standard.md`, `compare-large.md` and `compare-xlarge.md`: worst field, largest difference over the field maximum, relative L2, worst observable).

## Standard tier

Upstream: [benchmarks/results/upstream-standard.md](../../benchmarks/results/upstream-standard.md). The fork, with speedup and peak memory against upstream: {{TABLE_STANDARD}} (filled from `compare-standard.md` and `summary-standard.md`).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../figures/speedup-other-3d-dark.svg">
  <img alt="Speedup against threads for the five 3D cases other than the production cases, on the standard grids and on grids with four times the points, with the 10x line; points below it drawn as open markers" src="../figures/speedup-other-3d-light.svg">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../figures/speedup-2d-dark.svg">
  <img alt="Speedup against threads for the five 2D cases with the 10x line: above it at one and two threads for most cases, below it from four threads up; points below it drawn as open markers" src="../figures/speedup-2d-light.svg">
</picture>

## Large and xlarge tiers

Upstream: [upstream-large.md](../../benchmarks/results/upstream-large.md), [upstream-xlarge.md](../../benchmarks/results/upstream-xlarge.md). The fork: {{TABLE_LARGE}} (filled from `compare-large.md` and `summary-large.md`) and {{TABLE_XLARGE}} (from `compare-xlarge.md` and `summary-xlarge.md`).

Why the speedup falls with the grid, measured on 2 December 2026 on the code before the slimming, slip weakening at 16 threads over the last fifth of the steps: upstream's time per grid point and step stays flat (1.18, 1.12 and 1.13 µs at 256x256, 512x512 and 1024x1024) while the fork's grows (0.051, 0.068 and 0.077 µs). At 1024x1024 the fork spent 29% of its samples completing the lanes of the current block and 22% in the sweep: the work that touches every mode at every step and streams through more memory as the grid grows.

## Memory and the core requests

A core request on the maintainers' cluster gives 7000 MiB per core: 16, 32 and 64 cores are 117, 235 and 470 GB (109.4, 218.75 and 437.5 GiB). GB means 10^9 bytes, GiB 2^30.

Peak memory per grid point is nearly constant at fixed `tcut` and `beta`, so a 4096x4096 run is projected linearly from the 1024x1024 runs. Projections from the final run: {{TABLE_MEMORY}} (filled from `summary-xlarge.md`: upstream, the fork with two engines, with one engine and with the single-precision option, in GiB and GB, with the smallest request that holds each).

What the measurements before the slimming gave (2 and 3 December 2026; the slimmed code stores the same arrays, without a padding of the kernel rows that was a few bytes per row):

- Upstream: 22.1 KiB per grid point, 380 GB (354 GiB) at 4096x4096, the 64-core request.
- The fork with two engines: 16.5 KiB per point, 0.75 of upstream, 283 GB (264 GiB), also the 64-core request. To fit 235 GB it would need about a sixth less.
- With one engine, which a rate-and-state run keeps throughout: about 0.54 of that, 152 GB (142 GiB), the 32-core request. A cohesive law gets its second engine at the first step, so size a slip-weakening job for two.
- The single-precision option: 0.58 of the default build, about 164 GB with two engines, the 32-core request with either law.

Most of it is the convolution history, the same values as upstream's ([accounting](design-details.md#memory)). In the run of 2 December `bimaterial_2d` was the one case where the fork used more memory than upstream, 2% more, for a reason not investigated.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../figures/memory-ratio-dark.svg">
  <img alt="Peak memory of the fork divided by upstream's for every case at its largest grid, one bar per case, with a line at 1 for upstream" src="../figures/memory-ratio-light.svg">
</picture>

## The 2D cases

From four threads up the 2D cases stay below 10x. `viscoelastic_2d` also misses at one and two threads: its law runs upstream's Newton solver, gains little over upstream and takes about a quarter of a one-thread run.

A 2D step of the fork lasts a fraction of a millisecond at 16 threads, over a few hundred modes. Each parallel region leaves a few microseconds of work per thread, about what starting the region and its closing barrier cost, so every further region loses time. Profiles at 16 threads, on 2 December 2026 on the code before the slimming, found 72 to 84% of the CPU samples in threads waiting in the OpenMP runtime, against 16 to 42% for upstream, whose steps are six to nine times longer and worth sharing.

The point loops and the cohesive law on threads at these sizes, and the engine's in-block pushes on threads, were tried and lost time almost everywhere.

What would be needed is the whole step in one parallel region, with barriers between the stages. The staged public calls (`updateDisplacements`, `fftOnDisplacements`, `computeStress`, `computeInterfaceFields`, `increaseTimeStep`) cannot share a region, so this needs a new entry point for a whole step. Its gain was estimated at 20 to 30%, not enough for 10x on `viscoelastic_2d` and `rate_state_2d`, and the owner's rule was to stop at 10x unless going further costs no readability. Production runs are 3D. Some pieces dropped in the slimming made a few 2D rows slower ([last section](#what-the-reduction-of-the-code-cost)).

## Intel Ice Lake

The maintainers' nodes have Intel Ice Lake CPUs with AVX-512; the benchmark machine has neither. On 2 December 2026 a 4-core Intel Ice Lake cloud machine (Xeon Platinum 8375C, 8 hardware threads, GCC 13.3) timed upstream and the fork in one session, two repetitions, with the code of that day.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../figures/intel-icelake-dark.svg">
  <img alt="Speedup against threads (1, 4 and 8) for five 3D cases on a 4-core Intel Ice Lake machine: every point lies above the 10x line, the lowest at 10.2x" src="../figures/intel-icelake-light.svg">
</picture>

Every row was 10.2x to 14.7x faster than upstream, with the fields within tolerance. 8 threads means two per core.

The same machine decided the AVX-512 version of the sweep. It gave the same bits as the AVX2 version on every test program, five field dumps and restarts both ways, but ran 7 to 10% slower at 1 to 8 threads (six runs each, builds interleaved, ranges that never overlapped). The clock measured 3.17 GHz after 512-bit multiply-adds against 3.36 GHz after 256-bit ones, and the AVX-512 version limited to 256-bit vectors tied the AVX2 one. It was removed, so AVX-512 machines run the AVX2 sweep, which a CI job checks under Intel SDE. The slimmed code was not timed on that machine.

## 16 to 64 threads

On 2 and 3 December 2026 one socket of a shared 96-core AMD EPYC 9654 server (Zen 4, AVX-512, four NUMA nodes of 24 cores) timed the thread counts the maintainers use, with the code of that day. Other users kept 25 to 60 hardware threads busy and the memory was fragmented. [benchmarks/results/many-threads-epyc9654.md](../../benchmarks/results/many-threads-epyc9654.md) is the full record.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../figures/epyc9654-speedup-dark.svg">
  <img alt="Wall time of rough_surface_3d 1024x1024 for 600 steps at 16, 32 and 64 threads on a 96-core server: upstream 626, 548 and 596 s, fork 56, 45 and 51 s" src="../figures/epyc9654-speedup-light.svg">
</picture>

- `rough_surface_3d` 1024x1024: 11.3x at 16 threads, 12.2x at 32, 11.8x at 64 with bound threads. Upstream got no faster beyond 16 threads. Fields agreed with upstream to 3.4e-14, and the fork's at 32 and 64 threads were bitwise those at 16.
- At 64 threads the time loop varied twofold with the other users' load. The sweep and the in-block pushes needed about twice the CPU time at 64 threads as at 16 for the same work, while waiting in the OpenMP runtime stayed below 10%: the limit is the memory system, not serial code.
- Placement, `rough_surface_3d` 512x512, time loop, 32 threads over 2 NUMA nodes and 64 over 3, against bound threads (`OMP_PROC_BIND=close OMP_PLACES=cores`): unbound threads 10% slower at 32, many times slower at 64; all memory on one node 37% and 78% slower; `numactl --interleave` over the threads' nodes 12% and 14% faster.
- GCC 11 could not pick the AVX2 sweep, so its builds ran the baseline sweep, 7 to 8% slower in the time loop at 16 threads. The slimmed code dropped the fix, so this holds again.

Not measured: two sockets. The slimmed code shares the modes between threads with a dynamic schedule instead of that code's work-balanced split, which kept each thread on the memory it had first touched in one-engine runs; the effect at 32 to 64 threads is not measured.

## Single precision

Measured on 3 December 2026 on the benchmark machine, when the option `CRACKLET_SINGLE_PRECISION_HISTORY` was added.

- Memory: 0.585, 0.581 and 0.578 of the default build for the production cases at 256x256, 512x512 and 1024x1024.
- Speed, builds interleaved: within 1% of the default build at 1 and 4 threads on the 3D cases; 10 to 13% faster at 16 threads at 256x256 and 10 to 20% at 512x512, where the sweep is limited by memory traffic. It executes 10 to 13% more instructions, one conversion per history value read, so on a machine limited by arithmetic the low thread counts could be slower. Not measured on Ice Lake.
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

Each threshold is one number for every team size, and none depends on how idle threads wait. The rules of the code before for small teams and sleeping threads, and their measurements, are at the tag `pre-slim`.

The measurements below were taken on 1 and 2 December 2026 on the 16-core EPYC Milan machine with GCC 13.3 and the default wait policy, when each rule was set. They still describe the slimmed code where it runs the same loops; measure again before a new decision.

- One threshold for all point loops. Every point loop gives a thread the same block of points, so a thread mostly reads what it wrote in the loop before. A serial loop after a threaded one loses this: on 16 threads the serial loops were 3 to 6 times slower than on one thread, and a law left serial between threaded loops was 2.5 times slower on two threads.
- Point loops from 4096 points. 3D asperity case at 128x32 on 16 threads: 0.31 ms per step with every point loop on threads, 0.62 ms with only the law. Putting the point loops and the viscoelastic law on threads took `rough_surface_3d` 256x256 from 8.52 to 6.01 s at 16 threads and from 19.04 to 17.21 s at 4, and `viscoelastic_2d` from 1.06 to 0.75 s at 16.
- The two sides side by side. Asperity case at 256x64: the step went from 1.42 to 0.92 ms on 16 threads and from 1.99 to 1.48 ms on 4; on two threads at 4096 points, from 0.57 to 0.54 ms.
- Viscoelastic law from 512 points (a point costs about 220 ns, 20 times a point of `CohesiveLaw`). `viscoelastic_2d` solve time, law serial against on threads, measured before the fork rewrote the solver (the slimmed code has upstream's again): 1.81 against 1.73 s on 2 threads, 1.39 against 1.22 s on 4, 1.09 against 0.75 s on 16. Smaller interfaces were not measured.
- Rate and state law from 256 elements (an element costs about 100 ns). `computeInterfaceFields`, serial against threaded: 0.036 against 0.035 ms at 256 elements on 2 threads, 0.040 against 0.020 ms on 16; 0.41 against 0.28 ms at 4096 elements on 2 threads, 0.42 against 0.12 ms on 16.
- Full teams. Every region takes the whole team, also when two threads work: with `num_threads(2)` on the FFTs of the two sides, the push after them was 0.6 ms slower per step on 16 threads, because GCC's runtime ends the threads a smaller team leaves out and starts new ones.

## FFTs

On planes of 2^16 points or more each 2D FFT runs as 1D FFTs over fixed blocks of rows, then of columns, shared by the threads; smaller planes and lines keep upstream's plan for the whole grid. Measured on 1 December 2026 (16-core EPYC Milan, FFTW 3.3.10, GCC 13): time per step of the four transforms inside time steps of the 3D asperity case. The code before used FFTW's whole-grid plan, multi-threaded on grids of at least 2^18 points whose sides are powers of two. Before / rows then columns:

| grid | 1 thread | 2 threads | 4 threads | 16 threads |
|---|---|---|---|---|
| 512x128 | 2.38 / 2.43 ms | 2.09 / 1.82 ms | 2.11 / 1.07 ms | 2.51 / 0.52 ms |
| 1000x1000 | 74.4 / 74.6 ms | 73.3 / 39.4 ms | 74.2 / 21.5 ms | 72.9 / 10.2 ms |
| 1024x1024 | 70.4 / 72.6 ms | 43.2 / 38.8 ms | 23.0 / 21.2 ms | 10.6 / 9.7 ms |
| 2048x2048 | 369 / 368 ms | 221 / 197 ms | 121 / 104 ms | 57.3 / 50.3 ms |

At 4096x4096 on 16 threads, once: 254 against 324 ms. With idle threads sleeping the gains were smaller but remained. Peak memory does not change.

- Why 2^16 points. On smaller grids rows then columns was 6 to 10% slower on one thread and lost badly with sleeping threads (256x64 on 16 threads: 1.75 against 0.61 ms). On some grids the two methods give different bits, so the choice depends on the grid only, never on the threads or the environment.
- On one thread the FFTs alone were 2.5% slower on 512x128, 1.3% on 1000x1000 and 0.9% on 1024x1024, 0.1 to 0.3% of the run time; the whole-grid plan on one thread would make results depend on the thread count.

## Huge pages

On Linux the engine asks for transparent huge pages for its history, partial sums and block buffer, unless `CRACKLET_HUGE_PAGES=0`. Results do not depend on it. Two measurements on the code before the slimming, which has the same hint:

- On the benchmark machine, where huge pages are available, turning the hint off cost 4 to 22% of the whole run, most at 16 threads on larger grids (`rough_surface_3d` 512x512: 26.2 s with the hint, 32.0 s without).
- On the 96-core server, whose memory was fragmented, every first write in an advised range tried to compact memory and nearly always failed. `rough_surface_3d` 1024x1024 for 600 steps took 55.1 s with the hint and 39.6 s without at 16 threads (set-up 16.0 against 1.3 s, time loop 37.5 against 37.2 s), and 40.2 against 22.4 s at 64.

The hint stays on because the maintainers' runs are long: on fragmented memory the cost is paid once, at set-up, while the gain comes back in every step. Not measured: a long run on fragmented memory. [design-details.md](design-details.md#known-limits) says how to tell which case a machine is in.

## What the reduction of the code cost

To make the fork small enough to review, the library dropped pieces that gave less than about 2% on the production cases for the code they took. The costs were measured when each piece was dropped, against the code before, on the 16-core machine. On Linux x86-64 the results stayed bitwise the same, apart from the zeros of the last row; on macOS ARM one restart test moved by 3e-14 of a field's maximum.

| dropped | what it cost |
|---|---|
| Thresholds that followed how idle threads wait (`OMP_WAIT_POLICY`, `GOMP_SPINCOUNT`, `KMP_BLOCKTIME`), and larger ones for teams of two or three threads | production nothing; with `OMP_WAIT_POLICY=passive` the small 2D rate-and-state cases 1.4 to 1.9 times slower at 8 to 16 threads; with the defaults `rate_state_2d` about 5% slower at 2 threads |
| The fork's rewrite of the viscoelastic Newton solver | `viscoelastic_2d` 4 to 5% slower at 1 to 4 threads |
| The state update split out of the rate-and-state formulations | up to 1.6% on `mode2_rate_state_3d` at one thread; 2D rate and state about 1.5% at one thread |
| Cohesive formulations called without virtual calls | production within noise; `bimaterial_2d` 2% at 4 threads |
| A separate path for histories shorter than a block | `viscoelastic_2d` about 4% at 16 threads; production 1 to 4% faster at one thread |
| The work-balanced split of the modes between threads | production 0 to 4% faster; 2D up to about 4% slower at 4 threads; not measured at 32 to 64 threads or on two sockets |
| One parallel region for all of `computeStress` on small planes | 1 to 2% on small 3D grids (`asperity_3d` 128x32) at 4 and 16 threads; production nothing |
| The fork's restructuring of the points dumper | a points dump back to about upstream's cost, microseconds; one kind of text dump 4% slower per dump |
| A second way to pick the AVX2 sweep with GCC 11 | GCC 11 builds run the baseline sweep, 7 to 8% slower at 16 threads and 22% at one; the cluster uses GCC 13 |
| The build options `CRACKLET_OPTIMIZE_FOR_HOST_CPU` and `CRACKLET_SWEEP_VERSIONS` | none |
| Threads and the shared solver in `RateAndStateLaw::computeNextAverageVelocity` | none measured: no case, example or benchmark calls it |
| Zeros of the other sign recorded when one engine serves both sides | none in results; the bottom restart file can differ from a two-engine run's in the sign of a few exact zeros |
| All of them together, the slimmed `main` against `pre-slim` | {{SLIM_COST_TOTAL}} (filled from the run's comparison of the two on the production cases) |

Kept after measuring: threads in the viscoelastic law, the two sides side by side on medium grids, the skipping of exactly-zero inputs, the buffered output, huge pages, the AVX2 sweep and the blocked FFTs.
