# Benchmarks

How the speed and correctness numbers of the fork were produced, what they mean, and the results against upstream cRacklet `64520a3`. The mechanics (building, running, file formats, every option) are in [../benchmarks/README.md](../benchmarks/README.md), and every table behind the figures on this page is in [benchmark-tables.md](benchmark-tables.md).

Status: the results come from the final official run of the first phase of the work, on 2 December 2026, of `main` at `23fa345`, on the benchmark machine with nothing else running, unless a section names another source. Pull requests merged after that run are not in these numbers.

## Contents

1. [Results in brief](#results-in-brief)
2. [Where the targets stand](#where-the-targets-stand)
3. [What the maintainers run, and the cases that stand for it](#what-the-maintainers-run-and-the-cases-that-stand-for-it)
4. [Method](#method)
5. [Intel Ice Lake](#intel-ice-lake)
6. [16 to 64 threads on a 96-core server](#16-to-64-threads-on-a-96-core-server)
7. [Memory, and the core request at 4096x4096](#memory-and-the-core-request-at-4096x4096)
8. [The 2D cases above four threads](#the-2d-cases-above-four-threads)
9. [What is not measured](#what-is-not-measured)
10. [Reproducing the numbers](#reproducing-the-numbers)

## Results in brief

On the maintainers' production cases the fork is 10x to 22x faster than upstream at every thread count from 1 to 16, with the same results up to roundoff. Some rows of the other cases end below 10x: five 3D rows just under it, and most 2D rows from four threads up. Every case is faster than upstream at every thread count.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-production-3d-dark.svg">
  <img alt="Speedup over upstream against OpenMP threads for the three production 3D cases at 256x256: every point lies above the 10x target line, from about 11x at one thread to about 22x at 16" src="figures/speedup-production-3d-light.svg">
</picture>

The three production 3D cases stay above the 10x target at every thread count, and the speedup grows with the threads because the fork uses them better than upstream does.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/wall-time-1024-dark.svg">
  <img alt="Wall time at 1024x1024 on 16 threads, upstream against fork: 404 against 24 s for mode2_slip_weakening_3d, 442 against 29 s for mode2_rate_state_3d, 938 against 65 s for rough_surface_3d" src="figures/wall-time-1024-light.svg">
</picture>

On the largest grid that was run, a production run that took upstream almost seven minutes takes the fork 24 seconds.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-grid-size-dark.svg">
  <img alt="Speedup of the production 3D cases against grid size at 16 and at 4 threads: lower at 512x512 than at 256x256, level from 512x512 to 1024x1024, with 2048x2048 and 4096x4096 marked as not measured" src="figures/speedup-grid-size-light.svg">
</picture>

The speedup is lower on larger grids. Upstream's time per grid point stays flat as the grid grows while the fork's rises, because the work that touches every mode on every step takes a growing share ([the measurements](benchmark-tables.md#results-large-and-xlarge-tiers)). The maintainers run 4096x4096, which was not measured, and the speedup there may be lower than at 1024x1024.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-other-3d-dark.svg">
  <img alt="Speedup against threads for the five other 3D cases, on the standard grids and on grids with four times the points; five points lie just under the 10x line, drawn as open markers" src="figures/speedup-other-3d-light.svg">
</picture>

Five rows of the other 3D cases end just under 10x: two at one thread on the larger grids and three restart rows at 8 and 16 threads, the lowest at 9.4x.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-2d-dark.svg">
  <img alt="Speedup against threads for the five 2D cases: above 10x at one and two threads except viscoelastic_2d, below 10x from four threads up except bimaterial_2d at 16 threads" src="figures/speedup-2d-light.svg">
</picture>

The 2D cases reach 10x at one and two threads, except `viscoelastic_2d`, and fall below it from four threads up. A 2D step is so short that starting and closing the parallel regions costs about as much as the work they share; [The 2D cases above four threads](#the-2d-cases-above-four-threads) explains this and why the project stopped there.

The other results, each with its section below:

- Memory: the fork needs about a quarter less than upstream on the production cases and less in every case except `bimaterial_2d`, which needs 2% more. At 4096x4096 the measured fork needs the 64-core request on the maintainers' nodes, as upstream does; since [#67](https://github.com/thomas0903/cracklet-fast/pull/67) the rate-and-state case keeps one convolution engine and needs about half as much, which fits the 32-core request ([Memory](#memory-and-the-core-request-at-4096x4096)).
- Other machines: on a 4-core Intel Ice Lake machine every measured row stayed above 10x ([Intel Ice Lake](#intel-ice-lake)). On one socket of a 96-core AMD server the fork stayed 11x to 12x faster at 16, 32 and 64 threads ([16 to 64 threads](#16-to-64-threads-on-a-96-core-server)).
- Correctness: every field of every case stays within the tolerance of 1e-9 of the field maximum; the largest difference is about 4e-12, after 20 000 steps. Results do not depend on the thread count ([Method](#correctness-tolerances-and-measured-differences)).
- Not measured: a two-socket node, a 4096x4096 grid and a long run on fragmented memory ([What is not measured](#what-is-not-measured)).

## Where the targets stand

The owner's targets: at least 10x shorter end-to-end wall time than upstream at every thread count from 1 to 16, 3D first and 2D too, never slower anywhere; memory at or below upstream; results the same up to roundoff. The maintainers' answers added 32 and 64 threads on two sockets. Rows from the final run name no source; [benchmark-tables.md](benchmark-tables.md) has every row.

| target | outcome | source |
|---|---|---|
| 10x, 3D production cases, 1 to 16 threads | Met in every row: 10x to 22x on the whole run, 11x to 21x over the last fifth of the steps. The lowest row is `mode2_rate_state_3d` at 512x512 on 4 threads. | final run |
| the same on Intel | Met on a 4-core Ice Lake cloud machine at 1, 4 and 8 threads: 10x to 15x | [Intel Ice Lake](#intel-ice-lake) |
| 32 and 64 threads | About 12x at both on `rough_surface_3d` 1024x1024, on one socket of a shared server. Not measured on two sockets. | [#28](https://github.com/thomas0903/cracklet-fast/pull/28) |
| 10x, other 3D cases | Met in all but five of 38 rows, each just under (9.4x to 9.95x): `asperity_3d` 512x128 and `bimaterial_3d` 256x256 at one thread, `asperity_restart_3d` at 8 and 16 threads, `asperity_restart_3d_output` at 16 threads. | final run |
| 10x, 2D, 1 and 2 threads | Met by four of the five 2D cases. Missed by `viscoelastic_2d` (9.6x and 8.8x): its viscoelastic law is only 1.4x faster than upstream's (#24). | final run |
| 10x, 2D, 4 to 16 threads | Missed in 14 of 15 rows (6.5x to 9.6x); `bimaterial_2d` reaches 10.0x at 16 threads. The project stopped there ([why](#the-2d-cases-above-four-threads)). | final run |
| never slower | Met: every case faster than upstream at every thread count, the smallest factor 6.5x (`mode2_rate_state_2d` at 16 threads). | final run |
| memory at or below upstream | Met in every case except `bimaterial_2d` (2% more). The production cases need a quarter less, which is not enough to lower the core request at 4096x4096. | final run, #26 |
| same results | Met: every field and observable within the tolerances at every thread count, crack states identical, results independent of the thread count. They depend on the x86 instruction set at roundoff level, which upstream's did not. | final run, #26 |
| 32 and 64 threads on two sockets | Not measured. `benchmarks/cluster/bench_node.sh` measures it on one of the maintainers' nodes. | [What is not measured](#what-is-not-measured) |


## What the maintainers run, and the cases that stand for it

The maintainers told the owner on 2 December what their production runs look like ([questions-for-maintainers.md](questions-for-maintainers.md#answered)): the rate-and-state and the slip-weakening (cohesive) law, in 3D, with the same material on both sides, on power-of-two grids of 4096x4096 (larger if they could), for at least 20 000 steps, with a cut-off of `tcut = 100` and `beta = 0.2`. They run on cluster nodes with two Intel Ice Lake sockets (Xeon Platinum 8360Y, 36 cores each), one job per node with 16, 32 or 64 OpenMP threads and at most 7 GB of memory per requested core. They accept differences at roundoff level when the verification outputs stay the same, and they confirmed that frictionless contact without a contact law is the intended behaviour.

They named two programs as representative: `examples/005_friction/mode_II_slip_weakening.cc` and `examples/005_friction/mode_II_rate_and_state.cc`, the second with its open-ended loop replaced by a step limit. Both are 2D programs with the single-material constructor and no step count given to the model. [#26](https://github.com/thomas0903/cracklet-fast/pull/26) made them benchmark cases in 2D and in 3D, and these production cases lead every table on this page:

| case | from | what it is | standard tier | large | xlarge |
|---|---|---|---|---|---|
| `mode2_slip_weakening_3d` | `mode_II_slip_weakening.cc` | 3D construction of this project: single material, full histories (`nb_time_steps = 0`), tcut 100, beta 0.2, the example's law set-up, a broken circular patch that grows by itself as mode II along x and mode III along z | 256x256, 1000 steps | 512x512, 500 steps, 4 and 16 threads | 1024x1024, 400 steps, 16 threads |
| `mode2_rate_state_3d` | `mode_II_rate_and_state.cc` | 3D construction of this project: the same settings, standard rate-and-state law with aging, a Gaussian dip of the state variable in the centre from which the slip rate grows over a widening region | 256x256, 1000 steps | 512x512, 500 steps, 4 and 16 threads | 1024x1024, 400 steps, 16 threads |
| `rough_surface_3d` | `examples/007_rough_surfaces/onset_of_sliding.cc` | Homogeneous cohesive interface over a microcontact map, full histories, tcut 100, beta 0.2, binary output during the run; the program the JOSS paper ran at 4096x4096 | 256x256, 2000 steps | 512x512, 2000 steps, 4 and 16 threads | 1024x1024, 1000 steps, 16 threads |
| `mode2_slip_weakening_2d` | `mode_II_slip_weakening.cc` | The named program in 2D | 1024 elements, 5000 steps | | |
| `mode2_rate_state_2d` | `mode_II_rate_and_state.cc` | The named program in 2D | 512 elements, 20 000 steps | | |

How they differ from the named programs ([../benchmarks/README.md](../benchmarks/README.md#differences-from-the-upstream-programs) has every detail):

- The 2D cases are the named programs with a fixed number of steps and a stronger start. The review of #26 checked the constructor, material, load, law set-up and per-step sequence against the examples. Slip weakening launches its seed crack to 1.75 Griffith lengths instead of the example's 0.875: at the example's load 0.875 is below the critical length, and with upstream at 1024 elements the crack stopped once the launch ended. Rate and state lowers the state by 99% of its mean at step 5 instead of the example's relative change of about 1e-4, which would need far more steps than a benchmark can afford to leave the quasi-static phase.
- The 3D cases are this project's constructions. They run the same per-step code as the 2D programs, with the law set up the same way, but the nucleation had to change: `launchCrack` would grow a crack uniform in z, and `perturbState` runs along the flattened element index. Upstream has one maintainer-written 3D rate-and-state program, `examples/python/003-mode-III-RAS-3D`; it uses mode III, the regularised law, beta 0.1, capped histories and a perturbation of the slip rate, so it is the source of the older case `rate_state_3d` but not of the production case.
- The rate-and-state parameters are a guess. `mode_II_rate_and_state.cc` reads `input_PMMA.dat`, which is not in the upstream repository. The cases use the PMMA values of `input_pulse_PMMA.dat` from the same directory and k = 1; `tests/friction/test_rate_and_state_PMMA.cc` uses the same D, a, b, v*, phi* and k, with f0 0.285 instead of 0.28. The question is open with the maintainers.
- At the end of every 3D run the rupture is still active: slip weakening has 55%, 6.5% and 2% of the interface broken at 256x256, 512x512 and 1024x1024 with a process zone still moving; rate and state has 54%, 26% and 20% of the interface slipping faster than 2 mm/s, a slow acceleration rather than a dynamic front. In 2D the rate-and-state interface slides uniformly from about step 6000 of 20 000 on.

With the rate-and-state law the normal displacement stays exactly zero on both sides for the whole run, so since [#24](https://github.com/thomas0903/cracklet-fast/pull/24) the sweep skips two of its five convolutions there; with slip weakening it skips nothing ([design/convolution-engine.md](design/convolution-engine.md#inputs-that-are-exactly-zero)).

### The last fifth of the steps

A production run is 20 000 steps or more, and every mode keeps its full history. The history fills one entry per step, so the convolution, which dominates a step, costs less early in a run than in the bulk of a long one. In the last fifth of a 20 000-step run the histories are 99.6% full; in the last fifth of the benchmark runs they are 92% (256x256, 1000 steps), 84% (512x512, 500 steps) and 80% full (1024x1024, 400 steps). The production cases therefore print the wall time of their last fifth of steps (`tail_s`), and `compare.py` gives a second speedup for it and fails a row when either speedup is below `--min-speedup`. The last-fifth speedup is the better estimate of what a long run gains; the whole-run speedup includes set-up and the cheap early steps.

### The other cases

The other benchmark cases cover the rest of the library: bimaterial interfaces, contact, restarts, output, the viscoelastic law, the regularised rate-and-state law and long 2D runs. Each is a copy of an upstream test or example that takes its grid and step count from the command line.

| case | from upstream | stands for | standard tier |
|---|---|---|---|
| `asperity_3d` | `tests/asperity_3d/test_asperity.cc` | The case the project started from: 3D bimaterial interface, cohesive law, an asperity, regularized Coulomb contact. The 10x target was first stated on it. | 256x64, 600 steps |
| `asperity_restart_3d` | `single_asp_3d.cc`, `test_asperity_restart.cc` | Restart files: a 2D launch, a 2D-to-3D restart, a 3D pause and a 3D-to-3D restart | 256x64, 400 steps |
| `asperity_restart_3d_output` | as above | The same with the example's output files and per-step crack tip search | 256x64, 400 steps |
| `bimaterial_3d` | `tests/bima_fract_3d/test_alu_homa3d.cc` | 3D mixed-mode fracture between aluminium and Homalite | 128x128, 400 steps |
| `rate_state_3d` | `examples/python/003-mode-III-RAS-3D` (ported to C++) | 3D regularized rate and state friction | 128x128, 400 steps |
| `bimaterial_2d` | `tests/bima_fract/test_bima_fract.cc` | 2D bimaterial fracture with contact | 2048 points, 3500 steps |
| `rate_state_2d` | `tests/friction/test_rate_and_state_PMMA.cc` | 2D rate and state friction, a long run | 256 points, 20001 steps |
| `viscoelastic_2d` | `tests/cohesive_law_viscoelastic/test_cohesive_viscoelastic.cc` | 2D viscoelastic cohesive law | 512 points, 5000 steps |

Four of these pass their step count to the model, as their upstream programs do, which caps every history at that length. Their histories never fill the way a production run's do (`asperity_3d` reaches 87% full at the end and averages 64% of the full convolution cost over the run; [../benchmarks/README.md](../benchmarks/README.md#how-full-the-convolution-histories-get) has the table for every case).

## Method

### The machine

Every timing in the official tables comes from one virtual machine: AMD EPYC Milan, 16 vCPUs (one thread per core, one socket), 30 GiB, AVX2 and FMA (no AVX-512), Ubuntu 24.04, Linux 6.8, GCC 13.3, FFTW 3.3.10, GSL 2.7.1, transparent huge pages in `madvise` mode. Release builds with OpenMP and upstream's flags (`-O3 -DNDEBUG -DAKANTU_NDEBUG`), plus `-fno-math-errno` for the fork since #15; no `-march=native`. The fork runs its AVX2 sweep there. Timing runs held the machine alone through an exclusive lock; builds and correctness runs of other agents ran in between, and nothing else ran during the final run. Measured memory read bandwidth: 33 GB/s on one thread, 94 GB/s on four, 110 GB/s on 16.

### Tiers and repetitions

The standard tier runs every case at 1, 2, 4, 8 and 16 threads (`rough_surface_3d` and `asperity_restart_3d_output` at 1, 4 and 16), with three repetitions and five at 16 threads, and field dumps at every thread count (`--dump-threads all`). The large tier runs the 3D cases at four times the grid points, with three repetitions and field dumps at the lowest and highest thread count. The xlarge tier runs the three production-type cases at 1024x1024 on 16 threads once. [../benchmarks/README.md](../benchmarks/README.md#size-tiers) lists every size and how the step counts were chosen: the upstream baseline of the production cases alone took 3.3 hours.

### What the numbers mean

- Speedup is the wall time of the whole process, from start to exit (set-up, kernel loading, the time loop and output included), of upstream divided by that of the fork, both medians over the repetitions. `compare.py` also reports a speedup from the fastest repetitions and, for the production cases, the speedup of the last fifth of the steps.
- Upstream was timed on the same machine with the same compiler and settings, from the same benchmark sources. The committed upstream baseline (`benchmarks/results/`) was measured in sessions on 1 and 2 December. A verdict from one session would mean timing upstream next to the fork, which takes more than a day of machine time for all tiers; `compare.py` labels a verdict across sessions "different sessions". The production cases of #26 were timed for upstream and the fork in one session. The final session also re-timed upstream on the headline rows, to measure how far the machine drifted since the baseline (below).
- Two sources give slightly different upstream times for the 256x64 asperity case: the project baseline measured with a timing script on 1 December (37.6 s at one thread, 9.33 s at 16) and the harness baseline (38.86 s and 9.41 s). Pull request texts that quote 37.6 s use the first; this page uses the second.
- Peak RSS is the largest resident set of the process over the repetitions, from `os.wait4`.
- `run.py` checks the CPU time of every run against its thread count, so a run whose threads did not get a core each is flagged and fails the comparison.

### Drift between the sessions

The committed upstream baseline is from 1 and 2 December, and a virtual machine can drift between sessions. The final session timed upstream again on eight headline rows: at one thread it was within 2% of the baseline, and at 16 threads it was 4 to 11% slower. The speedups on this page, computed against the committed baseline, are therefore if anything on the low side at 16 threads; one run per row supports no more than that ([table](benchmark-tables.md#drift-upstream-timed-again)).

### Correctness tolerances and measured differences

For every case `compare.py` compares the final fields (displacements, velocities, tractions, strengths, crack state, state variable), the binary output files of the cases that write them, and a time series of observables (crack tip position, energies, probe values, maximum velocity jumps) with upstream's. A field passes when its largest difference is at most 1e-9 of the field's largest magnitude and its relative L2 difference at most 1e-10; an observable column passes at 1e-9 of its largest magnitude. Any NaN or infinity fails. The tolerances are about three orders of magnitude above the differences measured between upstream runs at different thread counts on small grids (up to 6e-13), and a 1e-8 change in every value fails them (`selftest_compare.py`, in CI).

The measured differences of every case are in [benchmark-tables.md](benchmark-tables.md#measured-differences-against-upstream). In the final run the largest is about 4e-12 of the field maximum (`mode2_rate_state_2d` velocities after 20 000 steps), the same at every thread count of a case; every pull request merged after `1381ccb` gave results bitwise identical to the `main` it started from.

The tolerance leaves a wide margin, and it is relative to the whole field on purpose. Between `main` and upstream on the standard tier, at 1, 4 and 16 threads, the worst per-field difference is about 4e-12 against the limit of 1e-9. Compared value by value, the relative differences grow where values are small, up to 5e-8 for values a millionth of their field's maximum, while the absolute difference never exceeds about 4e-12 of the maximum: each value comes out of spectral sums over the whole field, so its roundoff scales with the field's maximum, not with the value.

## Intel Ice Lake

The maintainers' nodes have Intel Xeon Platinum 8360Y CPUs (Ice Lake server, AVX-512); the benchmark machine is an AMD EPYC Milan without AVX-512. On 2 December the project rented a 4-core Intel Ice Lake cloud machine (Xeon Platinum 8375C, 8 hardware threads) and timed upstream and the fork there in one session.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/intel-icelake-dark.svg">
  <img alt="Speedup against threads (1, 4 and 8) for five 3D cases on a 4-core Intel Ice Lake machine: every point lies above the 10x target line" src="figures/intel-icelake-light.svg">
</picture>

Every measured row stayed above 10x on that machine, and the fields passed the comparison with upstream. The same machine showed that the AVX-512 version of the convolution sweep, which no machine of the project had run before, gave the same bits as the AVX2 version but was 7 to 10% slower, so [#27](https://github.com/thomas0903/cracklet-fast/pull/27) removed it and AVX-512 machines now run the AVX2 sweep ([details and the table](benchmark-tables.md#intel-ice-lake)).

## 16 to 64 threads on a 96-core server

The benchmark machine has 16 cores. For the thread counts the maintainers use, the project used one socket of a shared 96-core AMD EPYC 9654 server (Zen 4, AVX-512, four NUMA nodes) with its owner's permission; other users kept part of it busy throughout. [../benchmarks/results/many-threads-epyc9654.md](../benchmarks/results/many-threads-epyc9654.md) is the full record ([#28](https://github.com/thomas0903/cracklet-fast/pull/28)).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/epyc9654-speedup-dark.svg">
  <img alt="Wall time of rough_surface_3d 1024x1024 for 600 steps at 16, 32 and 64 threads on a 96-core server: upstream 626, 548 and 596 s, fork 56, 45 and 51 s" src="figures/epyc9654-speedup-light.svg">
</picture>

Upstream got no faster beyond 16 threads, and the fork stayed 11x to 12x faster. The fields agreed with upstream to roundoff, and the fork's fields at 32 and 64 threads were bitwise those at 16. Three findings there changed the advice for many-core nodes:

- Bind the threads, one per core (`OMP_PROC_BIND=close OMP_PLACES=cores`). On a busy machine, unbound threads made runs many times slower.
- The engine's huge-page hint made the set-up slow on that server's fragmented memory. [#30](https://github.com/thomas0903/cracklet-fast/pull/30) kept the hint on by default, because it pays off in every step of a long run, and added `CRACKLET_HUGE_PAGES=0` to turn it off.
- Interleaving the memory over the NUMA nodes of the threads (`numactl --interleave`) was the fastest placement on that machine. Whether it helps across two sockets is not measured.

The advice is in [compatibility.md](compatibility.md#environment-variables-and-run-time-settings); the measurements behind it are in [benchmark-tables.md](benchmark-tables.md#16-to-64-threads-on-a-96-core-server).

## Memory, and the core request at 4096x4096

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/memory-ratio-dark.svg">
  <img alt="Peak memory of the fork divided by upstream's for every case at its largest grid: 0.71 to 0.88, except bimaterial_2d at 1.02" src="figures/memory-ratio-light.svg">
</picture>

The fork uses less memory than upstream in every case except `bimaterial_2d`, where it uses 2% more for a reason not investigated. Its history is the same size as upstream's; the savings come from the kernel table, which is shared between modes and between the two sides of a homogeneous model ([design/convolution-engine.md](design/convolution-engine.md#memory)).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/memory-4096-dark.svg">
  <img alt="Peak memory at 4096x4096 extrapolated from 1024x1024: about 380 GB for upstream and 280 GB for the fork, against 112, 224 and 448 GB for requests of 16, 32 and 64 cores" src="figures/memory-4096-light.svg">
</picture>

Peak memory per grid point is nearly constant at fixed tcut and beta, so the memory of a 4096x4096 run can be extrapolated from the measured 1024x1024 runs. In the final run neither code fits the 32-core request there; the fork would need about a fifth less memory to fit it, so a 4096x4096 run took the 64-core request with either code ([table](benchmark-tables.md#memory-per-grid-point-and-at-4096x4096)). Since [#67](https://github.com/thomas0903/cracklet-fast/pull/67) a model with the same material on both sides keeps one convolution engine while its two sides move as mirror images, which rate-and-state runs always do: the rate-and-state case then needs about 152 GB (142 GiB), projected from runs at 256x256, 512x512 and 1024x1024, and fits the 32-core request (235 GB, 219 GiB). The slip-weakening case keeps two engines and the 64-core request ([design/convolution-engine.md](design/convolution-engine.md#one-engine-for-identical-materials)). The figure above and the tables show the measured runs, before that change.

Most of the memory is the convolution history, which holds the same values as upstream's ([where the memory goes](design/convolution-engine.md#memory)). A prototype that stores the history of the normal displacement only for the modes where it is not zero brought the rate-and-state case under the 32-core request with the same results, but made the cases with a nonzero normal displacement a few percent slower at 1 to 4 threads, so it was not merged. It is kept ready as draft pull request [#62](https://github.com/thomas0903/cracklet-fast/pull/62) for the maintainers to decide ([question 35](questions-for-maintainers.md#35-less-memory-at-4096x4096-for-slower-runs-at-low-thread-counts)). The slip-weakening case cannot get under that request by any exact change of storage of two engines: its history alone takes about as much; with an exactly zero normal load it would keep one engine too ([question 8](questions-for-maintainers.md#8-the-small-load-component-from-cosm_pi2)).

## The 2D cases above four threads

In the final run the 2D cases fell below 10x from four threads up, with one exception, `bimaterial_2d` at 16 threads at 10.0x. `viscoelastic_2d` also misses at one and two threads, for another reason: its viscoelastic law is only 1.4x faster than upstream's and takes a quarter of a one-thread run (#24).

A 2D step of the fork lasts a fraction of a millisecond at 16 threads, over a few hundred modes. Each parallel region leaves a few microseconds of work per thread, about what starting the region and its closing barrier cost, so every further region loses time instead of saving it. In profiles at 16 threads most CPU samples were threads waiting in the OpenMP runtime. Upstream scales well there because its per-step convolution was expensive enough to share; the fork's is not ([profiles](benchmark-tables.md#the-2d-cases-at-16-threads-profiles)).

What was tried, all with bitwise-identical results: the point loops and the cohesive law on threads at these sizes, and a lower work threshold so that the engine's in-block pushes run on threads. Both lost time almost everywhere ([details](benchmark-tables.md#the-2d-cases-at-16-threads-profiles)).


What would be needed: the whole step in one parallel region (convolution push, traction assembly, transforms, law and point loops), with the stages separated by barriers instead of regions. The staged public calls (`updateDisplacements`, `fftOnDisplacements`, `computeStress`, `computeInterfaceFields`, `increaseTimeStep`) cannot share a region, so that needs a new entry point for a whole step, which existing programs do not call. The reviewer of #23 estimated the gain at 20 to 30%, not enough for 10x on `viscoelastic_2d` and `rate_state_2d`. The owner's stop rule says to stop at 10x and to go further only with changes that cost no readability. A second way of running a step costs some, for a gain the reviewer put at 20 to 30%, so the orchestrator stopped there. The 2D cases are faster than upstream at every thread count, and the maintainers' production runs are 3D.

## What is not measured

- A two-socket node. Every measurement so far is from single-socket machines. On two sockets a remote memory access costs more and the link between the sockets has less bandwidth than between the NUMA nodes of one EPYC socket. #27 found by instrumentation that the engine's first touch puts half of each engine's memory on the other half of the thread team, which on two sockets with bound threads means the other socket.
- 4096x4096. The largest grid run is 1024x1024; the memory at 4096x4096 is extrapolated, and the speedup there is likely lower than at 1024x1024 (see [Results in brief](#results-in-brief)).
- More than 16 threads on the project's own machine. The 32 and 64-thread numbers come from one socket of a shared server whose other users moved the 64-thread results by a factor of two between series.
- A long run on a machine with fragmented memory. The huge-page default was chosen on the argument that a 20 000-step run amortises a set-up cost paid once; the runs on the fragmented server were 600 steps long.

`benchmarks/cluster/bench_node.sh` measures the first three on one of the maintainers' nodes ([../benchmarks/cluster/README.md](../benchmarks/cluster/README.md)). It clones and builds both codes on the node, runs the two 3D production cases at 16, 32 and 64 threads (default 1024x1024 for 1000 steps, about 7 hours by the script's estimate; the grid is a setting, and 4096x4096 needs the 64-core request), and writes one report: a status line, the field comparison verdict, `lscpu`, the NUMA layout, the cores the job got and the NUMA nodes that 16, 32 and 64 bound threads sit on, the transparent huge page settings, compiler and modules, which sweep versions were built, and for each case and thread count one row per code and variant (site binding, bound threads, bound with `numactl --interleave=all`, bound with `CRACKLET_HUGE_PAGES=0`) with whole-run time, set-up, time loop, last fifth, peak RSS, CPU seconds per wall second and the speedups. The script has never run under SLURM; it was tested on the benchmark machine with stand-ins for `sbatch`, `srun` and `module`.

## Reproducing the numbers

1. Build the fork with `-DCRACKLET_BENCHMARKS=ON` and upstream with `benchmarks/build_baseline.sh` (Release, OpenMP, the same compiler).
2. Time both with `benchmarks/run.py --tier standard` (then `--tier large` and `--tier xlarge`) on an otherwise idle machine, ideally in one session (`--session`), with an exclusive lock in front of each run if the machine is shared (`--exclusive-prefix`). The final run used `--dump-threads all --reps 3 --reps-top 5` for the standard tier, `--dump-threads minmax --reps 3 --reps-top 3` for the large tier and `--reps 1 --reps-top 1` for the xlarge tier.
3. Compare with `benchmarks/compare.py <upstream results> <fork results> --min-speedup 10`. On the production cases it also prints the last-fifth speedup.

On another machine the absolute times differ; the speedups are what the comparison is about, and they hold only for upstream and the fork timed on the same machine. On a cluster node, `benchmarks/cluster/bench_node.sh` does all three steps.
