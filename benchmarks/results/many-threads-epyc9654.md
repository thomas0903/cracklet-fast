# Upstream and the fork at 16 to 64 threads on a 96-core AMD EPYC 9654

Measured on 2 December 2026 on a shared 96-core AMD EPYC 9654 server, with `main` at `5ae6f6c` and upstream at `64520a3`. The maintainers run 3D simulations on cluster nodes with two Intel Ice Lake sockets and 16, 32 or 64 OpenMP threads, and nothing had been measured at those thread counts or across NUMA nodes. This page gives the speedup over upstream at 16, 32 and 64 threads, the fork's scaling curve and profiles, what memory placement across NUMA nodes does, and the AVX-512 sweep clone on Zen 4. The scripts are in [../many_threads/](../many_threads/).

## Summary

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../../docs/figures/epyc9654-speedup-dark.svg">
  <img alt="Wall time of rough_surface_3d 1024x1024 for 600 steps at 16, 32 and 64 threads: upstream 626, 548 and 596 s, fork 56, 45 and 51 s" src="../../docs/figures/epyc9654-speedup-light.svg">
</picture>

The fork stayed 11x to 12x faster than upstream at 16, 32 and 64 threads, and upstream got no faster beyond 16 threads ([Speedup over upstream](#speedup-over-upstream)). Fields agreed with upstream to roundoff at every thread count, and the fork's fields at 32 and 64 threads were bitwise those at 16.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../../docs/figures/epyc9654-scaling-dark.svg">
  <img alt="Time loop of the fork against threads, log scale, with perfect scaling from one thread for comparison: close to it up to 8 threads, flattening from 16, and two 64-thread runs at about 18 and 36 s" src="../../docs/figures/epyc9654-scaling-light.svg">
</picture>

The fork's time loop gains little beyond 32 threads. The convolution sweep and the in-block pushes need more CPU time for the same work as threads are added, while waiting in the OpenMP runtime stays small, which points at the memory system rather than at serial code or imbalance ([Profiles](#profiles-at-16-32-and-64-threads)).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../../docs/figures/epyc9654-huge-pages-dark.svg">
  <img alt="Whole run split into time loop and set-up, with the huge-page hint on and off, at 16 and 64 threads: turning the hint off removes most of the set-up, 55 to 40 s at 16 threads and 40 to 22 s at 64" src="../../docs/figures/epyc9654-huge-pages-light.svg">
</picture>

At 32 and 64 threads the largest single cost was the set-up, almost all of it page faults made slow by the engine's huge-page hint on this machine's fragmented memory. Without the hint the time loop was no slower; against the upstream times above, such runs would be about 16x faster at 16 threads and about 27x at 64 (computed across series; [Huge pages](#huge-pages)). [#30](https://github.com/thomas0903/cracklet-fast/pull/30) later added `CRACKLET_HUGE_PAGES=0` to turn the hint off.

- NUMA placement: binding the threads (`OMP_PROC_BIND=close OMP_PLACES=cores`) mattered most; on the busy machine unbound threads made a 64-thread run more than ten times slower. Interleaving the memory over the nodes of the threads (`numactl --interleave`) was the fastest placement, 12 to 14% faster than first touch, and all memory on one node the slowest. Making the engine's first write match the sweep's split put each history on the right nodes, as predicted, but gained little; making the in-block pushes use the same split cost time ([NUMA placement](#numa-placement)).
- The AVX-512 clone ran as fast as the AVX2 clone on Zen 4 and gave the same bits. GCC 11 could not build the clones, so its builds ran the baseline SSE2 sweep, 7 to 8% slower in the time loop at 16 threads; a later change let GCC 11 build the AVX2 sweep, and the reduction of the code for review dropped it again, so this holds today ([AVX-512 clone and compilers](#avx-512-clone-and-compilers)).

## Machine

- AMD EPYC 9654 (Zen 4), one socket, 96 cores, two hardware threads per core, 384 MiB of L3 in 12 slices of 8 cores, AVX-512. The BIOS splits the socket into 4 NUMA nodes of 24 cores; `numactl --hardware` gives a distance of 10 to the local node and 12 to the three others. 755 GB of memory.
- Ubuntu 22.04 host, Linux 5.15, transparent huge pages `enabled=madvise` and `defrag=madvise`. `/proc/vmstat` showed 144 million compaction stalls since boot, 99% of them failed: memory is fragmented, so a huge page fault usually runs compaction, fails and falls back to small pages.
- Shared with other users throughout. Their processes are not pinned and kept 25 to 45 hardware threads busy, at times about 60; the 1-minute load average before every run is in the tables. Their RAM disk held about 440 GB spread over all nodes, so free memory per node varied between 1 and 51 GB during the day.

## Method

Everything ran in throw-away Docker containers made from two images:

- `bench`: Ubuntu 24.04, GCC 13.3, FFTW 3.3.10, GSL 2.7.1, upstream at `64520a3` and the fork at `5ae6f6c`, both Release with OpenMP and the benchmark cases, built as [../README.md](../README.md) describes (upstream with `benchmarks/build_baseline.sh`). Two more builds of the same commit: the fork with the sweep cloned for `default` and `x86-64-v3` only, which is what `main` does since #27 (called "v3" below; the plain build is "v4"), and two local NUMA experiments on top of the v3 build (below; not committed).
- `gcc11`: Ubuntu 22.04, GCC 11.4, the fork with tests, Python bindings and the cases, plus a second build with `CRACKLET_OPTIMIZE_FOR_HOST_CPU=ON` (`-march=native`), an option the fork has since dropped.

Each series ran in one container pinned with `--cpuset-cpus` to distinct physical cores (one hardware thread per core) that were idle when it started, chosen by NUMA node from `/proc/stat` (`pick_cores.py`), with `OMP_NUM_THREADS` equal to the number of cores. When fewer idle cores existed after five minutes, the set was topped up with the least busy ones; the tables say how many were busy. Inside a container `pair_run.py` ran the builds alternately (A B, then B A), first one untimed run of each with `--dump` for the field comparison, then the timed repetitions. Times are the wall time of the whole process (set-up, time loop, output) as `benchmarks/run.py` measures it; medians with minimum and maximum. `benchmarks/compare.py` compared the dumps of builds run in the same container, and the SHA-256 of every dump file compared runs at different thread counts.

Cases:

- `rough_surface_3d` at 1024x1024 for 600 steps, the production-like case of the harness (homogeneous, cohesive law, every mode keeps its full history, binary space-time output). 600 steps make an upstream run at 16 threads take about ten minutes here. Peak RSS 22.7 GB for upstream, 16.9 GB for the fork.
- `rate_state_3d` at 512x512 for 400 steps.
- For the NUMA study, `rough_surface_3d` at 512x512 for 2000 steps (fork 4.3 GB, histories 96% full at the end), small enough to place on any node.

Commands, for example the 32-thread pair:

```sh
series.sh rough-t32 <bench image> 32 "--nnodes 2 --per-node 16" - 40g -- \
  --build upstream=/opt/cf/baseline/bench-build --build fork=/opt/cf/fork/build \
  --case rough_surface_3d --nx 1024 --nz 1024 --steps 600 --reps 3 --dump --numa-every 30
```

The other series differ in the thread count, the core choice (`--nnodes`, `--per-node`), the builds and `--env OMP_PROC_BIND=close,OMP_PLACES=cores`, `--label-env` or `--label-prefix numactl+...` for the placements.

## Speedup over upstream

`rough_surface_3d` 1024x1024, 600 steps, wall time of the whole process in seconds.

| threads | cores (NUMA nodes) | binding | load before runs | upstream | fork | speedup (median) | speedup (fastest runs) |
|---|---|---|---|---:|---:|---:|---:|
| 16 | 16 idle (node 0) | none | 31 to 41 | 626.5 (625.0 to 631.1) | 55.5 (55.2 to 60.3), v4 | 11.28 | 11.32 |
| 32 | 32 idle (nodes 0, 3) | none | 46 to 64 | 548.0 (530.0 to 580.2) | 45.0 (42.2 to 48.9), v4 | 12.17 | 12.55 |
| 64 | 64 idle (nodes 1, 2, 3) | close, cores | 24 to 50 | 596.2 (568.8, 623.6), 2 runs | 50.7 (46.9, 54.5), v3, 2 runs | 11.76 | 12.13 |
| 64 | 48 idle and 16 busy (nodes 0, 2, 3) | none | 60 to 88 | 655.2 (649.0 to 671.7) | 102.9 (101.2 to 106.6), v4; 104.4 (81.1 to 111.9), v3 | 6.37 (v4), 6.27 (v3) | 6.41, 8.00 |

The last row is what happens on a machine where other jobs share some of the cores: without binding, a 64-thread team waits at every barrier for threads that share a core with someone else (see the NUMA section). The v3 build gives the same results as v4 bit for bit and ran as fast at 16 threads (57.5 against 57.3 s in a separate pair), so the 16 and 32-thread rows stand for `main` too.

In the bound 64-thread runs the fork's set-up took 13.8 s of 50.7 s and its time loop 35.8 s. A perf run on idle bound cores, one run each, took 57.2, 38.2 and 33.2 s at 16, 32 and 64 threads (time loop 37.1, 22.2 and 17.7 s).

`rate_state_3d` 512x512, 400 steps, 16 threads (idle cores on node 0, load 35 to 44): upstream 154.4 s (one timed run; the untimed dump run took 154.4 s as well), fork 12.8 s (12.6, 13.0) with the v4 clone and 13.0 s (12.9, 13.1) with v3, a speedup of 12.0x. Set-up is 6 s of those 13 s. The container of this series was killed by the out-of-memory killer of its 24 GB limit during the second upstream run, for a reason not found (the largest process peaked at 7.5 GB), so these numbers come from its log; the field comparison was repeated in a separate run with a 32 GB limit. The runs at 32 and 64 threads were dropped for time.

Correctness: `compare.py` passed for every pair. `rough_surface_3d` at 16, 32 and 64 threads: worst field `interface_tractions`, largest difference 3.4e-14 of the field maximum, relative L2 8.5e-15, worst observable 5.9e-15. `rate_state_3d` at 16 threads: `bottom_velocities` 5.1e-13, relative L2 1.0e-14, worst observable 2.4e-14. All 21 dump files of the fork at 32 and at 64 threads have the same SHA-256 as at 16 threads, and so do upstream's.

## Scaling of the fork

`rough_surface_3d` 1024x1024, 600 steps, fork with the v4 clone unless noted. One series per thread count; cores idle when the series started.

| threads | cores (NUMA nodes) | binding | whole run | set-up | time loop | time loop speedup over 1 thread |
|---|---|---|---:|---:|---:|---:|
| 1 | node 2 | none | 441.2 (1 run) | 113.7 | 326.4 | 1.0 |
| 2 | node 2 | none | 258.1 (1 run) | 73.9 | 182.8 | 1.8 |
| 4 | node 2 | none | 142.4 (141.6 to 143.3) | 43.4 | 97.9 | 3.3 |
| 8 | node 2 | none | 90.6 (88.2 to 92.2) | 28.7 | 60.4 | 5.4 |
| 16 | node 0 | none | 55.5 (55.2 to 60.3) | 17.0 | 37.2 | 8.8 |
| 32 | nodes 0, 3 | none | 45.0 (42.2 to 48.9) | 15.7 | 27.9 | 11.7 |
| 32 | nodes 1, 2 | close, v3 | 40.8 (40.3 to 41.0) | 14.9 | 24.5 | 13.3 |
| 48 | nodes 1, 2, 3 | close, v3 | 37.4 (34.8 to 39.5) | 13.3 | 22.9 | 14.2 |
| 64 | nodes 1, 2, 3 | close, v3 | 50.7 (46.9, 54.5) | 13.8 | 35.8 | 9.1 |
| 64 | nodes 1, 2, 3 | close, v3, under perf | 33.2 (1 run) | 12.7 | 17.7 | 18.4 |

The two 64-thread rows ran half an hour apart on the same kind of core set and differ by a factor of two in the time loop; the load before the slower runs was 35 to 48 against 26 to 38 for the perf run. At 64 threads the result depends on what the other users do more than on anything else, so the 64-thread time loop lies somewhere between 18 and 36 s.

The set-up stops shrinking at about 16 threads and is a third of the run from 32 threads on. Its CPU time is almost all system time (25 to 38% of the fork's whole CPU time at 16 and 32 threads, against 1% for upstream): page faults on the 16.9 GB of engine arrays, with the kernel trying to compact memory for huge pages on each fault (next section). Upstream's set-up is 6 s at every thread count.

## Profiles at 16, 32 and 64 threads

`perf record -F 499` of one whole run (set-up included) of the v3 build, 1024x1024, 600 steps, bound threads on idle cores (node 1; nodes 1 and 2; nodes 1, 2 and 3), inside a container started with `--cap-add PERFMON`; `perf_stages.py` groups the samples. Samples are taken only while a thread runs, so a sleeping thread does not count; idle OpenMP threads spin first, which counts as "OpenMP runtime".

| stage | 16 threads | 32 threads | 64 threads |
|---|---:|---:|---:|
| convolution sweep (`modalConvolutionSweep`, `sweepPastSamples`) | 19.6% | 16.6% | 14.5% |
| in-block pushes (`completeLane`, `pushMode`) | 18.6% | 17.5% | 18.0% |
| traction assembly | 3.2% | 2.8% | 2.6% |
| FFTs (libfftw3) | 0.6% | 0.3% | 0.2% |
| interface law, jump fields, point velocities | 10.3% | 8.9% | 5.0% |
| OpenMP runtime (waiting) | 2.2% | 4.7% | 9.9% |
| kernel (page faults, compaction) | 18.2% | 25.7% | 28.9% |
| rest (point loops of the step, libc, output) | 9.3% | 7.6% | 7.7% |
| whole run / set-up / time loop (s) | 57.2 / 18.0 / 37.1 | 38.2 / 14.0 / 22.2 | 33.2 / 12.7 / 17.7 |

Multiplying each share by threads x wall time gives the CPU seconds of a stage: the sweep took about 180, 200 and 310 thread-seconds at 16, 32 and 64 threads, the in-block pushes 170, 210 and 380, for the same work. The interface law stayed at about 100 thread-seconds, so it scales. Waiting grew from 20 to 210 thread-seconds, 10% of the run at 64 threads.

What limits scaling:

- In the time loop, the engine: the sweep and the in-block pushes. Their work is fixed and spread evenly (waiting stays small), but each thread gets through it more slowly as threads are added. That is the signature of a shared resource, most likely memory bandwidth or latency: the sweep streams every mode's history once per block of 16 steps, and the in-block pushes touch the block buffer, the partial sums and the first kernel entries of every mode on every step, about 1 KB per mode and step, roughly 1 GB per step at 1024x1024 with both sides. Uncore counters were not available, so this is an inference from the CPU times, not a bandwidth measurement.
- In this 600-step case the histories are short, so the in-block pushes cost as much as the sweep. In a production run of 20 000 steps the sweep's share grows with the history length while the in-block cost stays per step.
- Over the whole run, the set-up: 13 to 18 s of system time from page faults, a quarter of all samples at 32 and 64 threads.
- Not the FFTs (below 1%) and not serial code: waiting in the OpenMP runtime is 2% at 16 threads and 10% at 64.


## Huge pages

The engine advises the kernel to back its arrays with transparent huge pages (`madvise(MADV_HUGEPAGE)`, added in #17, which measured about 3% at one thread on the 256x64 asperity case). With `defrag=madvise`, the Ubuntu default, every first touch of an advised region tries direct compaction, and on this machine compaction nearly always fails. The fork with the hint against the same build run through `nothp.py`, which sets `prctl(PR_SET_THP_DISABLE)` before starting the case (v3 build, 1024x1024, 600 steps, alternating in one container):

| threads | cores | variant | whole run | set-up | time loop | system CPU s |
|---|---|---|---:|---:|---:|---:|
| 16 | 16 idle, node 0, no binding | huge page hint | 55.1 (54.5 to 55.2) | 16.0 | 37.5 | 216 to 234 |
| 16 | | THP disabled | 39.6 (39.6 to 39.6) | 1.3 | 37.2 | 12 |
| 64 | 64 idle, nodes 1, 2, 3, bound | huge page hint | 40.2 (39.8 to 49.0) | 13.2 | 26.3 | 601 to 617 |
| 64 | | THP disabled | 22.4 (21.0 to 23.5) | 1.2 | 19.7 | 33 to 41 |

Disabling huge pages takes 14 s off every run and does not slow the time loop; at 64 threads the time loop is faster without them as well (26.3 to 19.7 s), and user time drops from 1440 to 2000 s to about 1100 s, so the threads also spent time waiting on each other's faults. The results do not depend on the page size. On a freshly booted node with unfragmented memory huge pages are cheap to get and may still help the sweep a little, which this machine cannot show.

## NUMA placement

`rough_surface_3d` 512x512 for 2000 steps (fork 4.3 GB), v3 build, three repetitions of each variant, alternating in one container. "Time loop" is the solve time printed by the case, which over 2000 steps is dominated by the steady state (the histories are 96% full at the end). Memory placement is from `/proc/<pid>/numa_maps`, read every 5 s during the run; the two engine histories are separate mappings of 1.68 GB each (which one belongs to the top engine was not recorded).

Variants: `default` no binding, first touch; `bind` `OMP_PROC_BIND=close OMP_PLACES=cores`, first touch; `onenode` bound, `numactl --preferred=<node>` (one node of the threads, with enough free memory); `interleave` bound, `numactl --interleave=<nodes of the threads>`; `touch` bound, local change that first-writes both engines in one loop over the combined list of modes, split as the sweep splits them in steady state (weights equal to the full history lengths); `touchin` as `touch`, and the pushes between block starts also use that split instead of an equal count of modes per thread; `touch_free` as `touch` without binding.

32 threads, 16 cores on node 0 and 16 on node 3, all idle, load 51 to 61:

| variant | time loop (s) | against `bind` | first history (nodes 0 / 3) | second history (nodes 0 / 3) |
|---|---:|---:|---|---|
| default | 19.43 (16.84 to 19.97) | +10% | 46% / 54% | 57% / 43% |
| bind | 17.74 (17.69 to 18.25) | | 97% / 3% | 41% / 59% |
| onenode | 24.26 (24.21 to 24.46) | +37% | all on node 3 | all on node 3 |
| interleave | 15.64 (15.18 to 15.67) | -12% | 50% / 50% | 50% / 50% |
| touch | 17.30 (17.28 to 17.38) | -2.5% | all on node 3 | all on node 0 |
| touchin | 18.60 (18.42 to 18.74) | +5% | all on node 3 | all on node 0 |
| touch_free | 20.98 (19.40 to 22.68) | +18% | | |

64 threads, 22 cores on node 0, 22 on node 2 and 20 on node 3, 15 of them busy, load 79 to 88:

| variant | time loop (s) | against `bind` | first history (nodes 0 / 2 / 3) | second history |
|---|---:|---:|---|---|
| default | 150.95 (136.86 to 217.40) | x12.7 | 37 / 34 / 29% | 35 / 34 / 31% |
| bind | 11.92 (11.83 to 12.02) | | 34 / 34 / 31% | 65 / 33 / 2% |
| onenode | 21.17 (20.87 to 21.37) | +78% | all on node 2 | all on node 2 |
| interleave | 10.23 (10.17 to 10.26) | -14% | 33 / 33 / 33% | 33 / 33 / 33% |
| touch | 11.90 (11.88 to 12.20) | 0% | 0 / 43 / 57% | 68 / 32 / 0% |
| touchin | 12.61 (12.47 to 15.23) | +6% | 0 / 43 / 57% | 68 / 32 / 0% |
| touch_free | 209.56 (192.47 to 233.91) | x17.6 | | |

16 threads on one node (node 3, idle, load 39 to 48): `bind` 29.02 s (28.88 to 29.05), `touch` 29.02 s (28.96 to 29.08), `touchin` 30.76 s (30.72 to 30.78), all memory on node 3. The fields of `touch` and `touchin` are bitwise identical to those of the unchanged build.

16 threads spread over nodes, bound, one run per placement in three rounds: one node 30.8 s (29.3 to 34.1), 8 cores on each of nodes 0 and 3 41.7 s (39.0 to 64.1), 4 cores on each of the four nodes 390.5 s (368.8 to 422.0). The four-node sets included cores on nodes 1 and 2, where most of the other users' processes ran; the threads got 0.70 of a core each (0.92 on one node), so that row measures sharing cores with other jobs, not memory placement. The two-node row is too noisy to give more than a sign: spreading 16 threads over two nodes did not help and probably cost 25 to 35%.

What this shows:

- First touch with bound threads (`bind`) is a reasonable default, and binding matters far more than placement: without it, a busy machine made the 64-thread run 13 to 18 times slower, because threads share CPUs and every barrier waits for the slowest. The unbound 32-thread run on idle cores lost 10%.
- The engine's first write does not match its later use, as found by instrumentation on a small machine: with bound threads, one engine's history ends up spread over all nodes of the team, and the other was concentrated on the first node in both the 32 and the 64-thread runs (97% and 65%; the second effect was not investigated). The `touch` change fixes this exactly: each engine's history lies on the nodes of the threads that sweep it (all on node 3 and all on node 0 at 32 threads; 43/57% over nodes 2 and 3 and 68/32% over nodes 0 and 2 at 64 threads, matching the thread ranges).
- Fixing it gains 2.5% at 32 threads and nothing at 64 on this machine. Interleaving gains 12 to 14%. Interleaving also spreads the memory that `touch` leaves where it is: the spatial fields, first written by the master thread, the FFT buffers and the kernel table rows, which every thread reads. On one socket with NUMA distances of 10 and 12, even placement over the memory controllers matters more than local placement.
- Making the in-block pushes use the sweep's split (`touchin`) costs 5 to 6%, at 16 threads on one node too: equal work per thread for the sweep is unequal work for the in-block pushes, whose cost is the same for every mode.
- All memory on one node costs 37% at 32 threads and 78% at 64.

What it does not show: a two-socket Ice Lake node has a remote distance of about 20 and a socket link with much less bandwidth than local memory, so remote accesses cost more there than between the nodes of one EPYC socket. Interleaving over two sockets sends half of all accesses over that link; it may lose there, and the mislocated half of each history that `touch` fixes may cost more. Both are cheap to try on a cluster node: one run with `numactl --interleave=all` and bound threads, one without, and, if the first-touch change is made in `main`, one with it.

A two-socket Ice Lake node of the maintainers' cluster tried both on 8 December 2026 ([measurements](../../docs/appendix/measurements.md#the-maintainers-cluster-node)): interleaving made the fork 1.2x to 1.4x faster at 16, 32 and 64 threads (one run each), and the work-balanced split, which places each history near the thread that sweeps it, was 1.08x to 1.11x faster than the dynamic schedule at 64 threads and came back into `main`.

Advice for a user on a two-socket node: set `OMP_PROC_BIND=close` and `OMP_PLACES=cores` and one thread per core, and compare one run with `numactl --interleave=all` against one without.

## AVX-512 clone and compilers

On this Zen 4 CPU the loader picks the `arch_x86_64_v4` clone of `modalConvolutionSweep` (perf symbol names; GCC 13 build). Against the v3-only build, alternating in one container, 1024x1024, 600 steps:

| threads | cores | v4 | v3 | fields |
|---|---|---:|---:|---|
| 16 | 16 idle, node 3, no binding | 57.33 (57.02 to 58.77), time loop 37.42 | 57.52 (57.27 to 57.99), time loop 37.98 | bitwise identical |
| 16 | 16, node 1, two runs in separate containers | 51.02, 51.05 | 50.48, 50.33 | |
| 64 | 16 of 64 busy, no binding | 102.86 (101.22 to 106.62) | 104.43 (81.08 to 111.89) | bitwise identical |

On Zen 4 the v4 clone is as fast as the v3 clone within 1%, and gives the same bits, at 16 threads; at 64 threads the contended runs cannot separate them. Zen 4 executes 512-bit instructions as two 256-bit halves without lowering the clock, which fits. Nothing here argues against #27's removal of the v4 clone for the Intel nodes. The clone comparison was not repeated with bound threads at 64 threads, nor at one thread, where the sweep is compute-bound and a difference would show most.

GCC 11.4 (Ubuntu 22.04, plausibly the cluster's compiler generation) builds the fork and passes all 96 ctest tests (`OMP_NUM_THREADS=1`, `ctest -j8`; three were skipped: two locale tests and `compat_api_defaults`, which needs libclang). But GCC 11 has no dispatcher for `target_clones("arch=x86-64-v3")` ("error: no dispatcher found for the versioning attributes"), so the CMake probe fails and the library has no clones: the sweep runs the baseline SSE2 code on every machine. The ISA names (`"avx2"`, `"avx512f"`) do work with GCC 11. 16 threads, idle cores on node 1, two rounds, each round a GCC 13 container followed by a GCC 11 container on the same cores:

| build | whole run | time loop |
|---|---:|---:|
| GCC 13, v4 clone runs | 51.02, 51.05 | 35.74, 35.14 |
| GCC 13, v3 only | 50.48, 50.33 | 35.85, 35.29 |
| GCC 11, no clones | 53.25, 54.61 | 38.46, 38.95 |
| GCC 11, `-march=native` | 51.11, 51.11 | 35.77, 35.98 |

The GCC 11 build is 7 to 8% slower in the time loop at 16 threads, where the loop is limited by memory; at one thread the gap would be larger (not measured). `-march=native` recovers it, and its fields differ from the default GCC 11 build by 2.8e-14 of the field maximum.

## Limits of these measurements

- One machine, one socket, shared with other users. Their load changed during the day (load average 18 to 88) and their processes are not pinned, so they also ran on cores picked as idle. Upstream and the fork alternated within each series, but the 64-thread results moved by a factor of two between series.
- The 64-thread speedup with bound threads rests on two repetitions of each code; there were not 64 idle cores for long enough to do more.
- The case runs 600 steps; production runs of 20 000 steps or more have longer histories, where the sweep's share is larger. The NUMA study used 512x512 for 2000 steps for that reason, but at one quarter of the points.
- Dropped for time: `rate_state_3d` at 32 and 64 threads, the 2048x2048 pair (upstream needs about 94 GB, and free memory per node was 16 to 51 GB, so it would have run mostly on remote memory and pushed out other users' page cache), the clone comparison at 32 threads, at one thread and with bound threads at 64, the fork's points at 1 to 8 threads with the v3 build and with binding, and repetitions of the 16-thread spread runs on quiet nodes.
- No uncore or memory-bandwidth counters; the memory-bound diagnosis is an inference from CPU time.
