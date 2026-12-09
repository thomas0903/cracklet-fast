# Results

On a node of the maintainers' cluster the fork runs both production laws at 1024x1024 17x to 21x faster than upstream on 16 threads, 23x to 27x on 32 and 29x to 39x on 64, with the same fields, and a 4096x4096 rate-and-state run fits a 32-core request. On a 16-core machine the three 3D production cases are 12x to 27x faster at 256x256 on 1 to 16 threads. The work aimed at ten times ([where each target stands](appendix/measurements.md#the-targets)).

## The maintainers' cluster node

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/cluster-speedup-dark.svg">
  <img alt="Speedup over upstream on a node of the maintainers' cluster at 1024x1024, 16, 32 and 64 threads: slip weakening 17x, 23x and 29x, rate and state 21x, 27x and 39x" src="figures/cluster-speedup-light.svg">
</picture>

A maintainer ran the [cluster job](../benchmarks/cluster/README.md) on 8 December 2026 on a Jed node: two Intel Xeon Platinum 8360Y, 72 cores in four NUMA domains, GCC 13.2, the fork at the tag `cluster-run-1`. Each point is one run of 1000 steps. Upstream gains at most 1.2x beyond 16 threads, the fork 1.8x to 1.9x from 16 to 64. Every field differed from upstream's by at most 6.1e-13 of its largest value. Peak memory was 0.39 of upstream's with rate and state, which kept one convolution engine with the cluster's FFTW, and 0.73 with slip weakening ([all rows](appendix/measurements.md#the-maintainers-cluster-node)).

On a 32-core request of a shared node, rate and state at 4096x4096 peaked at 142 GiB of the request's 219 GiB and took about 0.54 s per step at the end of 1000 steps. At that rate 20 000 steps would take about 3 hours, an extrapolation. Upstream did not run at that size, so there is no measured speedup at 4096x4096.

`numactl --interleave=all` made the fork another 1.2x to 1.4x faster, one run per point on a node the job had to itself; it is worth trying and not yet confirmed. Turning the huge page hint off changed nothing there, since the cluster gives huge pages to every allocation.

## The 16-core machine

The fork at `5a3b17e` was timed on 4 December 2026 on a 16-core AMD EPYC Milan machine, upstream `64520a3` on 1 and 2 December on another machine of the same type. Upstream timed again there moved two cases' speedups by at most 6%. Single runs differed by up to 6% at 1 and 4 threads and 20% at 16; every number is a median ([method](appendix/measurements.md#method)). There, the three production cases at 1024x1024 (400 steps) were 15x to 20x faster on 16 threads.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/wall-time-1024-dark.svg">
  <img alt="Wall time at 1024x1024 on 16 threads: upstream 404 to 938 s, the fork 22 to 61 s" src="figures/wall-time-1024-light.svg">
</picture>

### Every case

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-all-cases-dark.svg">
  <img alt="Speedup of every case at 1 and 16 threads: higher at 16 on five 3D cases, lower on the others" src="figures/speedup-all-cases-light.svg">
</picture>

Every case is faster than upstream at every thread count. From 1 to 16 threads the speedup grows on the production 3D cases and falls on the 2D cases, whose step is too short to share; their runs still get shorter with more threads ([why](appendix/measurements.md#the-2d-cases)).

### Larger grids

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-grid-size-dark.svg">
  <img alt="Speedup of the production 3D cases at 16 and 4 threads, lower on each larger grid" src="figures/speedup-grid-size-light.svg">
</picture>

The work that touches every mode, the sweep at each block start and the completion of an open sum at every step, streams through more memory on larger grids, so at 4096x4096 the speedup is likely lower; upstream was not timed at that size ([measurements](appendix/measurements.md#large-and-xlarge-tiers)).

## Memory

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/memory-4096-dark.svg">
  <img alt="Peak memory at 4096x4096: upstream 379 GB, the fork 283 GB with two engines, 153 GB with one, 163 GB in single precision, against requests of 117, 235 and 470 GB" src="figures/memory-4096-light.svg">
</picture>

With two engines the fork needs about 0.74 of upstream's memory. A rate-and-state run keeps one engine, about 0.40 of upstream's memory (about half of what the fork needs with two), and fits a 32-core request at 4096x4096, as the cluster run confirmed: 142.2 GiB measured against 142.4 projected. Slip weakening needs 64 cores, as with upstream, or 32 with the single-precision option and an exactly zero normal load ([why](changes.md#build), [measurements](appendix/measurements.md#memory-and-the-core-requests)).

## Same results

Every field stays within the tolerance, 1e-9 of its largest value; the largest difference is about 4e-12, and the fork's bits are the same at every thread count ([details](appendix/measurements.md#tolerances-and-differences)).

## Other machines

On a 4-core Intel Ice Lake machine the measured cases ran 10x to 15x faster. On one socket of a shared 96-core AMD server upstream stopped gaining after 16 threads; the fork stayed 11x to 12x faster at 32 and 64. Both ran earlier code ([measurements](appendix/measurements.md#intel-ice-lake)).

## Not measured

Upstream at 4096x4096, slip weakening at 4096x4096, a 20 000-step run, the timings on a shared node apart from the 4096x4096 run, interleaved memory with repetitions, a long run on fragmented memory. The [cluster recipe](../benchmarks/cluster/README.md#two-optional-jobs-interleaved-memory) has two optional jobs for interleaving.

## Reproducing

The harness and its commands: [benchmarks/README.md](../benchmarks/README.md).
