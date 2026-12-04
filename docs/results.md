# Results

The fork at `5a3b17e` was timed on 4 December 2026 on a 16-core AMD EPYC Milan machine, upstream `64520a3` on 1 and 2 December on another machine of the same type. Upstream timed again there moved two cases' speedups by at most 6%. Single runs differed by up to 6% at 1 and 4 threads and 20% at 16; every number is a median ([method](appendix/measurements.md#method)).

On the three 3D production cases the fork is about 15x to 20x faster at 1024x1024 on 16 threads, the largest grid measured, and 12x to 27x faster at 256x256 on 1 to 16 threads. The speedup falls as the grid grows, and 4096x4096 was not measured. The work aimed at ten times ([where each target stands](appendix/measurements.md#the-targets)).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/wall-time-1024-dark.svg">
  <img alt="Wall time at 1024x1024 on 16 threads: upstream 404 to 938 s, the fork 22 to 61 s" src="figures/wall-time-1024-light.svg">
</picture>

## Every case

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-all-cases-dark.svg">
  <img alt="Speedup of every case at 1 and 16 threads: higher at 16 on five 3D cases, lower on the others" src="figures/speedup-all-cases-light.svg">
</picture>

Every case is faster than upstream at every thread count. From 1 to 16 threads the speedup grows on the production 3D cases and falls on the 2D cases, whose step is too short to share; their runs still get shorter with more threads ([why](appendix/measurements.md#the-2d-cases)).

## Larger grids

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-grid-size-dark.svg">
  <img alt="Speedup of the production 3D cases at 16 and 4 threads, lower on each larger grid" src="figures/speedup-grid-size-light.svg">
</picture>

The work that touches every mode, the sweep at each block start and the completion of an open sum at every step, streams through more memory on larger grids, so at 4096x4096 the speedup is likely lower ([measurements](appendix/measurements.md#large-and-xlarge-tiers)).

## Memory

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/memory-4096-dark.svg">
  <img alt="Peak memory at 4096x4096: upstream 379 GB, the fork 283 GB with two engines, 153 GB with one, 163 GB in single precision, against requests of 117, 235 and 470 GB" src="figures/memory-4096-light.svg">
</picture>

With two engines the fork needs about 0.74 of upstream's memory. A rate-and-state run keeps one engine, about 0.40 of upstream's memory (about half of what the fork needs with two), and fits a 32-core request at 4096x4096. Slip weakening needs 64 cores, as with upstream, or 32 with the single-precision option and an exactly zero normal load ([why](changes.md#build), [measurements](appendix/measurements.md#memory-and-the-core-requests)).

## Same results

Every field stays within the tolerance, 1e-9 of its largest value; the largest difference is about 4e-12, and the fork's bits are the same at every thread count ([details](appendix/measurements.md#tolerances-and-differences)).

## Other machines

On a 4-core Intel Ice Lake machine, as in the maintainers' nodes, the measured cases ran 10x to 15x faster. On one socket of a shared 96-core AMD server upstream stopped gaining after 16 threads; the fork stayed 11x to 12x faster at 32 and 64. Both ran earlier code ([measurements](appendix/measurements.md#intel-ice-lake)).

## Not measured

4096x4096, more than 16 threads on a quiet machine, two sockets, a long run on fragmented memory. The [cluster job](../benchmarks/cluster/README.md) runs both codes and production laws at 1024x1024 on one two-socket node at 16, 32 and 64 threads, with several thread and memory placements; 4096x4096 is a separate, longer job per law. It measures the tag named in the recipe.

## Reproducing

The harness and its commands: [benchmarks/README.md](../benchmarks/README.md).
