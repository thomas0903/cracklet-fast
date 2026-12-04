# Results

The numbers come from one run of `main` at `5a3b17e` on 4 December 2026, on a 16-core AMD EPYC Milan cloud machine, against upstream cRacklet `64520a3`. The tables and method are in the [appendix](appendix/measurements.md).

The fork runs the maintainers' three 3D production cases 12x to 27x faster than upstream at 256x256, from 1 to 16 threads, with the same results.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/wall-time-1024-dark.svg">
  <img alt="Wall time of the three production 3D cases at 1024x1024 on 16 threads: mode2_slip_weakening_3d takes 404 s with upstream and 22 s with the fork" src="figures/wall-time-1024-light.svg">
</picture>

## Every case

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-all-cases-dark.svg">
  <img alt="Speedup over upstream of every case, one dot per thread count from 1 to 16: the 3D production cases lie above the 10x line everywhere, most 2D cases below it from four threads up" src="figures/speedup-all-cases-light.svg">
</picture>

Every case is faster than upstream at every thread count. A few other 3D rows sit just under 10x, and most 2D cases fall below it from four threads up: a 2D step is too short to share ([why](appendix/measurements.md#the-2d-cases)).

## Larger grids

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-grid-size-dark.svg">
  <img alt="Speedup of the production 3D cases against grid size at 16 and 4 threads: lower on each larger grid, above 10x up to 1024x1024; larger grids not measured" src="figures/speedup-grid-size-light.svg">
</picture>

The speedup falls as the grid grows and stays above 10x up to 1024x1024. The work that touches every mode at every step takes a growing share of the fork's time, so at 4096x4096 it is likely lower ([measurements](appendix/measurements.md#large-and-xlarge-tiers)).

## Memory

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/memory-4096-dark.svg">
  <img alt="Peak memory at 4096x4096 projected from 1024x1024: upstream 379 GB, fork with two engines 283 GB, with one engine 153 GB, with single precision 163 GB, against 117, 235 and 470 GB for 16, 32 and 64 cores" src="figures/memory-4096-light.svg">
</picture>

The fork needs less memory than upstream on the production cases. At 4096x4096 a rate-and-state run keeps one convolution engine and fits a 32-core request on the maintainers' nodes; a slip-weakening run needs 64 cores, as with upstream, unless built with the single-precision option ([measurements](appendix/measurements.md#memory-and-the-core-requests)).

## Same results

Every field of every case stays within the tolerance, 1e-9 of the field's largest value; the largest difference is about 4e-12, after 20 000 steps. The fork gives the same bits at every thread count ([details](appendix/measurements.md#tolerances-and-differences)).

## Other machines

On a 4-core Intel Ice Lake machine, the generation of the maintainers' nodes, every measured case stayed above 10x. On one socket of a shared 96-core AMD server, upstream stopped gaining after 16 threads and the fork kept its lead at 32 and 64. Both predate the slimmed code ([Ice Lake](appendix/measurements.md#intel-ice-lake), [96 cores](appendix/measurements.md#16-to-64-threads)). On many-core nodes, bind the threads one per core ([settings](changes.md#run-time-settings)).

## Not measured

- The maintainers' grid, 4096x4096.
- 32 and 64 threads on a quiet machine.
- Two sockets.
- A long run on fragmented memory.

Every speedup compares two sessions, since upstream was timed earlier; timing upstream again on two cases moved them by at most 6%. `benchmarks/cluster/bench_node.sh` measures the first three on one of the maintainers' nodes, both codes in one job ([how](../benchmarks/cluster/README.md)).

## Reproducing

Build the fork with `-DCRACKLET_BENCHMARKS=ON` and upstream with `benchmarks/build_baseline.sh`, time both with `benchmarks/run.py --tier standard` on an idle machine, and compare with `benchmarks/compare.py --min-speedup 10`. Details: [benchmarks/README.md](../benchmarks/README.md).
