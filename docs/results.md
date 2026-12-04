# Results

The numbers come from one run of `main` at {{RUN_COMMIT}} on {{RUN_DATE}}, on a 16-core AMD EPYC Milan cloud machine, against upstream cRacklet `64520a3`. The tables and the method are in the [appendix](appendix/measurements.md).

The fork runs the maintainers' three 3D production cases {{SPEEDUP_PROD_MIN}}x to {{SPEEDUP_PROD_MAX}}x faster than upstream, from 1 to 16 threads, with the same results.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/wall-time-1024-dark.svg">
  <img alt="Wall time of the three production 3D cases at 1024x1024 on 16 threads: mode2_slip_weakening_3d takes {{WALL_1024_UP}} with upstream and {{WALL_1024_FORK}} with the fork, the other two cases about the same ratio" src="figures/wall-time-1024-light.svg">
</picture>

## Every case

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-all-cases-dark.svg">
  <img alt="Speedup over upstream of every case, one row per case, one dot per thread count from 1 to 16: the 3D production cases lie above the 10x line everywhere, most 2D cases below it from four threads up" src="figures/speedup-all-cases-light.svg">
</picture>

Every case is faster than upstream at every thread count. Most 2D cases fall below 10x from four threads up: a 2D step is too short to share among many threads ([why](appendix/measurements.md#the-2d-cases)).

## Larger grids

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-grid-size-dark.svg">
  <img alt="Speedup of the production 3D cases against grid size at 16 and 4 threads: lower at 512x512 than at 256x256, level to 1024x1024, larger grids marked as not measured" src="figures/speedup-grid-size-light.svg">
</picture>

The speedup drops from 256x256 to 512x512 and then holds to 1024x1024. On larger grids the work that touches every mode at every step takes a growing share of the fork's time, so at 4096x4096 the speedup may be lower ([measurements](appendix/measurements.md#large-and-xlarge-tiers)).

## Memory

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/memory-4096-dark.svg">
  <img alt="Peak memory at 4096x4096 projected from 1024x1024: upstream {{MEM_4096_UP}}, fork with two engines {{MEM_4096_FORK}}, with one engine {{MEM_4096_RS}}, with single precision {{MEM_4096_SP}}, against 117, 235 and 470 GB for 16, 32 and 64 cores" src="figures/memory-4096-light.svg">
</picture>

The fork needs less memory than upstream on the production cases. At 4096x4096 a rate-and-state run keeps one convolution engine and fits a 32-core request on the maintainers' nodes; a slip-weakening run needs 64 cores, as with upstream, unless built with the single-precision option ([measurements](appendix/measurements.md#memory-and-the-core-requests)).

## Same results

Every field of every case stays within the tolerance of 1e-9 of the field's largest value; the largest difference is {{MAX_DIFF}}, after {{MAX_DIFF_STEPS}} steps. The fork gives the same bits at every thread count ([details](appendix/measurements.md#tolerances-and-differences)).

## Other machines

On a 4-core Intel Ice Lake machine, the generation of the maintainers' nodes, every measured case stayed above 10x. On one socket of a shared 96-core AMD server, upstream stopped gaining after 16 threads and the fork kept its lead at 32 and 64. Both predate the slimmed code ([Ice Lake](appendix/measurements.md#intel-ice-lake), [96 cores](appendix/measurements.md#16-to-64-threads)). On many-core nodes, bind the threads one per core ([settings](changes.md#run-time-settings)).

## Not measured

- The maintainers' grid, 4096x4096.
- 32 and 64 threads on a quiet machine.
- Two sockets.
- A long run on fragmented memory.

Every speedup of the final run compares two sessions on one machine type: upstream's times were recorded earlier. `benchmarks/cluster/bench_node.sh` measures the first three on one of the maintainers' nodes, both codes in one job ([how](../benchmarks/cluster/README.md)).

## Reproducing

Build the fork with `-DCRACKLET_BENCHMARKS=ON` and upstream with `benchmarks/build_baseline.sh`, time both with `benchmarks/run.py --tier standard` on an idle machine, and compare with `benchmarks/compare.py --min-speedup 10`. Details: [benchmarks/README.md](../benchmarks/README.md).
