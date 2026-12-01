# Upstream baseline results

Upstream cRacklet at 64520a3, measured with this harness on the project's benchmark machine: AMD EPYC Milan, 16 vCPUs (one thread per core), 30 GiB, Ubuntu 24.04, GCC 13.3, Release (`-O3`) with OpenMP, built by `build_baseline.sh`.

| file | content |
|---|---|
| `upstream-standard.json`, `upstream-standard.md` | `standard` tier, 3 repetitions (5 at 16 threads), field dumps at every thread count |
| `upstream-large.json`, `upstream-large.md` | `large` tier, 3 repetitions, field dumps at the lowest and highest thread count |
| `upstream-xlarge.json`, `upstream-xlarge.md` | `xlarge` tier, measured once |

The `.md` files are the `summary.md` that `run.py` writes. The JSON files are the full `results.json`, without the field dumps, which are too large to commit; rerun `run.py` with the same tier to regenerate them.

The runs were spread over several sessions with `run.py --resume` so that other jobs could use the machine in between, each run or each group of runs holding the machine alone (`flock` on the machine's benchmark lock, later `bench_exclusive`). The `harness` commit in the JSON is the one of the first session; later sessions ran with fixes to `run.py` that do not change what is measured. One repetition of the standard tier was first measured with a `run.py` bug that left `OMP_NUM_THREADS` unset, so every run used 16 threads; those 38 runs were deleted and measured again. Every run in the committed files used no more CPU time than its thread count allows.

Two short jobs of another agent (10 to 20 s on 2 to 4 cores) ran outside the lock at about 19:51 and 20:10 UTC on 1 December, during the large tier. The runs that overlapped them, reconstructed from the log file times, were `rough_surface_3d` 512x512 at 16 threads, repetition 1 (468.5 s; the other repetitions took 472.4 and 450.0 s), and `bimaterial_3d` 256x256 at 4 threads, repetition 2 (37.34 s; the others 37.18 and 37.86 s). Both lie within the spread of their other repetitions, so they were kept and not rerun. Runs made from now on record their start time in `started_utc`.

After review, the standard tier got two more repetitions at 16 threads for every case and the new case `asperity_restart_3d_output` (3 repetitions at 1 and 4 threads, 5 at 16), in a second session recorded in the JSON with its own machine and build information, including library versions and the steal time of every run (at most 0.17 CPU seconds per run, 0.6 s in total). Every case and dump of the standard tier is bitwise identical across thread counts, the new case included.

To compare a build with these numbers, run the same tier on the same kind of machine and use `compare.py --timing-only` on the result directory and the committed JSON (the field comparison needs dumps from both sides, so run upstream too for that, or use `build_baseline.sh`).

## Standard tier, median wall time in seconds

Three repetitions, five at 16 threads.

| case | size | 1 thr | 2 thr | 4 thr | 8 thr | 16 thr | peak RSS MiB |
|---|---|---:|---:|---:|---:|---:|---:|
| asperity_3d | 256x64_s600 | 38.86 | 23.54 | 15.15 | 10.78 | 9.41 (9.26 to 11.04) | 309 |
| asperity_restart_3d | 256x64_s400 | 46.23 | 28.36 | 18.11 | 13.00 | 10.80 | 376 |
| bimaterial_3d | 128x128_s400 | 23.57 | 14.59 (14.51 to 15.44) | 9.79 (9.34 to 10.06) | 7.43 (7.40 to 7.85) | 6.68 (6.56 to 7.18) | 289 |
| rate_state_3d | 128x128_s400 | 34.60 | 21.82 | 14.31 | 11.09 (10.83 to 11.42) | 9.97 (9.37 to 10.70) | 481 |
| rough_surface_3d | 256x256_s2000 | 687.48 |  | 238.53 |  | 133.97 (120.01 to 147.58) | 1458 |
| bimaterial_2d | 2048x1_s3500 | 37.78 | 22.21 | 13.58 | 9.77 (9.33 to 10.02) | 9.63 (9.36 to 10.52) | 99 |
| rate_state_2d | 256x1_s20001 | 33.59 | 23.73 | 15.29 | 10.85 | 8.88 (8.36 to 10.03) | 25 |
| viscoelastic_2d | 512x1_s5000 | 23.97 | 14.76 | 9.75 | 6.21 | 4.89 (4.75 to 6.24) | 73 |
| asperity_restart_3d_output | 256x64_s400 | 46.92 |  | 18.32 |  | 10.69 | 376 |

## Large tier, median wall time in seconds

| case | size | 1 thr | 2 thr | 4 thr | 8 thr | 16 thr | peak RSS MiB |
|---|---|---:|---:|---:|---:|---:|---:|
| asperity_3d | 512x128_s600 | 154.29 | 91.54 | 58.64 | 42.57 (41.25 to 44.38) | 38.70 (36.63 to 40.74) | 1205 |
| bimaterial_3d | 256x256_s400 | 94.07 | 56.81 | 37.34 | 28.16 | 25.69 | 1124 |
| rate_state_3d | 256x256_s400 | 138.44 | 82.48 | 54.68 | 41.74 | 38.66 (36.69 to 39.60) | 1886 |
| rough_surface_3d | 512x512_s2000 |  |  | 897.98 |  | 468.54 | 5780 |

## Xlarge tier, one run

| case | size | 16 thr | peak RSS MiB |
|---|---|---:|---:|
| rough_surface_3d | 1024x1024_s1000 | 938.22 | 22871 |
