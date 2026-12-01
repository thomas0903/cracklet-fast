# Upstream baseline results

Upstream cRacklet at 64520a3, measured with this harness on the project's benchmark machine: AMD EPYC Milan, 16 vCPUs (one thread per core), 30 GiB, Ubuntu 24.04, GCC 13.3, Release (`-O3`) with OpenMP, built by `build_baseline.sh`.

| file | content |
|---|---|
| `upstream-standard.json`, `upstream-standard.md` | `standard` tier, 3 repetitions, field dumps at every thread count |
| `upstream-large.json`, `upstream-large.md` | `large` tier, 3 repetitions, field dumps at the lowest and highest thread count |
| `upstream-xlarge.json`, `upstream-xlarge.md` | `xlarge` tier, measured once |

The `.md` files are the `summary.md` that `run.py` writes. The JSON files are the full `results.json`, without the field dumps, which are too large to commit; rerun `run.py` with the same tier to regenerate them.

Each tier was measured in batches of one repetition, each batch holding the machine alone (`bench_exclusive` around `run.py ... --resume --reps N`), so that other jobs could use the machine between batches. The `harness` commit in the JSON is the one of the first batch; later batches ran with fixes to `run.py` that do not change what is measured. The second repetition of the standard tier was first run with a `run.py` bug that left `OMP_NUM_THREADS` unset, so every run used 16 threads; those 38 runs were deleted and measured again.

To compare a build with these numbers, run the same tier on the same kind of machine and use `compare.py --timing-only` on the result directory and the committed JSON (the field comparison needs dumps from both sides, so run upstream too for that, or use `build_baseline.sh`).

## Standard tier, median wall time in seconds

| case | size | 1 thr | 2 thr | 4 thr | 8 thr | 16 thr | peak RSS MiB |
|---|---|---:|---:|---:|---:|---:|---:|
| asperity_3d | 256x64_s600 | 38.86 | 23.54 | 15.15 | 10.78 | 9.41 (9.26 to 11.04) | 309 |
| asperity_restart_3d | 256x64_s400 | 46.23 | 28.36 | 18.11 | 13.00 | 10.80 | 375 |
| bimaterial_3d | 128x128_s400 | 23.57 | 14.59 (14.51 to 15.44) | 9.79 (9.34 to 10.06) | 7.43 (7.40 to 7.85) | 6.68 (6.56 to 7.18) | 289 |
| rate_state_3d | 128x128_s400 | 34.60 | 21.82 | 14.31 | 11.09 (10.83 to 11.42) | 9.58 (9.37 to 10.13) | 481 |
| rough_surface_3d | 256x256_s2000 | 687.48 |  | 238.53 |  | 135.03 (133.68 to 147.58) | 1458 |
| bimaterial_2d | 2048x1_s3500 | 37.78 | 22.21 | 13.58 | 9.77 (9.33 to 10.02) | 10.02 (9.57 to 10.52) | 99 |
| rate_state_2d | 256x1_s20001 | 33.59 | 23.73 | 15.29 | 10.85 | 8.88 (8.65 to 10.03) | 25 |
| viscoelastic_2d | 512x1_s5000 | 23.97 | 14.76 | 9.75 | 6.21 | 4.98 (4.83 to 6.24) | 73 |
