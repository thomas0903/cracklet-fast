# Benchmark results: upstream

Tier `standard`, repetitions: 3 (5 at the highest thread count), created 2026-12-01T12:27:32+00:00.
Machine: AMD EPYC-Milan Processor, 16 usable vCPUs, 30.6 GiB, Ubuntu 24.04.4 LTS.
Build: cRacklet 64520a3cec59c8c3db0bd5d5636395d969005c71, c++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0, Release `-O3 -DNDEBUG -DAKANTU_NDEBUG`, OpenMP on.

Median wall time of the whole process in seconds (min to max over the repetitions in brackets when they differ by more than 5%), and the largest peak RSS over all runs of the row.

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
| mode2_slip_weakening_3d | 256x256_s1000 | 318.80 | 183.65 | 112.79 | 79.47 | 69.37 (64.45 to 73.28) | 1448 |
| mode2_rate_state_3d | 256x256_s1000 | 331.25 | 189.82 | 118.69 | 85.73 | 73.32 (70.23 to 76.32) | 1448 |
| mode2_slip_weakening_2d | 1024x1_s5000 | 31.10 | 18.69 | 11.92 | 8.81 | 6.92 | 82 |
| mode2_rate_state_2d | 512x1_s20000 | 75.27 | 45.74 | 31.44 (30.12 to 31.73) | 19.94 | 15.59 (14.84 to 15.77) | 45 |
