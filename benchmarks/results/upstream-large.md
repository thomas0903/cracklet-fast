# Benchmark results: upstream

Tier `large`, repetitions: 3, created 2026-12-01T17:13:35+00:00.
Machine: AMD EPYC-Milan Processor, 16 usable vCPUs, 30.6 GiB, Ubuntu 24.04.4 LTS.
Build: cRacklet 64520a3cec59c8c3db0bd5d5636395d969005c71, c++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0, Release `-O3 -DNDEBUG -DAKANTU_NDEBUG`, OpenMP on.

Median wall time of the whole process in seconds (min to max over the repetitions in brackets when they differ by more than 5%), and the largest peak RSS over all runs of the row.

| case | size | 1 thr | 2 thr | 4 thr | 8 thr | 16 thr | peak RSS MiB |
|---|---|---:|---:|---:|---:|---:|---:|
| asperity_3d | 512x128_s600 | 154.29 | 91.54 | 58.64 | 42.57 (41.25 to 44.38) | 38.70 (36.63 to 40.74) | 1205 |
| bimaterial_3d | 256x256_s400 | 94.07 | 56.81 | 37.34 | 28.16 | 25.69 | 1124 |
| rate_state_3d | 256x256_s400 | 138.44 | 82.48 | 54.68 | 41.74 | 38.66 (36.69 to 39.60) | 1886 |
| rough_surface_3d | 512x512_s2000 |  |  | 897.98 |  | 468.54 | 5780 |
| mode2_slip_weakening_3d | 512x512_s500 |  |  | 194.00 |  | 129.04 | 5688 |
| mode2_rate_state_3d | 512x512_s500 |  |  | 206.08 |  | 140.72 | 5687 |
