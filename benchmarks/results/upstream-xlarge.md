# Benchmark results: upstream

Tier `xlarge`, repetitions: 1, created 2026-12-01T20:44:32+00:00.
Machine: AMD EPYC-Milan Processor, 16 usable vCPUs, 30.6 GiB, Ubuntu 24.04.4 LTS.
Build: cRacklet 64520a3cec59c8c3db0bd5d5636395d969005c71, c++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0, Release `-O3 -DNDEBUG -DAKANTU_NDEBUG`, OpenMP on.

Median wall time of the whole process in seconds (min to max over the repetitions in brackets when they differ by more than 5%), and the largest peak RSS over all runs of the row.

| case | size | 16 thr | peak RSS MiB |
|---|---|---:|---:|
| rough_surface_3d | 1024x1024_s1000 | 938.22 | 22871 |
| mode2_slip_weakening_3d | 1024x1024_s400 | 404.26 | 22609 |
| mode2_rate_state_3d | 1024x1024_s400 | 442.18 | 22605 |
