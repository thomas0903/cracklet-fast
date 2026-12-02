# Many-thread measurements on a shared machine

Scripts used for [../results/many-threads-epyc9654.md](../results/many-threads-epyc9654.md): upstream and the fork timed back to back at 16 to 64 threads on a shared many-core server, with every run in a throw-away Docker container pinned to idle physical cores.

- `image_setup.sh`: installs the toolchain in a fresh Ubuntu container and builds upstream at 64520a3 and the fork with the benchmark cases (`bench` role, Ubuntu 24.04, GCC 13), or the fork alone with its tests (`gcc11` role, Ubuntu 22.04, GCC 11). The `bench` image also gets a fork build without the AVX-512 sweep clone. `Dockerfile` wraps it for hosts where `docker build` is fine.
- `pick_cores.py`: samples `/proc/stat` and prints a list of idle physical cores (one hardware thread each) for `docker --cpuset-cpus`, by NUMA node.
- `in_container.sh`: runs one command in a container on given cores and memory nodes and streams a folder in and out with tar (for hosts where the daemon cannot read the home folder).
- `series.sh`: picks cores with `pick_cores.py` and runs `pair_run.py` (or another command) through `in_container.sh`.
- `pair_run.py`: times two or more builds, or one build under different placements (`numactl` prefixes, OpenMP binding), alternating within each repetition, and writes results in the format of `../run.py` so that `../compare.py` works on them. It records the load average before every run and, on request, where the process's memory sits per NUMA node.
- `perf_profile.sh`, `perf_stages.py`: profile one run with `perf` inside a container started with `--cap-add PERFMON` and group the samples into the stages of a time step.
- `nothp.py`: runs a command with transparent huge pages disabled for it (`prctl(PR_SET_THP_DISABLE)`).

Example, one pair at 32 threads over two NUMA nodes:

```sh
./series.sh rough-t32 <image> 32 "--nnodes 2 --per-node 16" - 40g -- \
  --build upstream=/opt/cf/baseline/bench-build --build fork=/opt/cf/fork/build \
  --case rough_surface_3d --nx 1024 --nz 1024 --steps 600 --reps 3 --dump --numa-every 30
```

Results land in `series/rough-t32/out/`: one `results.json` per build, `summary.txt`, the `compare.py` report of the field dumps, and the SHA-256 of every dump file (for bitwise comparisons across thread counts measured in different containers). The binary dumps themselves are deleted inside the container.
