# Measuring upstream against cracklet-fast on a cluster node

`bench_node.sh` measures upstream cRacklet at commit [64520a3](https://gitlab.com/cracklet/cracklet/-/commit/64520a3cec59c8c3db0bd5d5636395d969005c71) against cracklet-fast on one node. It clones and builds both, runs the two 3D production cases (`mode2_slip_weakening_3d` and `mode2_rate_state_3d`, described in `../README.md`) at 16, 32 and 64 OpenMP threads, compares the fields of the fork with those of upstream, and writes one text report. Its defaults are for Jed, the EPFL cluster run by SCITAS. The script is plain bash and also runs on a machine without SLURM.

## Quick start on Jed

On a login node (compute nodes may have no internet access):

```sh
curl -fsSLO https://raw.githubusercontent.com/thomas0903/cracklet-fast/main/benchmarks/cluster/bench_node.sh
bash bench_node.sh prepare        # clone and build both codes in $SCRATCH/cracklet-bench, about 10 minutes
bash bench_node.sh submit-check   # short job on the debug QOS: tools, builds, a 1-minute run of both codes
cat $SCRATCH/cracklet-bench/report.txt
bash bench_node.sh submit         # the measurements, one node, 64 cores
```

When the job ends, the report is `$SCRATCH/cracklet-bench/report.txt`. If you belong to more than one SLURM account, put `ACCOUNT=<your account>` in front of the two `submit` commands. Every setting below can be given the same way, for example `NX=2048 NZ=2048 bash bench_node.sh submit`; the job inherits the settings of the shell that submits it. `bash bench_node.sh estimate` prints the expected run time and memory for the settings, to check against `TIME_LIMIT` and the memory the job asks for.

Elsewhere, without SLURM: `bash bench_node.sh prepare`, then `bash bench_node.sh job` on the machine to measure.

## What it does

- `prepare` clones cracklet-fast at `FORK_COMMIT` into `WORK_DIR/fork`, then runs `benchmarks/build_baseline.sh` from it, which clones upstream at 64520a3 into `WORK_DIR/baseline/cracklet`, builds it (Release, OpenMP) and builds the case programs against it. It then builds cracklet-fast with the cases (`-DCRACKLET_BENCHMARKS=ON`) in `WORK_DIR/fork-build`. Build logs go to `WORK_DIR/logs/`.
- `check` loads the modules, checks the compiler, CMake, Python and numpy, runs both cases with both codes on a 64x64 grid for 300 steps at 16 threads, and compares the fields. It prints the estimate. A failed tool or build stops it; a field difference is reported and does not.
- `job` runs `check`, then for each binding (`BINDINGS`) times both codes with `run.py` at each thread count of `THREADS`, compares them with `compare.py`, and writes the report. Before the first binding each code makes one extra untimed run per case at the largest thread count that writes the final fields for the comparison. A failed run is recorded and the job goes on with the next one.
- `submit-check` and `submit` hand `check` and `job` to `sbatch` with the SLURM settings below. The script itself has no `#SBATCH` lines.

The binding variants: `site` leaves `OMP_PROC_BIND` and `OMP_PLACES` as the site sets them, and the runs start directly in the batch step, without `srun`, so SLURM confines them to the allocated cores without binding threads. `close` sets `OMP_PROC_BIND=close OMP_PLACES=cores`. Each run gets `OMP_NUM_THREADS` equal to its thread count.

Everything is written under `WORK_DIR`:

| path | content |
|---|---|
| `report.txt` | the summary: `lscpu`, `numactl -H`, compiler, CMake, modules, the instruction set the fork's convolution sweep runs with, a table of wall time, speedup (whole run and last fifth of the steps) and peak RSS per case, binding and thread count, the field comparison verdict, and one line per failure |
| `failures.txt` | the failures of the last invocation |
| `results/<code>-<binding>/` | `run.py` output: `results.json`, logs, field dumps |
| `results/compare-<binding>.md`, `.json` | the full `compare.py` reports |
| `results/check-*` | the smoke runs of the check |
| `logs/` | build logs, module logs, the script's own log, `slurm-<job>.out` |
| `baseline/`, `fork/`, `fork-build/` | the clones and builds |

Rerunning `job` keeps the runs already made (`run.py --resume`) and makes only the missing ones, so a job that ran out of time can be resubmitted as it is. Delete `WORK_DIR/results` to start over.

## Settings

| variable | default | meaning |
|---|---|---|
| `WORK_DIR` | `$SCRATCH/cracklet-bench` (`$HOME/cracklet-bench` if `SCRATCH` is unset) | where everything goes |
| `MODULES` | `gcc cmake fftw gsl python py-numpy` | modules to load, in this order; empty for none |
| `MODULE_PURGE` | `1` | run `module purge` first |
| `PARTITION`, `QOS` | `standard`, `serial` | SLURM partition and QOS of the full job |
| `ACCOUNT` | empty | SLURM account; empty means your default account |
| `TIME_LIMIT` | `12:00:00` | wall time limit of the full job |
| `MEM_PER_CPU` | `7000M` | memory per requested core |
| `CHECK_QOS`, `CHECK_CPUS`, `CHECK_TIME`, `CHECK_THREADS` | `debug`, `16`, `00:30:00`, `16` | the check job |
| `CMAKE_ARGS` | empty | extra CMake arguments for all builds |
| `BUILD_JOBS` | `8` | parallel build jobs |
| `BUILD_WRAPPER`, `TIMING_WRAPPER`, `UNTIMED_WRAPPER` | empty | commands put in front of builds, timed runs and untimed runs, for shared machines (a lock, for example) |
| `UPSTREAM_URL`, `UPSTREAM_COMMIT` | GitLab, `64520a3...` | upstream |
| `FORK_URL`, `FORK_COMMIT` | GitHub, `main` | cracklet-fast; the commit must contain `benchmarks/cases/mode2_*.cc` |
| `THREADS` | `16 32 64` | thread counts; the job asks for as many cores as the largest |
| `CASES` | `mode2_slip_weakening_3d mode2_rate_state_3d` | cases to run |
| `NX`, `NZ`, `STEPS` | `1024`, `1024`, `1000` | grid and number of time steps |
| `REPS` | `1` | repetitions of each timed run |
| `BINDINGS` | `site close` | thread binding variants |
| `MIN_SPEEDUP` | `10` | speedup a row needs to pass in `compare.py` |
| `RUN_TIMEOUT` | `43200` | seconds before one run is killed |

## Software needed

| what | why | Jed module (`module load ...`) |
|---|---|---|
| C++17 and Fortran compilers | upstream's `CMakeLists.txt` enables CXX and Fortran | `gcc` (13.2.0 in the current stack) |
| CMake 3.10 or newer | both builds | `cmake` |
| FFTW 3, double precision | `find_package(FFTW)` needs `libfftw3` and `fftw3.h`; it also looks for `libfftw3_omp` and `libfftw3_threads` but does not link them, so the plain variant is enough | `fftw` |
| GSL | `find_package(GSL)`: `libgsl`, `libgslcblas` | `gsl` |
| OpenMP | from the compiler | |
| Python 3.8 or newer | `run.py` uses only the standard library | `python` (3.11.7 is the documented default) |
| numpy | `compare.py` | `py-numpy` |
| git, bash, curl | clone, script | system |

cracklet-fast compiles its convolution sweep three times, for baseline x86-64, AVX2 with FMA (x86-64-v3) and AVX-512 (x86-64-v4), and the loader picks the best one the CPU supports; the report says which. That needs a compiler that accepts `target_clones` with those `arch=` names (GCC 11 or newer); CMake tests it. With an older GCC, or a compiler that fails the test, the library builds without the clones and the sweep runs baseline x86-64 code, which is slower, so the measured speedup would understate the fork. We have not tried the Intel compiler. Both codes are built with the same compiler and flags (`-O3`, no `-march=native`).

## Run time and memory

Measured on the project's benchmark machine (AMD EPYC Milan, 16 cores, GCC 13.3) at 16 threads with `benchmarks/run.py`; the details are in `../results/` and in the pull request that added this directory. Peak memory grows with the number of grid points at fixed tcut and beta.

| case | grid | upstream peak RSS | cracklet-fast peak RSS |
|---|---|---:|---:|
| `mode2_slip_weakening_3d` | 1024x1024 (measured) | TBD | TBD |
| `mode2_rate_state_3d` | 1024x1024 (measured) | TBD | TBD |
| both | 2048x2048 (4 x 1024x1024) | TBD | TBD |
| both | 4096x4096 (16 x 1024x1024) | TBD | TBD |

A job may use 7000 MB per requested core on Jed's standard nodes: 112 GB at 16 cores, 224 GB at 32 and 448 GB at 64. Since the job asks for the cores of its largest thread count and all runs share that allocation, `THREADS="16 32 64"` gets 448 GB. TBD.

Time: TBD.

## Checked against the Jed documentation

Read on 2 December 2026 at [scitas-doc.epfl.ch](https://scitas-doc.epfl.ch/), without an account on Jed:

- Jed's 375 standard nodes have two Intel Xeon Platinum 8360Y (72 cores) and 492 GB (listed as 512 GB elsewhere); they are the default partition `standard`. SMT is off on SCITAS clusters. ([Jed](https://scitas-doc.epfl.ch/supercomputers/jed/), [FAQ](https://scitas-doc.epfl.ch/faq/))
- One-node jobs use the QOS `serial` (up to one node, 7 days); `parallel` starts above one node; `debug` allows up to 18 cores, 2 hours and one job per user and is meant for tests only. SCITAS recommends always giving partition and QOS. ([QOS and partitions](https://scitas-doc.epfl.ch/user-guide/using-clusters/slurm-qos-partitions/), [running jobs](https://scitas-doc.epfl.ch/user-guide/using-clusters/running-jobs/))
- Memory: by default each core gets the maximum, about 7000 MB on standard nodes; a request above that is rejected at submission (`7G` is 7168 MB, hence `7000M`). ([memory allocation](https://scitas-doc.epfl.ch/user-guide/using-clusters/memory-allocation/))
- `--account` is listed as optional; it is needed when you belong to several accounts. ([running jobs](https://scitas-doc.epfl.ch/user-guide/using-clusters/running-jobs/), [FAQ](https://scitas-doc.epfl.ch/faq/))
- The stable software stack is loaded by default, with GCC 13.2.0 and Python 3.11.7 on Jed; FFTW comes in variants with and without OpenMP and MPI. The FAQ suggests `#!/bin/bash -l` so that `module` works in jobs. ([software stack](https://scitas-doc.epfl.ch/user-guide/using-clusters/software-stack/), [Python](https://scitas-doc.epfl.ch/user-guide/software/python/python-venv/), [FAQ](https://scitas-doc.epfl.ch/faq/))
- Jobs should write to `/scratch/<user>` (`$SCRATCH`), which has no quota; files older than 30 days are deleted. ([scratch](https://scitas-doc.epfl.ch/storage/scratch_fs/), [file systems](https://scitas-doc.epfl.ch/user-guide/data-management/how-to-use-filesystems/))
- For OpenMP: one task, `--cpus-per-task`, `OMP_NUM_THREADS` equal to it; `srun` is not required; by default there is no CPU binding. ([running jobs](https://scitas-doc.epfl.ch/user-guide/using-clusters/running-jobs/), [CPU affinity](https://scitas-doc.epfl.ch/advanced-guide/cpu-affinity/))

Not verified, because the documentation does not say or it needs an account:

- the exact module names and versions of CMake, FFTW, GSL and numpy (`cmake`, `fftw`, `gsl` and `py-numpy` are the names in the public stack definition); check with `module spider <name>` and set `MODULES` accordingly
- whether compute nodes can reach GitLab and GitHub; the script therefore clones in `prepare` on the login node
- whether `$SCRATCH` is the same file system on login and compute nodes (the documentation implies it)
- whether `sbatch --test-only` works; we have no SLURM to try it on, and the script has never been submitted to SLURM. It was tested without SLURM on the project's benchmark machine: `prepare`, `check` and `job` with a 64x64 grid, threads 2 and 4, both bindings, the wrappers set to the machine's locks, and `submit` failing cleanly with no `sbatch` present.

## When something fails

Each failure is one line in `report.txt` with the log to look at. Usual causes: a module name that differs from the defaults (`module spider`), no internet access during `prepare` (run it on a login node), a `FORK_COMMIT` without the cases, a run killed by the time limit (resubmit; finished runs are kept) or by the memory limit (fewer grid points or more cores).
