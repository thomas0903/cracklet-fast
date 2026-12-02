# Measuring upstream against cracklet-fast on a cluster node

`bench_node.sh` measures upstream cRacklet at commit [64520a3](https://gitlab.com/cracklet/cracklet/-/commit/64520a3cec59c8c3db0bd5d5636395d969005c71) against cracklet-fast on one node. It clones both codes, builds them on the compute node, runs the two 3D production cases (`mode2_slip_weakening_3d` and `mode2_rate_state_3d`, described in `../README.md`) at 16, 32 and 64 OpenMP threads in several binding variants, compares the fields of the fork with those of upstream, and writes one text report. Its defaults are for Jed, the EPFL cluster run by SCITAS. The script is plain bash and also runs on a machine without SLURM.

## Quick start on Jed

On a login node:

```sh
curl -fsSLO https://raw.githubusercontent.com/thomas0903/cracklet-fast/main/benchmarks/cluster/bench_node.sh
bash bench_node.sh prepare                              # clone both codes into $SCRATCH/cracklet-bench (no build here)
ACCOUNT=<lab account> bash bench_node.sh submit-check   # debug QOS, 16 cores: build, tools, 1-minute run of both codes
cat $SCRATCH/cracklet-bench/report.txt                  # first line: STATUS; then the check's verdict
ACCOUNT=<lab account> bash bench_node.sh submit         # the measurements: a whole node, 64 threads at most
```

When the job ends, the report is `$SCRATCH/cracklet-bench/report.txt`; its first line says whether the job completed. Every setting below can be given the same way as `ACCOUNT`, for example `NX=2048 NZ=2048 bash bench_node.sh submit`; the job inherits the settings of the shell that submits it. `bash bench_node.sh estimate` prints the expected run time and memory, and `submit` refuses a job whose memory request or time limit is smaller than the estimate (`FORCE=1` submits anyway).

Elsewhere, without SLURM: `bash bench_node.sh prepare`, then `bash bench_node.sh job` on the machine to measure.

## What it does

- `prepare` clones cracklet-fast at `FORK_COMMIT` into `WORK_DIR/fork` and upstream at 64520a3 into `WORK_DIR/baseline/cracklet`. It needs internet access, which the Jed documentation shows only from login nodes, and builds nothing, because login nodes are shared.
- `build` loads the modules and builds upstream (Release, OpenMP, with `benchmarks/build_baseline.sh` from the fork) with the case programs against it, and cracklet-fast with the cases (`-DCRACKLET_BENCHMARKS=ON`, no examples, tests or Python module), with one build job per core it may use. It needs no network. `check` and `job` run it when a build is missing. On the project's 16-core benchmark machine with 4 build jobs it took 14 s for upstream and 15 s for cracklet-fast.
- `check` loads the modules (a module that fails to load stops it with the module system's message), builds if needed, checks the compiler, CMake, Python and numpy and that upstream found FFTW's OpenMP library, runs both cases with both codes on a 64x64 grid for 300 steps at 16 threads, compares the fields, and prints the estimate. A field difference is reported and does not stop the job.
- `job` runs `check`, then times both codes with `run.py` in each variant (below) at each thread count of `THREADS`, compares every cracklet-fast variant with the upstream variant of the same binding using `compare.py`, and rewrites the report after each variant. In its first variant each code makes one extra untimed run per case at the largest thread count that writes the final fields for the comparison. A failed run is recorded and the job goes on with the next one.
- `submit-check` and `submit` hand `check` and `job` to `sbatch` with the SLURM settings below. The script itself has no `#SBATCH` lines.

Variants, one row each in the report (`UPSTREAM_VARIANTS`, `FORK_VARIANTS`):

| variant | upstream | cracklet-fast | what it sets |
|---|---|---|---|
| `site` | yes | yes | `OMP_PROC_BIND` and `OMP_PLACES` as they were when the script started, that is as the site sets them. The runs start directly in the batch step without `srun`, so SLURM confines them to the allocated cores without binding threads |
| `bound` | yes | yes | `OMP_PROC_BIND=close OMP_PLACES=cores` |
| `interleave` | | yes | bound, and `numactl --interleave=all`, which spreads every memory page over all NUMA nodes; skipped, with a line under "Notes" in the report, when `numactl` is not installed |
| `nohugepages` | | yes | bound, and `CRACKLET_HUGE_PAGES=0` |

Each run gets `OMP_NUM_THREADS` equal to its thread count. The cracklet-fast variants `bound`, `interleave` and `nohugepages` are compared with upstream `bound`, `site` with `site`.

Why these: on a 96-core single-socket AMD EPYC 9654 with four NUMA nodes (`../results/many-threads-epyc9654.md`), bound threads were about 10% faster than unbound ones on quiet cores, and interleaving the memory gained another 12 to 14% at 32 and 64 threads. On a two-socket node a remote access costs more and the link between the sockets has less bandwidth, so interleaving may help less or lose there; the `interleave` row settles that for Jed. The fork advises the kernel to back its large arrays with transparent huge pages. On a freshly started machine this hint made the time loop 4 to 22% faster (most at 16 threads on larger grids), but on the EPYC 9654, whose memory was fragmented, it cost 13 to 16 s of set-up per run, because the kernel tried to compact memory on every page fault. The hint stays on, and `CRACKLET_HUGE_PAGES=0` turns it off on fork commits that have the switch (from `770b3f6` on). The `nohugepages` row shows what the hint gains in the time loop and costs in set-up on Jed's nodes; on an older commit the variable does nothing and the row only repeats `bound`. The report gives set-up time and time-loop time separately for every row, because the hint moves time between them, and it prints the node's transparent huge page settings.

Everything is written under `WORK_DIR`:

| path | content |
|---|---|
| `report.txt` | the summary. First line `STATUS`: `complete`, `check only`, or `INCOMPLETE` with the reason (an error, or SIGTERM at the time limit). Then the check's verdict, `lscpu`, `numactl -H` (or the NUMA lines of `lscpu`), the cores the job was given with their NUMA nodes and the nodes that 16, 32 and 64 bound threads sit on, the transparent huge page settings (`enabled`, `defrag`), compiler, CMake, modules, the configure line that says which versions of the fork's convolution sweep were built and whether the CPU has AVX2; then for each case and thread count one row per code and variant with whole-run time, set-up, time loop, last fifth of the steps, peak RSS, CPU seconds per wall second with a `!` where `run.py`'s CPU time check failed, and the speedups (whole run and last fifth); the field comparison verdict; notes (such as a skipped variant); and one line per failure |
| `failures.txt`, `notes.txt` | the failures and notes of the last invocation |
| `results/<grid>_s<steps>_<cores>cores_<fork commit>/` | one directory per grid, step count, core count and fork commit: `<code>-<variant>/` with the `run.py` output (`results.json`, logs, field dumps) and `compare-<variant>.md`, `.json`, the full `compare.py` reports |
| `check/` | the smoke runs of the check and their comparison |
| `logs/` | build logs, module logs, run logs, the script's own log, `slurm-<job>.out` |
| `baseline/`, `fork/`, `fork-build/` | the clones and builds |

A job with the same grid, step count, core count and fork commit as an earlier one continues its results directory (`run.py --resume`) and makes only the missing runs, so a job stopped at its time limit can be resubmitted as it is. A job with other settings gets a new directory. If `run.py` refuses to continue a directory because the build changed, the job stops and says so. The report is rewritten as soon as a job starts, so an older report never remains under a new job.

## Settings

| variable | default | meaning |
|---|---|---|
| `WORK_DIR` | `$SCRATCH/cracklet-bench` (`$HOME/cracklet-bench` if `SCRATCH` is unset) | where everything goes |
| `MODULES` | `gcc/13.2.0 cmake fftw/*-openmp gsl python py-numpy` | modules to load, in this order; a name with `*` loads the newest match in `module -t avail` (MPI builds left out); empty for none |
| `MODULE_PURGE` | `1` | run `module purge` first |
| `PARTITION`, `QOS` | `standard`, `serial` | SLURM partition and QOS of the full job |
| `ACCOUNT` | empty | SLURM account to charge; empty means your default account |
| `TIME_LIMIT` | `12:00:00` | wall time limit of the full job |
| `MEM_PER_CPU` | `7000M` | memory per requested core |
| `EXCLUSIVE` | `1` | the full job asks for the whole node (`--exclusive`) |
| `CHECK_QOS`, `CHECK_CPUS`, `CHECK_TIME`, `CHECK_THREADS` | `debug`, `16`, `00:45:00`, `16` | the check job |
| `CMAKE_ARGS` | empty | extra CMake arguments for all builds |
| `BUILD_JOBS` | one per usable core | parallel build jobs |
| `FORCE` | `0` | `1` submits although the estimate exceeds the memory request or the time limit |
| `BUILD_WRAPPER`, `TIMING_WRAPPER`, `UNTIMED_WRAPPER` | empty | commands put in front of builds, timed runs and untimed runs, for shared machines (a lock, for example) |
| `UPSTREAM_URL`, `UPSTREAM_COMMIT` | GitLab, `64520a3...` | upstream |
| `FORK_URL`, `FORK_COMMIT` | GitHub, `main` | cracklet-fast; the commit must contain `benchmarks/cases/mode2_*.cc` |
| `THREADS` | `16 32 64` | thread counts; the job asks for as many cores as the largest |
| `CASES` | `mode2_slip_weakening_3d mode2_rate_state_3d` | cases to run |
| `NX`, `NZ`, `STEPS` | `1024`, `1024`, `1000` | grid and number of time steps |
| `REPS` | `1` | repetitions of each timed run |
| `UPSTREAM_VARIANTS`, `FORK_VARIANTS` | `site bound`, `site bound interleave nohugepages` | the variants above |
| `MIN_SPEEDUP` | `10` | speedup a row needs to pass in `compare.py` |
| `RUN_TIMEOUT` | `43200` | seconds before one run is killed |

## Software needed

| what | why | Jed module (`module load ...`) |
|---|---|---|
| C++17 and Fortran compilers | upstream's `CMakeLists.txt` enables CXX and Fortran | `gcc/13.2.0` |
| CMake 3.10 or newer | both builds | `cmake` |
| FFTW 3, double precision, with its OpenMP library | upstream built with `CRACKLET_MULTI_THREADED=ON` links `libfftw3_omp` and calls `fftw_init_threads()`; cracklet-fast needs only `libfftw3` | the OpenMP build, `fftw/<version>-openmp` (`fftw/*-openmp` in `MODULES`) |
| GSL | `find_package(GSL)`: `libgsl`, `libgslcblas` | `gsl` |
| OpenMP | from the compiler | |
| Python 3.8 or newer | `run.py` uses only the standard library | `python` (3.11.7 is the documented default) |
| numpy | `compare.py` | `py-numpy` |
| git, bash, curl | clone, script | system |

If upstream does not find `libfftw3_omp`, its configure step leaves `FFTW_OPENMP_LIBRARY-NOTFOUND`, the build fails, and the script stops with a message naming the module to load.

cracklet-fast compiles its convolution sweep for baseline x86-64 and, where the compiler can, for AVX2 with FMA, and picks the AVX2 version at run time on CPUs that have it, such as the Ice Lake cores of Jed. Its configure step prints one line starting with `cRacklet: convolution sweep built for` (or a note when the AVX2 version is not built), and the report copies it. From fork commit `770b3f6` on, GCC 11 builds the AVX2 version too; with older fork commits GCC 11 builds only the baseline SSE2 code, which on the EPYC 9654 made the time loop 7 to 8% slower at 16 threads than with GCC 13, and more at fewer threads, so the measured speedup would understate the fork. The Jed documentation lists GCC 13.2.0 in the current software stack and GCC 11.3.0 in the older one; the script loads `gcc/13.2.0`. We have not tried the Intel compiler. Both codes are built with the same compiler and flags (`-O3`, no `-march=native`).

## Run time, memory and cost

Measured with `benchmarks/run.py` on the project's benchmark machine (AMD EPYC Milan, 16 cores, 30 GiB, GCC 13.3) at 16 threads, upstream 64520a3 against cracklet-fast at c075251; the runs are in `../results/` and in the pull request that added this directory. At fixed tcut and beta, peak memory grows with the number of grid points: upstream used 22.6, 22.2 and 22.1 KiB per point at 256x256, 512x512 and 1024x1024, cracklet-fast 16.8, 16.6 and 16.5. The larger grids below are extrapolated from 1024x1024.

| grid | upstream peak RSS | cracklet-fast peak RSS | smallest Jed request that fits both |
|---|---:|---:|---|
| 1024x1024 (measured, both cases) | 22.1 GiB | 16.5 GiB | 16 cores (112 GB) |
| 2048x2048 | 88 GiB (95 GB) | 66 GiB (71 GB) | 16 cores (112 GB) |
| 4096x4096 | 354 GiB (380 GB) | 264 GiB (283 GB) | 64 cores (448 GB) |

On Jed's standard nodes a job may use 7000 MB per requested core: 112 GB at 16 cores, 224 GB at 32 and 448 GB at 64. The job asks for the cores of its largest thread count and all runs share that allocation, so with the default `THREADS="16 32 64"` it has 448 GB. A run of 4096x4096 needs 64 cores with either code.

Time: one run of the default case (1024x1024, 1000 steps) at 16 threads on the benchmark machine takes about 0.24 h (slip weakening) and 0.27 h (rate and state) with upstream and about 0.02 h with cracklet-fast. The default job makes 7 upstream runs per case (three thread counts, two variants, one field dump run) and 13 cracklet-fast runs (four variants): about 4.0 h if every run were as slow as at 16 threads, which is close for upstream since it barely gets faster beyond 16 threads on the EPYC 9654, plus about half an hour for the builds and the check, 4.5 h in all against the 12-hour limit. `bash bench_node.sh estimate` prints these numbers for other settings. For cracklet-fast the time per grid point and step grew with the grid on the benchmark machine (slip weakening, last fifth of the steps, 16 threads: 0.051, 0.068 and 0.077 microseconds at 256x256, 512x512 and 1024x1024, against 1.18, 1.12 and 1.13 for upstream), so its estimates for larger grids are likely too low.

Cost: SCITAS bills jobs by the cores they are allocated, with memory beyond 7000 MB per core counted as more cores, against a lab account; the debug QOS is free, so `submit-check` costs nothing. The full job asks for the whole node (`EXCLUSIVE=1`), which as far as the documentation shows is billed as 72 cores: about 4.5 h x 72 = 320 core-hours for the default job, roughly CHF 2 at the rate implied by the documentation's own examples for EPFL labs (the price list itself needs the EPFL network). The scheduler accepts a job without `--account` and charges your default account; set `ACCOUNT` to choose. The whole node costs 12% more than 64 cores and keeps other jobs off the node's memory controllers, caches and remaining cores during the timings, which matters most for the 64-thread rows, where both codes are limited by memory bandwidth (`../results/many-threads-epyc9654.md`). Set `EXCLUSIVE=0` to share the node; the report's cores section then shows which cores the job got.

## What to send back

`report.txt`, the `compare-*.md` files of the job's results directory, and `logs/slurm-*.out` of the job. If something failed, also the log the failure line names.

## What to check first if something looks wrong

- `report.txt` starts with `STATUS: INCOMPLETE`: the Failures section at the end says why; for a time limit, resubmit.
- A module did not load: `module spider gcc fftw gsl py-numpy cmake python` shows the names on offer; set `MODULES` to them (keep the OpenMP build of FFTW).
- The upstream build failed: `logs/build-upstream.log`; `FFTW_OPENMP_LIBRARY-NOTFOUND` there means the plain FFTW module was loaded.
- A bound row much slower than the site row, or CPU seconds per wall second far below the thread count (marked `!`): the threads did not get a core each. `run.py` from this pull request on starts every case with all the cores it was given; with an older fork commit the bound variants could run on one core.
- The report looks old: compare its `written` line and job number with `logs/slurm-*.out`.

## Checked against the Jed documentation

Read in December 2026 at [scitas-doc.epfl.ch](https://scitas-doc.epfl.ch/), without an account on Jed:

- Jed's 375 standard nodes have two Intel Xeon Platinum 8360Y (72 cores) and 492 GB (listed as 512 GB elsewhere); they are the default partition `standard`. SMT is off on SCITAS clusters. ([Jed](https://scitas-doc.epfl.ch/supercomputers/jed/), [FAQ](https://scitas-doc.epfl.ch/faq/))
- One-node jobs use the QOS `serial` (up to one node, 7 days); `parallel` starts above one node; `debug` allows up to 18 cores, 2 hours and one job per user, is meant for tests only, and is free of charge. SCITAS recommends always giving partition and QOS. ([QOS and partitions](https://scitas-doc.epfl.ch/user-guide/using-clusters/slurm-qos-partitions/), [running jobs](https://scitas-doc.epfl.ch/user-guide/using-clusters/running-jobs/), [FAQ](https://scitas-doc.epfl.ch/faq/))
- Memory: by default each core gets the maximum, about 7000 MB on standard nodes; a request above that is rejected at submission (`7G` is 7168 MB, hence `7000M`). ([memory allocation](https://scitas-doc.epfl.ch/user-guide/using-clusters/memory-allocation/))
- Billing is by allocated cores, with memory counted as cores. ([billing scheme](https://scitas-doc.epfl.ch/blog/2023/06/27/new-billing-scheme-and-usage-capping/), [prices](https://scitas-doc.epfl.ch/accounts/prices/), [pay-per-use](https://scitas-doc.epfl.ch/accounts/pay-per-use-account/))
- `--account` is listed as optional; the FAQ suggests `SBATCH_ACCOUNT` to set a default for people in several labs. ([running jobs](https://scitas-doc.epfl.ch/user-guide/using-clusters/running-jobs/), [FAQ](https://scitas-doc.epfl.ch/faq/))
- The stable software stack is loaded by default, with GCC 13.2.0 and Python 3.11.7 on Jed (the older stack, reached with `slmodules`, has GCC 11.3.0; GCC 14.3.0 is listed for Lyra only); FFTW comes in variants with and without OpenMP and MPI, named like `fftw/3.3.10-openmp` in the documented module listings. The FAQ suggests `#!/bin/bash -l` so that `module` works in jobs. ([software stack](https://scitas-doc.epfl.ch/user-guide/using-clusters/software-stack/), [Python](https://scitas-doc.epfl.ch/user-guide/software/python/python-venv/), [FAQ](https://scitas-doc.epfl.ch/faq/))
- Jobs should write to `/scratch/<user>` (`$SCRATCH`), which has no quota; files older than 30 days are deleted. ([scratch](https://scitas-doc.epfl.ch/storage/scratch_fs/), [file systems](https://scitas-doc.epfl.ch/user-guide/data-management/how-to-use-filesystems/))
- For OpenMP: one task, `--cpus-per-task`, `OMP_NUM_THREADS` equal to it; `srun` is not required; by default there is no CPU binding. ([running jobs](https://scitas-doc.epfl.ch/user-guide/using-clusters/running-jobs/), [CPU affinity](https://scitas-doc.epfl.ch/advanced-guide/cpu-affinity/))

Not verified, because the documentation does not say or it needs an account:

- the module names and versions on Jed today: the FFTW listing with `-openmp` in the documentation comes from the older stack, and the names `cmake`, `gsl`, `py-numpy` from the public stack definition; `check` stops with the module system's message if one is missing
- whether compute nodes can reach GitLab and GitHub (the script clones on the login node in any case), and the limits on login nodes (the script builds in the job in any case)
- whether `--exclusive` is billed as the whole node (inferred from a job record shown in the documentation) and the price per core-hour
- whether `$SCRATCH` is the same file system on login and compute nodes (the documentation implies it)
- anything that needs SLURM itself: `sbatch` option handling, the time-limit signal, `sbatch --test-only`. The script has never run under SLURM. It was tested on the project's benchmark machine (one socket, one NUMA node, no SLURM) with fake `sbatch`, `srun` and `module` commands and the wrappers set to the machine's locks: `prepare`, `submit-check` and `submit` (the fake `sbatch` runs the job in the foreground), with `check` and `job` at 64x64 with 1 and 4 threads and all variants; a failing `module load`; two submissions that `submit` must refuse (4096x4096 on 16 cores, and on 64 cores with a one-hour limit); a job stopped by SIGTERM sent to its process group; and a job whose results directory `run.py` refuses to continue.

## When something fails

Each failure is one line in `report.txt` with the log to look at. Usual causes: a module name that differs from the defaults, no internet access during `prepare` (run it on a login node), a `FORK_COMMIT` without the cases, a run killed by the time limit (resubmit; finished runs are kept) or by the memory limit (fewer grid points or more cores).
