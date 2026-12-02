# Measuring upstream against cracklet-fast on a cluster node

`bench_node.sh` measures upstream cRacklet at commit [64520a3](https://gitlab.com/cracklet/cracklet/-/commit/64520a3cec59c8c3db0bd5d5636395d969005c71) against cracklet-fast on one node. It clones both codes, builds them on the compute node, runs the two 3D production cases (`mode2_slip_weakening_3d` and `mode2_rate_state_3d`, described in `../README.md`) at 16, 32 and 64 OpenMP threads in several binding variants, compares the fields of the fork with those of upstream, and writes one text report. Its defaults are for Jed, the EPFL cluster run by SCITAS. The script is plain bash and also runs on a machine without SLURM.

## Quick start on Jed

On a login node:

```sh
curl -fsSLO https://raw.githubusercontent.com/thomas0903/cracklet-fast/main/benchmarks/cluster/bench_node.sh
bash bench_node.sh prepare        # clone both codes into $SCRATCH/cracklet-bench (no build here)
bash bench_node.sh estimate       # run time, memory and core-hours of both jobs: check them against your allocation
ACCOUNT=<lab account> bash bench_node.sh submit-check   # debug QOS, 16 cores, free: build, tools, 1-minute run of both codes
squeue -u $USER                   # wait until the check job has left the queue (usually a few minutes)
head -12 $SCRATCH/cracklet-bench/report.txt             # first line STATUS, then the check's verdict
ACCOUNT=<lab account> bash bench_node.sh submit         # the measurements: a whole node, about 4.5 h, 64 threads at most
```

When the job has ended, the first line of `$SCRATCH/cracklet-bench/report.txt` says whether it completed. Then:

```sh
bash bench_node.sh pack           # one archive, a few MB, with everything to send back
```

and send the file it names. To clean up afterwards: `rm -rf $SCRATCH/cracklet-bench` (SCITAS also deletes files in `/scratch` after 30 days).

Every setting below is given the same way as `ACCOUNT`, for example `NX=2048 NZ=2048 bash bench_node.sh submit`; the job inherits the settings of the shell that submits it. Give `estimate` the same settings as `submit` to see what that job will cost.

Elsewhere, without SLURM: `bash bench_node.sh prepare`, then `bash bench_node.sh job` on the machine to measure.

## What it does

- `prepare` clones cracklet-fast at `FORK_COMMIT` into `WORK_DIR/fork` and upstream at 64520a3 into `WORK_DIR/baseline/cracklet`. It needs internet access, which the Jed documentation shows only from login nodes, and builds nothing, because login nodes are shared. It refuses to run while a job of this script is queued or running, because the job builds and measures whatever the clone holds when it starts.
- `estimate` prints the memory one run needs, the expected wall time of the check job and of the full job, and the core-hours the full job is billed for. It needs nothing but Python and runs anywhere.
- `submit-check` and `submit` hand `check` and `job` to `sbatch` with the SLURM settings below; the script itself has no `#SBATCH` lines. Before submitting anything they read the memory per core of the partition from the scheduler, compare the job's memory and time limit with the estimate, and ask the scheduler with `sbatch --test-only` whether it would accept the job. If any of this fails, nothing is submitted and the script says what to change (see [Memory and time limit](#memory-and-time-limit)). They also refuse while another job of this script is queued or running, since two jobs in one `WORK_DIR` would overwrite each other's builds: submit the full job after the check job has ended.
- `build` loads the modules and builds, from scratch, upstream (Release, OpenMP, with `benchmarks/build_baseline.sh` from the fork) with the case programs against it, and cracklet-fast with the cases (`-DCRACKLET_BENCHMARKS=ON`, no examples, tests or Python module), with one build job per core it may use. Both builds use Ninja when it is installed and Unix Makefiles otherwise. It needs no network. After a successful build it writes `build-stamp.txt`: both commits, any local change in the fork's clone, the generator, `CMAKE_ARGS`, the paths and versions of CMake and the compilers, and the loaded modules. On the project's 16-core benchmark machine with 4 build jobs it took 14 s for upstream and 15 s for cracklet-fast.
- `check` loads the modules (a module that fails to load stops it with the module system's message), checks the compilers (C++ and Fortran), CMake, ninja or make, Python and numpy, builds both codes again unless `build-stamp.txt` matches the current sources and settings, checks that upstream found FFTW's OpenMP library, runs both cases with both codes on a 64x64 grid for 300 steps at 16 threads, compares the fields, and prints the estimate. A field difference is reported and does not stop the job.
- `job` runs `check`, then reads how much memory it may use (the node's memory, its cgroup limit, SLURM's allocation) and stops if that is less than the estimate (`FORCE=1` measures anyway). Then it times both codes with `run.py` in each variant (below) at each thread count of `THREADS`, compares every cracklet-fast variant with the upstream variant of the same binding using `compare.py`, and rewrites the report after each variant. In its first variant each code makes one extra untimed run per case at the largest thread count that writes the final fields for the comparison. A failed run is recorded and the job goes on with the next one. Before each variant it checks that the fork's clone still holds the commit its binaries were built from, so that the results never name a commit the binaries do not come from.
- `pack` writes `cracklet-bench-<date>.tar.gz` in `WORK_DIR` with `report.txt`, `failures.txt`, `notes.txt`, `build-stamp.txt`, `logs/`, `check/` and `results/`, without the field dumps.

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
| `report.txt` | the summary. First line `STATUS`: `complete`, `check only`, or `INCOMPLETE` with the reason (an error, the time limit, `scancel`), followed by the number of failures in this job and in earlier jobs on the same results. Then the check's verdict, `lscpu`, `numactl -H` (or the NUMA lines of `lscpu`), the cores the job was given with their NUMA nodes and the nodes that 16, 32 and 64 bound threads sit on, the memory the job may use and where that limit comes from, the transparent huge page settings (`enabled`, `defrag`), compiler, CMake and generator, modules, the configure line that says which versions of the fork's convolution sweep were built and whether the CPU has AVX2; then for each case and thread count one row per code and variant with whole-run time, set-up, time loop, last fifth of the steps, peak RSS, CPU seconds per wall second with a `!` where `run.py`'s CPU time check failed, and the speedups (whole run and last fifth); the jobs that made the runs of each row; the field comparison verdict; notes (such as a skipped variant); the failures of this job; and the failures that earlier jobs recorded in the same results directory |
| `failures.txt` | every failure of every invocation, one line each, tagged with the job (`slurm-job-<id>`, or `local-<start time>` without SLURM) and the mode; never emptied |
| `notes.txt` | the notes of the last invocation |
| `build-stamp.txt` | what the current builds were made from (see `build` above) |
| `results/<grid>_s<steps>_<cores>cores_<fork commit>/` | one directory per grid, step count, core count and fork commit (the commit the binaries were built from): `<code>-<variant>/` with the `run.py` output (`results.json`, logs, field dumps), `compare-<variant>.md`, `.json`, the full `compare.py` reports, and `failures.txt`, the failures of every job that worked on this directory |
| `check/` | the smoke runs of the check and their comparison |
| `logs/` | build logs, module logs, run logs (appended to by every job), the script's own log, `slurm-<job>.out` |
| `baseline/`, `fork/`, `fork-build/` | the clones and builds |

### After the time limit, or a cancelled job

`submit` asks SLURM (`--signal B:USR1@300`) to warn the script 5 minutes before the time limit. The script then stops the run in progress, records which code and variant it was measuring, and writes the report with `STATUS: INCOMPLETE`. `scancel` gives the same, with SIGTERM.

Resubmit with the same settings to continue. A job with the same grid, step count, core count and fork commit as an earlier one continues its results directory (`run.py --resume`) and makes only the missing runs; a job with other settings gets a new directory. If `run.py` refuses to continue a directory because the build changed, the job stops and says so. Each job is its own `run.py` session (`slurm-job-<id>`), so a comparison of upstream timed in one job with cracklet-fast timed in another is marked "different sessions" by `compare.py`, and the report's sessions section says which job made each row. A run that failed in an earlier job is made again, and its failure stays in the report under "Failures in earlier jobs on the same results directory". The report is rewritten as soon as a job starts, so an older report never remains under a new job.

## Memory and time limit

On Jed every core of a standard node gets 7000 MB by default, which is also the most it may have ([Jed](https://scitas-doc.epfl.ch/supercomputers/jed/), [memory allocation](https://scitas-doc.epfl.ch/user-guide/using-clusters/memory-allocation/)); a job that asks for more is refused. So by default (`MEM_PER_CPU` empty) the script passes no memory option at all, and the job gets the partition's default for every core it asks for: 448 GB for the 64 cores of the default job.

Before submitting, `submit` reads `DefMemPerCPU` and `MaxMemPerCPU` from `scontrol show partition` (or `scontrol show config`):

- If `MEM_PER_CPU` is set above `MaxMemPerCPU`, it stops and says the limit.
- If neither `MEM_PER_CPU` nor `DefMemPerCPU` is known, it stops and asks you to set `MEM_PER_CPU` to the value the site documents (`FORCE=1` submits anyway; the job checks its memory when it starts).
- If the cores times the memory per core are less than 1.1 times the estimated peak of the largest run, or the time limit is shorter than the estimated run time, it stops and says which (`FORCE=1` submits anyway).
- Then `sbatch --test-only` with the same options. If the scheduler refuses, the script prints its message and what to change for memory, time limit, account or QOS, partition, and the commands that show the limits (`scontrol show partition`, `sacctmgr show qos`, `sacctmgr show assoc`, `sinfo -s`). Nothing is submitted.

Inside the job, the script reads the memory it may really use before the first measurement (the smallest of the node's memory, the cgroup limits of the job and SLURM's allocation; the report lists each) and stops if the runs need more.

## Settings

| variable | default | meaning |
|---|---|---|
| `WORK_DIR` | `$SCRATCH/cracklet-bench` (`$HOME/cracklet-bench` if `SCRATCH` is unset) | where everything goes |
| `MODULES` | `gcc/13.2.0 cmake fftw/*-openmp gsl python py-numpy` | modules to load, in this order; a name with `*` loads the newest match in `module -t avail` (MPI builds left out); empty for none |
| `MODULE_PURGE` | `1` | run `module purge` first |
| `PARTITION`, `QOS` | `standard`, `serial` | SLURM partition and QOS of the full job |
| `ACCOUNT` | empty | SLURM account to charge; empty means your default account |
| `TIME_LIMIT` | `12:00:00` | wall time limit of the full job |
| `MEM_PER_CPU` | empty | memory per requested core (`--mem-per-cpu`); empty: no memory option, so every core gets the partition's default |
| `EXCLUSIVE` | `1` | the full job asks for the whole node (`--exclusive`) |
| `CHECK_QOS`, `CHECK_CPUS`, `CHECK_TIME`, `CHECK_THREADS` | `debug`, `16`, `00:45:00`, `16` | the check job |
| `CMAKE_ARGS` | empty | extra CMake arguments for all builds |
| `BUILD_JOBS` | one per usable core | parallel build jobs |
| `FORCE` | `0` | `1` submits although a check before submission failed (memory or time limit below the estimate, memory per core unknown, a job of this script already queued), and lets the job measure with less memory than the estimate |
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
| CMake 3.10 or newer, and ninja or make | both builds | `cmake` |
| FFTW 3, double precision, with its OpenMP library | upstream built with `CRACKLET_MULTI_THREADED=ON` links `libfftw3_omp` and calls `fftw_init_threads()`; cracklet-fast needs only `libfftw3` | the OpenMP build, `fftw/<version>-openmp` (`fftw/*-openmp` in `MODULES`) |
| GSL | `find_package(GSL)`: `libgsl`, `libgslcblas` | `gsl` |
| OpenMP | from the compiler | |
| Python 3.8 or newer | `run.py` uses only the standard library | `python` (3.11.7 is the documented default) |
| numpy | `compare.py` | `py-numpy` |
| git, bash, curl, tar | clone, script, `pack` | system |

If upstream does not find `libfftw3_omp`, its configure step leaves `FFTW_OPENMP_LIBRARY-NOTFOUND`, the build fails, and the script stops with a message naming the module to load.

cracklet-fast compiles its convolution sweep for baseline x86-64 and, where the compiler can, for AVX2 with FMA, and picks the AVX2 version at run time on CPUs that have it, such as the Ice Lake cores of Jed. Its configure step prints one line starting with `cRacklet: convolution sweep built for` (or a note when the AVX2 version is not built), and the report copies it. From fork commit `770b3f6` on, GCC 11 builds the AVX2 version too; with older fork commits GCC 11 builds only the baseline SSE2 code, which on the EPYC 9654 made the time loop 7 to 8% slower at 16 threads than with GCC 13, and more at fewer threads, so the measured speedup would understate the fork. The Jed documentation lists GCC 13.2.0 in the current software stack and GCC 11.3.0 in the older one; the script loads `gcc/13.2.0`. We have not tried the Intel compiler.

Both codes are built with the same compiler, the same CMake arguments and no `-march=native`. Each uses its own Release flags: upstream's are `-O3 -DNDEBUG -DAKANTU_NDEBUG`, and cracklet-fast adds `-fno-math-errno`, plus `-fopenmp-simd` on the source file of its convolution sweep, as `../../docs/benchmarks.md` describes. The `compare-*.md` reports list this difference under "differs: build cxx_flags"; it is expected.

## Run time, memory and cost

Measured with `benchmarks/run.py` on the project's benchmark machine (AMD EPYC Milan, 16 cores, 30 GiB, GCC 13.3) at 16 threads, upstream 64520a3 against cracklet-fast at c075251; the runs are in `../results/` and in the pull request that added this directory. At fixed tcut and beta, peak memory grows with the number of grid points: upstream used 22.6, 22.2 and 22.1 KiB per point at 256x256, 512x512 and 1024x1024, cracklet-fast 16.8, 16.6 and 16.5. The larger grids below are extrapolated from 1024x1024.

| grid | upstream peak RSS | cracklet-fast peak RSS | smallest Jed request that fits both |
|---|---:|---:|---|
| 1024x1024 (measured, both cases) | 22.1 GiB | 16.5 GiB | 16 cores (112 GB) |
| 2048x2048 | 88 GiB (95 GB) | 66 GiB (71 GB) | 16 cores (112 GB) |
| 4096x4096 | 354 GiB (380 GB) | 264 GiB (283 GB) | 64 cores (448 GB) |

The job asks for the cores of its largest thread count and all runs share that allocation, so with the default `THREADS="16 32 64"` it has 448 GB. A run of 4096x4096 needs 64 cores with either code.

Time: one run of the default case (1024x1024, 1000 steps) at 16 threads on the benchmark machine takes about 0.24 h (slip weakening) and 0.27 h (rate and state) with upstream and about 0.02 h with cracklet-fast. The estimate assumes every run takes as long as at 16 threads, which is close for upstream since it barely gets faster beyond 16 threads on the EPYC 9654, and adds half an hour for the builds and the check. For cracklet-fast the time per grid point and step grew with the grid on the benchmark machine (slip weakening, last fifth of the steps, 16 threads: 0.051, 0.068 and 0.077 microseconds at 256x256, 512x512 and 1024x1024, against 1.18, 1.12 and 1.13 for upstream), so its estimates for larger grids are likely too low; upstream's time dominates every job.

What `bash bench_node.sh estimate` gives for some settings (core-hours with `EXCLUSIVE=1`, the whole node of 72 cores):

| job | settings | runs per case (upstream, fork) | wall time | core-hours | time limit to set |
|---|---|---|---:|---:|---|
| `submit-check` | defaults | 2 smoke runs each | a few minutes | free (debug QOS) | default `00:45:00` |
| `submit` | defaults (1024x1024, 1000 steps, 16/32/64 threads, all variants) | 7, 13 | 4.5 h | 320 | default `12:00:00` |
| `submit` | `NX=2048 NZ=2048` | 7, 13 | 16.6 h | 1200 | `TIME_LIMIT=1-00:00:00` |
| `submit` | `NX=4096 NZ=4096 THREADS=64 UPSTREAM_VARIANTS=bound FORK_VARIANTS=bound` | 2, 2 | 18.0 h | 1300 | `TIME_LIMIT=1-06:00:00` |
| `submit` | the same with `STEPS=500` | 2, 2 | 7.4 h | 530 | default `12:00:00` |

These are extrapolated from a different CPU; the time limits leave room for Jed's cores being slower. `submit` refuses a time limit shorter than the estimate.

Cost: SCITAS bills jobs by the cores they are allocated, with memory beyond 7000 MB per core counted as more cores, against a lab account; the debug QOS is free, so `submit-check` costs nothing. The full job asks for the whole node (`EXCLUSIVE=1`), which as far as the documentation shows is billed as 72 cores: about 4.5 h x 72 = 320 core-hours for the default job, roughly CHF 2 at the rate implied by the documentation's own examples for EPFL labs (the price list itself needs the EPFL network). A job that runs until its time limit is billed for all of it: at most 12 h x 72 = 864 core-hours for the default job. The scheduler accepts a job without `--account` and charges your default account; set `ACCOUNT` to choose. The whole node costs 12% more than 64 cores and keeps other jobs off the node's memory controllers, caches and remaining cores during the timings, which matters most for the 64-thread rows, where both codes are limited by memory bandwidth (`../results/many-threads-epyc9654.md`). Set `EXCLUSIVE=0` to share the node; the report's cores section then shows which cores the job got.

## What to send back

The archive that `bash bench_node.sh pack` writes. It holds `report.txt`, the failure record, the logs (including `slurm-*.out`), the `results.json` and `compare-*` files of every results directory and the check, and the build stamp; the field dumps are left out. If you would rather send single files: `report.txt`, the `compare-*.md` files of the job's results directory, `logs/slurm-*.out`, and for a failure the log its line names.

## What to check first if something looks wrong

- `report.txt` starts with `STATUS: INCOMPLETE`: the reason follows on the same line, and the failures section at the end gives details; after the time limit or `scancel`, resubmit.
- `submit` stopped before submitting: its last lines say which check failed and what to change.
- A module did not load: `module spider gcc fftw gsl py-numpy cmake python` shows the names on offer; set `MODULES` to them (keep the OpenMP build of FFTW).
- The upstream build failed: `logs/build-upstream.log`; `FFTW_OPENMP_LIBRARY-NOTFOUND` there means the plain FFTW module was loaded.
- A bound row much slower than the site row, or CPU seconds per wall second far below the thread count (marked `!`): the threads did not get a core each. `run.py` from fork commit `bf1086b` on starts every case with all the cores it was given; with an older fork commit the bound variants could run on one core.
- A row fails in `compare.py` on the CPU time check of upstream (marked `!` in the upstream row): `run.py` flags a run whose CPU seconds per wall second fall below 0.3 times the thread count, which upstream could do at 64 threads if it spends long enough in serial code. We have not seen it happen; the row's times are still in the report.
- The report looks old: compare its `written` line and session with `logs/slurm-*.out`.

## Checked against the Jed documentation

Read in December 2026 at [scitas-doc.epfl.ch](https://scitas-doc.epfl.ch/), without an account on Jed:

- Jed's 375 standard nodes have two Intel Xeon Platinum 8360Y (72 cores) and 492 GB (listed as 512 GB elsewhere); they are the default partition `standard`. SMT is off on SCITAS clusters. ([Jed](https://scitas-doc.epfl.ch/supercomputers/jed/), [FAQ](https://scitas-doc.epfl.ch/faq/))
- One-node jobs use the QOS `serial` (up to one node, 7 days; the default QOS on Jed); `parallel` starts above one node; `debug` allows up to 18 cores, 2 hours and one job per user, is meant for tests only, and is free of charge. SCITAS recommends always giving partition and QOS. ([QOS and partitions](https://scitas-doc.epfl.ch/user-guide/using-clusters/slurm-qos-partitions/), [running jobs](https://scitas-doc.epfl.ch/user-guide/using-clusters/running-jobs/), [FAQ](https://scitas-doc.epfl.ch/faq/))
- Memory: "7'000 MB/core allocated by Slurm" on standard nodes; `DefMemPerCPU` is set equal to `MaxMemPerCPU`, so a job without a memory option gets the maximum; a job above it is refused, with an example message "exceeds MaxMemPerCPU limit (7000.0) for the partition standard". The pay-per-use page derives the limit as 504000 / 72 = 7000; SLURM's memory unit is the MiB. ([Jed](https://scitas-doc.epfl.ch/supercomputers/jed/), [memory allocation](https://scitas-doc.epfl.ch/user-guide/using-clusters/memory-allocation/), [pay-per-use](https://scitas-doc.epfl.ch/accounts/pay-per-use-account/))
- Billing is by allocated cores, with memory counted as cores. ([billing scheme](https://scitas-doc.epfl.ch/blog/2023/06/27/new-billing-scheme-and-usage-capping/), [prices](https://scitas-doc.epfl.ch/accounts/prices/), [pay-per-use](https://scitas-doc.epfl.ch/accounts/pay-per-use-account/))
- `--account` is listed as optional; the FAQ suggests `SBATCH_ACCOUNT` to set a default for people in several labs. ([running jobs](https://scitas-doc.epfl.ch/user-guide/using-clusters/running-jobs/), [FAQ](https://scitas-doc.epfl.ch/faq/))
- The stable software stack is loaded by default, with GCC 13.2.0 and Python 3.11.7 on Jed (the older stack, reached with `slmodules`, has GCC 11.3.0); FFTW comes in variants with and without OpenMP and MPI, named like `fftw/3.3.10-openmp` in the documented module listings. The FAQ suggests `#!/bin/bash -l` so that `module` works in jobs, and the documented MPI job example starts with `module purge`. ([software stack](https://scitas-doc.epfl.ch/user-guide/using-clusters/software-stack/), [Python](https://scitas-doc.epfl.ch/user-guide/software/python/python-venv/), [FAQ](https://scitas-doc.epfl.ch/faq/))
- Jobs should write to `/scratch/<user>` (`$SCRATCH`), which has no quota; files older than 30 days are deleted, and younger ones too when the file system is 80% full. ([scratch](https://scitas-doc.epfl.ch/storage/scratch_fs/), [file systems](https://scitas-doc.epfl.ch/user-guide/data-management/how-to-use-filesystems/))
- For OpenMP: one task, `--cpus-per-task`, `OMP_NUM_THREADS` equal to it; `srun` is not required; by default there is no CPU binding. ([running jobs](https://scitas-doc.epfl.ch/user-guide/using-clusters/running-jobs/), [CPU affinity](https://scitas-doc.epfl.ch/advanced-guide/cpu-affinity/))

From the SLURM manual ([sbatch](https://slurm.schedmd.com/sbatch.html)): `--mem-per-cpu` defaults to `DefMemPerCPU`; an exclusive job gets all CPUs of the node and as much memory as it asked for; `--signal B:<sig>@<seconds>` signals only the batch shell, up to 60 s earlier than asked; `--test-only` validates the job without submitting it.

Not verified, because the documentation does not say or it needs an account:

- the module names and versions on Jed today: the FFTW listing with `-openmp` in the documentation comes from an example, and the names `cmake`, `gsl`, `py-numpy` from the public stack definition; `check` stops with the module system's message if one is missing
- whether compute nodes can reach GitLab and GitHub (the script clones on the login node in any case), and the limits on login nodes (the script builds in the job in any case)
- whether `--exclusive` is billed as the whole node (inferred from a job record shown in the documentation), how much memory an exclusive job without a memory option gets on Jed (at least the default per requested core; the job reports what it got), and the price per core-hour
- whether SCITAS's check of the memory request also runs for `sbatch --test-only`; if it does not, a refused real submission prints the same advice
- whether `$SCRATCH` is the same file system on login and compute nodes (the documentation implies it)

## How it was tested

The script has never run under SLURM. On the project's Linux benchmark machine (one socket, one NUMA node, ninja and no make, no SLURM, no module command), restricted to 4 cores, at 64x64 with 300 steps and 1 and 2 threads, for real: `prepare`, `estimate`, `build`, `check`, `job` with all four variants, `prepare` at another fork commit followed by `job` (both codes rebuilt, results directory and `run.py`'s recorded commit both name the new commit), a changed `CMAKE_ARGS` (rebuilt), the fork's clone moved to another commit during a job (stopped before the next variant), a job stopped with SIGTERM to its whole process group as `scancel` does (no process left behind), and `pack`.

Against stub `sbatch`, `squeue`, `scontrol` and `sinfo` commands written for the test, which print what the real ones print and run the job in the foreground with `SLURM_JOB_ID` set: `submit-check` and `submit`; refusals by `sbatch --test-only` and by the real submission; `MEM_PER_CPU` above `MaxMemPerCPU`; no `DefMemPerCPU` in the partition (stops) or only in `scontrol show config` (found); a time limit below the estimate; a job of the script already queued (`submit` and `prepare` refuse); a job given less memory than the estimate (stopped before measuring); and a job in which one timed run crashed and the time limit arrived (SIGUSR1 to the batch shell, then SIGTERM and SIGKILL to the job) during the first run of a variant, followed by a resubmission that continued the results directory, made the missing runs and listed the crash and the stop of the first job in its report.

## When something fails

Each failure is one line in `report.txt` with the log to look at. Usual causes: a module name that differs from the defaults, no internet access during `prepare` (run it on a login node), a `FORK_COMMIT` without the cases, a run killed by the time limit (resubmit; finished runs are kept) or by the memory limit (fewer grid points or more cores).
