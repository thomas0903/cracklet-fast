# Measuring upstream against cracklet-fast on a cluster node

`bench_node.sh` measures upstream cRacklet at commit [64520a3](https://gitlab.com/cracklet/cracklet/-/commit/64520a3cec59c8c3db0bd5d5636395d969005c71) against cracklet-fast on one node. It clones both codes, builds them on the compute node, runs the two 3D production cases (`mode2_slip_weakening_3d` and `mode2_rate_state_3d`, described in `../README.md`) at 16, 32 and 64 OpenMP threads in several binding variants, compares the fields of the fork with those of upstream, and writes one text report. Its defaults are for Jed, the EPFL cluster run by SCITAS. The script is plain bash and also runs on a Linux machine without SLURM.

The script and the code it measures are pinned to the tag `cluster-run-1`, so that what runs is what was tested; `main` moves.

## Quick start on Jed

On a login node:

```sh
curl -fsSLO https://raw.githubusercontent.com/thomas0903/cracklet-fast/cluster-run-1/benchmarks/cluster/bench_node.sh
bash bench_node.sh prepare        # clone both codes into $SCRATCH/cracklet-bench (no build here)
bash bench_node.sh estimate       # run time, memory and core-hours of both jobs: check them against your allocation
ACCOUNT=<lab account> bash bench_node.sh submit-check   # debug QOS, 16 cores, free: build, tools, 1-minute run of both codes
squeue -u $USER                   # wait until the check job has left the queue (usually a few minutes)
head -12 $SCRATCH/cracklet-bench/report.txt
```

The check went well when the report starts with exactly

```
STATUS: check only, no measurements; no failures
```

and the line under `== Check` is `Result: correctness: PASS`. Then submit the measurements:

```sh
ACCOUNT=<lab account> bash bench_node.sh submit         # a whole node for about 7 h, 64 threads at most
```

If the first line says anything else, or the check line is not `Result: correctness: PASS`, do not submit: run `bash bench_node.sh pack` and send us the file it names. The report's last section says what failed.

When the full job has ended, its report's first line says whether it completed. Then run `bash bench_node.sh pack` and send the file it names (see [What to send back](#what-to-send-back)). To clean up afterwards: `rm -rf $SCRATCH/cracklet-bench` (SCITAS also deletes files in `/scratch` after 30 days).

Every setting below is given the same way as `ACCOUNT`, for example `NX=2048 NZ=2048 bash bench_node.sh submit`; the job inherits the settings of the shell that submits it. Give `estimate` the same settings as `submit` to see what that job will cost.

Elsewhere, without SLURM: `bash bench_node.sh prepare`, then `bash bench_node.sh job` on the machine to measure.

### The 4096x4096 jobs

Submit them only after the default job has finished, in the same `WORK_DIR`, one job per case. Upstream needs about 6 to 7 hours per run at 4096x4096 by the estimate, and the only way to know how fast Jed's cores run it is the default job's upstream rows at 16 threads. `estimate` reads them from the earlier results directory and says so on its first line ("calibrated on ... upstream row(s) at 16 threads timed here"), so

```sh
NX=4096 NZ=4096 THREADS=64 UPSTREAM_VARIANTS=bound FORK_VARIANTS=bound CASES=mode2_slip_weakening_3d bash bench_node.sh estimate
```

prints the time limit to set, and `submit` with the same settings refuses a shorter one; then the same with `CASES=mode2_rate_state_3d`. Each job is about 14 to 15 hours by the uncalibrated estimate, and `TIME_LIMIT=1-00:00:00` is the limit to expect.

By hand: one 4096x4096 run of 1000 steps takes about 16 times the `upstream bound` row of the same case at 16 threads in the default job's report. The job makes two upstream runs (one timed, one that writes the fields for the comparison) and two short ones of cracklet-fast; set `TIME_LIMIT` to at least 1.5 times their sum, plus half an hour.

The factor 16 is an extrapolation. Upstream's time per grid point stayed the same from 256x256 to 1024x1024, but no 4096x4096 run has been made: its working set of about 354 GiB spans the memory of both sockets, and the 64-thread run is assumed to take as long as a 16-thread one. Once the default job has measured the speed of a core, the factor 1.5 on the time limit covers this extrapolation and nothing else. One case per job means that if it is wrong, the time limit costs the runs of one case only.

### Measuring another commit of the fork

These jobs were written for the memory variant of pull request [#62](https://github.com/thomas0903/cracklet-fast/pull/62) (branch `memory-sparse-normal-history`), which was closed without merging: one convolution engine already brings a 4096x4096 rate-and-state run under the 32-core request. They are not requested, and they stay as the recipe for timing another commit of the fork against `main`, with that commit's tag in place of `cluster-run-1-memory-variant`. Run them after the default job has ended. They measure the tag `cluster-run-1-memory-variant`, not the branch: the tags `cluster-run-1` and `cluster-run-1-memory-variant` are created together, the second on the first with the branch merged in, so that the two differ by the variant only. As for the default job, what runs is what was tested; a branch can move between two `prepare` runs, and a tag does not.

- A, the speed: the branch against `main` at 1024x1024, both cases, 16, 32 and 64 threads, on one node.
- B, the memory: whether the branch's 4096x4096 rate-and-state run fits a 32-core request, and its time per step there.
- C, optional: the branch against `main` at 4096x4096, rate and state, 32 and 64 threads, on one node.

None of them times upstream (`UPSTREAM_VARIANTS=none`); upstream still builds and runs in the check, as the reference of the smoke fields. `FORK2_COMMIT` builds a second commit next to `FORK_COMMIT`, and the job times both in turn, one repetition at a time in alternating order, so that both see the same node in the same state. Each job has a `WORK_DIR` of its own. `submit` refuses while any job of this script is queued, so run the blocks one after the other, each to its end. Each block starts with the same `unset` line, so that no setting of the block before carries over in the same shell.

A (whole node, 2.1 h and about 153 core-hours by the estimate, 288 at most):

```sh
unset FORK_COMMIT FORK2_COMMIT UPSTREAM_VARIANTS FORK_VARIANTS CASES NX NZ THREADS REPS EXCLUSIVE FORK_KIB_PER_POINT TIME_LIMIT
export WORK_DIR=$SCRATCH/cracklet-bench-ab FORK2_COMMIT=cluster-run-1-memory-variant UPSTREAM_VARIANTS=none
export FORK_VARIANTS=bound REPS=5 TIME_LIMIT=04:00:00
bash bench_node.sh prepare
ACCOUNT=<lab account> bash bench_node.sh submit-check
squeue -u $USER                 # wait until the check job has left the queue
head -12 $WORK_DIR/report.txt   # STATUS: check only, no measurements; no failures; under == Check two lines ending in PASS
ACCOUNT=<lab account> bash bench_node.sh submit
squeue -u $USER                 # wait until the job has left the queue
head -3 $WORK_DIR/report.txt    # STATUS: complete
bash bench_node.sh pack         # send the file it names
```

B (32 cores, 0.9 h and about 30 core-hours, 96 at most; a peak of 193.6 GiB against the 218.75 GiB of 32 x 7000 MiB):

```sh
unset FORK_COMMIT FORK2_COMMIT UPSTREAM_VARIANTS FORK_VARIANTS CASES NX NZ THREADS REPS EXCLUSIVE FORK_KIB_PER_POINT TIME_LIMIT
export WORK_DIR=$SCRATCH/cracklet-bench-sparse FORK_COMMIT=cluster-run-1-memory-variant UPSTREAM_VARIANTS=none
export FORK_VARIANTS=bound CASES=mode2_rate_state_3d NX=4096 NZ=4096 THREADS=32 EXCLUSIVE=0
export FORK_KIB_PER_POINT=12.1 TIME_LIMIT=03:00:00
bash bench_node.sh prepare
ACCOUNT=<lab account> bash bench_node.sh submit-check
squeue -u $USER                 # wait until the check job has left the queue
head -12 $WORK_DIR/report.txt   # STATUS: check only, no measurements; no failures; under == Check a line ending in PASS
ACCOUNT=<lab account> bash bench_node.sh submit
squeue -u $USER                 # wait until the job has left the queue
head -3 $WORK_DIR/report.txt    # STATUS: complete
bash bench_node.sh pack         # send the file it names
```

C, optional (whole node, 2.3 h and about 163 core-hours, 504 at most):

```sh
unset FORK_COMMIT FORK2_COMMIT UPSTREAM_VARIANTS FORK_VARIANTS CASES NX NZ THREADS REPS EXCLUSIVE FORK_KIB_PER_POINT TIME_LIMIT
export WORK_DIR=$SCRATCH/cracklet-bench-ab4096 FORK2_COMMIT=cluster-run-1-memory-variant UPSTREAM_VARIANTS=none
export FORK_VARIANTS=bound CASES=mode2_rate_state_3d NX=4096 NZ=4096 THREADS="32 64" FIELD_DUMPS=0 TIME_LIMIT=07:00:00
bash bench_node.sh prepare
ACCOUNT=<lab account> bash bench_node.sh submit-check
squeue -u $USER                 # wait until the check job has left the queue
head -12 $WORK_DIR/report.txt   # as for A
ACCOUNT=<lab account> bash bench_node.sh submit
squeue -u $USER                 # wait until the job has left the queue
head -3 $WORK_DIR/report.txt    # STATUS: complete
bash bench_node.sh pack         # send the file it names
```

`FORK_KIB_PER_POINT=12.1` describes the variant with the rate and state law, and must not be used with `main` or with slip weakening, which need 16.5. The script refuses it with slip weakening in `CASES` or with a second commit, but it cannot tell `main` from the variant by name. B's memory check needs the memory the job may use to be at least 1.1 times the estimated peak, 213 GiB against the 218.75 GiB of the request; if the cluster's cgroup limit lies a little below the request, the job stops at that check after the builds. In that one case `FORCE=1` is reasonable for B. It turns off the memory and time-limit checks of `submit`, its refusal while another job is queued, and the job's memory check before measuring. C makes no field dump runs (`FIELD_DUMPS=0`): they would add one 4096x4096 run per commit, about 0.9 h of the job, and A already compares the fields of the two commits bit for bit. The time limits of B and C are about twice what `submit` requires (3.0 against 1.4 h, 7.0 against 3.4 h), because the fork's time at 4096x4096 has never been measured and may be up to twice the estimate. A new `WORK_DIR` holds no upstream timings, so `estimate` there assumes `CPU_FACTOR`.

Reading the reports. In A and C each case and thread count has a `cracklet-fast bound` row and a `second commit bound` row, and the speedup of the second is main's time divided by the branch's: below 1, the branch is slower. `compare-fork2-bound.md` in the results directory has the full comparison. In A the field comparison runs without tolerance and says "fields bitwise identical" or gives the largest difference. A difference is not expected and does not spoil the timings: send the archive. If the sessions section says a row was timed in more than one job, the job was stopped and resumed, perhaps on another node, and a difference of a few percent means little. In B the row gives the peak RSS, to read against "Memory this job may use", and the time loop, which divided by 1000 is the time per step; `sacct` in the archive gives MaxRSS too.

For the branch: B completes with its peak at least 5% under 218.75 GiB, and A shows slip weakening within about 2% of `main` at 32 and 64 threads, and rate and state the same or faster. Against it: slip weakening clearly slower at 32 or 64 threads, or B killed for lack of memory or with its peak close to the limit. Whether B's time per step on 32 cores is worth it against `main` on 64 cores is for you to judge; C gives both on one node, or else the fork row of the 4096x4096 rate-and-state job above.

## What it does

- `prepare` clones cracklet-fast at `FORK_COMMIT` into `WORK_DIR/fork` (and at `FORK2_COMMIT` into `WORK_DIR/fork2`, if set) and upstream at 64520a3 into `WORK_DIR/baseline/cracklet`, and prints the commit `FORK_COMMIT` resolved to. It needs internet access, which the Jed documentation shows only from login nodes, and builds nothing, because login nodes are shared. It refuses to run while a job of this script is queued or running, because the job builds and measures whatever the clone holds when it starts.
- `estimate` prints the memory one run needs, the expected wall time of the check job and of the full job, the time limit the full job needs, and the core-hours it is billed for (see [Run time, memory and cost](#run-time-memory-and-cost)). It needs nothing but Python.
- `submit-check` and `submit` hand `check` and `job` to `sbatch` with the SLURM settings below; the script itself has no `#SBATCH` lines. The job runs a copy of the script that `submit` writes to `WORK_DIR/bench_node.sh`, so the downloaded file may be moved, replaced or deleted once the job is submitted. Before submitting anything they compare the job's memory and time limit with the estimate and ask the scheduler with `sbatch --test-only` whether it would accept the job. If either fails, nothing is submitted and the script says what to change (see [Memory and time limit](#memory-and-time-limit)). They refuse while another job of this script is queued or running, since two jobs in one `WORK_DIR` would overwrite each other's builds: submit the full job after the check job has ended. They also refuse when a clone is not at the commit its setting names, for example after a failed `prepare` or with a changed `FORK_COMMIT` (run `prepare` again), and when `FORK_COMMIT` and `FORK2_COMMIT` are the same commit; `check` and `job` do the same. Their output goes to `logs/bench_node.log` too.
- `build` loads the modules and builds, from scratch, upstream (Release, OpenMP, with `benchmarks/build_baseline.sh` from the fork) with the case programs against it, and cracklet-fast with the cases (`-DCRACKLET_BENCHMARKS=ON`, no examples, tests or Python module), and the same for `FORK2_COMMIT` if set, with one build job per core it may use. Both builds use Ninja when it is installed and Unix Makefiles otherwise. It needs no network. After a successful build it writes `build-stamp.txt`: the commits, any local change in the fork's clones, the generator, `CMAKE_ARGS`, the paths and versions of CMake and the compilers, and the loaded modules. On the project's 16-core benchmark machine with 4 build jobs it took 14 s for upstream and 15 s for cracklet-fast.
- `check` loads the modules (a module that fails to load stops it with the module system's message), checks the compilers (C++ and Fortran), CMake, ninja or make, Python and numpy, `setsid` and `taskset`, builds the codes again unless `build-stamp.txt` matches the current sources and settings, checks that upstream found FFTW's OpenMP library, runs both cases with each code (upstream, cracklet-fast and `FORK2_COMMIT`) on a 64x64 grid for 300 steps at 16 threads, with the timed runs started the same way as in the measurements, compares the fields, and prints the estimate.
- `job` runs `check`, then reads how much memory it may use (the node's memory, its cgroup limit, SLURM's allocation) and stops if that is less than the estimate (`FORCE=1` measures anyway). Then it times both codes with `run.py` in each variant (below) at each thread count of `THREADS`, compares every cracklet-fast variant with the upstream variant of the same binding using `compare.py`, and rewrites the report after each variant. In its first variant each code makes one extra untimed run per case at the largest thread count that writes the final fields for the comparison (none with `FIELD_DUMPS=0`). A failed run is recorded and the job goes on with the next one.
- `pack` writes `cracklet-bench-<date>.tar.gz` in `WORK_DIR` (see [What to send back](#what-to-send-back)).

What counts as a failure: a crash or a killed run, a run missing from a comparison, fields that differ from upstream beyond the tolerances, an error that stops the job, and a stop (time limit, `scancel`, Ctrl-C, or an exit the script did not decide on, which it records with the exit status and the step it was in). A row below the 10x target, or one whose timing failed `run.py`'s CPU time check, is a result: the report lists those rows in a section of their own.

### Variants

One row each in the report (`UPSTREAM_VARIANTS`, `FORK_VARIANTS`). Every timed run with N threads is confined (`taskset`) to the first N cores the job was given, so the variants differ only in thread binding, memory interleaving and the huge page hint:

| variant | upstream | cracklet-fast | what it sets |
|---|---|---|---|
| `site` | yes | yes | `OMP_PROC_BIND` and `OMP_PLACES` as they were when the script started, that is as the site sets them; on Jed the threads are not bound and may move between the N cores |
| `bound` | yes | yes | `OMP_PROC_BIND=close OMP_PLACES=cores`: one thread per core |
| `interleave` | | yes | bound, and `numactl --interleave=all`, which spreads every memory page over all NUMA nodes of the job; skipped, with a line under "Notes" in the report, when `numactl` is not installed |
| `nohugepages` | | yes | bound, and `CRACKLET_HUGE_PAGES=0` |

Each run gets `OMP_NUM_THREADS` equal to its thread count. The cracklet-fast variants `bound`, `interleave` and `nohugepages` are compared with upstream `bound`, `site` with `site`.

On a two-socket node, which socket the first N cores are on decides how much memory traffic crosses between the sockets. The report's cores section prints it: for each thread count, the cores and the NUMA nodes they belong to. If the node numbers its cores socket by socket, which `numactl -H` in the report shows, 16 and 32 threads sit on one socket and 64 on 36 + 28. The `site` row is then what a 16- or 32-core job of yours sees when SLURM gives it cores on one socket and does not bind threads; with `EXCLUSIVE=1` the job has the whole node, and without the confinement 16 unbound threads could wander over both sockets.

Why these: on a 96-core single-socket AMD EPYC 9654 with four NUMA nodes (`../results/many-threads-epyc9654.md`), bound threads were about 10% faster than unbound ones on quiet cores, and interleaving the memory gained another 12 to 14% at 32 and 64 threads. On a two-socket node a remote access costs more and the link between the sockets has less bandwidth, so interleaving may help less or lose there; the `interleave` row settles that for Jed. The fork advises the kernel to back its large arrays with transparent huge pages. On a freshly started machine this hint made the time loop 4 to 22% faster (most at 16 threads on larger grids), but on the EPYC 9654, whose memory was fragmented, it cost 13 to 16 s of set-up per run, because the kernel tried to compact memory on every page fault. The hint stays on, and `CRACKLET_HUGE_PAGES=0` turns it off on fork commits that have the switch (from `770b3f6` on). The `nohugepages` row shows what the hint gains in the time loop and costs in set-up on Jed's nodes. The report gives set-up time and time-loop time separately for every row, because the hint moves time between them, and it prints the node's transparent huge page settings.

### Files

Everything is written under `WORK_DIR`:

| path | content |
|---|---|
| `report.txt` | the summary. First line `STATUS`: `complete`, `check only, no measurements`, or `INCOMPLETE` with the reason, then `no failures` or the number of failures in this job, and the number recorded by earlier jobs on the same results. Then `FORK_COMMIT` and the commit the binaries were built from (and the same for `FORK2_COMMIT`); the time and the host name the report was written on; the check's verdict; `lscpu`; `numactl -H`; the cores the job was given and, for each thread count, the cores its runs use and their NUMA nodes; the memory the job may use and where that limit comes from; transparent huge page settings; compiler, CMake, generator, modules; which versions of the fork's convolution sweep were built and whether the CPU has AVX2. Then for each case and thread count one row per code and variant with whole-run time, set-up, time loop, last fifth of the steps, peak RSS, CPU seconds per wall second (`!` where `run.py`'s CPU time check failed), and the speedups; the rows below the 10x target or without a valid timing; the field comparison verdicts; the jobs that made the runs of each row, flagged when there are more than one; notes; the failures of this job; and the failures earlier jobs recorded in the same results directory |
| `failures.txt` | every failure of every invocation, one line each, tagged with the job (`slurm-job-<id>`, or `local-<start time>` without SLURM) and the mode; never emptied |
| `notes.txt` | the notes of the last invocation |
| `build-stamp.txt` | what the current builds were made from (see `build` above) |
| `bench_node.sh` | the copy of the script that submitted jobs run |
| `fork2/`, `fork2-build/` | with `FORK2_COMMIT`: the clone and build of the second commit |
| `results/<grid>_s<steps>_<cores>cores_<fork commit>/` | one directory per grid, step count, core count and fork commit (the commit the binaries were built from): `<code>-<variant>/` with the `run.py` output (`results.json`, logs, field dumps), `compare-<variant>.md` and `.json`, the full `compare.py` reports, and `failures.txt`, the failures of every job that worked on this directory. With `FORK2_COMMIT` the name ends in `_and_<second commit>`, the second commit's runs are in `fork2-<variant>/` and its comparisons with `FORK_COMMIT` in `compare-fork2-<variant>.md` and `.json` |
| `check/` | the smoke runs of the check and their comparison |
| `logs/` | build logs, module logs, run logs (appended to by every job), the script's own log including the output of `submit-check` and `submit`, `slurm-<job>.out`, and `cluster-info.txt` (written by `pack`) |
| `baseline/`, `fork/`, `fork-build/` | the clones and builds |

### After the time limit, or a cancelled job

`submit` asks SLURM (`--signal=B:USR1@300`) to warn the script 5 minutes before the time limit. The script then stops the run in progress with everything it started, records the runs of that variant that had already failed, records which code and variant it was measuring, and writes the report with `STATUS: INCOMPLETE`. `scancel` gives the same, with SIGTERM.

Resubmit with the same settings to continue. A job with the same grid, step count, core count and fork commit as an earlier one continues its results directory (`run.py --resume`) and makes only the missing runs; a job with other settings gets a new directory. A variant stopped during its first run has no `results.json` yet, which `run.py` cannot continue: the job moves that directory aside (`<code>-<variant>-stopped-<time>`) and makes its runs again. If `run.py` refuses to continue a directory because the build changed, the job stops and says so. Each job is its own `run.py` session (`slurm-job-<id>`), so a comparison of upstream timed in one job with cracklet-fast timed in another is marked "different sessions" by `compare.py`, and the report's sessions section says which job made each row. A run that failed in an earlier job is made again, and its failure stays in the report under "Failures recorded by earlier jobs on the same results directory". `run.py` keeps the failed run on record too, so the comparison of that row keeps failing in every later job, on purpose: the report lists it with the rows below the target, as a row with a crashed run, and does not count it as a failure of the later job. If that happens, do not delete the results directory to make the row pass: run `pack` and send the archive. The crash is the finding. The report is rewritten as soon as a job starts, so an older report never remains under a new job.

## Memory and time limit

On Jed every core of a standard node gets 7000 MB by default, which is also the most it may have ([Jed](https://scitas-doc.epfl.ch/supercomputers/jed/), [memory allocation](https://scitas-doc.epfl.ch/user-guide/using-clusters/memory-allocation/)). So by default (`MEM_PER_CPU` empty) the script passes no memory option, and the job gets the partition's default for every core it asks for: 448,000 MiB (437.5 GiB) for the 64 cores of the default job, enough for a 4096x4096 run of either code.

Before submitting the full job, `submit`:

- reads the default memory per core (`DefMemPerCPU`) from `scontrol show partition` or `scontrol show config`, or takes `MEM_PER_CPU`; if neither tells, it notes that and submits, because the job checks its real memory before measuring;
- stops if the cores times the memory per core are less than 1.1 times the estimated peak of the largest run, or if the time limit is less than 1.5 times the estimated wall time, and says which (`FORCE=1` submits anyway);
- runs `sbatch --test-only` with the same options. If the scheduler refuses, the script prints its message, what to change for memory, time limit, account or QOS, and partition, and the commands that show the limits (`scontrol show partition`, `sacctmgr show qos`, `sacctmgr show assoc`, `sinfo -s`). Nothing is submitted.

Inside the job, the script reads the memory it may really use before the first measurement (the smallest of the node's memory, the cgroup limits of the job and SLURM's allocation; the report lists each) and stops if the runs need more.

## Settings

| variable | default | meaning |
|---|---|---|
| `WORK_DIR` | `$SCRATCH/cracklet-bench` (`$HOME/cracklet-bench` if `SCRATCH` is unset) | where everything goes |
| `MODULES` | `gcc/13.2.0 cmake fftw/*-openmp gsl python py-numpy` | modules to load, in this order; a name with `*` loads the newest match in `module -t avail` (MPI builds left out); empty for none |
| `MODULE_PURGE` | `1` | run `module purge` first |
| `PARTITION`, `QOS` | `standard`, `serial` | SLURM partition and QOS of the full job |
| `ACCOUNT` | empty | SLURM account to charge; empty means your default account |
| `TIME_LIMIT` | `12:00:00` | wall time limit of the full job; at least 1.5 times the estimate |
| `MEM_PER_CPU` | empty | memory per requested core in MiB (`--mem-per-cpu`); empty: no memory option, so every core gets the partition's default |
| `EXCLUSIVE` | `1` | the full job asks for the whole node (`--exclusive`) |
| `CHECK_QOS`, `CHECK_CPUS`, `CHECK_TIME`, `CHECK_THREADS` | `debug`, `16`, `00:45:00`, `16` | the check job |
| `CMAKE_ARGS` | empty | extra CMake arguments for all builds |
| `BUILD_JOBS` | one per usable core | parallel build jobs |
| `CPU_FACTOR` | `1.3` | how much longer runs take on the cluster than on the estimate's reference machine, until a job has measured it (see below) |
| `FORCE` | `0` | `1` submits although a check before submission failed (memory or time limit below what the estimate needs, a job of this script already queued), and lets the job measure with less memory than the estimate |
| `BUILD_WRAPPER`, `TIMING_WRAPPER`, `UNTIMED_WRAPPER` | empty | commands put in front of builds, timed runs and untimed runs, for shared machines (a lock, for example) |
| `UPSTREAM_URL`, `UPSTREAM_COMMIT` | GitLab, `64520a3...` | upstream |
| `FORK_URL`, `FORK_COMMIT` | GitHub, `cluster-run-1` | cracklet-fast; a tag, commit or branch that contains `benchmarks/cases/mode2_*.cc` |
| `FORK2_COMMIT` | empty | a second commit of cracklet-fast (a tag, such as `cluster-run-1-memory-variant`), cloned into `fork2/`, built and timed in the same job as `FORK_COMMIT` and compared with it (see [Measuring another commit of the fork](#measuring-another-commit-of-the-fork)); needs `UPSTREAM_VARIANTS=none` |
| `THREADS` | `16 32 64` | thread counts; the job asks for as many cores as the largest |
| `CASES` | `mode2_slip_weakening_3d mode2_rate_state_3d` | cases to run |
| `NX`, `NZ`, `STEPS` | `1024`, `1024`, `1000` | grid and number of time steps |
| `REPS` | `1` | repetitions of each timed run |
| `UPSTREAM_VARIANTS`, `FORK_VARIANTS` | `site bound`, `site bound interleave nohugepages` | the variants above; `UPSTREAM_VARIANTS=none` times cracklet-fast only (upstream still runs in the check); empty means the default |
| `FORK_KIB_PER_POINT` | empty | peak memory of cracklet-fast in KiB per grid point, for the estimate and the memory checks; empty: 16.5, measured on `main` for both cases. Between 10 and 30; below 16.5 only with rate and state alone and no `FORK2_COMMIT`. 12.1 is the variant of pull request #62 (tag `cluster-run-1-memory-variant`) with rate and state, never `main` |
| `FIELD_DUMPS` | `1` | `1`: one untimed run per code and case at the largest thread count writes the final fields, which are compared; `0`: no such runs and no field comparison (the check still compares the smoke fields) |
| `MIN_SPEEDUP` | `10` | the target speedup; rows below it are listed in the report, not counted as failures |
| `RUN_TIMEOUT` | `43200` | seconds before one run is killed |

## Software needed

| what | why | Jed module (`module load ...`) |
|---|---|---|
| C++17 and Fortran compilers | upstream's `CMakeLists.txt` enables CXX and Fortran | `gcc/13.2.0` |
| CMake 3.11 or newer, and ninja or make | both builds | `cmake` |
| FFTW 3, double precision, with its OpenMP library | upstream built with `CRACKLET_MULTI_THREADED=ON` links `libfftw3_omp` and calls `fftw_init_threads()`; cracklet-fast needs only `libfftw3` | the OpenMP build, `fftw/<version>-openmp` (`fftw/*-openmp` in `MODULES`) |
| GSL | `find_package(GSL)`: `libgsl`, `libgslcblas` | `gsl` |
| OpenMP | from the compiler | |
| Python 3.8 or newer | `run.py` uses only the standard library | `python` (3.11.7 is the documented default) |
| numpy | `compare.py` | `py-numpy` |
| git, bash, curl, tar, `setsid` and `taskset` (util-linux) | clone, script, `pack`, stopping runs, confining runs | system |

If upstream does not find `libfftw3_omp`, its configure step leaves `FFTW_OPENMP_LIBRARY-NOTFOUND`, the build fails, and the script stops with a message naming the module to load.

cracklet-fast compiles its convolution sweep for baseline x86-64 and, where the compiler can, for AVX2 with FMA, and picks the AVX2 version at run time on CPUs that have it, such as the Ice Lake cores of Jed. Its configure step prints one line starting with `cRacklet: convolution sweep built for` (or a note when the AVX2 version is not built), and the report copies it. GCC 11 builds the baseline version only. The Jed documentation lists GCC 13.2.0 in the current software stack and GCC 11.3.0 in the older one; the script loads `gcc/13.2.0`. We have not tried the Intel compiler.

Both codes are built with the same compiler, the same CMake arguments and no `-march=native`. Each uses its own Release flags: upstream's are `-O3 -DNDEBUG -DAKANTU_NDEBUG`, and cracklet-fast adds `-fno-math-errno`, plus `-fopenmp-simd` on the source file of its convolution sweep, as [`../../docs/appendix/compatibility-details.md`](../../docs/appendix/compatibility-details.md#build-system) describes. The `compare-*.md` reports list this difference under "differs: build cxx_flags"; it is expected.

## Run time, memory and cost

Memory: at fixed tcut and beta, peak memory grows with the number of grid points. On the project's benchmark machine (AMD EPYC Milan, 16 cores, GCC 13.3) upstream used 22.6, 22.2 and 22.1 KiB per point at 256x256, 512x512 and 1024x1024, cracklet-fast 16.8, 16.6 and 16.5. The larger grids are extrapolated:

| grid | upstream peak RSS | cracklet-fast peak RSS | smallest Jed request that fits both |
|---|---:|---:|---|
| 1024x1024 (measured, both cases) | 22.1 GiB | 16.5 GiB | 16 cores (109.4 GiB) |
| 2048x2048 | 88 GiB (95 GB) | 66 GiB (71 GB) | 16 cores (109.4 GiB) |
| 4096x4096 | 354 GiB (380 GB) | 264 GiB (283 GB) | 64 cores (437.5 GiB) |

These are the fork before [#67](https://github.com/thomas0903/cracklet-fast/pull/67). Since then a homogeneous rate-and-state run keeps one convolution engine and needs about half the memory of the cracklet-fast column, about 142 GiB (152 GB) at 4096x4096, which a 32-core request (218.75 GiB) holds; the slip-weakening case is unchanged. The job's allocation follows its largest thread count, so this changes nothing for the job.

The job asks for the cores of its largest thread count and all runs share that allocation, so with the default `THREADS="16 32 64"` it has 437.5 GiB.

Time: the estimate starts from the whole-run times at 16 threads on the benchmark machine in [`docs/benchmark-tables.md` at the tag `pre-slim`](https://github.com/thomas0903/cracklet-fast/blob/pre-slim/docs/benchmark-tables.md). For upstream it uses, per grid point, a cost per step plus a cost per step weighted by how full the convolution histories are, which grows over the first few hundred steps. This fits all six measured 16-thread rows (both cases at 256x256 for 1000 steps, 512x512 for 500 and 1024x1024 for 400) within 0.4%. For cracklet-fast it uses the largest measured cost per point and step, from 1024x1024 at 400 steps. Its cost per point grows with the grid (slip weakening: 0.051, 0.068 and 0.077 microseconds per point and step in the last fifth of the steps at 256x256, 512x512 and 1024x1024) and with the fill of the histories, so the estimate is too high for small, short runs (1.28 times at 256x256, 1000 steps) and too low for longer runs on larger grids, possibly by a factor 1.5 to 2 at 4096x4096, which has never been measured. That is under an hour of a 14-hour job, inside the margin: cracklet-fast is a few percent of every job. The estimate then:

- multiplies by `CPU_FACTOR`, 1.3 by default. This is an assumption: on a 4-core Intel Ice Lake cloud machine, upstream and the fork ran 1.12 to 1.30 times as long as on the benchmark machine. Once a job in the same `WORK_DIR` has timed upstream at 16 threads (256x256 or larger), `estimate` uses the largest measured ratio instead and says so;
- assumes runs at 32 and 64 threads take as long as at 16, which is close for upstream since it barely got faster beyond 16 threads on the EPYC 9654;
- adds half an hour for the builds and the check.

`submit` requires a time limit of at least 1.5 times the estimate. What `bash bench_node.sh estimate` gives with the assumed factor (core-hours with `EXCLUSIVE=1`, the whole node of 72 cores):

| job | settings | runs per case (upstream, fork) | wall time | core-hours | time limit to set |
|---|---|---|---:|---:|---|
| `submit-check` | defaults | 2 smoke runs each | a few minutes | free (debug QOS) | default `00:45:00` |
| `submit` | defaults (1024x1024, 1000 steps, 16/32/64 threads, all variants) | 7, 13 | 6.9 h | 500 | default `12:00:00` |
| `submit` | `NX=2048 NZ=2048` | 7, 13 | 26 h | 1900 | `TIME_LIMIT=1-16:00:00` |
| `submit` | `NX=4096 NZ=4096 THREADS=64 UPSTREAM_VARIANTS=bound FORK_VARIANTS=bound CASES=mode2_slip_weakening_3d` | 2, 2 | 14.1 h | 1000 | `TIME_LIMIT=1-00:00:00` |
| `submit` | the same with `CASES=mode2_rate_state_3d` | 2, 2 | 14.9 h | 1070 | `TIME_LIMIT=1-00:00:00` |

For 4096x4096, recompute after the default job (see [The 4096x4096 jobs](#the-4096x4096-jobs)); both cases in one job would take about 28.5 h.

Cost: SCITAS bills jobs by the cores they are allocated, with memory beyond 7000 MB per core counted as more cores, against a lab account; the debug QOS is free, so `submit-check` costs nothing. The full job asks for the whole node (`EXCLUSIVE=1`), which as far as the documentation shows is billed as 72 cores: about 6.9 h x 72 = 500 core-hours for the default job. A job that runs until its time limit is billed for all of it: at most 12 h x 72 = 864 core-hours for the default job. The scheduler accepts a job without `--account` and charges your default account; set `ACCOUNT` to choose. The whole node costs 12% more than 64 cores and keeps other jobs off the node's memory controllers, caches and remaining cores during the timings, which matters most for the 64-thread rows, where both codes are limited by memory bandwidth (`../results/many-threads-epyc9654.md`). Set `EXCLUSIVE=0` to share the node; the report's cores section then shows which cores the job got.

## What to send back

The archive that `bash bench_node.sh pack` writes, a few MB. It holds `report.txt`, `failures.txt`, `notes.txt`, `build-stamp.txt`, the logs (including `slurm-*.out` and the output of `submit-check` and `submit` with the `--test-only` answer), the `results.json` and `compare-*` files of every results directory and of the check, and `logs/cluster-info.txt`: `sacct` for every job of the script (state, elapsed time, cores, memory asked for and used, exit code), `scontrol show partition` and `sinfo -s`. The field dumps are left out.

What we will read in it:

- the cores and sockets the job got, and the memory it got;
- the module names that were found and loaded;
- upstream's 16-thread rows, as the measure of a Jed core's speed against the benchmark machine;
- whether the time-limit warning arrived five minutes early, if a job reached its limit;
- the rows at 64 threads flagged by the CPU time check;
- the speedups, set-up and time-loop times of every variant, and the field comparison.

## What to check first if something looks wrong

- `report.txt` starts with `STATUS: INCOMPLETE`: the reason follows on the same line, and the failures section at the end gives details; after the time limit or `scancel`, resubmit.
- `submit` stopped before submitting: its last lines say which check failed and what to change.
- A module did not load: `module spider gcc fftw gsl py-numpy cmake python` shows the names on offer; set `MODULES` to them (keep the OpenMP build of FFTW).
- The upstream build failed: `logs/build-upstream.log`; `FFTW_OPENMP_LIBRARY-NOTFOUND` there means the plain FFTW module was loaded.
- CPU seconds per wall second far below the thread count (marked `!`): the threads did not get a core each, or the code spent long in serial parts. `run.py` flags a run below 0.3 times the thread count; upstream could fall below that at 64 threads if it spends long enough in serial code. We have not seen it happen; the row's times are still in the report, in the section of rows without a valid timing.
- The report looks old: compare its `written` line and session with `logs/slurm-*.out`.
- A fix to the script or the code after your first `prepare` comes under a new tag name, never by moving `cluster-run-1` (`prepare` would not pick up a moved tag): download the script from the URL with the new tag and set `FORK_COMMIT` to the same tag.

## Assumptions about Jed

Read in December 2026 at [scitas-doc.epfl.ch](https://scitas-doc.epfl.ch/), without an account on Jed. Documented there, and used by the defaults:

- Jed's 375 standard nodes have two Intel Xeon Platinum 8360Y (72 cores) and 492 GB (listed as 512 GB elsewhere); they are the default partition `standard`. SMT is off on SCITAS clusters. ([Jed](https://scitas-doc.epfl.ch/supercomputers/jed/), [FAQ](https://scitas-doc.epfl.ch/faq/))
- One-node jobs use the QOS `serial` (up to one node, 7 days; the default QOS on Jed); `debug` allows up to 18 cores, 2 hours and one job per user, is meant for tests, and is free of charge. SCITAS recommends always giving partition and QOS. ([QOS and partitions](https://scitas-doc.epfl.ch/user-guide/using-clusters/slurm-qos-partitions/), [FAQ](https://scitas-doc.epfl.ch/faq/))
- Memory: "7'000 MB/core allocated by Slurm" on standard nodes, and `DefMemPerCPU` is set equal to `MaxMemPerCPU`, so a job without a memory option gets 7000 MiB per core: 437.5 GiB at 64 cores, 492 GiB at 72, against the 389 GiB a 4096x4096 upstream run needs with the script's 10% margin. ([Jed](https://scitas-doc.epfl.ch/supercomputers/jed/), [memory allocation](https://scitas-doc.epfl.ch/user-guide/using-clusters/memory-allocation/), [pay-per-use](https://scitas-doc.epfl.ch/accounts/pay-per-use-account/))
- Billing is by allocated cores, with memory counted as cores. ([billing scheme](https://scitas-doc.epfl.ch/blog/2023/06/27/new-billing-scheme-and-usage-capping/), [pay-per-use](https://scitas-doc.epfl.ch/accounts/pay-per-use-account/))
- `--account` is optional. ([running jobs](https://scitas-doc.epfl.ch/user-guide/using-clusters/running-jobs/))
- `#!/bin/bash -l` makes `module` work in jobs; the documented MPI job example starts with `module purge`. ([FAQ](https://scitas-doc.epfl.ch/faq/), [running jobs](https://scitas-doc.epfl.ch/user-guide/using-clusters/running-jobs/))
- Jobs should write to `/scratch/<user>` (`$SCRATCH`), which has no quota; files older than 30 days are deleted, and younger ones too when the file system is 80% full. ([scratch](https://scitas-doc.epfl.ch/storage/scratch_fs/))
- From the SLURM manual ([sbatch](https://slurm.schedmd.com/sbatch.html)): `--signal=B:<sig>@<seconds>` signals only the batch shell, up to 60 s earlier than asked; `--mem-per-cpu` defaults to `DefMemPerCPU`; an exclusive job gets all CPUs of the node and as much memory as it asked for.

Not documented, or documented two ways, with what the script does if the assumption is wrong:

- `--exclusive` is not mentioned anywhere in the SCITAS pages. If the site refuses it, `--test-only` says so and nothing is submitted; set `EXCLUSIVE=0`. Whether it is billed as 72 cores is inferred from a job record shown in the documentation.
- What happens to a request above the per-core memory limit: one page says the job is refused, an older one that cores are added. The script sends no memory option unless `MEM_PER_CPU` is set, so neither applies by default.
- Whether SCITAS's check of the memory request runs for `sbatch --test-only`. If it does not and the real submission is refused, the script prints the same advice.
- The module names: `gsl` and `py-numpy` come from the public stack definition, and the documented `fftw/3.3.10-openmp` example is from the older software stack. `check` stops at the first module that does not load, with the module system's message.
- Whether compute nodes can reach GitLab and GitHub: the script clones on the login node in any case.
- How fast a Jed core runs these codes: `CPU_FACTOR` is an assumption until the default job has timed upstream; the 1.5 margin on the time limit covers cores up to about twice as slow as the benchmark machine.
- How long a 4096x4096 run takes: extrapolated from 1024x1024 and from 16 threads (see [The 4096x4096 jobs](#the-4096x4096-jobs)). After the default job, the 1.5 margin covers only this; with one case per job, a wrong guess loses one case's runs.

## How it was tested

The script has never run under SLURM. On the project's Linux benchmark machine (one socket, one NUMA node, ninja and no make, no SLURM, no module command), restricted to 4 cores, at 64x64 with 1 and 2 threads, for real: `prepare` (including a `FORK_COMMIT` that does not exist), `estimate`, `build`, `check`, `job` with all four variants, `prepare` at another fork commit followed by `job` (both codes rebuilt, results directory and `run.py`'s recorded commit both name the new commit), a changed `CMAKE_ARGS` (rebuilt), Ctrl-C and SIGTERM during a job (stopped, no process left behind), an unexpected exit of the shell during module loading (recorded with its exit status and step), the thread placement of the `site` and `bound` variants (`OMP_DISPLAY_AFFINITY`: unbound on the first N cores, one per core), and `pack`. The estimate's self-calibration was tried on a results file with a known ratio.

Against stub `sbatch`, `squeue`, `scontrol`, `sinfo` and `sacct` commands written for the test, which print what the real ones print and run the job in the foreground with `SLURM_JOB_ID` set: `submit-check` and `submit`; refusals by `sbatch --test-only` and by the real submission; no `DefMemPerCPU` shown (noted, submitted); a time limit below 1.5 times the estimate; a job of the script already queued (`submit` and `prepare` refuse); a job given less memory than the estimate (stopped before measuring); a timed run that crashed, followed by the time limit later in the same variant (SIGUSR1 to the batch shell, then SIGTERM and SIGKILL to the job), and two resubmissions, after which the crash and the stop were still in the report, in `failures.txt` and in the results directory's `failures.txt`; and the time limit during the first run of a variant, followed by a resubmission that moved the directory aside and completed. The crash scenarios ran with the `run.py` of `main` and with the one that keeps failed runs on record across a resume; with the latter, a job after a crash reports no failure of its own, lists the crash under the earlier jobs, and lists the row with its crashed run.

The settings `UPSTREAM_VARIANTS=none`, `FORK2_COMMIT` and `FORK_KIB_PER_POINT` were tested the same way on a 4-core machine with the same CPU, with `main` and `memory-sparse-normal-history` as the two commits: `prepare`, `check` (three builds, both smoke comparisons PASS), `job` with two variants and two repetitions (runs in the order fork, fork2, fork2, fork; fields bitwise identical), `pack`, and the job of B scaled down to 128x128. The three blocks of [Measuring another commit of the fork](#measuring-another-commit-of-the-fork) were followed literally in one shell against the stub commands, with a local copy of the repository carrying both tags (the second made as described there); the check jobs ran, and the full jobs were accepted but not run, since their settings are for a cluster node. Against the stubs, also: a crash of a timed run of each commit, the time limit during a run of the second commit and a resubmission (the report then flags the rows timed in two jobs), an exit the script did not decide on between the two commits and during their comparison, a failed build of the second commit (the report shows no older verdict), a field of the second commit raised by one unit in the last place (reported as not bitwise identical, with the size of the difference), a misspelt or changed `FORK_COMMIT` or `FORK2_COMMIT` (refused until `prepare` has run with it), the two settings naming one commit, and the settings of A left in the shell for B (refused). In a cgroup of 700 to 900 MiB with `FORK_KIB_PER_POINT=12.1`, a run was killed for lack of memory, with the cgroup's counters readable, hidden and unreadable, alone and followed by the time limit or by SIGTERM, and the time limit and SIGTERM alone: a failure line names memory only when the kernel counted a kill since the last failure line, the time limit is never blamed on memory, and with the counters unreadable a run killed or a SIGTERM names both possible causes. With none of the new settings, the job made the same report, files and log lines as before, apart from the timings, the host name in the report and the `NodeList` column asked of `sacct`.

## When something fails

Each failure is one line in `report.txt` with the log to look at. Usual causes: a module name that differs from the defaults, no internet access during `prepare` (run it on a login node), a `FORK_COMMIT` without the cases, a run killed by the time limit (resubmit; finished runs are kept) or by the memory limit (fewer grid points or more cores).
