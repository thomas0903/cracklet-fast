# Measuring upstream against cracklet-fast on a cluster node

`bench_node.sh` measures upstream cRacklet at commit [64520a3](https://gitlab.com/cracklet/cracklet/-/commit/64520a3cec59c8c3db0bd5d5636395d969005c71) against cracklet-fast on one node. It clones both codes, builds them on the compute node, runs the two 3D production cases (`mode2_slip_weakening_3d` and `mode2_rate_state_3d`, described in `../README.md`) at 16, 32 and 64 OpenMP threads in several binding variants, compares the fields of the fork with those of upstream, and writes one text report. Its defaults are for Jed, the EPFL cluster run by SCITAS. The script is plain bash and also runs on a Linux machine without SLURM.

The script and the code it measures are pinned to the tag `cluster-run-1`, so that what runs is what was tested; `main` moves. This page stays the record of what ran; the optional jobs C and D at the end of [the jobs](#two-optional-jobs-interleaved-memory) use the same script on newer code.

## What the first run gave

On 8 December 2026 a maintainer ran the default job, job A and job B below on Jed, each to completion with no failure. At 1024x1024 the fork was 17x to 21x faster than upstream on 16 threads, 23x to 27x on 32 and 29x to 39x on 64, with fields within 6.1e-13 of upstream's. `numactl --interleave=all` made the fork another 1.2x to 1.4x faster, in single runs; the huge page hint changed nothing. In A the work-balanced split was 1.08x to 1.11x faster at 64 threads, so `main` took it back (tag `cluster-run-2`). In B rate and state at 4096x4096 peaked at 142 GiB on a 32-core request and took about 0.54 s per step. The three jobs took 0.75, 0.5 and 0.25 of the time `estimate` printed. Every row: [measurements](../../docs/appendix/measurements.md#the-maintainers-cluster-node).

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
ACCOUNT=<lab account> bash bench_node.sh submit         # a whole node for about 7 h (it took 5 h 08), 64 threads at most
```

If the first line says anything else, or the check line is not `Result: correctness: PASS`, do not submit: run `bash bench_node.sh pack` and send us the file it names. The report's last section says what failed.

When the full job has ended, its report's first line says whether it completed. Then run `bash bench_node.sh pack` and send the file it names (see [What to send back](#what-to-send-back)). To clean up afterwards: `rm -rf $SCRATCH/cracklet-bench` (SCITAS also deletes files in `/scratch` after 30 days).

Every setting below is given the same way as `ACCOUNT`, for example `NX=2048 NZ=2048 bash bench_node.sh submit`; the job inherits the settings of the shell that submits it. Give `estimate` the same settings as `submit` to see what that job will cost.

Elsewhere, without SLURM: `bash bench_node.sh prepare`, then `bash bench_node.sh job` on the machine to measure.

### The 4096x4096 jobs

Submit them only after the default job has finished, in the same `WORK_DIR`, one job per case. Upstream needs about 6 to 7 hours per run at 4096x4096 by the estimate, and the only way to know how fast Jed's cores run it is the default job's upstream rows at 16 threads. `estimate` reads them from the earlier results directory and says so on its first line ("calibrated on ... upstream row(s) at 16 threads timed here"), so

```sh
unset WORK_DIR FORK_COMMIT FORK2_COMMIT UPSTREAM_VARIANTS FORK_VARIANTS CASES NX NZ THREADS REPS EXCLUSIVE FORK_KIB_PER_POINT FIELD_DUMPS TIME_LIMIT
NX=4096 NZ=4096 THREADS=64 UPSTREAM_VARIANTS=bound FORK_VARIANTS=bound CASES=mode2_slip_weakening_3d bash bench_node.sh estimate
```

prints the time limit to set, and `submit` with the same settings refuses a shorter one (the `unset` line drops what jobs A and B below set in the same shell); then the same with `CASES=mode2_rate_state_3d`. Each job is about 14 to 15 hours by the uncalibrated estimate, and `TIME_LIMIT=1-00:00:00` is the limit to expect.

By hand: one 4096x4096 run of 1000 steps takes about 16 times the `upstream bound` row of the same case at 16 threads in the default job's report. The job makes two upstream runs (one timed, one that writes the fields for the comparison) and two short ones of cracklet-fast; set `TIME_LIMIT` to at least 1.5 times their sum, plus half an hour.

The factor 16 is an extrapolation. Upstream's time per grid point stayed the same from 256x256 to 1024x1024, but no 4096x4096 run has been made: its working set of about 354 GiB spans the memory of both sockets, and the 64-thread run is assumed to take as long as a 16-thread one. Once the default job has measured the speed of a core, the factor 1.5 on the time limit covers this extrapolation and nothing else. One case per job means that if it is wrong, the time limit costs the runs of one case only.

### Two more jobs: the thread schedule and the memory of rate and state

Three jobs ran in this order, each after the one before had ended:

1. The default job above: how much faster the fork is than upstream on your node, at 16, 32 and 64 threads, and with which thread binding and memory placement.
2. A: whether the way the fork hands its Fourier modes to the threads costs time on two sockets. It did, at 64 threads.
3. B: whether a rate-and-state production run, 4096x4096, fits a 32-core request. It does.

The 4096x4096 jobs above are separate and need only the default job before them; their commands start with an `unset` line for the settings of the other blocks. Each job has its own `WORK_DIR` and its own archive.

Why A. At the start of each block of 16 steps `cluster-run-1` shares the modes between threads with a dynamic schedule: a thread that is done takes the next chunk. Until pull request [#77](https://github.com/thomas0903/cracklet-fast/pull/77) the fork gave each thread a fixed range of equal work, which in a run with one convolution engine, as with rate and state, keeps each thread on the part of the history it first wrote. That had never been measured at 32 or 64 threads or on two sockets. A timed `cluster-run-1` against the same code with only that change reverted, both cases at 1024x1024, 16, 32 and 64 threads, five repetitions. Found: the same time at 16 and 32 threads, the fixed split 1.08x (rate and state) and 1.11x (slip weakening) faster at 64, fields bitwise identical. By the rule under "Reading A", the fork took the fixed split back (pull request [#91](https://github.com/thomas0903/cracklet-fast/pull/91), tag `cluster-run-2`).

Why B. With rate and state the fork keeps one convolution engine, and at 4096x4096 it was projected from 1024x1024 to peak at about 142 GiB, against the 218.75 GiB of 32 cores x 7000 MiB. B made the run: rate and state alone, 4096x4096, 32 threads on a 32-core request with the default memory per core. Found: 142.2 GiB, and about 0.54 s per step at the end of 1000 steps.

Both jobs time the fork only (`UPSTREAM_VARIANTS=none`); upstream still builds and runs in the check, as the reference of the smoke fields. They measure tags, not branches. A sets `FORK2_COMMIT=cluster-run-1-balanced-split`: `FORK2_COMMIT` builds a second commit next to `FORK_COMMIT`, and the job times both in turn, one repetition at a time in alternating order, so that both see the same node in the same state. The tags `cluster-run-1` and `cluster-run-1-balanced-split` are created together, the second on the branch `schedule-balanced-split` after the final `main` has been merged into it, so that the two differ by the reverted commit only. As for the default job, what runs is what was tested; a branch can move between two `prepare` runs, and a tag does not. `submit` refuses while any job of this script is queued, so run the blocks one after the other, each to its end. Each block starts with the same `unset` line, so that no setting of the block before carries over in the same shell.

A (whole node, 1.8 h and about 127 core-hours by the estimate, 288 at most; it took 52 minutes):

```sh
unset FORK_COMMIT FORK2_COMMIT UPSTREAM_VARIANTS FORK_VARIANTS CASES NX NZ THREADS REPS EXCLUSIVE FORK_KIB_PER_POINT FIELD_DUMPS TIME_LIMIT
export WORK_DIR=$SCRATCH/cracklet-bench-schedule FORK2_COMMIT=cluster-run-1-balanced-split UPSTREAM_VARIANTS=none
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

B (32 cores, 0.8 h and about 26 core-hours by the estimate, 80 at most; it took 11 minutes):

```sh
unset FORK_COMMIT FORK2_COMMIT UPSTREAM_VARIANTS FORK_VARIANTS CASES NX NZ THREADS REPS EXCLUSIVE FORK_KIB_PER_POINT FIELD_DUMPS TIME_LIMIT
export WORK_DIR=$SCRATCH/cracklet-bench-memory UPSTREAM_VARIANTS=none
export FORK_VARIANTS=bound CASES=mode2_rate_state_3d NX=4096 NZ=4096 THREADS=32 EXCLUSIVE=0 TIME_LIMIT=02:30:00
bash bench_node.sh prepare
ACCOUNT=<lab account> bash bench_node.sh submit-check
squeue -u $USER                 # wait until the check job has left the queue
head -12 $WORK_DIR/report.txt   # STATUS: check only, no measurements; no failures; under == Check a line ending in PASS
ACCOUNT=<lab account> bash bench_node.sh submit
squeue -u $USER                 # wait until the job has left the queue
head -3 $WORK_DIR/report.txt    # STATUS: complete
bash bench_node.sh pack         # send the file it names
```

B's time limit was about twice what `submit` required (2.5 against 1.2 h), because the fork's time at 4096x4096 had never been measured. A new `WORK_DIR` holds no upstream timings, so `estimate` there assumes `CPU_FACTOR`.

Reading A. Each case and thread count has a `cracklet-fast bound` row (`cluster-run-1`) and a `second commit bound` row (the fixed split), and the speedup of the second is the first's time divided by its own: above 1, the fixed split is faster. `compare-fork2-bound.md` in the results directory has the full comparison, with the column `speedup (min)` for the fastest repetitions; the field comparison runs without tolerance, since a schedule changes which thread handles a mode, not what is computed. The rule, set before the run: if the fixed split is clearly faster at 32 or 64 threads (a speedup of about 1.03 or more in either case, in the medians and in the fastest repetitions), the fork takes it back; if the two are within a few percent, the dynamic schedule stays. The run gave 1.08 and 1.11 at 64 threads (1.09 and 1.13 for the fastest repetitions), with repetitions within 2%.

Before B, the default job's `cracklet-fast bound` row of `mode2_rate_state_3d` showed 8.98 GiB at 1024x1024, the memory of one engine. With about 16.5 GiB, two engines, B would have needed about 264 GiB, more than 32 cores have.

Reading B. The row gives the peak RSS, to read against 218.75 GiB and against "Memory this job may use" in the report, and the time loop, which divided by 1000 is the time per step on 32 cores; `sacct` in the archive gives MaxRSS too. The run gave 142.2 GiB and a time loop of 623 s; the job's cores were spread over three of the node's four NUMA domains.

The same settings time any other commit of the fork against `cluster-run-1`: put that commit's tag in `FORK2_COMMIT` in block A. `FORK_KIB_PER_POINT` gives the estimate and the memory checks the peak memory of a commit that needs more or less than `cluster-run-1`, and `FIELD_DUMPS=0` drops the field dump runs, one per commit and case, which at 4096x4096 add a long run per commit.

### Two optional jobs: interleaved memory

In the default job `numactl --interleave=all` made the fork 1.18x to 1.44x faster than one bound thread per core, but in one run per row, with the dynamic schedule of `cluster-run-1`, on a node the job had to itself. C and D say whether that holds with the code of `cluster-run-2`, which has the fixed split of A, with repetitions: C on a whole node at 1024x1024, D on a 32-core request of a shared node at 4096x4096, where the memory controllers of the other NUMA domains also serve other jobs. Neither runs upstream, so neither says whether upstream would gain from interleaving too.

Both use the script you already have, the one of `cluster-run-1`. `FORK_COMMIT=cluster-run-2` makes `prepare` clone that tag, and the job builds and times it; like the other tags, `cluster-run-2` never moves. Run C, then D, each to its end; each block starts with the `unset` line and has a `WORK_DIR` of its own, and each gives one archive to send.

C (whole node, 1.7 h and about 122 core-hours by the estimate, 216 at most; A, with as many runs, took half its estimate, so expect about 50 minutes):

```sh
unset FORK_COMMIT FORK2_COMMIT UPSTREAM_VARIANTS FORK_VARIANTS CASES NX NZ THREADS REPS EXCLUSIVE FORK_KIB_PER_POINT FIELD_DUMPS TIME_LIMIT
export WORK_DIR=$SCRATCH/cracklet-bench-interleave FORK_COMMIT=cluster-run-2 UPSTREAM_VARIANTS=none
export FORK_VARIANTS="bound interleave" REPS=5 TIME_LIMIT=03:00:00
bash bench_node.sh prepare
bash bench_node.sh estimate     # 30 runs per case, about 1.7 h, at least 2.5 h of time limit
ACCOUNT=<lab account> bash bench_node.sh submit-check
squeue -u $USER                 # wait until the check job has left the queue
head -12 $WORK_DIR/report.txt   # STATUS: check only, no measurements; no failures; under == Check a line ending in PASS
ACCOUNT=<lab account> bash bench_node.sh submit
squeue -u $USER                 # wait until the job has left the queue
head -3 $WORK_DIR/report.txt    # STATUS: complete
bash bench_node.sh pack         # send the file it names
```

D (32 cores of a shared node, 2.4 h and about 76 core-hours by the estimate, 128 at most; B's run took 629 s, so expect about an hour for six runs):

```sh
unset FORK_COMMIT FORK2_COMMIT UPSTREAM_VARIANTS FORK_VARIANTS CASES NX NZ THREADS REPS EXCLUSIVE FORK_KIB_PER_POINT FIELD_DUMPS TIME_LIMIT
export WORK_DIR=$SCRATCH/cracklet-bench-interleave-4096 FORK_COMMIT=cluster-run-2 UPSTREAM_VARIANTS=none
export FORK_VARIANTS="bound interleave" CASES=mode2_rate_state_3d NX=4096 NZ=4096 THREADS=32 EXCLUSIVE=0 REPS=3 TIME_LIMIT=04:00:00
bash bench_node.sh prepare
bash bench_node.sh estimate     # 6 runs, about 2.4 h, at least 3.6 h of time limit
ACCOUNT=<lab account> bash bench_node.sh submit-check
squeue -u $USER                 # wait until the check job has left the queue
head -12 $WORK_DIR/report.txt   # STATUS: check only, no measurements; no failures; under == Check a line ending in PASS
ACCOUNT=<lab account> bash bench_node.sh submit
squeue -u $USER                 # wait until the job has left the queue
head -3 $WORK_DIR/report.txt    # STATUS: complete
bash bench_node.sh pack         # send the file it names
```

The time limits are round values above the 1.5 times the estimate that `submit` requires. The estimates assume `CPU_FACTOR`, since a new `WORK_DIR` holds no upstream timings, and the first run took less than its estimates, so the limits leave a wide margin; the core-hours "at most" are those of a job that runs until its limit.

Reading C and D. For each case and thread count the report has a `cracklet-fast bound` and a `cracklet-fast interleave` row, medians over the repetitions, and no speedup column, since nothing is compared with upstream or a second commit; the field comparison section says "none without upstream runs or a second commit" (the check still compares the smoke fields with upstream). The ratio to read is the `bound` time divided by the `interleave` time; every repetition is in the `results.json` files of `fork-bound/` and `fork-interleave/` in the archive. The job makes all `bound` runs first and then all `interleave` runs, so on the shared node of D a change in the neighbours' load between the two shows as a difference: compare it with the spread of the repetitions. Where `interleave` is faster by about 1.05x or more, in the medians and in the fastest repetitions, the fork's pages will advise it for that kind of job; where it is not, they will say so.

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

On Jed every core of a standard node gets 7000 MiB by default (SLURM counts in MiB; the documentation writes "7'000 MB"), which is also the most it may have ([Jed](https://scitas-doc.epfl.ch/supercomputers/jed/), [memory allocation](https://scitas-doc.epfl.ch/user-guide/using-clusters/memory-allocation/)). So by default (`MEM_PER_CPU` empty) the script passes no memory option, and the job gets the partition's default for every core it asks for: 448,000 MiB (437.5 GiB) for the 64 cores of the default job, enough for a 4096x4096 run of either code.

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
| `FORK2_COMMIT` | empty | a second commit of cracklet-fast (a tag, such as `cluster-run-1-balanced-split`), cloned into `fork2/`, built and timed in the same job as `FORK_COMMIT` and compared with it (see [Two more jobs](#two-more-jobs-the-thread-schedule-and-the-memory-of-rate-and-state)); needs `UPSTREAM_VARIANTS=none` |
| `THREADS` | `16 32 64` | thread counts; the job asks for as many cores as the largest |
| `CASES` | `mode2_slip_weakening_3d mode2_rate_state_3d` | cases to run |
| `NX`, `NZ`, `STEPS` | `1024`, `1024`, `1000` | grid and number of time steps |
| `REPS` | `1` | repetitions of each timed run |
| `UPSTREAM_VARIANTS`, `FORK_VARIANTS` | `site bound`, `site bound interleave nohugepages` | the variants above; `UPSTREAM_VARIANTS=none` times cracklet-fast only (upstream still runs in the check); empty means the default |
| `FORK_KIB_PER_POINT` | empty | peak memory of cracklet-fast in KiB per grid point, for the estimate and the memory checks of every case; empty: as measured on `main`, 8.9 with rate and state (one convolution engine) and 16.5 with slip weakening (two). Between 5 and 30; below 16.5 not with slip weakening in `CASES`, below 8.9 not with `FORK2_COMMIT` |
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

cracklet-fast compiles its convolution sweep for baseline x86-64 and, where the compiler can, for AVX2 with FMA, and picks the AVX2 version at run time on CPUs that have it, such as the Ice Lake cores of Jed. Its configure step prints one line starting with `cRacklet: convolution sweep built for`, which names the versions built, and the report copies it. GCC 11 builds the baseline version only. The Jed documentation lists GCC 13.2.0 in the current software stack and GCC 11.3.0 in the older one; the script loads `gcc/13.2.0`. We have not tried the Intel compiler.

Both codes are built with the same compiler, the same CMake arguments and no `-march=native`. Each uses its own Release flags: upstream's are `-O3 -DNDEBUG -DAKANTU_NDEBUG`, and cracklet-fast adds `-fno-math-errno`, plus `-fopenmp-simd` on the source file of its convolution sweep, as [`../../docs/appendix/compatibility-details.md`](../../docs/appendix/compatibility-details.md#build-system) describes. The `compare-*.md` reports list this difference under "differs: build cxx_flags"; it is expected.

## Run time, memory and cost

Memory: at fixed tcut and beta, peak memory grows with the number of grid points. On the project's benchmark machine (AMD EPYC Milan, 16 cores, GCC 13.3) upstream used 22.6, 22.2 and 22.1 KiB per point at 256x256, 512x512 and 1024x1024 with either case. cracklet-fast, in the final run of 4 December 2026, used 9.2, 9.0 and 8.9 with rate and state, where it keeps one convolution engine, and 16.8, 16.6 and 16.4 with slip weakening, which has two. The script uses 22.1, 8.9 and 16.5, and the larger grids are extrapolated:

| grid | upstream | cracklet-fast, rate and state | cracklet-fast, slip weakening |
|---|---:|---:|---:|
| 1024x1024 (measured) | 22.1 GiB, 16 cores | 8.9 GiB, 16 cores | 16.4 GiB, 16 cores |
| 2048x2048 | 88 GiB (95 GB), 16 cores | 36 GiB (38 GB), 16 cores | 66 GiB (71 GB), 16 cores |
| 4096x4096 | 354 GiB (380 GB), 64 cores | 142 GiB (153 GB), 32 cores | 264 GiB (283 GB), 64 cores |

The core count is the smallest Jed request that holds the run with the script's margin of 10%: at 7000 MiB per core, 16, 32 and 64 cores have 109.4, 218.75 and 437.5 GiB (117, 235 and 470 GB).

One engine holds only while the bottom side mirrors the top. A model with identical materials starts with one engine and gives the bottom side its own at the first step where the mirror no longer holds; from that step on it needs the memory of two engines, about 16.5 KiB per grid point instead of 8.9, and no message says so. A cohesive law such as slip weakening does this at the first step, so its peak is that of two engines; the rate and state law keeps the mirror for the whole run, so `mode2_rate_state_3d` never switches. The default job's report shows which happened: the fork's peak RSS for rate and state at 1024x1024 is about 8.9 GiB with one engine and about 16.5 GiB with two. For a program of your own, size the job for two engines unless you know it keeps the mirror.

The job asks for the cores of its largest thread count and all runs share that allocation, so with the default `THREADS="16 32 64"` it has 437.5 GiB.

Time: the estimate starts from the whole-run times at 16 threads on the benchmark machine. For upstream it uses, per grid point, a cost per step plus a cost per step weighted by how full the convolution histories are, which grows over the first few hundred steps. This fits all six 16-thread rows of upstream's baseline in [`../results/`](../results/README.md) (both cases at 256x256 for 1000 steps, 512x512 for 500 and 1024x1024 for 400) within 0.4%. For cracklet-fast it uses the largest cost per point and step of the same six rows in the final run of 4 December 2026 ([`final-run.csv`](../../docs/figures/data/final-run.csv)), which for both cases is at 1024x1024 and 400 steps: 0.0525 microseconds with slip weakening (22.0 s) and 0.0518 with rate and state (21.7 s). Its cost per point grows with the grid (slip weakening: 0.044, 0.045 and 0.053 microseconds per point and step in the last fifth of the steps at 256x256, 512x512 and 1024x1024) and with the fill of the histories, so the estimate is too high for small, short runs (1.24 to 1.27 times at 256x256, 1000 steps) and too low for longer runs on larger grids, possibly by a factor 1.5 to 2 at 4096x4096, which has never been measured. That is under an hour of a 14-hour job, inside the margin: cracklet-fast is a few percent of every job that times upstream. The estimate then:

- multiplies by `CPU_FACTOR`, 1.3 by default. This is an assumption: on a 4-core Intel Ice Lake cloud machine, upstream and the fork ran 1.12 to 1.30 times as long as on the benchmark machine. Once a job in the same `WORK_DIR` has timed upstream at 16 threads (256x256 or larger), `estimate` uses the largest measured ratio instead and says so;
- assumes runs at 32 and 64 threads take as long as at 16, which is close for upstream since it barely got faster beyond 16 threads on the EPYC 9654;
- adds half an hour for the builds and the check.

`submit` requires a time limit of at least 1.5 times the estimate. What `bash bench_node.sh estimate` gives with the assumed factor (core-hours with `EXCLUSIVE=1`, the whole node of 72 cores):

| job | settings | runs per case (upstream, fork) | wall time | core-hours | time limit to set |
|---|---|---|---:|---:|---|
| `submit-check` | defaults | 2 smoke runs each | a few minutes | free (debug QOS) | default `00:45:00` |
| `submit` | defaults (1024x1024, 1000 steps, 16/32/64 threads, all variants) | 7, 13 | 6.8 h | 490 | default `12:00:00` |
| `submit` | `NX=2048 NZ=2048` | 7, 13 | 25.6 h | 1850 | `TIME_LIMIT=1-16:00:00` |
| `submit` | `NX=4096 NZ=4096 THREADS=64 UPSTREAM_VARIANTS=bound FORK_VARIANTS=bound CASES=mode2_slip_weakening_3d` | 2, 2 | 13.9 h | 1000 | `TIME_LIMIT=1-00:00:00` |
| `submit` | the same with `CASES=mode2_rate_state_3d` | 2, 2 | 14.7 h | 1060 | `TIME_LIMIT=1-00:00:00` |

For 4096x4096, recompute after the default job (see [The 4096x4096 jobs](#the-4096x4096-jobs)); both cases in one job would take about 28 h. On Jed the first run's jobs took less than the estimate: the default job 0.75 of it, A 0.5 and B 0.25, mostly because runs at 32 and 64 threads are shorter than at 16, which the estimate does not assume, and because the builds and the check took minutes, not the half hour it adds.

Cost: SCITAS bills jobs by the cores they are allocated, with memory beyond 7000 MiB per core counted as more cores, against a lab account; the debug QOS is free, so `submit-check` costs nothing. The full job asks for the whole node (`EXCLUSIVE=1`), which as far as the documentation shows is billed as 72 cores: about 6.8 h x 72 = 490 core-hours for the default job. A job that runs until its time limit is billed for all of it: at most 12 h x 72 = 864 core-hours for the default job. The scheduler accepts a job without `--account` and charges your default account; set `ACCOUNT` to choose. The whole node costs 12% more than 64 cores and keeps other jobs off the node's memory controllers, caches and remaining cores during the timings, which matters most for the 64-thread rows, where both codes are limited by memory bandwidth (`../results/many-threads-epyc9654.md`). Set `EXCLUSIVE=0` to share the node; the report's cores section then shows which cores the job got.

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

The first run settled several of these: the scheduler accepted `--exclusive` and gave the job all 72 cores, a job without a memory option got 7000 MiB per core, and the default module names loaded (`gcc/13.2.0`, `cmake/3.27.9`, `fftw/3.3.10-openmp`, `gsl/2.7.1`, `python/3.11.7`, `py-numpy/1.26.4`).

## How it was tested

Before the first run on Jed the script had never run under SLURM; there, on 8 December 2026, its three jobs ran without a failure. On the project's Linux benchmark machine (one socket, one NUMA node, ninja and no make, no SLURM, no module command), restricted to 4 cores, at 64x64 with 1 and 2 threads, for real: `prepare` (including a `FORK_COMMIT` that does not exist), `estimate`, `build`, `check`, `job` with all four variants, `prepare` at another fork commit followed by `job` (both codes rebuilt, results directory and `run.py`'s recorded commit both name the new commit), a changed `CMAKE_ARGS` (rebuilt), Ctrl-C and SIGTERM during a job (stopped, no process left behind), an unexpected exit of the shell during module loading (recorded with its exit status and step), the thread placement of the `site` and `bound` variants (`OMP_DISPLAY_AFFINITY`: unbound on the first N cores, one per core), and `pack`. The estimate's self-calibration was tried on a results file with a known ratio.

Against stub `sbatch`, `squeue`, `scontrol`, `sinfo` and `sacct` commands written for the test, which print what the real ones print and run the job in the foreground with `SLURM_JOB_ID` set: `submit-check` and `submit`; refusals by `sbatch --test-only` and by the real submission; no `DefMemPerCPU` shown (noted, submitted); a time limit below 1.5 times the estimate; a job of the script already queued (`submit` and `prepare` refuse); a job given less memory than the estimate (stopped before measuring); a timed run that crashed, followed by the time limit later in the same variant (SIGUSR1 to the batch shell, then SIGTERM and SIGKILL to the job), and two resubmissions, after which the crash and the stop were still in the report, in `failures.txt` and in the results directory's `failures.txt`; and the time limit during the first run of a variant, followed by a resubmission that moved the directory aside and completed. The crash scenarios ran with the `run.py` of `main` and with the one that keeps failed runs on record across a resume; with the latter, a job after a crash reports no failure of its own, lists the crash under the earlier jobs, and lists the row with its crashed run.

The settings `UPSTREAM_VARIANTS=none`, `FORK2_COMMIT` and `FORK_KIB_PER_POINT` were tested the same way on a 4-core machine with the same CPU, with `main` and another commit of the fork as the two commits: `prepare`, `check` (three builds, both smoke comparisons PASS), `job` with two variants and two repetitions (runs in the order fork, fork2, fork2, fork; fields bitwise identical), and `pack`. Against the stubs, also: a crash of a timed run of each commit, the time limit during a run of the second commit and a resubmission (the report then flags the rows timed in two jobs), an exit the script did not decide on between the two commits and during their comparison, a failed build of the second commit (the report shows no older verdict), a field of the second commit raised by one unit in the last place (reported as not bitwise identical, with the size of the difference), a misspelt or changed `FORK_COMMIT` or `FORK2_COMMIT` (refused until `prepare` has run with it), and the two settings naming one commit. In a cgroup of 700 to 900 MiB with `FORK_KIB_PER_POINT` set, a run was killed for lack of memory, with the cgroup's counters readable, hidden and unreadable, alone and followed by the time limit or by SIGTERM, and the time limit and SIGTERM alone: a failure line names memory only when the kernel counted a kill since the last failure line, the time limit is never blamed on memory, and with the counters unreadable a run killed or a SIGTERM names both possible causes. With none of the new settings, the job made the same report, files and log lines as before, apart from the timings, the host name in the report and the `NodeList` column asked of `sacct`.

After the memory and time model of the fork was updated for its one-engine mode and the final run, again on the 4-core machine: every mode of the old and the new script with the default settings (through the stub commands where SLURM is needed) gave the same output, files, log lines and `sbatch` options, apart from the numbers of the estimate, the order of lines in the parallel build logs, and what depends on the timings (the times, the CPU time check and the speedup verdicts). The two blocks of [Two more jobs](#two-more-jobs-the-thread-schedule-and-the-memory-of-rate-and-state) were followed literally in one shell against the stubs, with a local copy of the repository carrying both tags, the second made as described there: the check jobs ran (A: three builds, two smoke comparisons PASS), and the full jobs were accepted but not run, since their settings are for a cluster node. With B's settings the old script refuses the job for memory (264 GiB estimated) and the new one accepts it (142.4 GiB against 218.75). A scaled down to 128x128 with two repetitions completed, ran the commits in the order fork, fork2, fork2, fork, and gave bitwise identical fields; B scaled down to 128x128 completed; B at 4096x4096 with less memory in the job than the scheduler showed stopped at the job's memory check. On the two-commit path, also again: a crashed timed run of each commit, the time limit during a run of the second commit followed by a resubmission, and an exit the script did not decide on between the two commits (followed by a resubmission) and during their comparison. With a test commit that gives the bottom side its own engine at step 20, B scaled down to 512x512 on 2 threads in a cgroup of 3200 MiB passed the job's memory check, and the kernel killed the run: its failure line, and the stop line of a SIGTERM that followed, named the memory limit as the cause with the kernel's counters readable and as a possible cause with them unreadable. The 4096x4096 commands were run in the same shell after block A and after block B, and estimated and submitted the job of the default `WORK_DIR` with none of their settings.

Blocks C and D were followed on 9 December 2026 in a Docker container (Ubuntu 24.04, GCC 13.3, 14 cores, no SLURM, no module command), with the script of `cluster-run-1` and `FORK_COMMIT=cluster-run-2` as written, one block after the other in one shell: `estimate` with the settings as written (C: 30 runs per case, 1.7 h, at least 2.5 h of time limit; D: 6 runs, 2.4 h, at least 3.6 h, 76 core-hours), then the block scaled down (C: `NX=64 NZ=64 STEPS=300 THREADS="2 4" REPS=2`; D: `NX=128 NZ=128 STEPS=300 THREADS=4 REPS=2`), with `check` in place of `submit-check` and `job` in place of `submit`. Both checks passed, both jobs ended with `STATUS: complete; no failures`, the reports had one `bound` and one `interleave` row per case and thread count, and `pack` wrote both archives. The container's kernel has no NUMA support, so for these two runs a stand-in `numactl` on the `PATH` ran the program without a memory policy. With the real `numactl` there, every `interleave` run fails ("This system does not support NUMA policy") and the report lists it as a failure: the script checks only that `numactl` is installed. Jed's nodes have NUMA, and the default job ran its `interleave` rows there.

## When something fails

Each failure is one line in `report.txt` with the log to look at. Usual causes: a module name that differs from the defaults, no internet access during `prepare` (run it on a login node), a `FORK_COMMIT` without the cases, a run killed by the time limit (resubmit; finished runs are kept) or by the memory limit (fewer grid points or more cores).
