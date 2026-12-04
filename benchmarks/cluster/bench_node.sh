#!/bin/bash -l
# Measure upstream cRacklet (64520a3) against cracklet-fast on one cluster node.
#
# usage: bench_node.sh MODE
#
#   prepare       clone the codes (on a login node: compute nodes may have no
#                 internet access, and login nodes are too small to build on)
#   estimate      print the expected run time, memory and core-hours of both jobs
#   submit-check  submit the check below as a short SLURM job
#   submit        submit the full job (build, check, then the measurements)
#   pack          put the report, logs, results (without field dumps) and the
#                 scheduler's view of the jobs into one archive to send back
#   build         build the codes here and now, from scratch
#   check         here and now: build if needed, tools, a smoke run of each
#                 code and the field comparison with upstream
#   job           here and now: check, then the measurements
#
# Everything is written under WORK_DIR. The summary is WORK_DIR/report.txt.
# See README.md next to this script. Every setting below can also be given in
# the environment, for example: NX=2048 NZ=2048 bash bench_node.sh submit
#
# shellcheck disable=SC2317  # functions called from traps

# --------------------------------------------------------------------------
# Site settings. The defaults are for Jed (EPFL SCITAS), taken from its public
# documentation in December 2026; README.md says which were checked where.
# --------------------------------------------------------------------------
# Directory for clones, builds, results and the report. On Jed $SCRATCH is
# /scratch/<user>: no quota, but files older than 30 days are deleted.
: "${WORK_DIR:=${SCRATCH:-$HOME}/cracklet-bench}"
# Modules to load before building and running, in this order (none if empty,
# or if there is no module command). A name with * is matched against
# "module -t avail" and the last match is loaded: fftw/*-openmp is the
# OpenMP build of FFTW, which upstream links. GCC 13.2.0 is the compiler of
# Jed's current stack. Check the names with: module spider <name>
: "${MODULES=gcc/13.2.0 cmake fftw/*-openmp gsl python py-numpy}"
# 1: run "module purge" before loading MODULES.
: "${MODULE_PURGE:=1}"
# SLURM partition and QOS of the full job. Jed: one-node jobs of up to 72
# cores go to partition standard with QOS serial (7 days at most).
: "${PARTITION:=standard}"
: "${QOS:=serial}"
# SLURM account (sbatch --account) to charge. The scheduler takes a job
# without it and charges your default account; set it to choose.
: "${ACCOUNT:=}"
# Wall time limit of the full job (HH:MM:SS or D-HH:MM:SS). submit refuses a
# limit below 1.5 times the estimate (bash bench_node.sh estimate).
: "${TIME_LIMIT:=12:00:00}"
# Memory per requested core in MiB (sbatch --mem-per-cpu), for example 6000.
# Empty: no memory option, so every core gets the partition's default, which
# on Jed is also the most a core may have.
: "${MEM_PER_CPU:=}"
# 1: the full job asks for the whole node (sbatch --exclusive), so that no
# other job shares its memory bandwidth and caches during the timings.
: "${EXCLUSIVE:=1}"
# QOS, cores and time limit of the check job. Jed's debug QOS allows at most
# 18 cores, 2 hours and one job at a time, and is free of charge.
: "${CHECK_QOS:=debug}"
: "${CHECK_CPUS:=16}"
: "${CHECK_TIME:=00:45:00}"
# Threads of the smoke runs in the check (at most the cores available).
: "${CHECK_THREADS:=16}"
# Extra CMake arguments for all builds, e.g. "-DCMAKE_CXX_COMPILER=g++".
: "${CMAKE_ARGS:=}"
# Parallel build jobs; empty means one per usable core.
: "${BUILD_JOBS:=}"
# How much longer a run takes on the cluster's cores than on the reference
# machine of the estimate (a 16-core AMD EPYC Milan). 1.3 is an assumption
# from a 4-core Intel Ice Lake cloud machine, where upstream and the fork ran
# up to 1.3 times longer. estimate replaces it with a measured value once a
# job has timed upstream at 16 threads in this WORK_DIR.
: "${CPU_FACTOR:=1.3}"
# 1: submit even when a check before submission fails (memory or time limit
# below what the estimate needs, a cracklet job already queued), and let the
# job measure when it may use less memory than the estimate.
: "${FORCE:=0}"
# Commands put in front of builds, of timed runs and of untimed runs (field
# dumps, smoke runs, comparisons). Empty on a cluster node that is yours
# alone; on a shared machine a lock, for example "flock /path/to/lock".
: "${BUILD_WRAPPER:=}"
: "${TIMING_WRAPPER:=}"
: "${UNTIMED_WRAPPER:=}"

# --------------------------------------------------------------------------
# What to measure
# --------------------------------------------------------------------------
: "${UPSTREAM_URL:=https://gitlab.com/cracklet/cracklet.git}"
: "${UPSTREAM_COMMIT:=64520a3cec59c8c3db0bd5d5636395d969005c71}"
: "${FORK_URL:=https://github.com/thomas0903/cracklet-fast.git}"
# Tag, commit or branch of cracklet-fast; it must contain benchmarks/cases/mode2_*.cc.
# The tag cluster-run-1 marks the commit this script was written for.
: "${FORK_COMMIT:=cluster-run-1}"
# A second commit of cracklet-fast, to time against FORK_COMMIT in the same job
# on the same node (needs UPSTREAM_VARIANTS=none). Empty: none.
: "${FORK2_COMMIT:=}"
# Thread counts, one run each (OMP_NUM_THREADS); the job asks for the largest.
: "${THREADS:=16 32 64}"
# Benchmark cases (see benchmarks/README.md): the 3D production cases.
: "${CASES:=mode2_slip_weakening_3d mode2_rate_state_3d}"
# Grid (powers of two) and number of time steps.
: "${NX:=1024}"
: "${NZ:=1024}"
: "${STEPS:=1000}"
# Repetitions of every timed run.
: "${REPS:=1}"
# Variants, one row each in the report. Every timed run with N threads is
# confined to the first N cores of the job, so that the variants differ only
# in what they name:
#   site         OMP_PROC_BIND and OMP_PLACES as the site sets them (as they
#                were when this script started)
#   bound        OMP_PROC_BIND=close OMP_PLACES=cores: one thread per core
#   interleave   bound, and memory interleaved over all NUMA nodes with
#                numactl --interleave=all (skipped if numactl is missing)
#   nohugepages  bound, with CRACKLET_HUGE_PAGES=0, which turns off the fork's
#                transparent huge page hint (no effect on builds without the switch)
# Each fork variant is compared with the upstream variant of the same binding.
# UPSTREAM_VARIANTS=none times cracklet-fast only (upstream still runs in the
# check, as the reference of the smoke fields).
: "${UPSTREAM_VARIANTS:=site bound}"
: "${FORK_VARIANTS:=site bound interleave nohugepages}"
# Peak memory of cracklet-fast in KiB per grid point, for the estimate and the
# memory checks of every case; give the largest of the commits measured.
# Empty: as measured on main at 1024x1024, 8.9 for rate and state (one
# convolution engine) and 16.5 for slip weakening (two engines).
: "${FORK_KIB_PER_POINT:=}"
# 1: each code makes one untimed run per case at the largest thread count that
# writes the final fields, and the fields are compared. 0: no such runs and no
# field comparison (the check still compares the smoke fields).
: "${FIELD_DUMPS:=1}"
# Speedup a row needs to meet the project's target (reported, not a failure).
: "${MIN_SPEEDUP:=10}"
# Seconds before a single run is killed.
: "${RUN_TIMEOUT:=43200}"

set -uo pipefail

MODE=${1:-}
# This file. A job runs the copy that submit keeps in WORK_DIR (the scheduler
# runs a copy of its own, so submit passes the path on), so that the timed
# runs, which start this file again (confine below), do not depend on the
# downloaded file staying where it was.
SCRIPT=${BENCH_NODE_SCRIPT:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/$(basename "${BASH_SOURCE[0]}")}
SCRIPT_Q=$(printf %q "$SCRIPT")  # for commands printed to be pasted

# Internal: run.py puts "bash bench_node.sh confine" in front of every timed
# run. It runs the rest of the command line on the first OMP_NUM_THREADS
# cores this process may use, the cores where bound threads go.
if [ "$MODE" = confine ]; then
  shift
  cores=$(python3 -c 'import os, sys; c = sorted(os.sched_getaffinity(0)); print(",".join(map(str, c[:int(sys.argv[1])])))' \
    "${OMP_NUM_THREADS:-1}") || exit 1
  exec taskset -c "$cores" "$@"
fi

BASELINE=$WORK_DIR/baseline    # upstream clone and builds (build_baseline.sh layout)
FORK=$WORK_DIR/fork            # cracklet-fast clone
FORK_BUILD=$WORK_DIR/fork-build
FORK2=$WORK_DIR/fork2          # clone of FORK2_COMMIT, if set
FORK2_BUILD=$WORK_DIR/fork2-build
BUILD_STAMP=$WORK_DIR/build-stamp.txt  # what the current builds were made from
CHECK_DIR=$WORK_DIR/check      # smoke runs of the check
LOGS=$WORK_DIR/logs
FAILURES=$WORK_DIR/failures.txt  # every failure of every invocation, never emptied
NOTES=$WORK_DIR/notes.txt      # notes of the last invocation
REPORT=$WORK_DIR/report.txt
RESULTS=""                     # set by the job: one directory per fork commit, grid and core count
JOB_STATE=""                   # "complete" once the job has made every run
STEP=""                        # what the job is doing, for the message when it stops
CHILD=""                       # the long command the script is waiting for
RUN_LOG="" RUN_LOG_OFFSET=0 RUN_LABEL=""  # the run.py log being written, see record_failed_runs
OOM_SEEN=""                    # out-of-memory kills counted at the start or the last failure line, see memory_cause
# This invocation, as run.py's session name and as the tag of its failure lines.
# Runs timed in different jobs or on different nodes never share a session.
if [ -n "${SLURM_JOB_ID:-}" ]; then
  SESSION="slurm-job-$SLURM_JOB_ID"
else
  SESSION="local-$(date -u '+%Y%m%dT%H%M%SZ')-$$"
fi

# The binding variables as the site set them, restored by the site variant.
SITE_BIND_SET=${OMP_PROC_BIND+1}; SITE_BIND=${OMP_PROC_BIND-}
SITE_PLACES_SET=${OMP_PLACES+1}; SITE_PLACES=${OMP_PLACES-}

say() { echo "[$(date '+%F %T')] $*" | tee -a "$LOGS/bench_node.log"; }
# The command put in front of every timed run: confine it to its cores.
confine_prefix() { echo "bash $SCRIPT_Q confine"; }
# One line per failure (a crash, a missing run, an error, a stop), kept for the
# report; the job goes on. Failures during the measurements are also kept in
# the results directory, so that a job that continues it reports the failures
# of the jobs before it.
failed() {
  local line
  line="[$SESSION $MODE] $*"
  say "FAILED: $*"
  echo "$line" >> "$FAILURES"
  [ -n "$RESULTS" ] && echo "$line" >> "$RESULTS/failures.txt"
}
die() { failed "$*"; JOB_STATE="stopped by an error"; exit 1; }
# Something the reader should know that is not a failure, such as a skipped variant.
note() { say "NOTE: $*"; echo "$*" >> "$NOTES"; }
# run WRAPPER_VARIABLE_CONTENT CMD...: CMD behind the wrapper (word-split on purpose)
run() { local wrapper=$1; shift; ${wrapper:+$wrapper} "$@"; }
# run_long LOG WRAPPER CMD...: CMD behind the wrapper, output appended to LOG,
# in a process group of its own and in the background while the script waits,
# so that a signal (time limit, scancel, Ctrl-C) is handled at once and stops
# CMD with everything it started.
run_long() {
  local log=$1 wrapper=$2 status
  shift 2
  # shellcheck disable=SC2086  # the wrapper is word-split on purpose
  setsid $wrapper "$@" >> "$log" 2>&1 &
  CHILD=$!
  wait "$CHILD"
  status=$?
  CHILD=""
  return "$status"
}
max_threads() { local m=0 t; for t in $THREADS; do [ "$t" -gt "$m" ] && m=$t; done; echo "$m"; }
# The thread count of the field dump runs for run.py: the largest, or none (FIELD_DUMPS=0).
dump_threads() { if [ "$FIELD_DUMPS" = 1 ]; then max_threads; else echo none; fi; }
comma() { echo "$*" | tr ' ' ','; }
usable_cpus() { python3 -c 'import os; print(len(os.sched_getaffinity(0)))' 2> /dev/null || getconf _NPROCESSORS_ONLN; }

setup_dirs() { mkdir -p "$WORK_DIR" "$LOGS" && touch "$FAILURES" "$NOTES"; }

# Stop on a variant, combination or number this script cannot use, before
# anything is cloned, built or submitted.
check_settings() {
  local v
  for v in $FORK_VARIANTS; do
    case $v in site|bound|interleave|nohugepages) ;;
      *) die "FORK_VARIANTS: unknown variant $v (use site, bound, interleave or nohugepages)" ;;
    esac
  done
  if [ "$UPSTREAM_VARIANTS" != none ]; then
    for v in $UPSTREAM_VARIANTS; do
      case $v in site|bound|interleave|nohugepages) ;;
        *) die "UPSTREAM_VARIANTS: unknown variant $v (use site, bound, interleave or nohugepages, or none alone for no upstream runs)" ;;
      esac
    done
  fi
  if [ -n "$FORK2_COMMIT" ] && [ "$UPSTREAM_VARIANTS" != none ]; then
    die "FORK2_COMMIT=$FORK2_COMMIT needs UPSTREAM_VARIANTS=none: a job times either upstream against cracklet-fast or two commits of cracklet-fast"
  fi
  case $FIELD_DUMPS in 0|1) ;; *) die "FIELD_DUMPS=$FIELD_DUMPS: use 1 (field dumps and their comparison) or 0 (none)" ;; esac
  [ -n "$FORK_KIB_PER_POINT" ] && check_fork_kib
  return 0
}

# FORK_KIB_PER_POINT: a number in the range of what the codes need, and below
# what main needs (8.9 KiB with rate and state, 16.5 with slip weakening) only
# where another commit can need less: not with slip weakening, which keeps two
# convolution engines with every commit, and not with FORK2_COMMIT, where it
# must cover main too.
check_fork_kib() {
  local kib=$FORK_KIB_PER_POINT
  if ! [[ $kib =~ ^[0-9]*\.?[0-9]+$ ]] || ! awk -v v="$kib" 'BEGIN { exit !(v >= 5 && v <= 30) }'; then
    die "FORK_KIB_PER_POINT=$kib: give KiB per grid point between 5 and 30 (main needs 8.9 with rate and state, 16.5 with slip weakening), or leave it empty"
  fi
  if awk -v v="$kib" 'BEGIN { exit !(v < 16.5) }'; then
    case " $CASES " in *" mode2_slip_weakening_3d "*)
      die "FORK_KIB_PER_POINT=$kib is below the 16.5 KiB per grid point that slip weakening needs with every commit: set CASES=mode2_rate_state_3d, or leave FORK_KIB_PER_POINT empty" ;;
    esac
  fi
  if [ -n "$FORK2_COMMIT" ] && awk -v v="$kib" 'BEGIN { exit !(v < 8.9) }'; then
    die "FORK_KIB_PER_POINT=$kib is below the 8.9 KiB per grid point of main with rate and state, and with FORK2_COMMIT it must cover both commits: give at least 8.9, or leave it empty"
  fi
}

# --------------------------------------------------------------------------
# Modules
# --------------------------------------------------------------------------
# The newest module matching a name with *, e.g. fftw/*-openmp. MPI builds
# (names with "mpi") are left out unless the pattern asks for them.
resolve_module() {
  local pattern=$1 name best=""
  case $pattern in *"*"*) ;; *) echo "$pattern"; return 0 ;; esac
  # "module -t avail" lists one module per line on standard error.
  while read -r name; do
    case $pattern:$name in *mpi*:*) ;; *:*mpi*) continue ;; esac
    # shellcheck disable=SC2053  # the pattern is meant to match as a glob
    [[ $name == $pattern ]] && best=$name
  done < <(module -t avail "${pattern%%/*}" 2>&1 | sed 's/(default)$//' | sort -V)
  [ -n "$best" ] && echo "$best"
}

load_modules() {
  [ -z "$MODULES" ] && return 0
  if ! type module > /dev/null 2>&1; then
    note "no module command here; using the compilers and libraries on PATH"
    return 0
  fi
  STEP="loading modules"
  [ "$MODULE_PURGE" = 1 ] && module purge
  local entry m log
  for entry in $MODULES; do
    m=$(resolve_module "$entry") || true
    [ -n "$m" ] || die "no module matches $entry (try: module spider ${entry%%/*})"
    log=$LOGS/module-${m//\//_}.log
    if ! module load "$m" > "$log" 2>&1; then
      die "module load $m failed: $(tr '\n' ' ' < "$log" | cut -c1-300) (try: module spider ${m%%/*})"
    fi
    say "module load $m"
  done
  STEP=""
}

# --------------------------------------------------------------------------
# SLURM
# --------------------------------------------------------------------------
# This user's cracklet jobs that are queued or running, one per line.
active_jobs() {
  command -v squeue > /dev/null || return 0
  squeue -h -u "${USER:-$(id -un)}" -o "%i %j %T" 2> /dev/null | grep -E "^[^ ]+ cracklet-(check|job) "
}

# The default memory per core of PARTITION in MiB (DefMemPerCPU), from the
# partition or else the cluster configuration; empty when it cannot be read.
default_mem_per_core() {
  local value
  value=$(scontrol show partition "$PARTITION" 2> /dev/null | tr ' ' '\n' | sed -n 's/^DefMemPerCPU=//p' | head -1)
  case $value in ""|0|UNLIMITED)
    value=$(scontrol show config 2> /dev/null | sed -n 's/^DefMemPerCPU *= *//p' | head -1) ;;
  esac
  value=${value%M}
  case $value in ""|0|*[!0-9]*) ;; *) echo "$value" ;; esac
}

# The memory this process may use in MiB: the smallest of the node's memory,
# the cgroup limits on the way up from this process's cgroup, and SLURM's
# allocation. Prints the value, then where each number came from.
memory_limit_mib() {
  python3 << 'EOF'
import os
from pathlib import Path
limits = []
meminfo = Path("/proc/meminfo")
if meminfo.exists():
    for line in meminfo.read_text().splitlines():
        if line.startswith("MemTotal:"):
            limits.append((int(line.split()[1]) // 1024, "memory of the node"))
for line in Path("/proc/self/cgroup").read_text().splitlines() if Path("/proc/self/cgroup").exists() else []:
    _, controllers, path = line.split(":", 2)
    if controllers == "":  # cgroup v2
        root, name = Path("/sys/fs/cgroup"), "memory.max"
    elif "memory" in controllers.split(","):  # cgroup v1
        root, name = Path("/sys/fs/cgroup/memory"), "memory.limit_in_bytes"
    else:
        continue
    d = root / path.lstrip("/")
    while True:
        f = d / name
        if f.exists():
            v = f.read_text().strip()
            if v.isdigit() and int(v) < 2**60:
                limits.append((int(v) // 2**20, f"cgroup limit {f}"))
        if d == root or root not in d.parents:
            break
        d = d.parent
env = os.environ
if env.get("SLURM_MEM_PER_NODE", "").isdigit():
    limits.append((int(env["SLURM_MEM_PER_NODE"]), "SLURM_MEM_PER_NODE"))
elif env.get("SLURM_MEM_PER_CPU", "").isdigit() and env.get("SLURM_CPUS_ON_NODE", "").isdigit():
    limits.append((int(env["SLURM_MEM_PER_CPU"]) * int(env["SLURM_CPUS_ON_NODE"]),
                   "SLURM_MEM_PER_CPU x SLURM_CPUS_ON_NODE"))
if not limits:
    print("")
else:
    print(min(limits)[0])
    for v, source in limits:
        print(f"  {v} MiB: {source}")
EOF
}

# Processes the kernel killed for lack of memory in this script's cgroup so
# far: oom_kill in memory.events (cgroup v2) or memory.oom_control (cgroup v1);
# empty when neither can be read.
oom_kills() {
  local path
  path=$(sed -n 's/^0:://p' /proc/self/cgroup 2> /dev/null)
  if [ -n "$path" ] && [ -r "/sys/fs/cgroup$path/memory.events" ]; then
    sed -n 's/^oom_kill //p' "/sys/fs/cgroup$path/memory.events"
    return
  fi
  path=$(sed -n 's/^[0-9]*:\([^:]*,\)\{0,1\}memory\(,[^:]*\)\{0,1\}:\(.*\)$/\3/p' /proc/self/cgroup 2> /dev/null)
  [ -n "$path" ] && sed -n 's/^oom_kill //p' "/sys/fs/cgroup/memory$path/memory.oom_control" 2> /dev/null
}

# Processes the kernel killed for lack of memory since OOM_SEEN was counted,
# that is since the job started or since the last failure line that named
# them; empty when the kernel does not tell.
oom_kills_new() {
  local now
  now=$(oom_kills)
  [ -n "$now" ] && [ -n "$OOM_SEEN" ] && echo $((now - OOM_SEEN))
}

# Whether the job may be sized for one convolution engine where a run takes
# two: rate and state without upstream runs (which, when present, need more
# than two engines and size the job), with the estimate's 8.9 KiB per grid
# point or a FORK_KIB_PER_POINT below the 16.5 of two engines.
sized_for_one_engine() {
  [ "$UPSTREAM_VARIANTS" = none ] || return 1
  case " $CASES " in *" mode2_rate_state_3d "*) ;; *) return 1 ;; esac
  [ -z "$FORK_KIB_PER_POINT" ] || awk -v v="$FORK_KIB_PER_POINT" 'BEGIN { exit !(v < 16.5) }'
}

# memory_cause KILLS: what a failed run or a stop may owe to the memory limit,
# for its failure line, with KILLS from oom_kills_new. When the kernel does
# not tell (KILLS empty) and the memory estimate may be too low
# (FORK_KIB_PER_POINT set, or a job sized for one engine), the memory limit
# is named as a possible cause.
memory_cause() {
  local advice="more cores in THREADS or a smaller grid"
  sized_for_one_engine && advice="more cores in THREADS, a smaller grid, or FORK_KIB_PER_POINT=16.5 if the run took a second convolution engine"
  if [ "${1:-0}" -gt 0 ]; then
    echo "; the kernel killed $1 process(es) of this job for lack of memory: the runs need more memory than the job has ($advice), and a resubmission with the same settings fails again"
  elif [ -z "$1" ] && [ -n "$FORK_KIB_PER_POINT" ]; then
    echo "; with FORK_KIB_PER_POINT=$FORK_KIB_PER_POINT the cause may also be the memory limit (sacct then shows OUT_OF_MEMORY), which a resubmission does not cure ($advice)"
  elif [ -z "$1" ] && sized_for_one_engine; then
    echo "; the job is sized for rate and state with one convolution engine (8.9 KiB per grid point), so the cause may also be the memory limit, reached if the run took a second engine (sacct then shows OUT_OF_MEMORY), which a resubmission does not cure (more cores in THREADS, a smaller grid, or FORK_KIB_PER_POINT=16.5)"
  fi
}

# Cores a job of CPUS cores is billed for: the whole node with EXCLUSIVE=1
# (its core count from sinfo, empty if sinfo cannot tell), CPUS otherwise.
billed_cores() {
  if [ "$EXCLUSIVE" = 1 ]; then
    sinfo -h -p "$PARTITION" -o %c 2> /dev/null | tr -dc '0-9\n' | sort -n | tail -1
  else
    echo "$1"
  fi
}

# --------------------------------------------------------------------------
# fetch_fork DIR COMMIT: clone cracklet-fast into DIR (once) and check out COMMIT.
fetch_fork() {
  local dir=$1 commit=$2
  say "fetching cracklet-fast $commit from $FORK_URL"
  if [ ! -d "$dir/.git" ]; then
    git clone --quiet "$FORK_URL" "$dir" || die "git clone $FORK_URL (no internet access here?)"
  fi
  git -C "$dir" fetch --quiet --tags origin || failed "git fetch in $dir"
  git -C "$dir" checkout --quiet --detach "origin/$commit" 2> /dev/null \
    || git -C "$dir" checkout --quiet --detach "$commit" || die "no commit $commit in $FORK_URL"
  say "cracklet-fast $commit is $(git -C "$dir" rev-parse HEAD)"
  [ -f "$dir/benchmarks/cases/mode2_rate_state.cc" ] || die "$commit has no benchmarks/cases/mode2_rate_state.cc"
}

# The commit NAME stands for in the clone DIR, without network: the branch
# origin/NAME as prepare last fetched it, else a tag or commit; empty if none.
resolve_in_clone() {
  git -C "$1" rev-parse --verify -q "origin/$2^{commit}" 2> /dev/null || git -C "$1" rev-parse --verify -q "$2^{commit}" 2> /dev/null
}

# Each clone is at the commit its setting names (a failed prepare, or settings
# changed since, would build and time one commit under the name of another),
# and the two commits of cracklet-fast differ. A missing clone is left to the
# callers, which say to run prepare.
check_clones() {
  local name dir commit head want heads=()
  for name in FORK_COMMIT ${FORK2_COMMIT:+FORK2_COMMIT}; do
    commit=${!name} dir=$FORK
    [ "$name" = FORK2_COMMIT ] && dir=$FORK2
    [ -d "$dir/.git" ] || continue
    head=$(git -C "$dir" rev-parse HEAD)
    want=$(resolve_in_clone "$dir" "$commit")
    [ -n "$want" ] || die "$name=$commit is no commit, tag or branch of the clone in $dir: check the name, then run bash $SCRIPT_Q prepare"
    [ "$head" = "$want" ] || die "the clone in $dir is at $head, not at $name=$commit ($want): run bash $SCRIPT_Q prepare with the same settings"
    heads+=("$head")
  done
  if [ "${#heads[@]}" = 2 ] && [ "${heads[0]}" = "${heads[1]}" ]; then
    die "FORK_COMMIT=$FORK_COMMIT and FORK2_COMMIT=$FORK2_COMMIT are the same commit (${heads[0]}); a setting left over from another job in this shell? Start that job's block again, which unsets the others"
  fi
}

prepare() {
  command -v git > /dev/null || die "git not found"
  local jobs
  jobs=$(active_jobs)
  if [ -n "$jobs" ] && [ "$FORCE" != 1 ]; then
    die "a cracklet job is queued or running ($(echo "$jobs" | tr '\n' ' ')); prepare would change the sources it builds and measures. Wait until it ends, or stop it with scancel"
  fi
  fetch_fork "$FORK" "$FORK_COMMIT"
  [ -n "$FORK2_COMMIT" ] && fetch_fork "$FORK2" "$FORK2_COMMIT"
  check_clones

  say "fetching upstream $UPSTREAM_COMMIT from $UPSTREAM_URL"
  mkdir -p "$BASELINE"
  if [ ! -d "$BASELINE/cracklet/.git" ]; then
    git clone --quiet "$UPSTREAM_URL" "$BASELINE/cracklet" || die "git clone $UPSTREAM_URL (no internet access here?)"
  fi
  git -C "$BASELINE/cracklet" cat-file -e "$UPSTREAM_COMMIT^{commit}" 2> /dev/null \
    || git -C "$BASELINE/cracklet" fetch --quiet origin || die "git fetch of upstream"
  git -C "$BASELINE/cracklet" checkout --quiet --detach "$UPSTREAM_COMMIT" || die "no commit $UPSTREAM_COMMIT upstream"
  say "sources ready; the builds run in the job. Next: bash $SCRIPT_Q estimate, bash $SCRIPT_Q submit-check, then bash $SCRIPT_Q submit"
}

# --------------------------------------------------------------------------
# Builds
# --------------------------------------------------------------------------
# The CMake generator of both builds: Ninja when it is installed, as
# build_baseline.sh chooses for upstream, otherwise Unix Makefiles.
generator() {
  if command -v ninja > /dev/null; then echo Ninja
  elif command -v make > /dev/null; then echo "Unix Makefiles"
  fi
}

# Everything the builds depend on besides the files of the two commits. When
# any of it differs from the stamp of the last build, check and job build
# both codes again from scratch, so that the binaries always match the commit
# that run.py and the report name.
build_inputs() {
  local cxx=${CXX:-c++} fc=${FC:-gfortran}
  echo "upstream $(git -C "$BASELINE/cracklet" rev-parse HEAD 2> /dev/null)"
  echo "cracklet-fast $(git -C "$FORK" rev-parse HEAD 2> /dev/null)"
  echo "cracklet-fast local changes $(git -C "$FORK" diff HEAD 2> /dev/null | cksum)"
  if [ -n "$FORK2_COMMIT" ]; then
    echo "cracklet-fast second commit $(git -C "$FORK2" rev-parse HEAD 2> /dev/null)"
    echo "cracklet-fast second commit local changes $(git -C "$FORK2" diff HEAD 2> /dev/null | cksum)"
  fi
  echo "generator $(generator)"
  echo "cmake arguments $CMAKE_ARGS"
  echo "cmake $(command -v cmake) $(cmake --version 2> /dev/null | head -1)"
  echo "c++ compiler $(command -v "$cxx") $("$cxx" --version 2> /dev/null | head -1)"
  echo "fortran compiler $(command -v "$fc") $("$fc" --version 2> /dev/null | head -1)"
  echo "modules ${LOADEDMODULES:-none}"
}

builds_current() {
  [ -x "$BASELINE/bench-build/cases/bench_mode2_rate_state" ] && [ -x "$FORK_BUILD/benchmarks/cases/bench_mode2_rate_state" ] \
    && { [ -z "$FORK2_COMMIT" ] || [ -x "$FORK2_BUILD/benchmarks/cases/bench_mode2_rate_state" ]; } \
    && [ -f "$BUILD_STAMP" ] && [ "$(build_inputs)" = "$(cat "$BUILD_STAMP")" ]
}

# The commit the fork's binaries were built from (empty before the first build).
built_fork_commit() { sed -n 's/^cracklet-fast \([0-9a-f]\{40\}\)$/\1/p' "$BUILD_STAMP" 2> /dev/null; }
# The same for the second commit (empty when FORK2_COMMIT was not built).
built_fork2_commit() { sed -n 's/^cracklet-fast second commit \([0-9a-f]\{40\}\)$/\1/p' "$BUILD_STAMP" 2> /dev/null; }

# The build directory of upstream, fork (FORK_COMMIT) or fork2 (FORK2_COMMIT).
side_build() {
  case $1 in
    upstream) echo "$BASELINE/bench-build" ;;
    fork) echo "$FORK_BUILD" ;;
    fork2) echo "$FORK2_BUILD" ;;
  esac
}

# build_fork SOURCE BUILD LOG NAME: build cracklet-fast with the cases, from
# scratch. Called from build, whose gen, jobs and cmake_args it uses.
build_fork() {
  local src=$1 dir=$2 log=$3 name=$4
  : > "$log"
  { run_long "$log" "$BUILD_WRAPPER" cmake -S "$src" -B "$dir" -G "$gen" ${cmake_args[@]+"${cmake_args[@]}"} \
      -DCMAKE_BUILD_TYPE=Release -DCRACKLET_MULTI_THREADED=ON -DCRACKLET_BENCHMARKS=ON -DCRACKLET_EXAMPLES=OFF \
      -DCRACKLET_TESTS=OFF -DCRACKLET_PYTHON_INTERFACE=OFF &&
    run_long "$log" "$BUILD_WRAPPER" cmake --build "$dir" -j "$jobs"; } \
    || die "$name build failed, see $log"
}

# Build both codes with the cases, from scratch. Needs the clones of prepare, no network.
build() {
  local jobs=${BUILD_JOBS:-$(usable_cpus)} start gen cmake_args
  { [ -d "$FORK/.git" ] && [ -d "$BASELINE/cracklet/.git" ]; } || die "no sources in $WORK_DIR: run prepare first (on a login node)"
  [ -z "$FORK2_COMMIT" ] || [ -d "$FORK2/.git" ] || die "no clone of FORK2_COMMIT in $FORK2: run prepare first (on a login node)"
  gen=$(generator)
  [ -n "$gen" ] || die "neither ninja nor make found: load a module that provides one, or install one"
  read -r -a cmake_args <<< "$CMAKE_ARGS"
  rm -f "$BUILD_STAMP"
  rm -rf "$BASELINE/cracklet/build" "$BASELINE/bench-build" "$FORK_BUILD" "$FORK2_BUILD"

  start=$(date +%s)
  STEP="building upstream"
  say "building upstream $UPSTREAM_COMMIT and the cases against it ($gen, $jobs jobs, log: $LOGS/build-upstream.log)"
  : > "$LOGS/build-upstream.log"
  # build_baseline.sh passes -G Ninja itself when ninja is installed; otherwise
  # CMAKE_GENERATOR names the generator chosen here.
  if ! run_long "$LOGS/build-upstream.log" "$BUILD_WRAPPER" env UPSTREAM_URL="$UPSTREAM_URL" CMAKE_ARGS="$CMAKE_ARGS" \
      CMAKE_GENERATOR="$gen" bash "$FORK/benchmarks/build_baseline.sh" "$BASELINE" "$jobs"; then
    if grep -q "FFTW_OPENMP_LIBRARY-NOTFOUND\|FFTW_OPENMP_LIBRARY.*NOTFOUND" "$LOGS/build-upstream.log"; then
      die "upstream needs FFTW's OpenMP library (libfftw3_omp), which CMake did not find: load the OpenMP build of FFTW (on Jed fftw/<version>-openmp, see module spider fftw) and run again"
    fi
    die "upstream build failed, see $LOGS/build-upstream.log"
  fi
  [ "$(git -C "$BASELINE/cracklet" rev-parse HEAD)" = "$UPSTREAM_COMMIT" ] || die "upstream clone is not at $UPSTREAM_COMMIT"
  say "upstream built in $(( $(date +%s) - start )) s"

  start=$(date +%s)
  STEP="building cracklet-fast"
  say "building cracklet-fast $(git -C "$FORK" rev-parse HEAD) with the benchmark cases ($gen, $jobs jobs, log: $LOGS/build-fork.log)"
  build_fork "$FORK" "$FORK_BUILD" "$LOGS/build-fork.log" cracklet-fast
  say "cracklet-fast built in $(( $(date +%s) - start )) s"
  if [ -n "$FORK2_COMMIT" ]; then
    start=$(date +%s)
    STEP="building the second commit of cracklet-fast"
    say "building cracklet-fast $(git -C "$FORK2" rev-parse HEAD) (FORK2_COMMIT) with the benchmark cases (log: $LOGS/build-fork2.log)"
    build_fork "$FORK2" "$FORK2_BUILD" "$LOGS/build-fork2.log" "second commit of cracklet-fast (FORK2_COMMIT)"
    say "second commit of cracklet-fast built in $(( $(date +%s) - start )) s"
  fi
  build_inputs > "$BUILD_STAMP"
  STEP=""
}

# Build unless the builds match the sources and settings of this invocation.
ensure_builds() {
  if builds_current; then
    say "builds match the sources and settings (see $BUILD_STAMP); not rebuilding"
  else
    [ -f "$BUILD_STAMP" ] && say "sources or settings changed since the last build; building both codes again"
    build
  fi
}

# --------------------------------------------------------------------------
# estimate                         print the estimate for both jobs
# estimate MEM_GIB [HOURS [CORES]] also exit 3 if the runs need more than
#                                  MEM_GIB, 4 if HOURS is less than 1.5 times
#                                  the estimated wall time (CORES: cores
#                                  billed, for the cost line)
estimate() {
  local hours
  hours=$(limit_hours "$TIME_LIMIT") || return 2
  python3 - "$NX" "$NZ" "$STEPS" "$CASES" "$THREADS" "$UPSTREAM_VARIANTS" "$FORK_VARIANTS" "$REPS" \
    "$CHECK_CPUS" "$CHECK_QOS" "$CHECK_TIME" "$TIME_LIMIT" "$hours" "$CPU_FACTOR" \
    "$WORK_DIR/results" "$FORK2_COMMIT" "$FORK_KIB_PER_POINT" "$FIELD_DUMPS" "$@" << 'EOF'
import json, sys
from pathlib import Path
nx, nz, steps = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
cases, threads = sys.argv[4].split(), sys.argv[5].split()
up_variants, fork_variants, reps = sys.argv[6].split(), sys.argv[7].split(), int(sys.argv[8])
check_cpus, check_qos, check_time, time_limit = sys.argv[9:13]
limit_h, cpu_factor, results = float(sys.argv[13]), float(sys.argv[14]), Path(sys.argv[15])
fork2, fork_kib = sys.argv[16], float(sys.argv[17]) if sys.argv[17] else None
dumps = int(sys.argv[18])  # field dump runs: 1 per code and case, or none
upstream = up_variants != ["none"]
extra = sys.argv[19:] + [""] * 3
mem_limit = float(extra[0]) if extra[0] else None
hours_limit = float(extra[1]) if extra[1] else None
billed = int(extra[2]) if extra[2] else None
TIME_MARGIN = 1.5  # the time limit must be this many times the estimate
MEMORY_MARGIN = 1.1

def fill_sum(n):
    """Sum over the steps of how full the convolution histories are (tcut 100,
    beta 0.2: about 1 - 80/t at step t, independent of the grid)."""
    return sum(t / 318 if t < 159 else 1 - 79.6 / t for t in range(1, n + 1))

# Whole-run seconds at 16 threads on the reference machine (16-core AMD EPYC
# Milan, GCC 13.3). Upstream: per grid point, C0 per step plus C1 per step
# weighted by how full the histories are; this fits its six 16-thread rows in
# benchmarks/results/upstream-*.json (256x256 1000 steps, 512x512 500,
# 1024x1024 400) within 0.4%. cracklet-fast: per point and step, the largest
# value of its 16-thread rows in the final run of 4 December 2026 (1024x1024,
# 400 steps). Its cost per point grows with the grid and with the fill of the
# histories, so this overestimates the small rows (1.24 to 1.27 times at
# 256x256) and underestimates longer runs on larger grids, possibly by a factor
# 1.5 to 2 at 4096x4096 (never measured), which is under an hour of a 14-hour
# job: cracklet-fast is a few percent of a job.
UPSTREAM = {"mode2_slip_weakening_3d": (0.7299e-6, 0.4456e-6), "mode2_rate_state_3d": (0.9000e-6, 0.2980e-6)}
FORK = {"mode2_slip_weakening_3d": 0.0525e-6, "mode2_rate_state_3d": 0.0518e-6}
# Peak RSS in KiB per grid point (upstream, cracklet-fast), measured at
# 1024x1024 (2 to 3% more at 256x256). cracklet-fast keeps one
# convolution engine with rate and state, whose bottom side mirrors the top for
# the whole run, and two with slip weakening.
MEMORY = {"mode2_slip_weakening_3d": (22.1, 16.5), "mode2_rate_state_3d": (22.1, 8.9)}

def reference_s(code, case, nx, nz, n):
    if code == "upstream":
        c0, c1 = UPSTREAM[case]
        return nx * nz * (c0 * n + c1 * fill_sum(n))
    return nx * nz * n * FORK[case]

# Calibration: upstream rows at 16 threads timed by earlier jobs in this
# WORK_DIR (256x256 or larger) give this machine's factor; the largest wins.
ratios = []
for path in sorted(results.glob("*/upstream-*/results.json")):
    try:
        summary = json.loads(path.read_text()).get("summary", [])
    except (OSError, ValueError):
        continue
    for s in summary:
        if s.get("threads") == 16 and s.get("wall_median_s") and s["case"] in UPSTREAM and s["nx"] * s["nz"] >= 65536:
            ratios.append((s["wall_median_s"] / reference_s("upstream", s["case"], s["nx"], s["nz"], s["steps"]),
                           f"{path.parent.parent.name}/{path.parent.name}"))
if ratios:
    factor, where = max(ratios)
    print(f"calibrated on {len(ratios)} upstream row(s) at 16 threads timed here: runs take {factor:.2f} times "
          f"as long as on the reference machine (largest ratio, in results/{where})")
else:
    factor = cpu_factor
    print(f"no upstream run at 16 threads timed here yet: assuming runs take {factor:.2f} times as long as on "
          f"the reference machine (CPU_FACTOR)")

# Timed runs plus one field dump run per code (none with FIELD_DUMPS=0). Without upstream (UPSTREAM_VARIANTS=none)
# the fork makes its dump run only when a second commit is compared with it.
up_runs = len(threads) * len(up_variants) * reps + dumps if upstream else 0
fork_runs = len(threads) * len(fork_variants) * reps + (dumps if upstream or fork2 else 0)
commits = 2 if fork2 else 1
print(f"grid {nx}x{nz}, {steps} steps")
total, memory = 0.0, 0.0
for c in cases:
    if c not in UPSTREAM:
        print(f"  {c}: no measurement to estimate from")
        continue
    up_s, fork_s = (factor * reference_s(code, c, nx, nz, steps) for code in ("upstream", "fork"))
    up_kib, measured_fork_kib = MEMORY[c]
    case_fork_kib = fork_kib or measured_fork_kib
    memory = max(memory, nx * nz * max(up_kib if upstream else 0, case_fork_kib) / 2**20)
    if upstream:
        print(f"  {c}: peak memory upstream {nx * nz * up_kib / 2**20:.1f} GiB, cracklet-fast "
              f"{nx * nz * case_fork_kib / 2**20:.1f} GiB; one run at 16 threads: upstream {up_s / 3600:.2f} h, "
              f"cracklet-fast {fork_s / 3600:.2f} h")
    else:
        print(f"  {c}: peak memory cracklet-fast {nx * nz * case_fork_kib / 2**20:.1f} GiB "
              f"({case_fork_kib} KiB per grid point); one run at 16 threads: cracklet-fast {fork_s / 3600:.2f} h")
    total += up_runs * up_s + commits * fork_runs * fork_s
hours = total / 3600 + 0.5  # plus about half an hour for the builds and the check
print(f"check job (submit-check): {check_cpus} cores, QOS {check_qos}, time limit {check_time}; {'three' if fork2 else 'two'} builds and "
      f"a smoke run of a few seconds, a few minutes in all" + ("; the debug QOS is free on Jed" if check_qos == "debug" else ""))
if upstream:
    runs = f"{up_runs} upstream and {fork_runs} cracklet-fast runs per case"
    speed = "close for upstream, which barely gets faster beyond 16 threads"
else:
    runs = (f"no upstream run, {fork_runs} cracklet-fast run{'' if fork_runs == 1 else 's'} per case"
            + (" of each commit" if fork2 else ""))
    speed = ("cracklet-fast gets faster beyond 16 threads, but its cost per point grows with the grid, and at "
             "4096x4096 a run may take 1.5 to 2 times this")
print(f"full job (submit): {runs}, about {hours:.1f} h with "
      f"builds and check, if runs at 32 and 64 threads take as long as at 16 ({speed}); time limit {time_limit} "
      f"({limit_h:.1f} h), at least {TIME_MARGIN * hours:.1f} h needed ({TIME_MARGIN} x the estimate)")
if billed:
    print(f"  cost: {billed} cores billed x {hours:.1f} h = about {billed * hours:.0f} core-hours; "
          f"at most {billed} x {limit_h:.1f} h = {billed * limit_h:.0f} core-hours if it runs until the time limit")
else:
    print(f"  cost: the cores billed (the whole node with EXCLUSIVE=1; 72 cores on a Jed standard node) "
          f"x {hours:.1f} h, at most x {limit_h:.1f} h")
if mem_limit is not None:
    print(f"  memory: the largest run needs about {memory:.1f} GiB; the job may use {mem_limit:.1f} GiB")
    if memory * MEMORY_MARGIN > mem_limit:
        sys.exit(3)
if hours_limit is not None and hours_limit < TIME_MARGIN * hours:
    sys.exit(4)
EOF
}

# SLURM time limit (D-HH:MM:SS, D-HH, HH:MM:SS, MM:SS or MM) in hours; a
# message and exit status 1 for anything else.
limit_hours() {
  python3 - "$1" << 'EOF'
import re, sys
if not re.fullmatch(r"\d+(:\d+){0,2}|\d+-\d+(:\d+){0,2}", sys.argv[1]):
    sys.exit(f"time limit {sys.argv[1]!r}: use HH:MM:SS or D-HH:MM:SS (also MM, MM:SS, D-HH, D-HH:MM)")
days, _, rest = sys.argv[1].rpartition("-")
p = [int(x) for x in rest.split(":")]
if days:  # D-HH, D-HH:MM, D-HH:MM:SS
    p += [0] * (3 - len(p))
    print(int(days) * 24 + p[0] + p[1] / 60 + p[2] / 3600)
else:     # MM, MM:SS, HH:MM:SS
    print({1: lambda: p[0] / 60, 2: lambda: p[0] / 60 + p[1] / 3600,
           3: lambda: p[0] + p[1] / 60 + p[2] / 3600}[len(p)]())
EOF
}

# --------------------------------------------------------------------------
check() {
  local ok=1 tool fc
  rm -f "$CHECK_DIR/verdict.txt"  # the report says "not run" until this check has a verdict
  STEP="checking tools"
  say "checking tools"
  for tool in c++ cmake python3 git setsid taskset; do
    command -v "$tool" > /dev/null || { failed "$tool not found"; ok=0; }
  done
  # Both CMake projects enable Fortran; CMake looks for these names, FC first.
  for fc in "${FC:-}" gfortran ifx ifort flang f95 ""; do
    [ -n "$fc" ] && command -v "$fc" > /dev/null && break
  done
  [ -n "$fc" ] || { failed "no Fortran compiler found (CMake needs one for upstream; gfortran comes with the gcc module)"; ok=0; }
  [ -n "$(generator)" ] || { failed "neither ninja nor make found"; ok=0; }
  say "C++ compiler: $(c++ --version 2> /dev/null | head -1)"
  python3 -c 'import sys; assert sys.version_info >= (3, 8)' || { failed "python3 is older than 3.8"; ok=0; }
  python3 -c 'import numpy' 2> /dev/null || { failed "numpy not importable (compare.py needs it; module py-numpy)"; ok=0; }
  [ "$ok" = 1 ] || die "tools missing, see above"
  ensure_builds
  if grep -q "^FFTW_OPENMP_LIBRARY:FILEPATH=.*NOTFOUND" "$BASELINE/cracklet/build/CMakeCache.txt" 2> /dev/null; then
    die "upstream was configured without FFTW's OpenMP library: load the OpenMP build of FFTW (on Jed fftw/<version>-openmp) and run again"
  fi

  local t nproc side b status
  nproc=$(usable_cpus)
  t=$(( nproc < CHECK_THREADS ? nproc : CHECK_THREADS ))
  STEP="smoke runs of the check"
  local codes="both codes"
  [ -n "$FORK2_COMMIT" ] && codes="all three builds"
  say "smoke run of $codes at $t threads (64x64, 300 steps) and field comparison"
  rm -rf "$CHECK_DIR"; mkdir -p "$CHECK_DIR"
  for side in upstream fork ${FORK2_COMMIT:+fork2}; do
    b=$(side_build "$side")
    : > "$LOGS/check-$side.log"
    run_long "$LOGS/check-$side.log" "$UNTIMED_WRAPPER" python3 "$FORK/benchmarks/run.py" --build "$b" \
      --out "$CHECK_DIR/$side" --cases "$(comma "$CASES")" --grid 64,64,300 --threads "$t" --reps 1 --reps-top 1 \
      --dump-threads all --label "$side" --session "$SESSION" --timeout 1800 --exclusive-prefix "$(confine_prefix)" \
      || die "smoke run of $side failed, see $LOGS/check-$side.log"
  done
  # The timed smoke runs go through the same prefix as the measurements, so
  # that a broken prefix shows in the free check job.
  # A difference in the fields is reported but does not stop the job: the
  # timings are still worth having, and the long runs are compared too.
  run "$UNTIMED_WRAPPER" python3 "$FORK/benchmarks/compare.py" "$CHECK_DIR/upstream" "$CHECK_DIR/fork" \
    --correctness-only > "$CHECK_DIR/compare.md" 2>&1
  status=$?
  case $status in
    0) ;;
    1) failed "smoke fields of cracklet-fast differ from upstream, see $CHECK_DIR/compare.md" ;;
    *) failed "compare.py could not compare the smoke runs (exit $status), see $CHECK_DIR/compare.md" ;;
  esac
  { grep "^Result:" "$CHECK_DIR/compare.md" || echo "no verdict (compare.py exit $status), see $CHECK_DIR/compare.md"; } > "$CHECK_DIR/verdict.txt"
  if [ -n "$FORK2_COMMIT" ]; then
    run "$UNTIMED_WRAPPER" python3 "$FORK/benchmarks/compare.py" "$CHECK_DIR/upstream" "$CHECK_DIR/fork2" \
      --correctness-only > "$CHECK_DIR/compare-fork2.md" 2>&1
    status=$?
    case $status in
      0) ;;
      1) failed "smoke fields of the second commit differ from upstream, see $CHECK_DIR/compare-fork2.md" ;;
      *) failed "compare.py could not compare the smoke runs of the second commit (exit $status), see $CHECK_DIR/compare-fork2.md" ;;
    esac
    echo "second commit: $(grep "^Result:" "$CHECK_DIR/compare-fork2.md" || echo "no verdict (compare.py exit $status)")" >> "$CHECK_DIR/verdict.txt"
  fi
  say "smoke comparison: $(cat "$CHECK_DIR/verdict.txt")"
  estimate | tee -a "$LOGS/bench_node.log"
  STEP=""
  say "check done"
}

# Stop before hours of runs that would be killed for lack of memory.
check_job_memory() {
  local lines mib status
  lines=$(memory_limit_mib)
  mib=$(echo "$lines" | head -1)
  if [ -z "$mib" ]; then
    note "could not find out how much memory this job may use"
    return 0
  fi
  say "memory this job may use: $mib MiB"
  echo "$lines" | tail -n +2 | tee -a "$LOGS/bench_node.log"
  estimate "$(python3 -c "print($mib / 1024)")" > /dev/null
  status=$?
  if [ "$status" = 3 ]; then
    if [ "$FORCE" = 1 ]; then
      note "this job may use $mib MiB, less than the runs need by the estimate; measuring anyway because FORCE=1"
    else
      die "this job may use $mib MiB, less than the runs need by the estimate (bash $SCRIPT_Q estimate): ask for more cores (THREADS), use a smaller grid, or set FORCE=1"
    fi
  fi
}

# --------------------------------------------------------------------------
# Set the environment of a variant; VARIANT_PREFIX is the command put in
# front of its timed runs. Returns 1 when the variant cannot run here.
set_variant() {
  unset OMP_PROC_BIND OMP_PLACES CRACKLET_HUGE_PAGES
  [ -n "$SITE_BIND_SET" ] && export OMP_PROC_BIND=$SITE_BIND
  [ -n "$SITE_PLACES_SET" ] && export OMP_PLACES=$SITE_PLACES
  VARIANT_PREFIX="${TIMING_WRAPPER:+$TIMING_WRAPPER }$(confine_prefix)"
  case $1 in
    site) ;;
    bound) export OMP_PROC_BIND=close OMP_PLACES=cores ;;
    interleave)
      if ! command -v numactl > /dev/null; then
        note "variant interleave skipped: numactl is not installed on this node"
        return 1
      fi
      export OMP_PROC_BIND=close OMP_PLACES=cores
      VARIANT_PREFIX="$VARIANT_PREFIX numactl --interleave=all" ;;
    nohugepages) export OMP_PROC_BIND=close OMP_PLACES=cores CRACKLET_HUGE_PAGES=0 ;;
    *) failed "unknown variant $1 (use site, bound, interleave or nohugepages)"; return 1 ;;
  esac
}

# The upstream variant a fork variant is compared with: the one with the same binding.
upstream_reference() {
  local want=bound
  [ "$1" = site ] && want=site
  case " $UPSTREAM_VARIANTS " in
    *" $want "*) echo "$want" ;;
    *) echo "${UPSTREAM_VARIANTS%% *}" ;;
  esac
}

# One failure line for each run that run.py reported as failed in RUN_LOG
# since RUN_LOG_OFFSET, so that the report keeps every crash even when a later
# job makes the run again. Called after each variant and when a signal stops one.
record_failed_runs() {
  local line cause="" asked=0
  [ -n "$RUN_LOG" ] || return 0
  while IFS= read -r line; do
    if [ "$asked" = 0 ]; then cause=$(memory_cause "$(oom_kills_new)"); OOM_SEEN=$(oom_kills); asked=1; fi
    failed "$RUN_LABEL: $(echo "$line" | sed 's/^ *//; s/  */ /g') (log: $RUN_LOG)$cause"
  done < <(tail -c +$((RUN_LOG_OFFSET + 1)) "$RUN_LOG" 2> /dev/null | grep "FAILED rc=")
  RUN_LOG=""
}

# measure_variant SIDE VARIANT DUMPS [REPS]: time one code (upstream, fork or
# fork2) in one variant at every thread count, REPS repetitions (default REPS)
# in all, counting those an earlier call made in the same directory.
measure_variant() {
  local side=$1 variant=$2 dumps=$3 reps=${4:-$REPS} b out log new status last all earlier outer_step=$STEP
  out=$RESULTS/$side-$variant
  b=$(side_build "$side")
  set_variant "$variant" || return 1
  # A directory without results.json holds only the logs of a first run that
  # was stopped (time limit, scancel), and run.py cannot continue it.
  if [ -d "$out" ] && [ ! -f "$out/results.json" ]; then
    mv "$out" "$out-stopped-$(date -u '+%Y%m%dT%H%M%SZ')"
    note "$out held only a stopped first run; moved aside, its runs are made again"
  fi
  log=$LOGS/run-$(basename "$RESULTS")-$side-$variant.log
  touch "$log"
  RUN_LOG=$log RUN_LOG_OFFSET=$(wc -c < "$log") RUN_LABEL="$side, variant $variant"
  STEP="$side, variant $variant"
  say "$side, variant $variant: $(comma "$CASES") at ${NX}x${NZ}, $STEPS steps, threads $THREADS"
  run_long "$log" "" python3 "$FORK/benchmarks/run.py" --build "$b" --out "$out" --resume \
    --cases "$(comma "$CASES")" --grid "$NX,$NZ,$STEPS" --threads "$(comma "$THREADS")" \
    --reps "$reps" --reps-top "$reps" --dump-threads "$dumps" --label "$side $variant" --session "$SESSION" \
    --timeout "$RUN_TIMEOUT" --exclusive-prefix "$VARIANT_PREFIX" --shared-prefix "$UNTIMED_WRAPPER"
  status=$?
  STEP=$outer_step
  set_variant site
  new=$(tail -c +$((RUN_LOG_OFFSET + 1)) "$log")
  if echo "$new" | grep -q "refusing to resume"; then
    die "run.py refused to continue $out: the build or the machine changed since its first runs (see $log); delete that directory or use another WORK_DIR"
  fi
  record_failed_runs
  # run.py also exits 1 when the only failed runs on record are from earlier
  # jobs, which recorded them: its last line then ends with
  # "N failed runs (N of them in earlier sessions)".
  last=$(echo "$new" | tail -1)
  all=$(echo "$last" | sed -n 's/.*, \([0-9]*\) failed runs.*/\1/p')
  earlier=$(echo "$last" | sed -n 's/.*(\([0-9]*\) of them in earlier sessions).*/\1/p')
  if [ "$status" != 0 ] && ! echo "$new" | grep -q "FAILED rc=" && { [ -z "$all" ] || [ "$all" != "$earlier" ]; }; then
    failed "run.py, $side variant $variant, exited with $status, see $log"
  fi
  report
}

# compare_variant VARIANT REF FIELDS: compare.py for one fork variant against
# its upstream reference. Fields differing and missing runs are failures. Rows
# below MIN_SPEEDUP, with a failed CPU time check, or with a failed repetition
# (a crash, recorded as a failure by the job it happened in) are listed in the
# report's section of rows, which reads them from the JSON.
compare_variant() {
  compare_runs "upstream-$2" "fork-$1" "$3" "$MIN_SPEEDUP" "compare-$1" "fork $1 against upstream $2"
}

# compare_fork2 VARIANT FIELDS: the same for the second commit against
# FORK_COMMIT in one variant, with no speed target (the report shows the ratio)
# and no tolerance: two commits on one node must give the same bits, so any
# difference is a finding.
compare_fork2() {
  STEP="comparing the second commit with cracklet-fast, variant $1"
  compare_runs "fork-$1" "fork2-$1" "$2" 0 "compare-fork2-$1" "second commit $1 against cracklet-fast $1" \
    --field-tol 0 --l2-tol 0 --obs-tol 0
  STEP=""
}

# compare_runs BASE CANDIDATE FIELDS MIN_SPEEDUP NAME DESCRIPTION [OPTION...]:
# compare.py on two directories of RESULTS, with the options given, writing
# NAME.md and NAME.json there.
compare_runs() {
  local base=$1 cand=$2 fields=$3 min=$4 name=$5 desc=$6 what=(--timing-only) line
  shift 6
  [ "$fields" = yes ] && what=()
  run "$UNTIMED_WRAPPER" python3 "$FORK/benchmarks/compare.py" "$RESULTS/$base" "$RESULTS/$cand" \
    "${what[@]}" "$@" --min-speedup "$min" --markdown "$RESULTS/$name.md" \
    --json "$RESULTS/$name.json" > "$LOGS/$name.log" 2>&1
  case $? in
    0|1) ;;
    *) failed "compare.py, $desc could not compare, see $LOGS/$name.log"; return ;;
  esac
  while IFS= read -r line; do
    failed "compare.py, $desc: $line (see $RESULTS/$name.md)"
  done < <(python3 - "$RESULTS/$name.json" "${base%%-*}" << 'EOF'
import json, sys
d = json.load(open(sys.argv[1]))
reference = {"upstream": "upstream", "fork": "cracklet-fast"}[sys.argv[2]]
def listed_with_rows(problem):
    """Speed verdicts, invalid timings, and the trace of a crash in the row (the
    crash itself is a failure line, written from run.py's log by its job)."""
    return (problem.startswith(("speedup ", "last-fifth speedup ")) or "CPU time check" in problem
            or "failed repetition" in problem or "no successful repetition" in problem)
for r in d.get("correctness") or []:
    if not r.get("pass"):
        bad = [f.get("field") or f.get("column") for f in r.get("fields", []) + r.get("observables", []) if not f.get("pass")]
        print(f"{r['case']} {r['size']}: " + "; ".join(r.get("problems", []) + ([f"differs from {reference}: {', '.join(bad)}"] if bad else [])))
for r in d.get("timing") or []:
    for p in r.get("problems", []):
        if not listed_with_rows(p):
            print(f"{r['case']} {r['size']}, {r['threads']} threads: {p}")
EOF
  )
}

measure() {
  local variant ref done_up=" " up_dumps fork_dumps fields
  if [ "$UPSTREAM_VARIANTS" = none ]; then
    measure_forks
    return
  fi
  # Field dumps (one extra untimed run per code and case at the largest thread
  # count) only in the first variant of each code; variants do not change results.
  up_dumps=$(dump_threads)
  fork_dumps=$(dump_threads)
  for variant in $FORK_VARIANTS; do
    ref=$(upstream_reference "$variant")
    case $done_up in
      *" $ref "*) ;;
      *) measure_variant upstream "$ref" "$up_dumps"; up_dumps=none; done_up="$done_up$ref " ;;
    esac
    measure_variant fork "$variant" "$fork_dumps" || continue
    fields=no
    [ "$fork_dumps" != none ] && fields=yes
    fork_dumps=none
    compare_variant "$variant" "$ref" "$fields"
  done
  # Upstream variants no fork variant asked for, for completeness.
  for variant in $UPSTREAM_VARIANTS; do
    case $done_up in *" $variant "*) ;; *) measure_variant upstream "$variant" "$up_dumps"; up_dumps=none ;; esac
  done
}

# UPSTREAM_VARIANTS=none: cracklet-fast only, without field dumps. With
# FORK2_COMMIT, both commits in each variant, one repetition at a time and in
# alternating order (fork, fork2, fork2, fork, fork, ...), so that a drift of
# the node's speed during the job affects both alike; both make a field dump
# run in the first variant (unless FIELD_DUMPS=0), and the second commit is
# compared with the first.
measure_forks() {
  local variant rep side order="fork fork2" dumps fields=yes
  if [ -z "$FORK2_COMMIT" ]; then
    for variant in $FORK_VARIANTS; do measure_variant fork "$variant" none; done
    return
  fi
  dumps=$(dump_threads)
  [ "$dumps" = none ] && fields=no
  for variant in $FORK_VARIANTS; do
    set_variant "$variant" || continue  # a variant that cannot run here (noted)
    for rep in $(seq "$REPS"); do
      STEP="both commits, variant $variant, repetition $rep of $REPS"
      for side in $order; do measure_variant "$side" "$variant" "$dumps" "$rep"; done
      order="${order#* } ${order%% *}"  # swap
    done
    STEP=""
    compare_fork2 "$variant" "$fields"
    dumps=none fields=no
  done
}

# --------------------------------------------------------------------------
# Report
# --------------------------------------------------------------------------
# Which versions of the fork's convolution sweep the build has (the configure
# step of cracklet-fast prints one line about it) and what the CPU offers.
sweep_info() {
  local line
  line=$(grep -h "cRacklet: convolution sweep built for\|cRacklet: note: the AVX2 version" "$LOGS/build-fork.log" 2> /dev/null \
           | head -1 | sed 's/^-- //')
  echo "configure: ${line:-not reported (fork commit from before that line existed, or no build in this directory)}"
  if grep -qw avx2 /proc/cpuinfo 2> /dev/null && grep -qw fma /proc/cpuinfo; then
    echo "CPU: AVX2 and FMA, so the AVX2 version runs where it was built"
  else
    echo "CPU: no AVX2 and FMA in /proc/cpuinfo, so the baseline version runs"
  fi
}

# The cores this process may use, their NUMA nodes, and the nodes that the
# first N of them (where each run with N threads is confined) cover.
cores_and_nodes() {
  python3 - "$THREADS" << 'EOF'
import os, sys
from pathlib import Path
cpus = sorted(os.sched_getaffinity(0))
node_of = {}
for d in Path("/sys/devices/system/node").glob("node[0-9]*"):
    for part in (d / "cpulist").read_text().strip().split(","):
        if part:
            lo, _, hi = part.partition("-")
            for c in range(int(lo), int(hi or lo) + 1):
                node_of[c] = int(d.name[4:])
def nodes(cs):
    count = {}
    for c in cs:
        count[node_of.get(c, "?")] = count.get(node_of.get(c, "?"), 0) + 1
    return ", ".join(f"node {n}: {k}" for n, k in sorted(count.items(), key=lambda x: str(x[0])))
def ranges(cs):
    out, start = [], None
    for i, c in enumerate(cs):
        if start is None:
            start = c
        if i + 1 == len(cs) or cs[i + 1] != c + 1:
            out.append(f"{start}-{c}" if c != start else f"{c}")
            start = None
    return ",".join(out)
print(f"cores this job may use: {len(cpus)} ({ranges(cpus)}); {nodes(cpus)}")
for n in sys.argv[1].split():
    n = int(n)
    if n <= len(cpus):
        print(f"runs with {n} threads: cores {ranges(cpus[:n])}; {nodes(cpus[:n])}")
    else:
        print(f"runs with {n} threads: more threads than cores ({len(cpus)})")
EOF
}

report() {
  local status now earlier="" n_now n_earlier built pairs="" v
  now=$(grep -F "[$SESSION " "$FAILURES" 2> /dev/null)
  [ -n "$RESULTS" ] && earlier=$(grep -vF "[$SESSION " "$RESULTS/failures.txt" 2> /dev/null)
  n_now=$(printf '%s' "$now" | grep -c .)
  n_earlier=$(printf '%s' "$earlier" | grep -c .)
  case $JOB_STATE in
    complete) status="complete" ;;
    check) status="check only, no measurements" ;;
    *) status="INCOMPLETE: ${JOB_STATE:-stopped before the end}; the tables hold the runs made so far" ;;
  esac
  if [ "$n_now" -gt 0 ]; then status="$status; $n_now failure(s) in this job"; else status="$status; no failures"; fi
  [ "$n_earlier" -gt 0 ] && status="$status; $n_earlier failure(s) recorded by earlier jobs on the same results"
  built=$(built_fork_commit)
  for v in $FORK_VARIANTS; do pairs="$pairs $v:$(upstream_reference "$v")"; done
  {
    echo "STATUS: $status"
    if [ "$UPSTREAM_VARIANTS" = none ]; then
      echo "cracklet-fast $FORK_COMMIT, binaries built from ${built:-nothing yet: no build}; upstream $UPSTREAM_COMMIT in the check only"
    else
      echo "cRacklet upstream $UPSTREAM_COMMIT against cracklet-fast $FORK_COMMIT, binaries built from ${built:-nothing yet: no build}"
    fi
    [ -n "$FORK2_COMMIT" ] && echo "second commit of cracklet-fast (FORK2_COMMIT) $FORK2_COMMIT, binaries built from $(built_fork2_commit | grep . || echo "nothing yet: no build")"
    echo "written $(date -u '+%F %T UTC') on $(hostname), session $SESSION, results in ${RESULTS:-none}"
    echo "grid ${NX}x${NZ}, $STEPS steps, cases $CASES, threads $THREADS, $REPS repetition(s)"
    echo "variants: upstream $UPSTREAM_VARIANTS; cracklet-fast $FORK_VARIANTS"
    [ -n "$FORK_KIB_PER_POINT" ] && echo "memory estimate of cracklet-fast: $FORK_KIB_PER_POINT KiB per grid point (FORK_KIB_PER_POINT)"
    [ "$FIELD_DUMPS" = 0 ] && echo "no field dump runs and no field comparison (FIELD_DUMPS=0)"
    echo
    echo "== Check"
    cat "$CHECK_DIR/verdict.txt" 2> /dev/null || echo "not run"
    echo
    echo "== CPU (lscpu)"; lscpu 2> /dev/null || echo "lscpu not available"
    echo
    echo "== NUMA (numactl -H)"; numactl -H 2> /dev/null || { echo "numactl not available; lscpu:"; lscpu 2> /dev/null | grep -i numa; }
    echo
    echo "== Cores given to the job (SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK:-unset})"; cores_and_nodes 2>&1
    echo
    echo "== Memory this job may use (MiB)"; memory_limit_mib 2>&1 | tail -n +2
    echo
    echo "== Transparent huge pages"
    for f in enabled defrag; do
      echo "$f: $(cat /sys/kernel/mm/transparent_hugepage/$f 2> /dev/null || echo "not readable")"
    done
    echo
    echo "== Compiler"; c++ --version 2> /dev/null | head -1
    echo "== CMake"; cmake --version 2> /dev/null | head -1; echo "generator: $(generator)"
    # In a subshell: a broken module command must not end the report.
    echo "== Modules"; { type module > /dev/null 2>&1 && (module list) 2>&1; } || echo "none"
    echo "== Convolution sweep of cracklet-fast"; sweep_info
    if [ -n "$RESULTS" ]; then
      echo
      python3 - "$RESULTS" "$UPSTREAM_VARIANTS" "$FORK_VARIANTS" "$pairs" "$MIN_SPEEDUP" "$FORK2_COMMIT" << 'EOF'
import json, sys
from pathlib import Path
results, up_variants, fork_variants = Path(sys.argv[1]), sys.argv[2].split(), sys.argv[3].split()
ref = dict(p.split(":") for p in sys.argv[4].split())
target, fork2 = sys.argv[5], sys.argv[6]
if up_variants == ["none"]:
    up_variants = []
def read(name):
    path = results / name
    return json.loads(path.read_text()) if path.exists() else {}
def load(side, variant):
    return {(s["case"], s["threads"]): s for s in read(f"{side}-{variant}/results.json").get("summary", [])}
def sessions(side, variant):
    return [s.get("session") for s in read(f"{side}-{variant}/results.json").get("sessions", [])]
def timing_sessions(side, variant):
    """The sessions that made a timed run of the row (a run started between
    their start and end), not only its untimed field dump; all of them for
    result files whose runs carry no start time."""
    d = read(f"{side}-{variant}/results.json")
    starts = [r["started_utc"] for r in d.get("runs", []) if r.get("started_utc")]
    timed = [s.get("session") for s in d.get("sessions", [])
             if any(s.get("started_utc", "") <= t <= (s.get("ended_utc") or "") for t in starts)]
    return timed if starts else sessions(side, variant)
NAMES = {"upstream": "upstream", "fork": "cracklet-fast", "fork2": "second commit"}
def label(side, variant):
    return f"{NAMES[side]} {variant}"
print("== Wall time in seconds (median over repetitions), set-up, time loop, last fifth of the steps, peak RSS")
print("cpu/wall: CPU seconds per wall second, near the thread count when every thread had a core of its own;")
print("!: run.py's CPU time check failed (far fewer CPU seconds than threads x wall time, or too many): not a valid timing")
if up_variants:
    print("speedup: upstream with the same binding divided by cracklet-fast, whole run and last fifth")
if fork2:
    print(f"speedup of the second commit ({fork2}): cracklet-fast in the same variant divided by it; below 1: it is slower")
rows = ([("upstream", v, load("upstream", v)) for v in up_variants] + [("fork", v, load("fork", v)) for v in fork_variants]
        + [("fork2", v, load("fork2", v)) for v in fork_variants if fork2])
for case, threads in sorted({k for _, _, d in rows for k in d}):
    print(f"\n{case}, {threads} threads")
    print(f"  {'code and variant':26s} {'whole':>8s} {'set-up':>7s} {'loop':>8s} {'last 5th':>8s} {'RSS GiB':>7s} "
          f"{'cpu/wall':>9s} {'speedup':>7s} {'last 5th':>8s}")
    for side, variant, d in rows:
        s = d.get((case, threads))
        if s is None:
            print(f"  {label(side, variant):26s} not run")
            continue
        if "wall_median_s" not in s:
            print(f"  {label(side, variant):26s} failed")
            continue
        f = lambda x, w, p: f"{x:{w}.{p}f}" if x is not None else f"{'':{w}s}"
        flag = "!" if s.get("cpu_check_flags") else " "
        line = (f"  {label(side, variant):26s} {f(s.get('wall_median_s'), 8, 1)} {f(s.get('setup_s_median'), 7, 1)} "
                f"{f(s.get('solve_s_median'), 8, 1)} {f(s.get('tail_s_median'), 8, 1)} {s['max_rss_mib'] / 1024:7.2f} "
                f"{f(s.get('cpu_per_wall_median'), 8, 1)}{flag}")
        if side != "upstream":
            u = (load("upstream", ref[variant]) if side == "fork" else load("fork", variant)).get((case, threads), {})
            if "wall_median_s" in u:
                line += f" {u['wall_median_s'] / s['wall_median_s']:7.2f}"
                if u.get("tail_s_median") and s.get("tail_s_median"):
                    line += f" {u['tail_s_median'] / s['tail_s_median']:8.2f}"
        print(line)
# The comparisons the job made: (file name without .json, what it compares).
comparisons = ([(f"compare-{v}", f"cracklet-fast {v} against upstream {ref[v]}") for v in fork_variants if up_variants]
               + [(f"compare-fork2-{v}", f"second commit {v} against cracklet-fast {v}") for v in fork_variants if fork2])
print(f"\n== Rows below the {target}x target, without a valid timing, or with a crashed run (listed under failures)"
      if up_variants else "\n== Rows without a valid timing, or with a crashed run (listed under failures)")
below = []
for name, what in comparisons:
    for r in read(f"{name}.json").get("timing") or []:
        verdicts = [p for p in r.get("problems", [])
                    if p.startswith(("speedup ", "last-fifth speedup ")) or "CPU time check" in p
                    or "failed repetition" in p or "no successful repetition" in p]
        if verdicts:
            below.append(f"{what}, {r['case']}, {r['threads']} threads: {'; '.join(verdicts)}")
print("\n".join(below) if below else "none")
pair = "cracklet-fast against upstream" if up_variants else "second commit against cracklet-fast" if fork2 else ""
print("\n== Field comparison" + (f" ({pair}, same thread count)" if pair else ": none without upstream runs or a second commit"))
def identical(d):
    """The verdict of a comparison without tolerance: identical, or the largest difference."""
    if d.get("correctness_pass"):
        return "fields bitwise identical"
    diffs = [(x.get("max_rel") or 0, x.get("field") or x.get("column"), r["case"])
             for r in d["correctness"] for x in r.get("fields", []) + r.get("observables", []) if not x.get("pass")]
    problems = [p for r in d["correctness"] for p in r.get("problems", [])]
    worst = max(diffs, key=lambda t: t[0] if t[0] == t[0] else float("inf"), default=None)
    return ("NOT bitwise identical" + (f": largest relative difference {worst[0]:.3g}, {worst[1]} of {worst[2]}" if worst else "")
            + "".join(f"; {p}" for p in problems))
verdicts = [f"{name}.md: " + (identical(d) if name.startswith("compare-fork2-")
                              else f"correctness {'PASS' if d.get('correctness_pass') else 'FAIL'}")
            for name, _ in comparisons for d in [read(f"{name}.json")] if d.get("correctness") is not None]
print("\n".join(verdicts) if verdicts else "not available")
print(f"full reports: {results}/compare-*.md")
print("\n== Sessions: the jobs that made the runs of each row (slurm-job-<id>, or local-<start time>)")
for side, variant, _ in rows:
    names = list(dict.fromkeys(timing_sessions(side, variant)))  # a job that resumed its own directory, once
    if not names:
        continue
    line = f"{label(side, variant)}: {', '.join(names)}"
    if len(names) > 1:
        line += f" (timed in {len(names)} jobs, possibly on different nodes: NodeList in logs/cluster-info.txt after pack)"
    if side == "fork" and sessions("upstream", ref[variant]) and not set(names) & set(timing_sessions("upstream", ref[variant])):
        line += f" (upstream {ref[variant]} was timed in other jobs, possibly on another node)"
    if side == "fork2" and not set(names) & set(timing_sessions("fork", variant)):
        line += f" (cracklet-fast {variant} was timed in other jobs, possibly on another node)"
    print(line)
EOF
    else
      echo
      echo "(no measurements in this invocation)"
    fi
    echo
    echo "== Notes"
    if [ -s "$NOTES" ]; then cat "$NOTES"; else echo "none"; fi
    echo
    echo "== Failures in this job (crashes, missing runs, errors, stops)"
    if [ -n "$now" ]; then echo "$now"; else echo "none"; fi
    if [ -n "$earlier" ]; then
      echo
      echo "== Failures recorded by earlier jobs on the same results directory"
      echo "$earlier"
    fi
  } > "$REPORT.tmp" 2>&1
  mv "$REPORT.tmp" "$REPORT"
}

# --------------------------------------------------------------------------
# Submission
# --------------------------------------------------------------------------
# What to do when the scheduler refuses a job, in plain words.
explain_refusal() {
  cat << EOF
The scheduler refused the job; nothing was submitted. Its message:
  ${1//$'\n'/$'\n'  }
What to change, depending on the message:
  memory: leave MEM_PER_CPU empty, or set it within the limit per core shown by
    scontrol show partition $PARTITION | tr ' ' '\n' | grep MemPer
  time limit: TIME_LIMIT (CHECK_TIME for the check) within the maximum of the QOS:
    sacctmgr show qos $2 format=name,maxwall
  account or QOS: set ACCOUNT to an account of yours that may use QOS $2:
    sacctmgr show assoc user=${USER:-\$USER} format=account,partition,qos
  partition: sinfo -s lists the partitions
Then run the same command again.
EOF
}

submit() { # submit MODE CPUS QOS TIME
  local mode=$1 cpus=$2 qos=$3 time=$4 jobs per_core mem_gib="" status what out id
  command -v sbatch > /dev/null || die "sbatch not found: run 'bash $SCRIPT_Q $mode' on the node instead"
  { [ -d "$FORK/.git" ] && [ -d "$BASELINE/cracklet/.git" ]; } || die "no sources in $WORK_DIR: run 'bash $SCRIPT_Q prepare' first"
  [ -z "$FORK2_COMMIT" ] || [ -d "$FORK2/.git" ] || die "no clone of FORK2_COMMIT in $FORK2: run 'bash $SCRIPT_Q prepare' with FORK2_COMMIT set first"
  check_clones
  case $MEM_PER_CPU in *[!0-9]*) die "MEM_PER_CPU=$MEM_PER_CPU: give a number of MiB, for example 6000, or leave it empty" ;; esac
  jobs=$(active_jobs)
  if [ -n "$jobs" ]; then
    if [ "$FORCE" = 1 ]; then
      note "a cracklet job is already queued or running ($(echo "$jobs" | tr '\n' ' ')); submitting anyway because FORCE=1"
    else
      die "a cracklet job is already queued or running ($(echo "$jobs" | tr '\n' ' ')); two jobs on the same WORK_DIR would overwrite each other's builds. Submit the jobs of this script one after the other: wait until it ends"
    fi
  fi

  if ! limit_hours "$time" > /dev/null; then
    [ "$mode" = job ] && die "TIME_LIMIT=$time is not a SLURM time, see above"
    die "CHECK_TIME=$time is not a SLURM time, see above"
  fi
  if [ "$mode" = job ]; then
    per_core=${MEM_PER_CPU:-$(default_mem_per_core)}
    if [ -n "$per_core" ]; then
      mem_gib=$(python3 -c "print($cpus * $per_core / 1024)")
    else
      note "the scheduler does not show the default memory per core of partition $PARTITION; the job checks the memory it gets before measuring"
    fi
    estimate "$mem_gib" "$(limit_hours "$time")" "$(billed_cores "$cpus")" | tee -a "$LOGS/bench_node.log"
    status=${PIPESTATUS[0]}
    case $status in
      0) ;;
      3|4)
        what="the memory of $cpus cores x $per_core MiB is less than 1.1 times what the largest run needs"
        [ "$status" = 4 ] && what="the time limit $time is less than 1.5 times the estimated wall time, which leaves no room for slower cores than assumed; raise TIME_LIMIT to the value printed above"
        if [ "$FORCE" = 1 ]; then
          note "$what; submitting anyway because FORCE=1"
        else
          die "$what (or use a smaller grid, fewer steps, or FORCE=1)"
        fi ;;
      *) die "the estimate failed (exit $status), see above" ;;
    esac
  fi

  # --signal: SIGUSR1 to this script 5 minutes before the time limit, so that
  # it can stop the running case and write the report before SLURM kills the job.
  local args=(--job-name="cracklet-$mode" --nodes=1 --ntasks=1 --cpus-per-task="$cpus"
              --partition="$PARTITION" --qos="$qos" --time="$time" --output="$LOGS/slurm-%j.out"
              --export=ALL --signal=B:USR1@300)
  [ -n "$MEM_PER_CPU" ] && args+=(--mem-per-cpu="$MEM_PER_CPU")
  [ -n "$ACCOUNT" ] && args+=(--account="$ACCOUNT")
  [ "$mode" = job ] && [ "$EXCLUSIVE" = 1 ] && args+=(--exclusive)

  # The job runs a copy in WORK_DIR (see SCRIPT above); replaced as a whole
  # so that a job still reading the old copy keeps it.
  local copy=$WORK_DIR/bench_node.sh
  if [ ! "$SCRIPT" -ef "$copy" ]; then
    { cp "$SCRIPT" "$copy.tmp" && mv "$copy.tmp" "$copy"; } || die "could not copy the script to $copy"
  fi
  SCRIPT=$copy SCRIPT_Q=$(printf %q "$copy")

  say "asking the scheduler whether it would accept: sbatch --test-only ${args[*]} $SCRIPT $mode"
  if ! out=$(sbatch --test-only "${args[@]}" "$SCRIPT" "$mode" 2>&1); then
    explain_refusal "$out" "$qos" | tee -a "$LOGS/bench_node.log"
    die "sbatch --test-only refused the job, see above"
  fi
  say "scheduler: $out"

  # The job sees the settings of this shell (--export=ALL).
  export BENCH_NODE_SCRIPT=$SCRIPT WORK_DIR MODULES MODULE_PURGE CHECK_THREADS CMAKE_ARGS BUILD_JOBS UPSTREAM_URL \
    UPSTREAM_COMMIT FORK_URL FORK_COMMIT FORK2_COMMIT THREADS CASES NX NZ STEPS REPS UPSTREAM_VARIANTS FORK_VARIANTS \
    FORK_KIB_PER_POINT FIELD_DUMPS MIN_SPEEDUP RUN_TIMEOUT FORCE CPU_FACTOR BUILD_WRAPPER TIMING_WRAPPER UNTIMED_WRAPPER
  say "sbatch ${args[*]} $SCRIPT $mode"
  if ! out=$(sbatch "${args[@]}" "$SCRIPT" "$mode" 2>&1); then
    explain_refusal "$out" "$qos" | tee -a "$LOGS/bench_node.log"
    die "sbatch refused the job, see above"
  fi
  say "$out"
  id=$(echo "$out" | sed -n 's/.*Submitted batch job \([0-9][0-9]*\).*/\1/p')
  tee -a "$LOGS/bench_node.log" << EOF
Submitted. While it waits or runs: squeue -u ${USER:-\$USER} (to stop it: scancel ${id:-<job id>})
Its output: $LOGS/slurm-${id:-<job id>}.out
When it has ended: $REPORT (first line STATUS), then bash $SCRIPT_Q pack
EOF
}

# --------------------------------------------------------------------------
# One archive with what to send back: the report, the failure record, logs,
# result files and comparisons without the field dumps (large, and only
# needed to compare again), and the scheduler's view of the jobs.
pack() {
  local out items=() item ids f
  ids=$( { for f in "$LOGS"/slurm-*.out; do [ -e "$f" ] && basename "$f" | tr -dc '0-9'; echo; done
           cat "$FAILURES" "$WORK_DIR"/results/*/failures.txt 2> /dev/null | grep -o 'slurm-job-[0-9]*' | sed 's/slurm-job-//'
         } | sort -un | paste -sd, -)
  {
    echo "== sacct -j ${ids:-none}"
    [ -n "$ids" ] && sacct -j "$ids" --format=JobID,JobName,State,Elapsed,AllocCPUS,ReqMem,MaxRSS,ExitCode,NodeList 2>&1
    echo; echo "== scontrol show partition $PARTITION"; scontrol show partition "$PARTITION" 2>&1
    echo; echo "== sinfo -s"; sinfo -s 2>&1
  } > "$LOGS/cluster-info.txt"
  for item in report.txt failures.txt notes.txt build-stamp.txt logs check results; do
    [ -e "$WORK_DIR/$item" ] && items+=("$item")
  done
  out=$WORK_DIR/cracklet-bench-$(date -u '+%Y%m%d-%H%M').tar.gz
  tar -C "$WORK_DIR" -czf "$out" --exclude=dumps --exclude=work "${items[@]}" || die "tar failed"
  say "wrote $out ($(du -h "$out" | cut -f1)); send this file back"
}

# --------------------------------------------------------------------------
# A signal ends the script: stop the command it waits for, record the runs
# that failed before, record why it stopped, and write the report (EXIT trap).
# stopped MESSAGE STATUS [memory]: with "memory", the signal may be the
# scheduler's answer to an out-of-memory kill (SLURM, or systemd, may stop the
# whole job then), and kills since the last failure line are named as the
# cause instead of MESSAGE. USR1 is always the warning before the time limit.
stopped() {
  local cause=""
  [ -n "$CHILD" ] && kill -TERM -- "-$CHILD" 2> /dev/null
  [ "${3:-}" = memory ] && cause=$(memory_cause "$(oom_kills_new)")
  record_failed_runs
  case $cause in
    "; the kernel killed"*) JOB_STATE="stopped by a signal${STEP:+ during $STEP}$cause" ;;
    *) JOB_STATE="$1${STEP:+ during $STEP}$cause" ;;
  esac
  failed "$JOB_STATE"
  exit "$2"
}
on_usr1() { stopped "stopped 5 minutes before the time limit; resubmit to continue (finished runs are kept)" 138; }
on_term() { stopped "stopped by SIGTERM (scancel, or the time limit); resubmit to continue (finished runs are kept)" 143 memory; }
on_int() { stopped "interrupted (Ctrl-C); run again to continue (finished runs are kept)" 130; }
# The EXIT trap: an exit the script did not decide on (an unset variable, a
# command that killed the shell) is recorded too, then the report is written.
on_exit() {
  local status=$?
  if [ "$JOB_STATE" = running ]; then
    [ -n "$CHILD" ] && kill -TERM -- "-$CHILD" 2> /dev/null
    JOB_STATE="ended unexpectedly with exit status $status${STEP:+ during $STEP}$(memory_cause "$(oom_kills_new)")"
    failed "$JOB_STATE; see $LOGS/bench_node.log and the job's output file"
  fi
  report
}

case $MODE in
  prepare|estimate|build|check|job|submit-check|submit|pack) setup_dirs ;;
  *) sed -n '2,21p' "$SCRIPT" | sed 's/^# \{0,1\}//'; exit 2 ;;
esac
case $MODE in prepare|build|check|job) : > "$NOTES" ;; esac
case $MODE in pack|check|job) ;; *) check_settings ;; esac  # check and job: once their report is written
case $MODE in
  prepare) prepare ;;
  estimate)
    estimate "" "" "$(billed_cores "$(max_threads)")" || exit 1
    echo "the full job asks for $(max_threads) cores$([ "$EXCLUSIVE" = 1 ] && echo ", and the whole node (EXCLUSIVE=1)"), memory per core: ${MEM_PER_CPU:-the default of partition $PARTITION}" ;;
  build) load_modules; build ;;
  check|job)
    JOB_STATE=running
    trap on_exit EXIT
    trap on_term TERM
    trap on_usr1 USR1
    trap on_int INT
    report  # replaces any older report at once
    OOM_SEEN=$(oom_kills)
    check_settings
    load_modules
    check_clones  # after the modules, which may provide git
    check
    if [ "$MODE" = check ]; then
      JOB_STATE=check
    else
      check_job_memory
      # One results directory per fork commit, grid and core count: a job with
      # the same settings continues it, a job with other settings starts afresh.
      # Two commits timed together get one of their own, so that neither
      # continues runs timed in another job.
      RESULTS=$WORK_DIR/results/${NX}x${NZ}_s${STEPS}_$(usable_cpus)cores_$(built_fork_commit | cut -c1-7)
      [ -n "$FORK2_COMMIT" ] && RESULTS=${RESULTS}_and_$(built_fork2_commit | cut -c1-7)
      mkdir -p "$RESULTS"
      touch "$RESULTS/failures.txt"
      say "results go to $RESULTS"
      grep -qvF "[$SESSION " "$RESULTS/failures.txt" \
        && note "this job continues $RESULTS, where earlier jobs recorded failures; they are listed at the end"
      measure
      JOB_STATE=complete
    fi ;;
  submit-check) submit check "$CHECK_CPUS" "$CHECK_QOS" "$CHECK_TIME" ;;
  submit) submit job "$(max_threads)" "$QOS" "$TIME_LIMIT" ;;
  pack) pack ;;
esac
