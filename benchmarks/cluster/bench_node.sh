#!/bin/bash -l
# Measure upstream cRacklet (64520a3) against cracklet-fast on one cluster node.
#
# usage: bench_node.sh MODE
#
#   prepare       clone both codes and build them (run on a login node: compute
#                 nodes may have no internet access)
#   submit-check  submit the check below as a short SLURM job
#   submit        submit the full job (check, then the measurements)
#   check         without SLURM, here and now: tools, builds, a smoke run of
#                 both codes at 16 threads and their field comparison
#   job           without SLURM, here and now: check, then the measurements
#   estimate      print the expected run time and memory for the settings
#
# Everything is written under WORK_DIR. The summary is WORK_DIR/report.txt.
# See README.md next to this script. Every setting below can also be given in
# the environment, for example: NX=2048 NZ=2048 bash bench_node.sh submit
#
# shellcheck disable=SC2317  # functions called indirectly through "run"

# --------------------------------------------------------------------------
# Site settings. The defaults are for Jed (EPFL SCITAS), taken from its public
# documentation on 2 December 2026; README.md says which were checked where.
# --------------------------------------------------------------------------
# Directory for clones, builds, results and the report. On Jed $SCRATCH is
# /scratch/<user>: no quota, but files older than 30 days are deleted.
: "${WORK_DIR:=${SCRATCH:-$HOME}/cracklet-bench}"
# Modules to load before building and running (none if empty, or if there is
# no module command). Names from the Jed documentation and software stack.
# GCC 13.2.0 is the compiler of Jed's current stack; GCC 12 or newer is needed
# for the AVX2 version of the fork's convolution sweep (README). The other
# versions are the stack defaults. Check with: module spider <name>
: "${MODULES=gcc/13.2.0 cmake fftw gsl python py-numpy}"
# 1: run "module purge" before loading MODULES.
: "${MODULE_PURGE:=1}"
# SLURM partition and QOS of the full job. Jed: one-node jobs of up to 72
# cores go to partition standard (512 GB nodes) with QOS serial (7 days max).
: "${PARTITION:=standard}"
: "${QOS:=serial}"
# SLURM account (sbatch --account). Optional on Jed unless you belong to
# several accounts; empty means the default account.
: "${ACCOUNT:=}"
# Wall time limit of the full job (HH:MM:SS or D-HH:MM:SS). Check it against
# the estimate that "bench_node.sh estimate" prints.
: "${TIME_LIMIT:=12:00:00}"
# Memory per requested core. Jed standard nodes allow about 7000 MB per core
# and reject more at submission (7G would be 7168 MB).
: "${MEM_PER_CPU:=7000M}"
# QOS, cores and time limit of the check job. Jed's debug QOS allows at most
# 18 cores, 2 hours and one job at a time.
: "${CHECK_QOS:=debug}"
: "${CHECK_CPUS:=16}"
: "${CHECK_TIME:=00:30:00}"
# Threads of the smoke runs in the check (at most the cores available).
: "${CHECK_THREADS:=16}"
# Extra CMake arguments for all builds, e.g. "-DCMAKE_CXX_COMPILER=g++".
: "${CMAKE_ARGS:=}"
# Parallel build jobs.
: "${BUILD_JOBS:=8}"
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
# Branch, tag or commit of cracklet-fast; it must contain benchmarks/cases/mode2_*.cc.
: "${FORK_COMMIT:=main}"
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
# Variants, one row each in the report:
#   site        OMP_PROC_BIND and OMP_PLACES left as the site sets them
#   bound       OMP_PROC_BIND=close OMP_PLACES=cores
#   interleave  bound, and memory interleaved over all NUMA nodes with
#               numactl --interleave=all (skipped if numactl is missing)
#   nohugepages bound, with CRACKLET_HUGE_PAGES=0, which turns off the fork's
#               transparent huge page hint (no effect on builds without the switch)
# Each fork variant is compared with the upstream variant of the same binding.
: "${UPSTREAM_VARIANTS:=site bound}"
: "${FORK_VARIANTS:=site bound interleave nohugepages}"
# Required speedup for the PASS line of each row (the project's goal is 10).
: "${MIN_SPEEDUP:=10}"
# Seconds before a single run is killed.
: "${RUN_TIMEOUT:=43200}"

set -uo pipefail

SCRIPT=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/$(basename "${BASH_SOURCE[0]}")
BASELINE=$WORK_DIR/baseline    # upstream clone and builds (build_baseline.sh layout)
FORK=$WORK_DIR/fork            # cracklet-fast clone
FORK_BUILD=$WORK_DIR/fork-build
RESULTS=$WORK_DIR/results
LOGS=$WORK_DIR/logs
FAILURES=$WORK_DIR/failures.txt
NOTES=$WORK_DIR/notes.txt
REPORT=$WORK_DIR/report.txt

say() { echo "[$(date '+%F %T')] $*" | tee -a "$LOGS/bench_node.log"; }
# One line per failure, collected for the report; the job goes on.
failed() { say "FAILED: $*"; echo "$*" >> "$FAILURES"; }
die() { failed "$*"; exit 1; }
# Something the reader should know that is not a failure, such as a skipped variant.
note() { say "NOTE: $*"; echo "$*" >> "$NOTES"; }
# run WRAPPER_VARIABLE_CONTENT CMD...: CMD behind the wrapper (word-split on purpose)
run() { local wrapper=$1; shift; ${wrapper:+$wrapper} "$@"; }
max_threads() { local m=0 t; for t in $THREADS; do [ "$t" -gt "$m" ] && m=$t; done; echo "$m"; }
comma() { echo "$*" | tr ' ' ','; }

setup_dirs() { mkdir -p "$WORK_DIR" "$RESULTS" "$LOGS" && touch "$FAILURES" "$NOTES"; }

load_modules() {
  [ -z "$MODULES" ] && return 0
  if ! type module > /dev/null 2>&1; then
    say "no module command here; using the compilers and libraries on PATH"
    return 0
  fi
  [ "$MODULE_PURGE" = 1 ] && module purge
  local m
  for m in $MODULES; do
    module load "$m" > "$LOGS/module-$m.log" 2>&1 || failed "module load $m (see $LOGS/module-$m.log; try: module spider $m)"
  done
  module list 2>&1 | tee -a "$LOGS/bench_node.log"
}

# --------------------------------------------------------------------------
prepare() {
  load_modules
  command -v git > /dev/null || die "git not found"
  say "fetching cracklet-fast $FORK_COMMIT from $FORK_URL"
  if [ ! -d "$FORK/.git" ]; then
    git clone --quiet "$FORK_URL" "$FORK" || die "git clone $FORK_URL (no internet access here?)"
  fi
  git -C "$FORK" fetch --quiet origin || failed "git fetch in $FORK"
  git -C "$FORK" checkout --quiet --detach "origin/$FORK_COMMIT" 2> /dev/null \
    || git -C "$FORK" checkout --quiet --detach "$FORK_COMMIT" || die "no commit $FORK_COMMIT in $FORK_URL"
  say "cracklet-fast at $(git -C "$FORK" rev-parse HEAD)"
  [ -f "$FORK/benchmarks/cases/mode2_rate_state.cc" ] || die "$FORK_COMMIT has no benchmarks/cases/mode2_rate_state.cc"

  say "building upstream $UPSTREAM_COMMIT and the cases against it (log: $LOGS/build-upstream.log)"
  UPSTREAM_URL=$UPSTREAM_URL CMAKE_ARGS=$CMAKE_ARGS run "$BUILD_WRAPPER" \
    bash "$FORK/benchmarks/build_baseline.sh" "$BASELINE" "$BUILD_JOBS" > "$LOGS/build-upstream.log" 2>&1 \
    || die "upstream build, see $LOGS/build-upstream.log"
  [ "$(git -C "$BASELINE/cracklet" rev-parse HEAD)" = "$UPSTREAM_COMMIT" ] || die "upstream clone is not at $UPSTREAM_COMMIT"

  say "building cracklet-fast with the benchmark cases (log: $LOGS/build-fork.log)"
  # shellcheck disable=SC2086  # CMAKE_ARGS holds several arguments
  { run "$BUILD_WRAPPER" cmake -S "$FORK" -B "$FORK_BUILD" $CMAKE_ARGS -DCMAKE_BUILD_TYPE=Release \
      -DCRACKLET_MULTI_THREADED=ON -DCRACKLET_BENCHMARKS=ON &&
    run "$BUILD_WRAPPER" cmake --build "$FORK_BUILD" -j "$BUILD_JOBS"; } > "$LOGS/build-fork.log" 2>&1 \
    || die "cracklet-fast build, see $LOGS/build-fork.log"
  say "builds ready; next: bash $SCRIPT submit-check, then bash $SCRIPT submit"
}

# --------------------------------------------------------------------------
# Memory per grid point and time per grid point and step, measured with
# benchmarks/run.py on a 16-core AMD EPYC Milan (GCC 13.3), see README.md.
estimate() {
  python3 - "$NX" "$NZ" "$STEPS" "$CASES" "$THREADS" "$UPSTREAM_VARIANTS" "$FORK_VARIANTS" "$REPS" << 'EOF'
import sys
nx, nz, steps = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
cases, threads = sys.argv[4].split(), sys.argv[5].split()
up_variants, fork_variants, reps = sys.argv[6].split(), sys.argv[7].split(), int(sys.argv[8])
# per case: peak RSS in KiB per grid point (upstream, cracklet-fast), and
# microseconds per grid point and step with full histories at 16 threads
# (upstream, cracklet-fast)
MEASURED = {
    "mode2_slip_weakening_3d": (22.1, 16.5, 1.13, 0.077),
    "mode2_rate_state_3d": (22.1, 16.5, 1.27, 0.081),
}
points = nx * nz
# Mean convolution cost relative to full histories over the run (tcut 100,
# beta 0.2; about 1 - 80/t at step t, independent of the grid).
fill = sum(t / 318 if t < 159 else 1 - 79.6 / t for t in range(1, steps + 1)) / steps
# timed runs plus one field dump run per code and case
up_runs = len(threads) * len(up_variants) * reps + 1
fork_runs = len(threads) * len(fork_variants) * reps + 1
print(f"grid {nx}x{nz} ({points} points), {steps} steps, convolution histories {fill:.0%} full on average")
total = 0.0
for c in cases:
    if c not in MEASURED:
        print(f"  {c}: no measurement to estimate from")
        continue
    up_kib, fork_kib, up_us, fork_us = MEASURED[c]
    up_s, fork_s = (points * steps * fill * us * 1e-6 for us in (up_us, fork_us))
    print(f"  {c}: peak memory upstream {points * up_kib / 2**20:.1f} GiB, cracklet-fast "
          f"{points * fork_kib / 2**20:.1f} GiB; one run at 16 threads on the reference machine: "
          f"upstream {up_s / 3600:.2f} h, cracklet-fast {fork_s / 3600:.2f} h")
    total += up_runs * up_s + fork_runs * fork_s
print(f"whole job, if every run took as long as at 16 threads ({up_runs} upstream and {fork_runs} "
      f"cracklet-fast runs per case): {total / 3600:.1f} h on the reference machine. Upstream barely "
      f"gets faster beyond 16 threads (benchmarks/results/many-threads-epyc9654.md), so most of that stays")
EOF
}

# --------------------------------------------------------------------------
cpu_level() {
  # The instruction set level the loader picks for the target clones of the
  # convolution sweep (same test as GCC's clone resolver).
  local dir
  dir=$(mktemp -d "$WORK_DIR/cpu.XXXXXX")
  cat > "$dir/level.c" << 'EOF'
#include <stdio.h>
int main(void) {
  __builtin_cpu_init();
  if (__builtin_cpu_supports("x86-64-v3")) puts("x86-64-v3 (AVX2 and FMA)");
  else puts("default (no AVX2)");
  return 0;
}
EOF
  if ${CC:-cc} -O0 "$dir/level.c" -o "$dir/level" > /dev/null 2>&1; then "$dir/level"; else echo "unknown (could not compile the probe)"; fi
  rm -rf "$dir"
}

check() {
  load_modules
  local ok=1 v
  say "checking tools"
  for tool in c++ cmake python3 git; do
    command -v "$tool" > /dev/null || { failed "$tool not found"; ok=0; }
  done
  v=$(c++ -dumpfullversion 2> /dev/null || echo 0)
  say "C++ compiler: $(c++ --version 2> /dev/null | head -1)"
  if c++ --version 2> /dev/null | grep -qi "g++\|gcc" && [ "${v%%.*}" -lt 12 ]; then
    note "GCC $v is older than 12: cracklet-fast may build without the AVX2 version of its convolution sweep and run baseline SSE2 code (see the sweep line of the report)"
  fi
  python3 -c 'import sys; assert sys.version_info >= (3, 8)' || { failed "python3 is older than 3.8"; ok=0; }
  python3 -c 'import numpy' 2> /dev/null || { failed "numpy not importable (compare.py needs it)"; ok=0; }
  local up_cases=$BASELINE/bench-build/cases fork_cases=$FORK_BUILD/benchmarks/cases
  [ -x "$up_cases/bench_mode2_rate_state" ] || { failed "no upstream build in $up_cases (run prepare first)"; ok=0; }
  [ -x "$fork_cases/bench_mode2_rate_state" ] || { failed "no cracklet-fast build in $fork_cases (run prepare first)"; ok=0; }
  [ "$ok" = 1 ] || return 1

  local nproc t
  nproc=$(python3 -c 'import os; print(len(os.sched_getaffinity(0)))' 2> /dev/null || getconf _NPROCESSORS_ONLN)
  t=$(( nproc < CHECK_THREADS ? nproc : CHECK_THREADS ))
  say "smoke run of both codes at $t threads (64x64, 300 steps) and field comparison"
  rm -rf "$RESULTS/check-upstream" "$RESULTS/check-fork"
  for side in upstream fork; do
    local build=$BASELINE/bench-build
    [ "$side" = fork ] && build=$FORK_BUILD
    run "$UNTIMED_WRAPPER" python3 "$FORK/benchmarks/run.py" --build "$build" --out "$RESULTS/check-$side" \
      --cases "$(comma "$CASES")" --grid 64,64,300 --threads "$t" --reps 1 --reps-top 1 --dump-threads all \
      --label "$side" --session check --timeout 1800 > "$LOGS/check-$side.log" 2>&1 \
      || { failed "smoke run of $side, see $LOGS/check-$side.log"; ok=0; }
  done
  if [ "$ok" = 1 ]; then
    # A difference in the fields is reported but does not stop the job: the
    # timings are still worth having, and the long runs are compared too.
    run "$UNTIMED_WRAPPER" python3 "$FORK/benchmarks/compare.py" "$RESULTS/check-upstream" "$RESULTS/check-fork" \
      --correctness-only > "$RESULTS/check-compare.md" 2>&1 \
      || failed "smoke fields of cracklet-fast differ from upstream, see $RESULTS/check-compare.md"
    tail -1 "$RESULTS/check-compare.md" | tee -a "$LOGS/bench_node.log"
  fi
  estimate | tee -a "$LOGS/bench_node.log"
  [ "$ok" = 1 ] && say "check passed"
  [ "$ok" = 1 ]
}

# --------------------------------------------------------------------------
# Set the environment of a variant; VARIANT_PREFIX is the command put in
# front of its timed runs. Returns 1 when the variant cannot run here.
set_variant() {
  unset OMP_PROC_BIND OMP_PLACES CRACKLET_HUGE_PAGES
  VARIANT_PREFIX=$TIMING_WRAPPER
  case $1 in
    site) ;;
    bound) export OMP_PROC_BIND=close OMP_PLACES=cores ;;
    interleave)
      if ! command -v numactl > /dev/null; then
        note "variant interleave skipped: numactl is not installed on this node"
        return 1
      fi
      export OMP_PROC_BIND=close OMP_PLACES=cores
      VARIANT_PREFIX="${TIMING_WRAPPER:+$TIMING_WRAPPER }numactl --interleave=all" ;;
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

# measure_variant SIDE VARIANT DUMPS: time one code in one variant at every thread count.
measure_variant() {
  local side=$1 variant=$2 dumps=$3 build=$BASELINE/bench-build
  [ "$side" = fork ] && build=$FORK_BUILD
  set_variant "$variant" || return 1
  say "$side, variant $variant: $(comma "$CASES") at ${NX}x${NZ}, $STEPS steps, threads $THREADS"
  python3 "$FORK/benchmarks/run.py" --build "$build" --out "$RESULTS/$side-$variant" --resume \
    --cases "$(comma "$CASES")" --grid "$NX,$NZ,$STEPS" --threads "$(comma "$THREADS")" \
    --reps "$REPS" --reps-top "$REPS" --dump-threads "$dumps" --label "$side $variant" --session "cluster" \
    --timeout "$RUN_TIMEOUT" --exclusive-prefix "$VARIANT_PREFIX" --shared-prefix "$UNTIMED_WRAPPER" \
    > "$LOGS/run-$side-$variant.log" 2>&1 \
    || failed "some runs of $side, variant $variant failed, see $LOGS/run-$side-$variant.log"
  set_variant site
}

measure() {
  local variant ref done_up=" " up_dumps fork_dumps mode
  fork_dumps=$(max_threads)
  # Field dumps (one extra untimed run per code and case at the largest thread
  # count) only in the first variant of each code; variants do not change results.
  up_dumps=$(max_threads)
  for variant in $FORK_VARIANTS; do
    ref=$(upstream_reference "$variant")
    case $done_up in
      *" $ref "*) ;;
      *) measure_variant upstream "$ref" "$up_dumps"; up_dumps=none; done_up="$done_up$ref " ;;
    esac
    measure_variant fork "$variant" "$fork_dumps" || continue
    mode=(--timing-only)
    [ "$fork_dumps" != none ] && mode=()
    fork_dumps=none
    run "$UNTIMED_WRAPPER" python3 "$FORK/benchmarks/compare.py" "$RESULTS/upstream-$ref" "$RESULTS/fork-$variant" \
      "${mode[@]}" --min-speedup "$MIN_SPEEDUP" --markdown "$RESULTS/compare-$variant.md" \
      --json "$RESULTS/compare-$variant.json" > "$LOGS/compare-$variant.log" 2>&1
    case $? in
      0) ;;
      1) failed "compare.py, fork $variant against upstream $ref: a row is below $MIN_SPEEDUP x or a check failed, see $RESULTS/compare-$variant.md" ;;
      *) failed "compare.py, fork $variant against upstream $ref could not compare, see $LOGS/compare-$variant.log" ;;
    esac
  done
  # Upstream variants no fork variant asked for, for completeness.
  for variant in $UPSTREAM_VARIANTS; do
    case $done_up in *" $variant "*) ;; *) measure_variant upstream "$variant" "$up_dumps"; up_dumps=none ;; esac
  done
}

# Whether the fork's library holds the AVX2 clone of the convolution sweep.
sweep_clones() {
  local lib line libs
  line=$(grep -iE "sweep|target.clone" "$LOGS/build-fork.log" 2> /dev/null | head -3)
  echo "configure output: ${line:-not reported}"
  libs=("$FORK_BUILD"/src/libcRacklet.so*)
  lib=${libs[0]}
  [ -e "$lib" ] || lib=
  if [ -z "$lib" ] || ! command -v nm > /dev/null; then
    echo "AVX2 (x86-64-v3) version of the sweep in the library: not reported (no library or no nm)"
  elif nm -C "$lib" 2> /dev/null | grep "modalConvolutionSweep" | grep -q "x86_64_v3"; then
    echo "AVX2 (x86-64-v3) version of the sweep in the library: yes; the loader picks: $(cpu_level)"
  else
    echo "AVX2 (x86-64-v3) version of the sweep in the library: no, the sweep runs baseline x86-64 (SSE2) code"
  fi
}

# The cores this process may use, their NUMA nodes, and the nodes that the
# first N of them (where OMP_PROC_BIND=close OMP_PLACES=cores puts N threads) cover.
cores_and_nodes() {
  python3 - "$THREADS" << 'EOF'
import os, re, sys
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
        print(f"bound, {n} threads: cores {ranges(cpus[:n])}; {nodes(cpus[:n])}")
    else:
        print(f"bound, {n} threads: more threads than cores ({len(cpus)})")
EOF
}

report() {
  {
    echo "cRacklet upstream ($UPSTREAM_COMMIT) against cracklet-fast ($(git -C "$FORK" rev-parse HEAD 2> /dev/null))"
    echo "written $(date -u '+%F %T UTC'), job ${SLURM_JOB_ID:-none}"
    echo "grid ${NX}x${NZ}, $STEPS steps, cases $CASES, threads $THREADS, $REPS repetition(s)"
    echo "variants: upstream $UPSTREAM_VARIANTS; cracklet-fast $FORK_VARIANTS"
    echo
    echo "== CPU (lscpu)"; lscpu 2> /dev/null || echo "lscpu not available"
    echo
    echo "== NUMA (numactl -H)"; numactl -H 2> /dev/null || { echo "numactl not available; lscpu:"; lscpu 2> /dev/null | grep -i numa; }
    echo
    echo "== Cores given to the job (SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK:-unset})"; cores_and_nodes 2>&1
    echo
    echo "== Transparent huge pages"
    for f in enabled defrag; do
      echo "$f: $(cat /sys/kernel/mm/transparent_hugepage/$f 2> /dev/null || echo "not readable")"
    done
    echo
    echo "== Compiler"; c++ --version 2> /dev/null | head -1
    echo "== CMake"; cmake --version 2> /dev/null | head -1
    echo "== Modules"; { type module > /dev/null 2>&1 && module list 2>&1; } || echo "none"
    echo "== Convolution sweep of cracklet-fast"; sweep_clones
    echo
    echo "== Wall time in seconds (median over repetitions), set-up, time loop, last fifth of the steps, peak RSS"
    echo "speedup: upstream with the same binding divided by cracklet-fast, whole run and last fifth"
    python3 - "$RESULTS" "$UPSTREAM_VARIANTS" "$FORK_VARIANTS" << 'EOF'
import json, sys
from pathlib import Path
results, up_variants, fork_variants = Path(sys.argv[1]), sys.argv[2].split(), sys.argv[3].split()
def load(side, variant):
    path = results / f"{side}-{variant}" / "results.json"
    if not path.exists():
        return {}
    return {(s["case"], s["threads"]): s for s in json.loads(path.read_text())["summary"]}
def ref(variant):
    want = "site" if variant == "site" else "bound"
    return want if want in up_variants else up_variants[0]
rows = [("upstream", v, load("upstream", v)) for v in up_variants] + \
       [("fork", v, load("fork", v)) for v in fork_variants]
keys = sorted({k for _, _, d in rows for k in d})
for case, threads in keys:
    print(f"\n{case}, {threads} threads")
    print(f"  {'code and variant':26s} {'whole':>8s} {'set-up':>7s} {'loop':>8s} {'last 5th':>8s} {'RSS GiB':>7s} "
          f"{'speedup':>7s} {'last 5th':>8s}")
    for side, variant, d in rows:
        s = d.get((case, threads))
        name = f"{'upstream' if side == 'upstream' else 'cracklet-fast'} {variant}"
        if s is None:
            print(f"  {name:26s} not run")
            continue
        if "wall_median_s" not in s:
            print(f"  {name:26s} failed")
            continue
        g = lambda k: s.get(k)
        f = lambda x, w, p: f"{x:{w}.{p}f}" if x is not None else f"{'':{w}s}"
        line = (f"  {name:26s} {f(g('wall_median_s'), 8, 1)} {f(g('setup_s_median'), 7, 1)} "
                f"{f(g('solve_s_median'), 8, 1)} {f(g('tail_s_median'), 8, 1)} {g('max_rss_mib') / 1024:7.2f}")
        if side == "fork":
            u = load("upstream", ref(variant)).get((case, threads), {})
            if "wall_median_s" in u:
                line += f" {u['wall_median_s'] / s['wall_median_s']:7.2f}"
                if u.get("tail_s_median") and s.get("tail_s_median"):
                    line += f" {u['tail_s_median'] / s['tail_s_median']:8.2f}"
        print(line)
EOF
    echo
    echo "== Field comparison (cracklet-fast against upstream, same thread count)"
    tail -1 "$RESULTS/compare-${FORK_VARIANTS%% *}.md" 2> /dev/null || echo "not available"
    echo "full reports: $RESULTS/compare-*.md"
    echo
    echo "== Notes"
    if [ -s "$NOTES" ]; then cat "$NOTES"; else echo "none"; fi
    echo
    echo "== Failures"
    if [ -s "$FAILURES" ]; then cat "$FAILURES"; else echo "none"; fi
  } > "$REPORT" 2>&1
  say "report written to $REPORT"
}

# --------------------------------------------------------------------------
submit() { # submit MODE CPUS QOS TIME
  command -v sbatch > /dev/null || die "sbatch not found: run 'bash $SCRIPT ${1}' on the node instead"
  local args=(--job-name "cracklet-$1" --nodes 1 --ntasks 1 --cpus-per-task "$2" --mem-per-cpu "$MEM_PER_CPU"
              --partition "$PARTITION" --qos "$3" --time "$4" --output "$LOGS/slurm-%j.out")
  [ -n "$ACCOUNT" ] && args+=(--account "$ACCOUNT")
  say "sbatch ${args[*]} $SCRIPT $1"
  # The job sees the settings of this shell (sbatch exports the environment).
  export WORK_DIR MODULES MODULE_PURGE CHECK_THREADS CMAKE_ARGS UPSTREAM_URL UPSTREAM_COMMIT FORK_URL FORK_COMMIT THREADS \
    CASES NX NZ STEPS REPS UPSTREAM_VARIANTS FORK_VARIANTS MIN_SPEEDUP RUN_TIMEOUT BUILD_WRAPPER TIMING_WRAPPER UNTIMED_WRAPPER
  sbatch "${args[@]}" "$SCRIPT" "$1"
}

setup_dirs
# failures and notes of this invocation only
[ -n "${1:-}" ] && [ "$1" != estimate ] && : > "$FAILURES" && : > "$NOTES"
case ${1:-} in
  prepare) prepare ;;
  estimate) estimate ;;
  check) check; status=$?; report; exit $status ;;
  job)
    if check; then measure; else failed "check failed, measurements skipped"; fi
    report ;;
  submit-check) submit check "$CHECK_CPUS" "$CHECK_QOS" "$CHECK_TIME" ;;
  submit) submit job "$(max_threads)" "$QOS" "$TIME_LIMIT" ;;
  *) sed -n '2,17p' "$SCRIPT" | sed 's/^# \{0,1\}//'; exit 2 ;;
esac
