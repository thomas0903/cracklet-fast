#!/usr/bin/env bash
# Profile one benchmark run with perf and group the samples by stage.
#
# usage: perf_profile.sh <cases dir> <threads> <out dir> <case> <case args...>
#
# Runs in a container started with --cap-add PERFMON (the default seccomp
# profile then allows perf_event_open). Writes <out dir>/t<threads>-*.txt:
# the flat profile of all threads, the per-thread sample counts, the flat
# profile of the main thread, and stages.md from perf_stages.py. perf.data
# stays in /tmp of the container.
set -eu  # no pipefail: head closes its pipe early
cases=$1 threads=$2 out=$3 case=$4
shift 4
here=$(cd "$(dirname "$0")" && pwd)
perf=$(ls /usr/lib/linux-tools/*/perf | head -1)
mkdir -p "$out" /tmp/perf-run
data=/tmp/perf-t$threads.data
cd "$cases"
start=$(date +%s%N)
OMP_NUM_THREADS=$threads "$perf" record -q -F 499 -o "$data" -- "./bench_$case" --out /tmp/perf-run "$@" \
  > "$out/t$threads-run.txt" 2>&1
echo "wall_s $(( ($(date +%s%N) - start) / 1000000 ))e-3" >> "$out/t$threads-run.txt"
report() { "$perf" report -i "$data" --stdio --no-children "$@" 2> /dev/null; }
report --sort dso,sym | grep -v '^#' | grep -v '^$' | head -80 > "$out/t$threads-all.txt"
# perf's "pid" key is the thread: one line "share tid:command" per thread
report --sort pid | grep -v '^#' | grep -v '^$' > "$out/t$threads-threads.txt"
# The main thread has the lowest thread id (it equals the process id)
main=$(sed -n 's/.*%[[:space:]]*\([0-9]*\):.*/\1/p' "$out/t$threads-threads.txt" | sort -n | head -1)
report --sort dso,sym --percentage relative --tid "$main" | grep -v '^#' | grep -v '^$' | head -60 > "$out/t$threads-main.txt"
python3 "$here/perf_stages.py" "$out/t$threads-all.txt" "$out/t$threads-main.txt" > "$out/t$threads-stages.md"
rm -rf "$data" /tmp/perf-run
cat "$out/t$threads-stages.md"
