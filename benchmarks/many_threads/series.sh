#!/usr/bin/env bash
# Pick idle cores and run one pair_run.py series in a container.
#
# usage: series.sh <name> <image> <ncores> "<pick_cores options>" <mems|-|local> <memory> \
#                  [docker args...] -- <pair_run.py options>
#        series.sh ... -- --raw <command run in the container's work folder>
#
# Waits up to five minutes for pick_cores.py to find <ncores> idle physical
# cores, then tops the set up with the least busy cores (pick_cores.py --fill),
# and runs pair_run.py in a container pinned to them with OMP_NUM_THREADS
# equal to <ncores>. Cores of other series running from the same folder
# (series/*.active) are never picked. <mems> "local" pins the memory to the nodes of the chosen
# cores. In the pair_run.py options, @NODES@ becomes the nodes of the chosen
# cores and @FREENODE@ the one of them with the most free memory. Results land in series/<name>/out, the container log in series/<name>.log.
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
name=$1 image=$2 n=$3 pick=$4 mems=$5 memory=$6
shift 6
docker_args=()
while [ $# -gt 0 ] && [ "$1" != -- ]; do docker_args+=("$1"); shift; done
shift
dir=$here/series/$name
mkdir -p "$dir"
cp "$here/pair_run.py" "$dir/"
cpus=""
for attempt in $(seq 6); do
  fill=""
  [ "$attempt" = 6 ] && fill=--fill
  # shellcheck disable=SC2086
  busy=$(cat "$here"/series/*.active 2> /dev/null | paste -sd, -)
  if out=$(python3 "$here/pick_cores.py" "$n" $pick $fill ${busy:+--exclude "$busy"} 2> "$dir.pick"); then
    read -r cpus nodes <<< "$out"
    break
  fi
  sleep 60
done
[ -z "$cpus" ] && { echo "series.sh: no $n idle cores for $name" >&2; exit 1; }
[ "$mems" = local ] && mems=$nodes
freenode=$(for node in ${nodes//,/ }; do
  echo "$(awk '/MemFree/ {print $4}' "/sys/devices/system/node/node$node/meminfo") $node"
done | sort -rn | head -1 | cut -d' ' -f2)
set -- "${@//@NODES@/$nodes}"
set -- "${@//@FREENODE@/$freenode}"
echo "$cpus" > "$dir.active"
trap 'rm -f "$dir.active"' EXIT
echo "series.sh: $name on cores $cpus (NUMA nodes $nodes), mems $mems, $(cat "$dir.pick")" | tee "$dir.cores"
if [ "${1:-}" = --raw ]; then
  # Another command than pair_run.py, run in the container's work folder
  shift
  command=("$@")
else
  command=(python3 /opt/cf/fork/benchmarks/many_threads/pair_run.py --threads "$n" --out /tmp/work/out
           --note "cores=$cpus+nodes=$nodes+mems=$mems" "$@")
fi
cp "$here"/perf_*.* "$here"/nothp.py "$dir/" 2> /dev/null
"$here/in_container.sh" "$dir" "$image" "$cpus" "$mems" "$memory" ${docker_args[@]+"${docker_args[@]}"} -- \
  "${command[@]}"
cat "$dir.cores" >> "$dir.log"
