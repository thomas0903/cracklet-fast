#!/usr/bin/env bash
# Run one measurement series in a throw-away container and stream its folder
# in and out with tar (for hosts where bind mounts of the home folder fail).
#
# usage: in_container.sh <dir> <image> <cpus> <mems|-> <memory> [docker args...] -- <command>
# (<command> is passed through bash -c: arguments must not contain blanks)
#
# <dir> is copied to /tmp/work in the container (it must hold pair_run.py);
# <command> runs there, with its output in <dir>.log; afterwards /tmp/work is
# copied back into <dir>. Large files must be deleted by <command> before it
# ends. <mems> is the --cpuset-mems value or - for none. NET=host in the
# environment gives the container network access (for steps that download).
set -uo pipefail
dir=$1 image=$2 cpus=$3 mems=$4 memory=$5
shift 5
extra=()
while [ $# -gt 0 ] && [ "$1" != -- ]; do extra+=("$1"); shift; done
shift
command=$*
name=${NAME_PREFIX:-cf}-$(basename "$dir")
mem_args=()
[ "$mems" != - ] && mem_args=(--cpuset-mems "$mems")
inner="mkdir -p /tmp/work && tar -xf - -C /tmp/work
mkdir -p /opt/cf/fork/benchmarks/many_threads && cp /tmp/work/pair_run.py /opt/cf/fork/benchmarks/many_threads/
( cd /tmp/work && $command ) 1>&2
tar -C /tmp/work -cf - ."
{
  echo "in_container: $(date -u +%FT%TZ) image $image cpus $cpus mems $mems memory $memory ${extra[*]}"
  echo "in_container: uptime $(uptime)"
} > "$dir.log"
tar -C "$dir" -cf - . |
  docker run -i --rm --name "$name" --network "${NET:-none}" --cpuset-cpus "$cpus" ${mem_args[@]+"${mem_args[@]}"} \
    --memory "$memory" --memory-swap "$memory" --user "$(id -u):$(id -g)" \
    ${extra[@]+"${extra[@]}"} "$image" bash -c "$inner" 2>> "$dir.log" |
  tar -C "$dir" -xf -
status=("${PIPESTATUS[@]}")
echo "in_container: $(date -u +%FT%TZ) done, pipe status ${status[*]}, uptime $(uptime)" >> "$dir.log"
