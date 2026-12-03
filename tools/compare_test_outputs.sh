#!/bin/bash
# Usage: tools/compare_test_outputs.sh <build A> <build B> [threads] [filter]
#
# Checks that two builds of cRacklet give the same bits on the test programs.
# Runs every C++ test program of both build trees (tests/<dir>/test_*) in a
# scratch directory with its input files and compares, byte for byte, stdout,
# stderr, the exit status and every file the program wrote.
# Simulation_Summary.cra is compared without its "Date and Time" line and its
# "Sources information" block, which differ between any two builds.
#
#   threads  OMP_NUM_THREADS for every program (default 1)
#   filter   extended regular expression: only the programs whose
#            <dir>/<name> matches run, e.g. friction or 'asperity_3d/test_asperity$'
#
# Both builds need the tests (-DCRACKLET_TESTS=ON). Each program may run for
# COMPARE_TIMEOUT seconds (default 3600) if timeout or gtimeout is installed.
# Without either (older macOS), a program that hangs stops the script.
#
# The last line is the verdict, and the exit status says the same:
#   IDENTICAL: ...  exit 0. Every program exited with status 0 in both builds
#                   and wrote the same bytes.
#   DIFFERENT: ...  exit 1. The lines above name each file that differs, each
#                   file only one build wrote, and each program that failed or
#                   timed out. The outputs are kept; the verdict says where.
#   ERROR: ...      exit 2. Wrong arguments, or no test program to run.
set -uo pipefail

error() { echo "ERROR: $*"; exit 2; }
if [ $# -lt 2 ] || [ $# -gt 4 ]; then
  sed -n '2,25s/^# \{0,1\}//p' "$0" >&2
  error "expected 2 to 4 arguments, got $#"
fi
for build in "$1" "$2"; do
  [ -f "$build/CMakeCache.txt" ] || error "$build is not a CMake build directory"
  [ -d "$build/tests" ] || error "$build has no tests (configure it with -DCRACKLET_TESTS=ON)"
done
A=$(cd "$1" && pwd -P)
B=$(cd "$2" && pwd -P)
threads=${3:-1}
filter=${4:-.}
case $threads in '' | 0 | *[!0-9]*) error "threads must be a positive integer, got '$threads'" ;; esac
export OMP_NUM_THREADS=$threads
seconds=${COMPARE_TIMEOUT:-3600}
timeout_command=$(command -v timeout || command -v gtimeout || true)

# The test programs of a build as <dir>/<name>, sorted, filtered.
programs() {
  (cd "$1/tests" && find . -mindepth 2 -maxdepth 2 -type f -perm -u+x -name 'test_*' ! -name '*.py') |
    sed 's|^\./||' | grep -E -- "$filter" | sort
}
nb_programs=$(programs "$A" | wc -l | tr -d ' ')
[ "$nb_programs" -gt 0 ] || error "no test program in $A/tests matches '$filter'"

with_time_limit() {
  if [ -n "$timeout_command" ]; then "$timeout_command" "$seconds" "$@"; else "$@"; fi
}

# Runs every test program of build $1 under $work/$2/<dir>/<name>.
work=$(mktemp -d)
run_tree() {
  local build=$1 out="$work/$2" src program
  src=$(grep '^CMAKE_HOME_DIRECTORY' "$build/CMakeCache.txt" | cut -d= -f2)
  programs "$build" | while IFS= read -r program; do
    local dir=${program%/*} run="$out/$program"
    mkdir -p "$run"
    # Kernel files from the build tree, input files from the source tree: the
    # build tree also holds whatever earlier ctest runs wrote there.
    find "$build/tests/$dir" -maxdepth 1 -type f -name 'nu_*.dat' -exec cp {} "$run/" \;
    find "$src/tests/$dir" -maxdepth 1 -type f -name '*.cra' -exec cp {} "$run/" \;
    (cd "$run" && with_time_limit "$build/tests/$program" > stdout.log 2> stderr.log
     echo $? > exit_code)
  done
}
# Both builds side by side only when that does not oversubscribe the cores.
if [ $((2 * threads)) -le "$(getconf _NPROCESSORS_ONLN)" ]; then
  run_tree "$A" A & run_tree "$B" B & wait
else
  run_tree "$A" A; run_tree "$B" B
fi

nb_problems=0
problem() { echo "$*"; nb_problems=$((nb_problems + 1)); }
files() { (cd "$work/$1" && find . -type f | sed 's|^\./||' | sort); }
without_build_info() { sed -e '/Sources information:/,/More details about the version/d' -e '/Date and Time:/d' "$1"; }

while IFS= read -r f; do
  if [ ! -e "$work/B/$f" ]; then problem "only in A: $f"; continue; fi
  case "$f" in
    */Simulation_Summary.cra) cmp -s <(without_build_info "$work/A/$f") <(without_build_info "$work/B/$f") ;;
    *) cmp -s "$work/A/$f" "$work/B/$f" ;;
  esac || problem "differs: $f"
done < <(files A)
while IFS= read -r f; do
  [ -e "$work/A/$f" ] || problem "only in B: $f"
done < <(files B)

# A program that crashed or timed out in both builds may have written the
# same bytes in both; it still fails the comparison.
for side in A B; do
  while IFS= read -r f; do
    code=$(cat "$work/$side/$f")
    if [ "$code" = 124 ] && [ -n "$timeout_command" ]; then
      problem "timed out in $side: ${f%/exit_code} (after $seconds s)"
    elif [ "$code" != 0 ]; then
      problem "failed in $side: ${f%/exit_code} (exit status $code)"
    fi
  done < <(files "$side" | grep '/exit_code$')
done

if [ "$nb_problems" -eq 0 ]; then
  nb_files=$(files A | wc -l | tr -d ' ')
  rm -rf "$work"
  echo "IDENTICAL: $nb_files files from $nb_programs test programs, OMP_NUM_THREADS=$threads"
  exit 0
fi
echo "DIFFERENT: $nb_problems problems in $nb_programs test programs, OMP_NUM_THREADS=$threads, outputs kept in $work"
exit 1
