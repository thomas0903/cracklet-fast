#!/bin/bash
# Usage: tools/compat/run_examples.sh <build_A> <build_B> <seconds> <work dir> [python]
#
# Runs every C++ example program of two cRacklet build trees (and with
# "python" every Python example script, against each build's module) for at
# most <seconds> each, one thread, in scratch copies of the example
# directories under <work dir>/{a,b}. Inputs: kernel files from the build tree,
# input files from the source tree, as compare_test_outputs.sh does.
#
# For each example it prints how each build ended (exit status, or "timeout"
# when it was still running) and, when both finished, whether the exit
# statuses, stdout and every written file are identical (Simulation_Summary.cra
# without its date and sources block). A program that runs into the time limit
# in both builds, or in A only, only shows that it starts and runs; its
# partial outputs are not compared. One that finishes in A and runs into the
# limit in B counts as a difference. The script exits with 1 if an example
# differs or is missing in B, or if no example was compared at all.
# EXAMPLES, a regular expression, limits the run to matching examples.
# SEQUENTIAL=1 runs the two builds one after the other (for examples that need
# more than half of the memory).
# PYTHON selects the interpreter for the Python examples (they need numpy and
# matplotlib).
set -uo pipefail
command -v timeout > /dev/null || { echo "run_examples.sh needs timeout (GNU coreutils)" >&2; exit 2; }
A=$(realpath "$1"); B=$(realpath "$2"); T=$3; work=$4; with_python=${5:-}
mkdir -p "$work"; work=$(realpath "$work")
source_dir() { grep -E "^CMAKE_HOME_DIRECTORY" "$1/CMakeCache.txt" | cut -d= -f2; }

prepare() { # <build> <label> <example dir relative to examples/> <name>
  local bld=$1 label=$2 dir=$3 name=$4 src; src=$(source_dir "$bld")
  local run="$work/$label/$dir/$name"
  rm -rf "$run"; mkdir -p "$run/out" "$run/output_viscoelastic"
  [ -d "$bld/examples/$dir" ] && find "$bld/examples/$dir" -maxdepth 1 -type f -name "*.dat" -exec cp {} "$run/" \;
  find "$src/examples/$dir" -maxdepth 1 -type f \( -name "*.cra" -o -name "*.txt" -o -name "*.py" \) \
    -exec cp {} "$run/" \;
  if [ "${dir%%/*}" = python ]; then
    # the Python examples are not built: take every kernel file from the sources
    for k in "$src"/pre-computed-kernels/*.dat; do
      cp "$k" "$run/"; cp "$k" "$run/$(basename "${k%.dat}")b.dat"
    done
  fi
  echo "$run"
}

run_one() { # <build> <label> <dir> <name> <command...>
  local bld=$1 label=$2 dir=$3 name=$4; shift 4
  local run; run=$(prepare "$bld" "$label" "$dir" "$name")
  (cd "$run" && OMP_NUM_THREADS=1 MPLBACKEND=Agg \
     PYTHONPATH="$bld/python:$bld/python/cracklet" timeout "$T" "$@" > stdout.log 2> stderr.log
   echo $? > exit_code)
}

# Small arguments for the examples that need some (see the usage line each
# example prints); the others run with their defaults.
example_args() {
  case "$1" in
    002_2d_heterog/andrews_transition) echo "out/" ;;
    002_2d_heterog/cst_speed_fracture) echo "0.5 loading.cra 1 out/ 2000 512" ;;
    003_3d_asperity/single_asp_3d) echo "out/ 1 64 1000" ;;
    004_crack_front_waves/cst_speed_fracture_2d_3d) echo "1 input_file.cra out/" ;;
    005_friction/mode_III_dual_slip_weakening|005_friction/mode_III_exponential_slip_weakening|\
    005_friction/mode_III_multi_slip_weakening) echo "out/ 256 6000" ;;
    005_friction/mode_I*_slip_weakening) echo "out/ 256 2000" ;;
    005_friction/mode_III_rate_and_state) echo "out/ 1 0.5 256 input_rate_and_state.cra" ;;
    005_friction/mode_II_rate_and_state) echo "out/ 1 0.5 256" ;;
    005_friction/rate_and_state_hybrid*) echo "classic 0.2 1000 out/" ;;
    005_friction/travelling_pulse) echo "out/ 1024 2000" ;;
    006_viscoelastic/viscoelastic) echo "out/" ;;
    007_rough_surfaces/onset_of_sliding) echo "out/ 200" ;;
    profiling/size_checking) echo "64 16 10" ;;
    python/004-mode-III-slip-weakening/*) echo "out/ 256 6000" ;;
    *) echo "" ;;
  esac
}

normalise() { sed -e '/Sources information:/,/More details about the version/d' -e '/Date and Time:/d' "$1"; }

compare_runs() { # <dir> <name>
  local ra="$work/a/$1/$2" rb="$work/b/$1/$2" ea eb
  ea=$(cat "$ra/exit_code"); eb=$(cat "$rb/exit_code")
  local da="exit $ea" db="exit $eb"
  [ "$ea" = 124 ] && da="timeout"; [ "$eb" = 124 ] && db="timeout"
  local verdict=""
  if [ "$eb" = 124 ] && [ "$ea" != 124 ]; then
    verdict="B did not finish in ${T}s, A did"; status=1
  elif [ "$ea" = 124 ] || [ "$eb" = 124 ]; then
    verdict="not compared (did not finish in ${T}s)"
  else
    compared=$((compared+1))
    local diffs=0
    if [ "$ea" != "$eb" ]; then diffs=1; echo "    different exit status"; fi
    for f in $(cd "$ra" && find . -type f ! -name exit_code ! -name stderr.log | sort); do
      if [ ! -e "$rb/$f" ]; then diffs=$((diffs+1)); echo "    only in A: $f"; continue; fi
      case "$f" in
        *Simulation_Summary.cra) cmp -s <(normalise "$ra/$f") <(normalise "$rb/$f") ;;
        *) cmp -s "$ra/$f" "$rb/$f" ;;
      esac || { diffs=$((diffs+1)); echo "    different: $f"; }
    done
    if [ $diffs = 0 ]; then verdict="all files identical"; else verdict="$diffs difference(s)"; status=1; fi
  fi
  printf "%-60s A: %-8s B: %-8s %s\n" "$1/$2" "$da" "$db" "$verdict"
}

examples=$(cd "$A/examples" && find . -mindepth 2 -maxdepth 2 -type f -perm -u+x ! -name "*.py" ! -name "*.sh" \
           | sed 's|^\./||' | sort)
launch() { if [ "${SEQUENTIAL:-0}" = 1 ]; then "$@"; else "$@" & fi; }
status=0 compared=0

for e in $examples; do
  [[ "$e" =~ ${EXAMPLES:-.} ]] || continue
  dir=$(dirname "$e"); name=$(basename "$e")
  if [ ! -x "$B/examples/$e" ]; then printf "%-60s missing in B (not built)\n" "$e"; status=1; continue; fi
  args=$(example_args "$e")
  launch run_one "$A" a "$dir" "$name" "$A/examples/$e" $args
  launch run_one "$B" b "$dir" "$name" "$B/examples/$e" $args
  wait
  compare_runs "$dir" "$name"
done

if [ "$with_python" = python ]; then
  src=$(source_dir "$A")
  for script in $(cd "$src/examples" && find python -name "*.py" ! -name utils.py | sort); do
    [[ "$script" =~ ${EXAMPLES:-.} ]] || continue
    dir=$(dirname "$script"); name=$(basename "$script")
    args=$(example_args "$script")
    launch run_one "$A" a "$dir" "$name" "${PYTHON:-python3}" "$name" $args
    launch run_one "$B" b "$dir" "$name" "${PYTHON:-python3}" "$name" $args
    wait
    compare_runs "$dir" "$name"
  done
fi
if [ "$compared" = 0 ]; then echo "no example was compared"; status=1; fi
exit $status
