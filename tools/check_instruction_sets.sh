#!/bin/bash
# Runs a build under Intel SDE as an AVX2 machine and as an AVX-512 machine
# and requires the same bits from both.
#
# Usage: tools/check_instruction_sets.sh <sde64> <build dir> <work dir>
#
# The sweep in src/modal_convolution_engine.cc is compiled for several x86-64
# levels (target_clones) and the loader picks one from the CPUID of the
# machine; libm and FFTW choose their own code paths the same way. SDE
# emulates the CPUID and the instructions of another CPU, so the same build
# runs as on a Haswell (sde64 -hsw, AVX2) and as on an Ice Lake server
# (sde64 -icx, AVX-512, the CPU of the maintainers' cluster nodes), whatever
# the CPU of the machine running this script.
#
#  1. Which clone runs: SDE's instruction count per function must show the
#     AVX2 clone of modalConvolutionSweep under -hsw (x86-64-v3, or avx2_fma
#     in a GCC 11 build), and under -icx the x86-64-v4 clone if the library
#     has one, else the AVX2 clone. Fails if the build has no clones.
#  2. The unit tests of the engine, the kernel table, the convolutions of the
#     model and the large OpenMP teams, under -icx.
#  3. Test programs under -hsw and under -icx: stdout, exit status and every
#     file they write must be byte-identical, and stdout must match the
#     .verified reference. Then the asperity_3d benchmark case (with the block
#     buffer and histories longer than one sweep tile) the same way, if the
#     build has the benchmark cases (-DCRACKLET_BENCHMARKS=ON).
#
# Needs a build with tests (-DCRACKLET_TESTS=ON) and nm. OMP_NUM_THREADS is
# taken from the environment. Exit status 0 if every check passed.
set -uo pipefail

if [ $# -ne 3 ]; then
  sed -n '2,29p' "$0"
  exit 2
fi
sde=$1
build=$(cd "$2" && pwd)
mkdir -p "$3"
work=$(cd "$3" && pwd)
src=$(grep -E '^CMAKE_HOME_DIRECTORY' "$build/CMakeCache.txt" | cut -d= -f2)
status=0
fail() { echo "FAIL: $*"; status=1; }

# --- 1. Which clone runs ---------------------------------------------------
# A short engine test is enough: the clone is chosen once, when the library
# is loaded.
library=$(find "$build/src" -maxdepth 1 -name 'libcRacklet.*' -type f | head -n 1)
# (grep reads all of nm's output: with grep -q, nm could fail on a closed pipe)
if nm -C "$library" | grep 'modalConvolutionSweep.*clone \.avx2_fma' > /dev/null; then
  avx2_clone=avx2_fma
else
  avx2_clone=arch_x86_64_v3
fi
if nm -C "$library" | grep 'modalConvolutionSweep.*clone \.arch_x86_64_v4' > /dev/null; then
  avx512_clone=arch_x86_64_v4
else
  avx512_clone=$avx2_clone
fi
for chip in icx hsw; do
  case $chip in
    icx) expected=$avx512_clone ;;
    hsw) expected=$avx2_clone ;;
  esac
  mix="$work/mix-$chip.txt"
  (cd "$build/tests/unit" &&
     "$sde" -$chip -mix -omix "$mix" -- ./unit_tests \
       --gtest_filter=ModalConvolutionEngine.MatchesLegacyManager > "$work/mix-$chip.log" 2>&1) ||
    fail "unit test under sde64 -$chip -mix (see $work/mix-$chip.log)"
  clones=$(grep -o 'modalConvolutionSweep([^)]*) (\.[a-z0-9_]*)' "$mix" | sed 's/.*(\.\(.*\))/\1/' | sort -u)
  if [ "$clones" = "$expected" ]; then
    echo "sde64 -$chip: the sweep ran as the $expected clone only"
  else
    fail "sde64 -$chip: expected the sweep to run as the $expected clone only, SDE saw: ${clones:-no clone}"
  fi
done

# --- 2. Unit tests under -icx ----------------------------------------------
filter='ModalConvolutionEngine.*:PreintegratedKernels.*:SpectralModelConvolutions.*:LargeTeams.*'
if (cd "$build/tests/unit" &&
      "$sde" -icx -- ./unit_tests --gtest_filter="$filter" > "$work/unit-icx.log" 2>&1); then
  echo "sde64 -icx: $(grep -E '^\[  PASSED  \]' "$work/unit-icx.log")"
else
  tail -n 40 "$work/unit-icx.log"
  fail "unit tests under sde64 -icx"
fi

# --- 3. Test programs, AVX2 machine against AVX-512 machine ------------------
# Runs a program in a fresh directory with its input files, under one chip.
# run <chip> <dir> <name> <command...>; the command runs in tests/<dir>
run() {
  local chip=$1 dir=$2 name=$3; shift 3
  local out="$work/$chip/$dir/$name"
  rm -rf "$out"
  mkdir -p "$out"
  find "$build/tests/$dir" -maxdepth 1 -type f -name '*.dat' -exec cp {} "$out/" \;
  find "$src/tests/$dir" -maxdepth 1 -type f \( -name '*.cra' -o -name '*.txt' \) -exec cp {} "$out/" \;
  (cd "$out" && "$sde" -$chip -- "$@" > stdout.log 2> stderr.log; echo $? > exit_code)
}

# Compares the two runs file by file. Simulation_Summary.cra holds the date.
compare() {
  local dir=$1 name=$2 a="$work/hsw/$1/$2" b="$work/icx/$1/$2" f ok=1
  for f in $(cd "$a" && find . -type f | sort); do
    case "$f" in
      *Simulation_Summary.cra)
        cmp -s <(grep -v 'Date and Time:' "$a/$f") <(grep -v 'Date and Time:' "$b/$f") ;;
      *) cmp -s "$a/$f" "$b/$f" ;;
    esac || { fail "$dir/$name: $f differs between -hsw and -icx"; ok=0; }
  done
  [ "$(cd "$a" && find . -type f | wc -l)" = "$(cd "$b" && find . -type f | wc -l)" ] ||
    { fail "$dir/$name: the two runs wrote different files"; ok=0; }
  [ "$(cat "$b/exit_code")" = 0 ] || { fail "$dir/$name exited with status $(cat "$b/exit_code")"; ok=0; }
  if [ -f "$src/tests/$dir/$name.verified" ]; then
    diff -w -q "$b/stdout.log" "$src/tests/$dir/$name.verified" > /dev/null ||
      { fail "$dir/$name: output differs from $name.verified"; ok=0; }
  fi
  [ $ok = 1 ] && echo "$dir/$name: identical under -hsw and -icx ($(cd "$a" && find . -type f | wc -l) files)"
}

# Every interface law of the test suite, 2D and 3D, at the shorter tests
programs="asperity_3d/test_asperity asperity_3d/test_asperity_restart
bima_fract_3d/test_alu_homa3d bima_fract_3d/test_alu_homa3d_restart
cohesive_law_viscoelastic/test_cohesive_viscoelastic
cohesive_law_viscoelastic/test_convergence_high_vlim
friction/test_rate_and_state_PMMA_exponential
cRacklet_engine/test_multimodal_convolution"
for program in $programs; do
  dir=$(dirname "$program")
  name=$(basename "$program")
  for chip in hsw icx; do
    run $chip "$dir" "$name" "$build/tests/$program"
  done
  compare "$dir" "$name"
done

cases="$build/benchmarks/cases"
if [ -x "$cases/bench_asperity_3d" ]; then
  for chip in hsw icx; do
    out="$work/$chip/bench/asperity_3d"
    rm -rf "$out"
    mkdir -p "$out"
    (cd "$cases" && "$sde" -$chip -- ./bench_asperity_3d --nx 128 --nz 64 --steps 300 --dump \
       --out "$out" > "$out.log" 2>&1) || fail "bench_asperity_3d under sde64 -$chip"
  done
  if diff -r -q -x 'Simulation_Summary.cra' -x 'case.json' "$work/hsw/bench/asperity_3d" \
       "$work/icx/bench/asperity_3d"; then
    echo "asperity_3d 128x64, 300 steps: fields identical under -hsw and -icx"
  else
    fail "asperity_3d 128x64: the fields differ between -hsw and -icx"
  fi
fi

if [ $status = 0 ]; then echo "PASS"; else echo "FAILED"; fi
exit $status
