#!/usr/bin/env bash
# Build the upstream cRacklet baseline and the benchmark cases against it.
#
# usage: benchmarks/build_baseline.sh <dir> [jobs]
#
#   <dir>/cracklet          upstream clone at the pinned commit
#   <dir>/cracklet/build    Release + OpenMP build of the library
#   <dir>/bench-build       benchmark cases linked to that library
#                           (pass this to run.py --build)
#
# Environment:
#   UPSTREAM_URL   repository to clone (default: the upstream GitLab project;
#                  any clone that contains the pinned commit works)
#   CMAKE_ARGS     extra arguments for both configure steps, for example
#                  "-DCMAKE_CXX_COMPILER=g++-15 -DCMAKE_Fortran_COMPILER=gfortran-15"
#
# Rerunning reuses an existing clone and build.
set -euo pipefail

UPSTREAM_URL=${UPSTREAM_URL:-https://gitlab.com/cracklet/cracklet.git}
UPSTREAM_COMMIT=64520a3cec59c8c3db0bd5d5636395d969005c71

if [ $# -lt 1 ]; then
  sed -n '2,19p' "$0" | sed 's/^# \{0,1\}//'
  exit 2
fi

mkdir -p "$1"
dir=$(cd "$1" && pwd)
jobs=${2:-$(getconf _NPROCESSORS_ONLN)}
bench_src=$(cd "$(dirname "$0")" && pwd)
src=$dir/cracklet
generator=()
if command -v ninja > /dev/null; then
  generator=(-G Ninja)
fi
read -r -a extra <<< "${CMAKE_ARGS:-}"

if [ ! -d "$src/.git" ]; then
  git clone --quiet "$UPSTREAM_URL" "$src"
fi
if ! git -C "$src" cat-file -e "$UPSTREAM_COMMIT^{commit}" 2> /dev/null; then
  git -C "$src" fetch --quiet origin
fi
git -C "$src" checkout --quiet --detach "$UPSTREAM_COMMIT"
echo "upstream at $(git -C "$src" rev-parse HEAD)"

cmake -S "$src" -B "$src/build" ${generator[@]+"${generator[@]}"} ${extra[@]+"${extra[@]}"} \
  -DCMAKE_BUILD_TYPE=Release \
  -DCRACKLET_MULTI_THREADED=ON \
  -DCRACKLET_EXAMPLES=OFF \
  -DCRACKLET_TESTS=OFF
cmake --build "$src/build" -j "$jobs"

cmake -S "$bench_src" -B "$dir/bench-build" ${generator[@]+"${generator[@]}"} ${extra[@]+"${extra[@]}"} \
  -DCMAKE_BUILD_TYPE=Release \
  -DcRacklet_DIR="$src/build"
cmake --build "$dir/bench-build" -j "$jobs"

echo
echo "Baseline ready. Run the benchmarks with:"
echo "  python3 $bench_src/run.py --build $dir/bench-build --out <result-dir> --tier smoke"
