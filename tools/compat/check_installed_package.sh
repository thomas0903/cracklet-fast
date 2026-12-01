#!/bin/bash
# Usage: tools/compat/check_installed_package.sh <cracklet build dir> <work dir>
#
# Installs a cRacklet build into <work dir>/prefix and checks what a
# downstream project sees:
#   - the installed files (headers, library, CMake package files), listed in
#     <work dir>/installed_files.txt
#   - a downstream CMake project that calls find_package(cRacklet) and
#     add_cracklet_simulation() on tests/compat/downstream_user.cc, configured
#     and built against the install tree and against the build tree
#   - add_cracklet_simulation(... NU_TOP 35), which copies kernel files
#
# Exit status 1 if the downstream project does not build, or if kernel files
# are not copied when building against the build tree. Kernel copying against
# the install tree is reported but not counted: upstream does not install the
# kernel files and does not set KERNELS_DIR there, so it fails for upstream
# too. Run it for two builds and compare the outputs. It does not change the
# build directory except for the install_manifest.txt that cmake --install
# writes.
set -uo pipefail
status=0
build=$(realpath "$1"); work=$2
here=$(cd "$(dirname "$0")" && pwd)
src=$(grep -E "^CMAKE_HOME_DIRECTORY" "$build/CMakeCache.txt" | cut -d= -f2)
rm -rf "$work"; mkdir -p "$work"; work=$(realpath "$work")

cmake --install "$build" --prefix "$work/prefix" > "$work/install.log" 2>&1 \
  || { echo "install failed, see $work/install.log"; exit 1; }
(cd "$work/prefix" && find . -type f -o -type l | sort) > "$work/installed_files.txt"
echo "installed $(wc -l < "$work/installed_files.txt") files"

# Downstream project: one simulation, with and without kernel copying
for variant in plain kernels; do
  proj="$work/downstream-$variant"
  mkdir -p "$proj"
  cp "$src/tests/compat/downstream_user.cc" "$proj/" 2>/dev/null \
    || cp "$here/../../tests/compat/downstream_user.cc" "$proj/"
  nu=""; [ $variant = kernels ] && nu="NU_TOP 35"
  cat > "$proj/CMakeLists.txt" <<EOF
cmake_minimum_required(VERSION 3.10)
project(downstream CXX)
find_package(cRacklet REQUIRED)
message(STATUS "CRACKLET_INCLUDE_DIRS=\${CRACKLET_INCLUDE_DIRS}")
message(STATUS "CRACKLET_LIBRARIES=\${CRACKLET_LIBRARIES}")
message(STATUS "KERNELS_DIR=\${KERNELS_DIR}")
add_cracklet_simulation(downstream_user downstream_user.cc $nu)
EOF
  for tree in install build; do
    dir=$work/prefix/share/cmake/cRacklet; [ $tree = build ] && dir=$build
    out="$proj/build-$tree"
    if cmake -S "$proj" -B "$out" -DcRacklet_DIR="$dir" > "$out.configure.log" 2>&1 \
       && cmake --build "$out" > "$out.build.log" 2>&1; then
      result="builds"
      [ -f "$out/nu_.35_h11.dat" ] && result="$result, kernel files copied"
    else
      result="FAILS: $(grep -m1 -E 'Error|error' "$out.configure.log" "$out.build.log" 2>/dev/null | cut -c1-200)"
      if [ $variant = plain ] || [ $tree = build ]; then status=1; else result="$result (expected, as upstream)"; fi
    fi
    if [ $variant = kernels ] && [ $tree = build ] && [ ! -f "$out/nu_.35_h11.dat" ]; then status=1; fi
    echo "downstream project ($variant) against the $tree tree: $result"
    grep -E "CRACKLET_|KERNELS_DIR" "$out.configure.log" | sed 's/^/    /'
  done
done
exit $status
