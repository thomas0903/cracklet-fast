#!/usr/bin/env bash
# Install the toolchain and build upstream cRacklet and this fork inside a
# fresh Ubuntu container, for the many-thread measurements described in
# benchmarks/results/many-threads-epyc9654.md.
#
# usage (as root, in a container started from ubuntu:24.04 or ubuntu:22.04
# with network access):
#   image_setup.sh bench <fork commit>   # ubuntu:24.04: both builds, with the cases
#   image_setup.sh gcc11 <fork commit>   # ubuntu:22.04: the fork with tests only
#
# Everything goes under /opt/cf:
#   /opt/cf/fork            fork sources at <fork commit>
#   /opt/cf/fork/build      Release + OpenMP, tests, Python, benchmark cases
#   /opt/cf/fork/build-v3   bench only: same, with the sweep cloned for
#                           default and x86-64-v3 only (no AVX-512 clone)
#   /opt/cf/baseline        bench only: upstream at 64520a3 and the cases built
#                           against it (benchmarks/build_baseline.sh)
#
# The script works without docker build (the shared server it was written for
# forbids build caches): start a container from the base image, run this
# script in it, then docker commit the container.
set -euo pipefail

role=${1:?role: bench or gcc11}
commit=${2:?fork commit}
jobs=${JOBS:-16}
fork_url=${FORK_URL:-https://github.com/thomas0903/cracklet-fast.git}

export DEBIAN_FRONTEND=noninteractive
apt-get update -qq
packages=(build-essential gfortran cmake ninja-build git time ca-certificates
          libfftw3-dev libgsl-dev libgtest-dev libgmock-dev
          pybind11-dev python3-dev python3-numpy python3-pytest)
if [ "$role" = bench ]; then
  # numactl and hwloc for memory placement, perf for profiles (the perf of
  # linux-tools-generic runs on older kernels too, called by its full path)
  packages+=(python3-scipy numactl hwloc-nox linux-tools-generic procps sysstat)
fi
apt-get install -y -qq --no-install-recommends "${packages[@]}" > /dev/null
gcc --version | head -1

mkdir -p /opt/cf
git clone --quiet "$fork_url" /opt/cf/fork
git -C /opt/cf/fork checkout --quiet --detach "$commit"
echo "fork at $(git -C /opt/cf/fork rev-parse HEAD)"

configure() { # <build dir> [extra cmake args]
  local dir=$1; shift
  cmake -S /opt/cf/fork -B "$dir" -G Ninja \
    -DCMAKE_BUILD_TYPE=Release \
    -DCRACKLET_MULTI_THREADED=ON \
    -DCRACKLET_TESTS=ON \
    -DCRACKLET_PYTHON_INTERFACE=ON \
    -DCRACKLET_BENCHMARKS=ON \
    -DCRACKLET_EXAMPLES=OFF "$@" > "$dir.configure.log"
  cmake --build "$dir" -j "$jobs" > "$dir.build.log"
}

mkdir -p /opt/cf/fork/build
configure /opt/cf/fork/build

if [ "$role" = bench ]; then
  # Second fork build whose sweep has no AVX-512 clone. A copy of the sources
  # so that the main build stays at the clean commit.
  cp -a /opt/cf/fork /opt/cf/fork-v3src
  rm -rf /opt/cf/fork-v3src/build /opt/cf/fork-v3src/build.*.log
  sed -i 's/"arch=x86-64-v3", "arch=x86-64-v4"/"arch=x86-64-v3"/' \
    /opt/cf/fork-v3src/src/modal_convolution_engine.cc
  grep -n 'target_clones("default", "arch=x86-64-v3")))' \
    /opt/cf/fork-v3src/src/modal_convolution_engine.cc
  mkdir -p /opt/cf/fork-v3src/build
  cmake -S /opt/cf/fork-v3src -B /opt/cf/fork-v3src/build -G Ninja \
    -DCMAKE_BUILD_TYPE=Release -DCRACKLET_MULTI_THREADED=ON \
    -DCRACKLET_BENCHMARKS=ON -DCRACKLET_EXAMPLES=OFF > /opt/cf/fork-v3src/build.configure.log
  cmake --build /opt/cf/fork-v3src/build -j "$jobs" > /opt/cf/fork-v3src/build.build.log
  ln -s /opt/cf/fork-v3src/build /opt/cf/fork/build-v3

  /opt/cf/fork/benchmarks/build_baseline.sh /opt/cf/baseline "$jobs" > /opt/cf/baseline.build.log
  tail -3 /opt/cf/baseline.build.log
fi

# Runs use the caller's user id; let it read everything and write next to the cases
chmod -R a+rwX /opt/cf
apt-get clean
rm -rf /var/lib/apt/lists/*
echo "image_setup.sh $role done"
