#===============================================================================
# Benchmark cases for cRacklet.
#
# Two ways to build them:
#  - inside this repository: configure with -DCRACKLET_BENCHMARKS=ON
#  - standalone, against any cRacklet build tree (for example upstream):
#      cmake -S benchmarks -B build-bench -DcRacklet_DIR=/path/to/cracklet/build
# The cases use only the public API of upstream commit 64520a3.
#===============================================================================

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  cmake_minimum_required(VERSION 3.10)
  project(cRackletBenchmarks CXX)
  set(CMAKE_CXX_STANDARD 17)
  set(CMAKE_CXX_STANDARD_REQUIRED ON)
  set(CMAKE_CXX_EXTENSIONS OFF)
  if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
  endif()
  # cRacklet registers its build trees in the user package registry; only use
  # the one given in cRacklet_DIR.
  set(CMAKE_FIND_PACKAGE_NO_PACKAGE_REGISTRY ON)
  find_package(cRacklet REQUIRED)
endif()

add_subdirectory(cases)
