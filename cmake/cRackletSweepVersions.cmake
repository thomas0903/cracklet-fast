#===============================================================================
# @file   cRackletSweepVersions.cmake
#
# @brief  which versions of the convolution sweep the compiler builds
#
# @section LICENSE
#
# cRacklet - A spectral boundary integral method for interface fracture simulation
# Copyright (©) 2012 - 2013 Fabian Barras
#               2014 EPFL (Ecole Polytechnique Fédérale de Lausanne)
#               Laboratory (LSMS - Laboratoire de Simulation en Mécanique des Solides)
#
# cRacklet is the result of a collaboration between the Computational Solid Mechanics
# Laboratory (LSMS) of Ecole Polytechnique Fédérale de Lausanne (EPFL), Switzerland
# and the Department of Aerospace Engineering of the University of Illinois at
# Urbana-Champaign, United States of America.
#
# cRacklet is free software: you can redistribute it and/or modify it under the terms
# of the GNU General Public License as published by the Free Software Foundation,
# either version 3 of the License, or (at your option) any later version.
#
# cRacklet is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
# without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
# See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with this program.
# If not, see <http://www.gnu.org/licenses/>.
#
#[=[.rst:
cRackletSweepVersions
---------------------
::

  cracklet_configure_sweep_versions(<target> <source>)

Chooses the per-instruction-set versions of the convolution sweep (see
CRACKLET_SWEEP_ATTRIBUTES in src/modal_convolution_engine.cc) and sets the
compile definition that selects them on <target>, and the -fopenmp-simd flag
on <source>, the file that holds the sweep. On x86-64 ELF systems:
target_clones for baseline x86-64 and x86-64-v3 if the compiler and the
linker accept them (GCC 12 and newer, clang), else two versions for the
baseline and for AVX2 with FMA (GCC 11, which has no dispatcher for
arch=x86-64-v3), else the baseline only. Elsewhere the sweep is compiled once.
The configure output says which versions are built.

The option CRACKLET_SWEEP_VERSIONS=OFF builds the baseline sweep only, which
gives the same bits on every x86-64 machine. Setting the probe results
CRACKLET_HAVE_TARGET_CLONES=OFF and CRACKLET_HAVE_SWEEP_AVX2_FMA=OFF has the
same effect and keeps working.
#]=]

include(CheckCXXSourceCompiles)
include(CheckCXXCompilerFlag)

option(CRACKLET_SWEEP_VERSIONS
  "Build the convolution sweep for several x86-64 instruction sets (baseline and AVX2 with FMA) and pick one when the library is loaded. OFF builds the baseline version only: the same bits on every x86-64 machine, slower in the time loop on machines with AVX2."
  ON)

# ThreadSanitizer instruments the resolver that picks the version when the
# library is loaded, which then runs before the sanitizer is set up and
# crashes, so such builds get no versions. The flag is looked for in
# CMAKE_CXX_FLAGS (which includes CXXFLAGS from the environment), in the
# flags of every build configuration, and in the compile options of the
# calling directory and of <target> known at this point. Options added later,
# or hidden in generator expressions or toolchain wrappers, are not seen: set
# CRACKLET_SWEEP_VERSIONS=OFF in such builds.
function(_cracklet_thread_sanitizer_requested target result)
  set(compile_flags "${CMAKE_CXX_FLAGS}")
  foreach(config ${CMAKE_BUILD_TYPE} ${CMAKE_CONFIGURATION_TYPES} Debug Release RelWithDebInfo MinSizeRel)
    string(TOUPPER "${config}" config)
    string(APPEND compile_flags " ${CMAKE_CXX_FLAGS_${config}}")
  endforeach()
  get_property(directory_options DIRECTORY PROPERTY COMPILE_OPTIONS)
  get_target_property(target_options ${target} COMPILE_OPTIONS)
  string(APPEND compile_flags " ${directory_options} ${target_options}")
  if(compile_flags MATCHES "-fsanitize=[^ ;]*thread")
    set(${result} TRUE PARENT_SCOPE)
  else()
    set(${result} FALSE PARENT_SCOPE)
  endif()
endfunction()

# Each probe compiles and links a small function in the form the sweep uses.
# The results are cached; the second probe runs only if the first fails.
function(_cracklet_probe_sweep_versions)
  check_cxx_source_compiles("
#if !defined(__x86_64__) || !defined(__ELF__)
#error only on x86-64 ELF systems
#endif
__attribute__((target_clones(\"default\", \"arch=x86-64-v3\")))
double cracklet_probe(const double * x, int n) { double s = 0; for (int i = 0; i < n; ++i) s += x[i]; return s; }
int main() { double x[4] = {1, 2, 3, 4}; return cracklet_probe(x, 4) == 10. ? 0 : 1; }
" CRACKLET_HAVE_TARGET_CLONES)
  if(NOT CRACKLET_HAVE_TARGET_CLONES)
    check_cxx_source_compiles("
#if !defined(__x86_64__) || !defined(__ELF__)
#error only on x86-64 ELF systems
#endif
namespace {
__attribute__((always_inline)) inline double body(const double * x, int n) { double s = 0; for (int i = 0; i < n; ++i) s += x[i]; return s; }
__attribute__((target(\"default\"))) double cracklet_probe(const double * x, int n) { return body(x, n); }
__attribute__((target(\"avx2,fma\"))) double cracklet_probe(const double * x, int n) { return body(x, n); }
}
int main() { double x[4] = {1, 2, 3, 4}; return cracklet_probe(x, 4) == 10. ? 0 : 1; }
" CRACKLET_HAVE_SWEEP_AVX2_FMA)
  endif()
endfunction()

function(cracklet_configure_sweep_versions target source)
  if(NOT CRACKLET_SWEEP_VERSIONS)
    message(STATUS "cRacklet: convolution sweep built for the baseline only (CRACKLET_SWEEP_VERSIONS=OFF)")
  else()
    _cracklet_probe_sweep_versions()
    _cracklet_thread_sanitizer_requested(${target} thread_sanitizer)
    if(thread_sanitizer)
      message(STATUS "cRacklet: convolution sweep built for the baseline only (ThreadSanitizer)")
    elseif(CRACKLET_HAVE_TARGET_CLONES)
      target_compile_definitions(${target} PRIVATE CRACKLET_SWEEP_TARGET_CLONES)
      message(STATUS "cRacklet: convolution sweep built for baseline x86-64 and x86-64-v3 (target_clones)")
    elseif(CRACKLET_HAVE_SWEEP_AVX2_FMA)
      target_compile_definitions(${target} PRIVATE CRACKLET_SWEEP_AVX2_FMA)
      message(STATUS "cRacklet: convolution sweep built for baseline x86-64 and AVX2 with FMA (target versions)")
    elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$")
      message(NOTICE "cRacklet: note: the AVX2 version of the convolution sweep is not built with this compiler or configuration (${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}): the sweep runs the baseline x86-64 code on every machine, about 8% slower at 16 threads and more at one thread. -DCRACKLET_OPTIMIZE_FOR_HOST_CPU=ON compiles for the CPU of the build machine and gives it back.")
    else()
      message(STATUS "cRacklet: convolution sweep built for the target's baseline instruction set")
    endif()
  endif()

  # The lane loop of the sweep carries an "omp simd" pragma, which
  # -fopenmp-simd honours without OpenMP threads (it changes no
  # floating-point semantics). Builds with OpenMP honour it anyway.
  check_cxx_compiler_flag(-fopenmp-simd CRACKLET_HAVE_OPENMP_SIMD)
  if(CRACKLET_HAVE_OPENMP_SIMD)
    set_source_files_properties(${source} PROPERTIES COMPILE_OPTIONS -fopenmp-simd)
  endif()
endfunction()
