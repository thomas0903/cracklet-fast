#===============================================================================
# @file   CMakeLists.txt
#
# @author Fabian Barras <fabian.barras@epfl.ch>
# @author Thibault Roch <thibault.roch@epfl.ch>
#
# @date   Mon Sept 1 9:12:20 2014
#
# @brief  main configuration file of cRacklet Library
#
# @section LICENSE
#
# cRacklet - A spectral boundary integral method for interface fracture simulation
# Copyright (©) 2012 - 2013 Fabian Barras
#               2014 - ongoing EPFL (Ecole Polytechnique Fédérale de Lausanne)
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

#===============================================================================
cmake_minimum_required(VERSION 3.11)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Without a build type, CMake compiles without optimisation. A new build
# directory configured with a plain "cmake .." builds Release instead, unless
# the build type is given on the command line or in the CMAKE_BUILD_TYPE
# environment variable (which CMake reads from version 3.22 on; older
# versions ignore it, and get the default). Not for generators with several
# configurations, and not when cRacklet is a subproject: there the parent
# project decides.
get_property(_cracklet_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR
    AND NOT _cracklet_multi_config
    AND NOT DEFINED CMAKE_BUILD_TYPE
    AND NOT (DEFINED ENV{CMAKE_BUILD_TYPE} AND CMAKE_VERSION VERSION_GREATER_EQUAL 3.22))
  message(STATUS "cRacklet: no CMAKE_BUILD_TYPE given, building Release")
  set(CMAKE_BUILD_TYPE Release CACHE STRING
    "Choose the type of build, options are: None Debug Release RelWithDebInfo MinSizeRel Coverage")
endif()

project(cRacklet)
enable_language(CXX Fortran)

cmake_policy(SET CMP0054 NEW)
cmake_policy(SET CMP0057 NEW)

if (CMAKE_VERSION VERSION_GREATER 3.12)
  cmake_policy(SET CMP0074 NEW)
endif()

set(cRacklet_CMAKE_DIR "${cRacklet_SOURCE_DIR}/cmake")
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${cRacklet_SOURCE_DIR}/cmake")
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${cRacklet_SOURCE_DIR}/cmake/Modules")

set(BUILD_SHARED_LIBS ON CACHE BOOL "Build shared libraries.")
mark_as_advanced(BUILD_SHARED_LIBS)

if(NOT CRACKLET_TARGETS_EXPORT)
  set(CRACKLET_TARGETS_EXPORT cRackletTargets)
endif()

include(GNUInstallDirs)

include(cRackletExtraCompilationProfiles)

#===============================================================================
# Release file target
#===============================================================================
set(GET_RELEASE_INFO ${PROJECT_SOURCE_DIR}/get_release_info.sh)
set(RELEASE_FILE ${PROJECT_BINARY_DIR}/release.cc)
set_property(SOURCE ${RELEASE_FILE} PROPERTY GENERATED 1)

find_program(uuencode_exec "uuencode")
mark_as_advanced(uuencode_exec)

#===============================================================================
# External Library
#===============================================================================
option(CRACKLET_MULTI_THREADED "Use multi-threaded version of cRacklet using OpenMP" OFF)

find_package(GSL REQUIRED)
find_package(FFTW REQUIRED)

include_directories(${GSL_INCLUDE_PATH})
include_directories(${FFTW_INCLUDE_PATH})

if(CRACKLET_MULTI_THREADED)
  find_package(OpenMP REQUIRED)
endif()

#===============================================================================
# Kernels pre-computation, now done in cRackletSimulationMacro
#===============================================================================
SET(KERNELS_DIR ${PROJECT_SOURCE_DIR}/pre-computed-kernels)

add_subdirectory(${KERNELS_DIR})

include(cRackletSimulationMacros)
include(cRackletTools)

#===============================================================================
# Code generation for the build machine
#===============================================================================
option(CRACKLET_OPTIMIZE_FOR_HOST_CPU
  "Compile for the CPU of the build machine (-march=native or -mcpu=native). The binaries may not run on other CPUs, and results differ from the default build at roundoff level."
  OFF)

if(CRACKLET_OPTIMIZE_FOR_HOST_CPU)
  cRacklet_host_cpu_flags(_host_cpu_flags)
  if(NOT _host_cpu_flags)
    message(FATAL_ERROR "CRACKLET_OPTIMIZE_FOR_HOST_CPU: ${CMAKE_CXX_COMPILER_ID} accepts neither -march=native nor -mcpu=native")
  endif()
  message(STATUS "cRacklet: compiling C++ for the host CPU with ${_host_cpu_flags}")
  # Applies to the library, the Python module, the tests and the examples.
  add_compile_options($<$<COMPILE_LANGUAGE:CXX>:${_host_cpu_flags}>)
endif()

#===============================================================================
# Storage of the convolution history
#===============================================================================
option(CRACKLET_SINGLE_PRECISION_HISTORY
  "Store the displacement history of the convolutions in single precision: about 0.58 of the memory of a 3D run, results within about 1e-6 of the default build. Homogeneous slip-weakening runs may flag broken points as in contact (crack state 3), which changes the crack tip and launchCrack, unless the normal load is exactly zero."
  OFF)
if(CRACKLET_SINGLE_PRECISION_HISTORY)
  message(STATUS "cRacklet: the convolution history is stored in single precision")
  message(STATUS "cRacklet: homogeneous slip-weakening runs may flag broken points as in contact (crack state 3) unless the normal load is exactly zero; see docs/design/convolution-engine.md#single-precision-history")
endif()

#===============================================================================
# Python interface
#===============================================================================
option(CRACKLET_PYTHON_INTERFACE "Activate python binding" OFF)

if(CRACKLET_PYTHON_INTERFACE)
  find_package(PythonInterp 3)
  add_external_package(pybind11 VERSION 2.11.1 CONFIG)
  add_subdirectory(python)
endif()

#===============================================================================
# Library
#===============================================================================

add_subdirectory(src)

#===============================================================================
# Documentation
#===============================================================================

option(CRACKLET_DOCUMENTATION "Build documentation" OFF)

if(CRACKLET_DOCUMENTATION)
  add_subdirectory(doc)
endif()

#===============================================================================
# Release
#===============================================================================

# Runs at every build, so that the information follows new commits and local
# changes. release.cc is rewritten, and recompiled, only when it changes.
add_custom_target(RELEASE_INFO
  COMMAND ${GET_RELEASE_INFO} ${PROJECT_BINARY_DIR} > ${RELEASE_FILE}.new
  COMMAND ${CMAKE_COMMAND} -E copy_if_different ${RELEASE_FILE}.new ${RELEASE_FILE}
  BYPRODUCTS ${RELEASE_FILE}
  WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
  COMMENT "Generating the Release files"
   )

#===============================================================================
# Examples and tests
#===============================================================================

option(CRACKLET_TESTS "Activate tests" OFF)
option(CRACKLET_EXAMPLES "Activate examples" ON)

if(CRACKLET_TESTS)
  enable_testing()
  include(CTest)
  include(cRackletTests)
  mark_as_advanced(BUILD_TESTING)
  add_subdirectory(tests)
endif()

if(CRACKLET_EXAMPLES)
  add_subdirectory(examples)
endif()

option(CRACKLET_BENCHMARKS "Build the benchmark cases in benchmarks/" OFF)

if(CRACKLET_BENCHMARKS)
  add_subdirectory(benchmarks)
endif()

#===============================================================================
# Install
#===============================================================================

include(cRackletInstall)
