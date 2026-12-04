#===============================================================================
# @file   cRackletExtraCompilationProfiles.cmake
#
# @author Nicolas Richart <nicolas.richart@epfl.ch>
# @author Thibault Roch <thibault.roch@epfl.ch>
#
# @date creation: Mon Jan 24 2022
#
# @brief  Compilation profiles
#
# @section LICENSE
#
# Copyright (©) 2012 - 2013 Fabian Barras
#               2014 EPFL (Ecole Polytechnique Fédérale de Lausanne)
# Laboratory (LSMS - Laboratoire de Simulation en Mécanique des Solides)
#===============================================================================

option (FORCE_COLORED_OUTPUT "Always produce ANSI-colored output (GNU/Clang only)." FALSE)
mark_as_advanced(FORCE_COLORED_OUTPUT)
if(FORCE_COLORED_OUTPUT)
  if (CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-fcolor-diagnostics>)
  else()
    add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-fdiagnostics-color=always>)
  endif()
endif()

# cRacklet's flags for its build types are variables of this directory, so
# that a value given with -DCMAKE_CXX_FLAGS_<CONFIG> and a parent project's
# flags are kept. A release value equal to CMake's default counts as not given.
string(STRIP "${CMAKE_CXX_FLAGS_RELEASE}" _cracklet_given_release_flags)
string(STRIP "${CMAKE_CXX_FLAGS_RELEASE_INIT}" _cracklet_default_release_flags)
if(_cracklet_given_release_flags STREQUAL _cracklet_default_release_flags)
  set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG -DAKANTU_NDEBUG")
endif()
if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  # cRacklet never reads errno. Without this flag, sqrt, exp and pow keep a
  # side effect that blocks inlining and vectorisation; no result changes.
  string(APPEND CMAKE_CXX_FLAGS_RELEASE " -fno-math-errno")
endif()
if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
  string(APPEND CMAKE_CXX_FLAGS_DEBUG " -ggdb3")
  string(APPEND CMAKE_CXX_FLAGS_RELWITHDEBINFO " -ggdb3")
endif()

# Fork-only: the flags of cRacklet's targets, kept in the cache for benchmarks/run.py
foreach(_config DEBUG RELEASE RELWITHDEBINFO MINSIZEREL)
  set(CRACKLET_CXX_FLAGS_${_config} "${CMAKE_CXX_FLAGS_${_config}}" CACHE INTERNAL
    "C++ flags of cRacklet's targets in the ${_config} configuration")
endforeach()

function(declare_compilation_profile name)
  include(CMakeParseArguments)

  cmake_parse_arguments(_args
    "" "COMPILER;LINKER;DOC" "" ${ARGN})

  string(TOUPPER "${name}" _u_name)

  if(NOT _args_DOC)
    string(TOLOWER "${name}" _args_DOC)
  endif()

  if(NOT _args_COMPILER)
    message(FATAL_ERROR "declare_compilation_profile: you should at least give COMPILER flags")
  endif()

  if(NOT _args_LINKER)
    set(_args_LINKER ${_args_COMPILER})
  endif()

  foreach(_flag CXX C Fortran SHARED_LINKER EXE_LINKER)
    set(_stage "compiler")
    set(_flags ${_args_COMPILER})
    if(_stage MATCHES ".*LINKER")
      set(_stage "linker")
      set(_flags ${_args_LINKER})
    endif()
    set(CMAKE_${_flag}_FLAGS_${_u_name} ${_flags}
      CACHE STRING "Flags used by the ${_stage} during coverage builds" FORCE)
    mark_as_advanced(CMAKE_${_flag}_FLAGS_${_u_name})
  endforeach()
endfunction()

# Coverage
declare_compilation_profile(COVERAGE
  COMPILER "-g -ggdb3 -DNDEBUG -DCRACKLET_NDEBUG -O2 --coverage")
