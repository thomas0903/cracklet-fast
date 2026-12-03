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

# cRacklet's compiler flags for its build types are set as variables of this
# directory, not in the cache. They apply to cRacklet's own targets (the
# library, the Python module, the tests and the examples), a value given with
# -DCMAKE_CXX_FLAGS_<CONFIG> is kept, and a parent project that adds cRacklet
# with add_subdirectory keeps its own flags. The cache entries
# CMAKE_CXX_FLAGS_<CONFIG>, which ccmake shows, are therefore not what
# cRacklet compiles with; CRACKLET_CXX_FLAGS_<CONFIG> records that, below.
# The release flags below replace CMake's default; the flags appended with
# _cracklet_append_cxx_flag are added to any value.
#
# Edge cases, as they are:
# - A release value given by the user that is exactly CMake's default
#   counts as not given, and gets cRacklet's flags.
# - A toolchain file's CMAKE_CXX_FLAGS_RELEASE_INIT is what CMake's default
#   is compared with, so it is replaced by cRacklet's flags, as before.
# - A user value with -fmath-errno keeps it: -fno-math-errno is not added.
macro(_cracklet_append_cxx_flag config flag)
  if(NOT " ${CMAKE_CXX_FLAGS_${config}} " MATCHES " ${flag} ")
    string(STRIP "${CMAKE_CXX_FLAGS_${config}} ${flag}" CMAKE_CXX_FLAGS_${config})
  endif()
endmacro()

string(STRIP "${CMAKE_CXX_FLAGS_RELEASE}" _cracklet_given_release_flags)
string(STRIP "${CMAKE_CXX_FLAGS_RELEASE_INIT}" _cracklet_default_release_flags)
if(_cracklet_given_release_flags STREQUAL _cracklet_default_release_flags)
  set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG -DAKANTU_NDEBUG")
endif()
if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  # std::sqrt and the other <cmath> functions set errno on a domain error
  # unless told otherwise. Keeping that possible makes GCC and Clang on Linux
  # follow every inline sqrt with a check and a fallback library call, and
  # treat exp, pow and the like as functions with a side effect: loops that
  # contain them cannot be vectorized and repeated calls cannot be merged.
  # cRacklet never reads errno, and the flag changes no computed value
  # (Apple Clang already defaults to it).
  if(NOT " ${CMAKE_CXX_FLAGS_RELEASE} " MATCHES " -fmath-errno ")
    _cracklet_append_cxx_flag(RELEASE -fno-math-errno)
  endif()
endif()
if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
  _cracklet_append_cxx_flag(DEBUG -ggdb3)
  _cracklet_append_cxx_flag(RELWITHDEBINFO -ggdb3)
endif()

# The flags cRacklet's targets use, for tools that read the cache, such as
# benchmarks/run.py.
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
