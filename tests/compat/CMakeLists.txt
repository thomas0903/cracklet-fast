#===============================================================================
# Compatibility guards against upstream cRacklet 64520a3 (see README.md)
#
# compat_api_surface               every public or protected member, function,
#                                  enumerator, typedef and macro of the upstream
#                                  headers still exists with the same signature
#                                  (compiles api_surface_probe.cc)
# compat_api_defaults              the same snapshot compared with a dump of the
#                                  current headers, which also covers default
#                                  values, virtual, static, access and new pure
#                                  virtual functions; "Not Run" when Python
#                                  cannot load libclang
# compat_downstream_user_compiles  a user program written against upstream
# compat_downstream_user_runs      ... and the overridden methods are called
# compat_python_surface            every name, signature and enum value of the
#                                  upstream Python module is still offered
# compat_openmp_flags_reach_user_code
#                                  records a known difference: user code is
#                                  compiled with OpenMP (upstream's code was
#                                  not), which breaks upstream's unchanged
#                                  single_asp_3d.cc; fails once that changes
#
# The compile checks build their target when the test runs, so a break shows
# up as a failing test (with the compiler errors in its output) instead of a
# failing build of everything else.
#===============================================================================

set(_compat_build_command ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --target)

# Builds of the same tree must not run at the same time
set(_compat_lock RESOURCE_LOCK compat_build)

# API surface: compiles only if the upstream API is still there
add_executable(compat_api_surface_probe EXCLUDE_FROM_ALL api_surface_probe.cc)
target_link_libraries(compat_api_surface_probe PRIVATE cRacklet)
add_test(NAME compat_api_surface
  COMMAND ${_compat_build_command} compat_api_surface_probe)
set_tests_properties(compat_api_surface PROPERTIES ${_compat_lock})

# Default arguments, virtual/static/access and macro values, from a dump of
# the headers with libclang. The test is always registered; it reports "Not
# Run" (exit code 77) when Python cannot load libclang (pip install libclang,
# or the python3-clang package).
if(PYTHON_EXECUTABLE)
  set(_compat_python ${PYTHON_EXECUTABLE})
else()
  find_program(_compat_python NAMES python3 python)
endif()

# Prepend directories to PYTHONPATH for a test, keeping the user's own
# setting: at test time with CMake 3.22 or newer, at configure time before.
function(_compat_prepend_pythonpath test)
  if(NOT ARGN)
    return()
  endif()
  if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.22)
    set(_mods)
    foreach(_dir IN LISTS ARGN)
      list(APPEND _mods "PYTHONPATH=path_list_prepend:${_dir}")
    endforeach()
    set_tests_properties(${test} PROPERTIES ENVIRONMENT_MODIFICATION "${_mods}")
  else()
    string(REPLACE ";" ":" _path "${ARGN}")
    if(DEFINED ENV{PYTHONPATH})
      set(_path "${_path}:$ENV{PYTHONPATH}")
    endif()
    set_tests_properties(${test} PROPERTIES ENVIRONMENT "PYTHONPATH=${_path}")
  endif()
endfunction()

if(_compat_python)
  add_test(NAME compat_api_defaults
    COMMAND ${_compat_python} ${PROJECT_SOURCE_DIR}/tools/compat/cpp_api.py check
            ${CMAKE_CURRENT_SOURCE_DIR}/upstream_cpp_api.txt ${PROJECT_SOURCE_DIR})
  set_tests_properties(compat_api_defaults PROPERTIES SKIP_RETURN_CODE 77)
  # Ubuntu's python3-clang puts the bindings under /usr/lib/llvm-<version>/,
  # outside the interpreter's own directories
  file(GLOB _compat_llvm_python_dirs
    /usr/lib/llvm-*/lib/python3/dist-packages
    /usr/lib/llvm-*/lib/python3*/site-packages)
  _compat_prepend_pythonpath(compat_api_defaults ${_compat_llvm_python_dirs})
endif()

# A downstream user program
add_executable(compat_downstream_user EXCLUDE_FROM_ALL downstream_user.cc)
target_link_libraries(compat_downstream_user PRIVATE cRacklet)
add_test(NAME compat_downstream_user_compiles
  COMMAND ${_compat_build_command} compat_downstream_user)
add_test(NAME compat_downstream_user_runs COMMAND compat_downstream_user)
set_tests_properties(compat_downstream_user_compiles PROPERTIES
  ${_compat_lock} FIXTURES_SETUP compat_downstream_user)
set_tests_properties(compat_downstream_user_runs PROPERTIES
  FIXTURES_REQUIRED compat_downstream_user)
copy_kernel_files(35 FALSE)

# Python interface
if(CRACKLET_PYTHON_INTERFACE AND _compat_python)
  add_test(NAME compat_python_surface
    COMMAND ${_compat_python} ${PROJECT_SOURCE_DIR}/tools/compat/python_api.py check
            ${CMAKE_CURRENT_SOURCE_DIR}/upstream_python_api.txt)
  _compat_prepend_pythonpath(compat_python_surface
    ${PROJECT_BINARY_DIR}/python/cracklet ${PROJECT_BINARY_DIR}/python)
endif()

# Known difference: cRacklet links OpenMP publicly, so its OpenMP compile
# flags reach everything that links it; upstream passed them to the linker
# only. See openmp_flags_reach_user_code.cc and
# docs/compatibility.md#the-source-incompatibility-openmp-flags-reach-user-code.
# The test fails once the flags stop reaching user code, so that the
# documentation gets updated.
if(CRACKLET_MULTI_THREADED)
  add_executable(compat_openmp_flags_reach_user_code EXCLUDE_FROM_ALL openmp_flags_reach_user_code.cc)
  target_link_libraries(compat_openmp_flags_reach_user_code PRIVATE cRacklet)
  add_test(NAME compat_openmp_flags_reach_user_code
    COMMAND ${_compat_build_command} compat_openmp_flags_reach_user_code)
  set_tests_properties(compat_openmp_flags_reach_user_code PROPERTIES ${_compat_lock})
endif()
