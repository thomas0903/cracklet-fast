#===============================================================================
# Compatibility guards against upstream cRacklet 64520a3 (see README.md)
#
# compat_api_surface               every public or protected member, function,
#                                  enumerator, typedef and macro of the upstream
#                                  headers still exists with the same signature
#                                  (compiles api_surface_probe.cc)
# compat_api_defaults              the same snapshot compared with a dump of the
#                                  current headers, which also covers default
#                                  values, virtual, static and access; only when
#                                  Python can import libclang
# compat_downstream_user_compiles  a user program written against upstream
# compat_downstream_user_runs      ... and the overridden methods are called
# compat_python_surface            every name, signature and enum value of the
#                                  upstream Python module is still offered
# compat_known_break_single_asp_3d upstream's examples/003_3d_asperity/
#                                  single_asp_3d.cc, unchanged, does not compile
#                                  in an OpenMP build: a known incompatibility.
#                                  The test passes while the compiler reports
#                                  that error, and fails once the file compiles.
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
# the headers with libclang (pip install libclang)
if(PYTHON_EXECUTABLE)
  set(_compat_python ${PYTHON_EXECUTABLE})
else()
  find_program(_compat_python NAMES python3 python)
endif()
if(_compat_python)
  # Ubuntu's python3-clang puts the bindings under /usr/lib/llvm-<version>/
  # instead of the interpreter's own directories
  file(GLOB _compat_llvm_python_dirs
    /usr/lib/llvm-*/lib/python3/dist-packages
    /usr/lib/llvm-*/lib/python3*/site-packages)
  set(_compat_libclang_path "")
  foreach(_dir "" ${_compat_llvm_python_dirs})
    execute_process(COMMAND ${CMAKE_COMMAND} -E env "PYTHONPATH=${_dir}"
                            ${_compat_python} -c "import clang.cindex"
      RESULT_VARIABLE _compat_no_libclang OUTPUT_QUIET ERROR_QUIET)
    if(_compat_no_libclang EQUAL 0)
      set(_compat_libclang_path "${_dir}")
      break()
    endif()
  endforeach()
  if(_compat_no_libclang EQUAL 0)
    add_test(NAME compat_api_defaults
      COMMAND ${_compat_python} ${PROJECT_SOURCE_DIR}/tools/compat/cpp_api.py check
              ${CMAKE_CURRENT_SOURCE_DIR}/upstream_cpp_api.txt ${PROJECT_SOURCE_DIR})
    if(_compat_libclang_path)
      set_tests_properties(compat_api_defaults PROPERTIES ENVIRONMENT
        "PYTHONPATH=${_compat_libclang_path}")
    endif()
  else()
    message(STATUS "compat_api_defaults is not registered: Python cannot import clang.cindex (pip install libclang)")
  endif()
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
  set_tests_properties(compat_python_surface PROPERTIES ENVIRONMENT
    "PYTHONPATH=${PROJECT_BINARY_DIR}/python/cracklet:${PROJECT_BINARY_DIR}/python")
endif()

# Known incompatibility: cRacklet now passes its OpenMP compile flags to
# everything that links it (PR #5). Upstream compiled its examples without
# them, so the code under `#if defined (_OPENMP)` in upstream's
# single_asp_3d.cc was never compiled, and it uses an undeclared variable. The
# fork fixed its copy of the example; the unchanged upstream file no longer
# compiles in an OpenMP build. This test passes as long as the compiler reports
# exactly that error. When it fails, either the file compiles again (the
# incompatibility is gone: delete this test and update docs/compatibility.md)
# or it fails for another reason (look at the output).
if(CRACKLET_MULTI_THREADED)
  add_executable(compat_upstream_single_asp_3d EXCLUDE_FROM_ALL upstream_single_asp_3d.cc)
  target_link_libraries(compat_upstream_single_asp_3d PRIVATE cRacklet)
  add_test(NAME compat_known_break_single_asp_3d
    COMMAND ${_compat_build_command} compat_upstream_single_asp_3d)
  set_tests_properties(compat_known_break_single_asp_3d PROPERTIES ${_compat_lock}
    PASS_REGULAR_EXPRESSION "max_num_threads.* was not declared|undeclared identifier .max_num_threads")
endif()
