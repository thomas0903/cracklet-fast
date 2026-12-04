if(CMAKE_VERSION VERSION_LESS 3.18)
  message(FATAL_ERROR "cRacklet: the unit tests need CMake 3.18 or newer, "
    "this is CMake ${CMAKE_VERSION}. Use a newer CMake, or configure with "
    "-DENABLE_UNIT_TESTS=OFF to build the other tests without the unit tests.")
endif()
cmake_minimum_required(VERSION 3.18)

# Include project source headers
include_directories(${cRacklet_SOURCE_DIR}/src)

# --- GoogleTest ---
# An installed GoogleTest is used if CMake finds one that links with this
# compiler (GTest_DIR or CMAKE_PREFIX_PATH point CMake to it). Otherwise
# GoogleTest is downloaded at configure time, in one attempt with a time
# limit, so that a machine without internet access stops with an
# explanation instead of FetchContent's retries.
find_package(GTest 1.10 CONFIG QUIET)
if(GTest_FOUND)
  include(CheckCXXSourceCompiles)
  set(CMAKE_REQUIRED_LIBRARIES GTest::gtest_main)
  check_cxx_source_compiles("#include <gtest/gtest.h>
TEST(installed_gtest, links) {}" CRACKLET_INSTALLED_GTEST_LINKS)
  unset(CMAKE_REQUIRED_LIBRARIES)
endif()

if(GTest_FOUND AND CRACKLET_INSTALLED_GTEST_LINKS)
  message(STATUS "cRacklet: unit tests use GoogleTest ${GTest_VERSION} from ${GTest_DIR}")
else()
  set(_gtest_url https://github.com/google/googletest/releases/download/v1.15.2/googletest-1.15.2.tar.gz)
  set(_gtest_archive ${CMAKE_CURRENT_BINARY_DIR}/googletest-1.15.2.tar.gz)
  set(_gtest_sha256 7b42b4d6ed48810c5362c265a17faebe90dc2373c885e5216439d37927f02926)
  if(NOT FETCHCONTENT_SOURCE_DIR_GOOGLETEST AND NOT EXISTS ${_gtest_archive})
    if(FETCHCONTENT_FULLY_DISCONNECTED)
      set(_gtest_status "1;FETCHCONTENT_FULLY_DISCONNECTED is ON")
    else()
      message(STATUS "cRacklet: downloading GoogleTest 1.15.2 for the unit tests")
      file(DOWNLOAD ${_gtest_url} ${_gtest_archive}.part
        EXPECTED_HASH SHA256=${_gtest_sha256} TIMEOUT 60 STATUS _gtest_status)
    endif()
    list(GET _gtest_status 0 _gtest_error)
    if(_gtest_error)
      file(REMOVE ${_gtest_archive}.part)
      message(FATAL_ERROR
        "cRacklet: the unit tests need GoogleTest. CMake found no installed "
        "GoogleTest that links with this compiler, and did not download it "
        "from ${_gtest_url} (${_gtest_status}). Without internet access:\n"
        "  - install GoogleTest 1.10 or newer and give its location in GTest_DIR or CMAKE_PREFIX_PATH,\n"
        "  - or give the path of a copy of its sources in FETCHCONTENT_SOURCE_DIR_GOOGLETEST,\n"
        "  - or copy the archive, downloaded elsewhere, to ${_gtest_archive},\n"
        "  - or configure with -DENABLE_UNIT_TESTS=OFF to build the other tests without the unit tests.")
    endif()
    file(RENAME ${_gtest_archive}.part ${_gtest_archive})
  endif()

  if(POLICY CMP0135)
    # Files extracted from the archive get the extraction time
    cmake_policy(SET CMP0135 NEW)
  endif()
  include(FetchContent)
  FetchContent_Declare(
    googletest
    URL      ${_gtest_archive}
    URL_HASH SHA256=${_gtest_sha256}
  )
  set(INSTALL_GTEST OFF CACHE BOOL "Disable installation" FORCE)
  FetchContent_MakeAvailable(googletest)
endif()

file(GLOB UNIT_TEST_SOURCES "*.cc")
add_executable(unit_tests ${UNIT_TEST_SOURCES})

target_link_libraries(unit_tests PRIVATE
    cRacklet
    GTest::gtest
    GTest::gtest_main
)

# Some tests include the engine's private header, whose storage type follows
# this definition of the library
if(CRACKLET_SINGLE_PRECISION_HISTORY)
  target_compile_definitions(unit_tests PRIVATE CRACKLET_SINGLE_PRECISION_HISTORY)
endif()

# std::filesystem lives in a separate libstdc++fs only before GCC 9. Newer
# toolchains, and Apple's libc++, have no such library and fail to link it.
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9)
  target_link_libraries(unit_tests PRIVATE stdc++fs)
endif()

copy_kernel_files(33 FALSE)
copy_kernel_files(35 FALSE)
copy_kernel_files(33 TRUE)
copy_kernel_files(35 TRUE)

include(GoogleTest)
gtest_discover_tests(unit_tests
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    DISCOVERY_MODE PRE_TEST
)

set_property(TARGET unit_tests PROPERTY LABELS "unit")

