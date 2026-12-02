cmake_minimum_required(VERSION 3.18)

# Include project source headers
include_directories(${cRacklet_SOURCE_DIR}/src)

# --- Fetch GoogleTest ---
include(FetchContent)

FetchContent_Declare(
  googletest
  GIT_REPOSITORY https://github.com/google/googletest.git
  GIT_TAG        v1.15.2
)

set(INSTALL_GTEST OFF CACHE BOOL "Disable installation" FORCE)
FetchContent_MakeAvailable(googletest)

file(GLOB UNIT_TEST_SOURCES "*.cc")
add_executable(unit_tests ${UNIT_TEST_SOURCES})

target_link_libraries(unit_tests PRIVATE
    cRacklet
    GTest::gtest
    GTest::gtest_main
)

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

