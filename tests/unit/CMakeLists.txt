# Fetch GoogleTest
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

include(GoogleTest)
gtest_discover_tests(unit_tests
    DISCOVERY_MODE PRE_TEST
)

set_property(TARGET unit_tests PROPERTY LABELS "unit")

