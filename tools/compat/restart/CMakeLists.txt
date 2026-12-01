#===============================================================================
# Driver for tools/compat/cross_restart.py: a small simulation that can pause
# into restart files and continue from restart files, built against one
# cRacklet build tree:
#
#   cmake -S tools/compat/restart -B <dir> -DcRacklet_DIR=<cRacklet build dir>
#   cmake --build <dir>
#
# Any cRacklet build tree works (it exports cRackletConfig.cmake), upstream
# included, so the same driver source runs against two versions.
#===============================================================================
cmake_minimum_required(VERSION 3.10)
project(cracklet_restart_driver CXX)

find_package(cRacklet REQUIRED)

add_executable(restart_driver restart_driver.cc)
target_link_libraries(restart_driver PRIVATE cRacklet)
target_include_directories(restart_driver PRIVATE ${CRACKLET_INCLUDE_DIRS})
set_target_properties(restart_driver PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES)
