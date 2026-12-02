#===============================================================================
# @file   CMakeLists.txt
#
# @author Fabian Barras <fabian.barras@epfl.ch>
#
# @date   Thu Feb 15 9:12:20 2014
#
# @brief  configuration file of cRacklet constsant speed test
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

include_directories (${cRacklet_SOURCE_DIR}/src)

register_cRacklet_test(test_constant_speed_writing_time_ctrl
  "Test tailoring fracture at constant speed with time-dependant loading")

register_cRacklet_test(test_constant_speed_writing_space_ctrl
  "Test tailoring fracture at constant speed with space-dependant loading")

# Both programs write and then read ./test_time_loading_file.txt, with
# different contents. ctest must not run them at the same time, or one reads
# the file of the other and its output differs from the reference.
set_tests_properties(
  test_constant_speed_writing_time_ctrl
  test_constant_speed_writing_space_ctrl
  PROPERTIES RESOURCE_LOCK cst_speed_loading_file)

copy_kernel_files(35 FALSE)

copy_kernel_files(33 FALSE)
