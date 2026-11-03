#===============================================================================
# @file   CMakeLists.txt
#
# @author Thibault Roch <thibault.roch@epfl.ch>
#
# @date   Fri Jan 29 17:27:10 2021
#
# @brief  configuration file of cRacklet python interface test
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
copy_kernel_files(33 FALSE)

configure_file(fixtures.py fixtures.py COPYONLY)
configure_file(${cRacklet_SOURCE_DIR}/examples/python/004-hybrid/input_rate_and_state.cra
               input_rate_and_state.cra COPYONLY)

register_cRacklet_test(test_pybind_2d "Python Interface for 2D model"
  PYTHON)

register_cRacklet_test(test_pybind_3d "Python Interface for 3D model"
  PYTHON)

register_cRacklet_test(test_rate_and_state_bindings
  "Python Interface for rate and state law"
  PYTHON)
