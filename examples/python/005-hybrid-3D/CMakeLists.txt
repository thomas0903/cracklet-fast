#===============================================================================
# @file   CMakeLists.txt
#
# @author Gaëtan Cortes <gaetan.cortes@epfl.ch>
#
# @date   Tue Nov 3 10:00:00 2026
#
# @brief configuration file for hybrid rate and state simulation using the python interface
#
# @section LICENSE
#
# cRacklet - A spectral boundary integral method for interface fracture simulation
# Copyright (©) 2012 - 2013 Fabian Barras
#               2014 EPFL (Ecole Polytechnique Fédérale de Lausanne)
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

copy_kernel_files(33 FALSE)

configure_file(hybrid_RAS_3D.py hybrid_RAS_3D.py COPYONLY)
configure_file(utils.py utils.py COPYONLY)
configure_file(input_rate_and_state.cra input_rate_and_state.cra COPYONLY)
