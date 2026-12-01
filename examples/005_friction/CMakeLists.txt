#===============================================================================
# @file   CMakeLists.txt
#
# @author Fabian Barras <fabian.barras@epfl.ch>
#
# @date   Mon Sept 1 9:12:20 2014
#
# @brief  configuration file for UIUC simulations folder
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

add_cracklet_simulation(mode_II_rate_and_state mode_II_rate_and_state.cc
  NU_TOP 33
  NU_BOT 33)

add_cracklet_simulation(mode_III_rate_and_state mode_III_rate_and_state.cc)

add_cracklet_simulation(travelling_pulse travelling_pulse.cc)
copy_input_file(input_pulse_PMMA.dat)

add_cracklet_simulation(mode_II_slip_weakening mode_II_slip_weakening.cc
  NU_TOP 35
  NU_BOT 35)

add_cracklet_simulation(mode_III_slip_weakening mode_III_slip_weakening.cc)

add_cracklet_simulation(rate_and_state_hybrid rate_and_state_hybrid.cc)

add_cracklet_simulation(rate_and_state_hybrid_symplectic rate_and_state_hybrid_symplectic.cc)

copy_input_file(input_rate_and_state.cra)
copy_input_file(noise_field_1000.dat)
copy_input_file(noise_field_2000.dat)

add_cracklet_simulation(mode_III_dual_slip_weakening mode_III_dual_slip_weakening.cc)

add_cracklet_simulation(mode_III_multi_slip_weakening mode_III_multi_slip_weakening.cc)

add_cracklet_simulation(mode_III_restrengthening_slip_weakening mode_III_restrengthening_slip_weakening.cc)

add_cracklet_simulation(mode_III_exponential_slip_weakening mode_III_exponential_slip_weakening.cc)
