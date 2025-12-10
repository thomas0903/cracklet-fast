/** 
 * @file   cohesive_law_all.cc
 * @author Roxane Ferry <roxane.ferry@epfl.ch>
 * @date   Wed Feb 15 14:35:06 2023
 *
 * @brief  Implementation of the CohesiveLawAll class
 *
 * @section LICENSE
 *
 * cRacklet - A spectral boundary integral method for interface fracture simulation
 * Copyright (©) 2012 - 2013 Fabian Barras
 *               2014 EPFL (Ecole Polytechnique Fédérale de Lausanne)
 *               Laboratory (LSMS - Laboratoire de Simulation en Mécanique des Solides)
 * 
 * cRacklet is the result of a collaboration between the Computational Solid Mechanics 
 * Laboratory (LSMS) of Ecole Polytechnique Fédérale de Lausanne (EPFL), Switzerland 
 * and the Department of Aerospace Engineering of the University of Illinois at 
 * Urbana-Champaign, United States of America.
 * 
 * cRacklet is free software: you can redistribute it and/or modify it under the terms 
 * of the GNU General Public License as published by the Free Software Foundation, 
 * either version 3 of the License, or (at your option) any later version.
 * 
 * cRacklet is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; 
 * without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  
 * See the GNU General Public License for more details.
 * 
 * You should have received a copy of the GNU General Public License along with this program.  
 * If not, see <http://www.gnu.org/licenses/>.
 */
/* -------------------------------------------------------------------------- */
#include "cohesive_law_all.hh"

/* -------------------------------------------------------------------------- */
void CohesiveLawAll::computeInitialVelocities() {
  
  // Get the stresses

  std::vector<CrackProfile*> loads = {datas[_top_loading],datas[_bottom_loading]};

  for (UInt side = 0; side < 2; ++side) {
    for (UInt i = 0; i < n_ele[0]; ++i) {
      for (UInt j = 0; j < n_ele[1]; ++j) {
	(*stresses[side])[(i*dim+1)+j*n_ele[0]*dim] = (*loads[side])[(i*dim+1)+j*n_ele[0]*dim];
      }
    }
  }
  
  this->computeVelocities();
  
}
