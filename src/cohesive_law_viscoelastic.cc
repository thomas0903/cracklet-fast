/**
 * @file   cohesive_law_viscoelastic.cc
 * @author Thibault Roch <thibault.roch@epfl.ch>
 * @date   Wed Nov 18 18:56:06 2020
 *
 * @brief  Implementation of the CohesiveLawViscoelastic class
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
#include "cohesive_law_viscoelastic.hh"
#include <fstream>
#include <algorithm>
#include <math.h> 
#include <typeinfo>

/* -------------------------------------------------------------------------- */
CohesiveLawViscoelastic::CohesiveLawViscoelastic()
  :CohesiveLaw(), visco_formulation(nullptr){
  
  UInt total_n_ele = n_ele[0]*n_ele[1];
  
  lim_velocity.resize(total_n_ele);
  op_eq.resize(total_n_ele);
  prev_nor_vel.resize(total_n_ele);
  prev_shr_vel.resize(total_n_ele);
  
  this->registerData(_lim_velocity, &lim_velocity);
  
  Real mu_top = this->getParameter<Real>("shear modulus top");
  Real mu_bot = this->getParameter<Real>("shear modulus bottom");
  Real cs_top = this->getParameter<Real>("shear wave speed top");
  Real cs_bot = this->getParameter<Real>("shear wave speed bottom");
  
  if ((mu_top==mu_bot)&&(cs_top==cs_bot)) {
    c_s = cs_top;
  }
  else
    cRacklet::error("Viscoelastic is only implemented for homogeneous properties");
  
};


/* -------------------------------------------------------------------------- */
void CohesiveLawViscoelastic::initLinearFormulation() {
  visco_formulation = std::make_shared<ViscoelasticFormulation>();
}

/* -------------------------------------------------------------------------- */
void CohesiveLawViscoelastic::initQuadraticFormulation() {
  visco_formulation = std::make_shared<ViscoelasticQuadraticFormulation>();
}

/* -------------------------------------------------------------------------- */
void CohesiveLawViscoelastic::initPowerLawFormulation() {
  visco_formulation = std::make_shared<ViscoelasticPowerLawFormulation>();
}

/* -------------------------------------------------------------------------- */
void CohesiveLawViscoelastic::initInterfaceConditions() {

  if (this->visco_formulation == nullptr)
    cRacklet::error("The viscoelastic formulation has not been initialized");
  
  memcpy(&this->max_nor_strength[0],&this->nor_strength[0],this->nor_strength.size()*sizeof(Real));
  memcpy(&this->max_shr_strength[0],&this->shr_strength[0],this->shr_strength.size()*sizeof(Real));
  
  this->computeInitialVelocities();
}

/* -------------------------------------------------------------------------- */
bool CohesiveLawViscoelastic::canUpdatePointsConcurrently() const {
  // The viscoelastic formulation is always a built-in one: it can only be set
  // by the init*Formulation methods.
  return typeid(*this) == typeid(CohesiveLawViscoelastic) && hasBuiltInContactLaw();
}

/* -------------------------------------------------------------------------- */
UInt CohesiveLawViscoelastic::pointLoopThreshold() const {
  return 512;
}

/* -------------------------------------------------------------------------- */
void CohesiveLawViscoelastic::updateCohesiveLaw() {

  CrackProfile * shr_opening = datas[_shear_displacement_jumps];
  CrackProfile * nor_opening = datas[_normal_displacement_jumps];

  updateStrengthOfPoints(0, max_nor_strength.size(), *nor_opening, *shr_opening);
}

/* -------------------------------------------------------------------------- */
void CohesiveLawViscoelastic::updateStrengthOfPoints(UInt begin, UInt end,
                                                     const CrackProfile & nor_opening_profile,
                                                     const CrackProfile & shr_opening_profile) {

  const CrackProfile * nor_opening = &nor_opening_profile;
  const CrackProfile * shr_opening = &shr_opening_profile;

  for (UInt i = begin; i < end; ++i) {     
    
    if (((*nor_opening)[i]==0)&&((*shr_opening)[i]==0)&&(ind_crack[i]!=2)){
      
      nor_strength[i] = max_nor_strength[i];
      shr_strength[i] = max_shr_strength[i];
      
    }
    
    else {
      
      this->op_eq[i] = std::min(sqrt(((*nor_opening)[i]/crit_nor_opening[i])*((*nor_opening)[i]/crit_nor_opening[i])+
				     ((*shr_opening)[i]/crit_shr_opening[i])*((*shr_opening)[i]/crit_shr_opening[i])),1.);      
      
      
      if ((this->op_eq[i]>=1)||(nor_strength[i] * shr_strength[i] == 0)) {

	bool in_contact = ((nor_strength[i] == 0)&&(cRacklet::is_negative((*nor_opening)[i])));
	// the case of contact is handled by the associated ContactLaw
	
	if (!in_contact) { 

	  ind_crack[i] = 2;
	  nor_strength[i] = 0.0;
	  shr_strength[i] = 0.0;
	}
      }
      
      else {
	
	ind_crack[i] = 1;
	
	Real rate_nor = ((*velocities[0])[i*dim+1]-(*velocities[1])[i*dim+1]);
	Real rate_shr = sqrt( ( (*velocities[0])[i*dim+0]-(*velocities[1])[i*dim+0])*( (*velocities[0])[i*dim+0]-(*velocities[1])[i*dim+0]) + ( (*velocities[0])[i*dim+2]-(*velocities[1])[i*dim+2]) * ( (*velocities[0])[i*dim+2]-(*velocities[1])[i*dim+2]));
	
	nor_strength[i] = visco_formulation->getStrength(max_nor_strength[i] * (1-this->op_eq[i]),rate_nor,lim_velocity[i]);
	shr_strength[i] = visco_formulation->getStrength(max_shr_strength[i] * (1-this->op_eq[i]),rate_shr,lim_velocity[i]);;
      }
    }
  }    
}

/* -------------------------------------------------------------------------- */
void CohesiveLawViscoelastic::computeVelocities(){

  // As in CohesiveLaw::computeVelocities
  if (hasBuiltInContactLaw()) {
    computeVelocitiesOfPoints(0, n_ele[0]*n_ele[1]);
    return;
  }

  CrackProfile deltaStresses(n_ele,dim);
  std::vector<Real> temp_veloc(dim);
  Real trac;
   
  deltaStresses = (*stresses[0]) - (*stresses[1]);
   
  Real cste = 1/(mu[0]/cs[0]+mu[1]/cs[1]); 

  (*velocities[0]) =  deltaStresses * cste;

  for (UInt i = 0; i < n_ele[0]; ++i) {
    for (UInt j = 0; j < n_ele[1]; ++j) {
      (*velocities[0])[(i*dim+1)+j*n_ele[0]*dim] *= 1/(mu[0]*eta[0]/cs[0]+mu[1]*eta[1]/cs[1])*(1/cste); 
    }
  }
  (*velocities[1])=(*velocities[0]); 
  
  for (UInt i = 0; i < n_ele[0]; ++i) {
    for (UInt j = 0; j < n_ele[1]; ++j) {
      
      Real trac = (*stresses[0])[(i*dim+1)+j*n_ele[0]*dim] - mu[0]*eta[0]* (*velocities[0])[(i*dim+1)+j*n_ele[0]*dim]/cs[0];
      if ((nor_strength[i+n_ele[0]*j] < trac)||(nor_strength[i+n_ele[0]*j]==0))
	computeIndepNormalVelocities(i,j);
      else {
	(*intfc_trac)[(i*dim+1)+j*n_ele[0]*dim] = trac;
	computeShearVelocities(shr_strength[i+n_ele[0]*j], i+j*n_ele[0]);
      }
    }
  }
}

/* -------------------------------------------------------------------------- */
void CohesiveLawViscoelastic::computeVelocitiesOfPoints(UInt begin, UInt end){

  // This loop is repeated, on purpose, in
  // CohesiveLaw::computeVelocitiesOfPoints. The per-point methods it calls
  // (computeIndepNormalVelocities, computeShearVelocities and those they call)
  // are non-virtual inline members that each class defines for itself, and
  // they must stay inlined in the loop. A fix to one copy belongs in the other.

  CrackProfile & top_stress = *stresses[0];
  CrackProfile & bot_stress = *stresses[1];
  CrackProfile & top_velo = *velocities[0];
  CrackProfile & bot_velo = *velocities[1];

  // Impedance factors of the elastic response, hoisted out of the point loop
  Real cste = 1/(mu[0]/cs[0]+mu[1]/cs[1]); 
  Real normal_correction = 1/(mu[0]*eta[0]/cs[0]+mu[1]*eta[1]/cs[1])*(1/cste);
  Real top_normal_impedance = mu[0]*eta[0];
  Real top_cs = cs[0];

  // Each point only reads and writes its own entries (and the per-point
  // history of the contact law), so other threads can compute other blocks
  // of points at the same time. The block [begin, end) is visited row by
  // row (iz is the index along z), each row from its first to its last
  // point inside the block.
  const UInt nx = n_ele[0];
  for (UInt iz = begin / nx; iz * nx < end; ++iz) {
    const UInt row_start = iz * nx;
    const UInt ix_begin = (begin > row_start) ? begin - row_start : 0;
    const UInt ix_end = std::min(end - row_start, nx);
    for (UInt ix = ix_begin; ix < ix_end; ++ix) {

      UInt i = ix + row_start;

      // Velocities when the interface is fully stuck, same on both sides
      for (UInt d = 0; d < dim; ++d) {
        Real velo = (top_stress[i*dim+d] - bot_stress[i*dim+d]) * cste;
        if (d == 1)
	  velo *= normal_correction;
        top_velo[i*dim+d] = velo;
        bot_velo[i*dim+d] = velo;
      }

      Real trac = top_stress[i*dim+1] - top_normal_impedance* top_velo[i*dim+1]/top_cs;
      if ((nor_strength[i] < trac)||(nor_strength[i]==0))
        computeIndepNormalVelocities(ix, iz);
      else {
        (*intfc_trac)[i*dim+1] = trac;
        computeShearVelocities(shr_strength[i], i);
      }
    }
  }
}
