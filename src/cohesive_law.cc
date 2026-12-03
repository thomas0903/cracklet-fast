/**
 * @file   cohesive_law.cc
 * @author Fabian Barras <fabian.barras@epfl.ch>
 * @author Thibault Roch <thibault.roch@epfl.ch>
 * @date   Sun Jan  6 19:35:47 2013
 *
 * @brief  Implementation of the CohesiveLaw class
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
#include "cohesive_law.hh"
#include "cohesive_law_viscoelastic.hh"
#include "point_threads.hh"
#include "coulomb_law.hh"
#include "regularized_coulomb_law.hh"
#include <fstream>
#include <algorithm>
#include <typeinfo>
/* -------------------------------------------------------------------------- */
CohesiveLaw::CohesiveLaw() : InterfaceLaw(),
			     contact_law(nullptr),
			     formulation(nullptr),
			     allow_overlapping(true) {
  
  UInt total_n_ele = n_ele[0]*n_ele[1];
    
  nor_strength.resize(total_n_ele);
  shr_strength.resize(total_n_ele);
  fric_strength.resize(total_n_ele);
  ind_crack.resize(total_n_ele);
  
  max_nor_strength.resize(total_n_ele);
  max_shr_strength.resize(total_n_ele);
  crit_nor_opening.resize(total_n_ele);
  crit_shr_opening.resize(total_n_ele);
  res_nor_strength.resize(total_n_ele);
  res_shr_strength.resize(total_n_ele);
  
  this->registerData(_normal_strength, &nor_strength);
  this->registerData(_shear_strength, &shr_strength);
  this->registerData(_maximum_normal_strength, &max_nor_strength);
  this->registerData(_maximum_shear_strength, &max_shr_strength);
  this->registerData(_frictional_strength, &fric_strength);
  this->registerData(_id_crack, &ind_crack);
  this->registerData(_critical_normal_opening, &crit_nor_opening);
  this->registerData(_critical_shear_opening, &crit_shr_opening); 
  // Register also the residual level of strength
  this->registerData(_residual_normal_strength, &res_nor_strength);
  this->registerData(_residual_shear_strength, &res_shr_strength);
  
  mu = {getParameter<Real>("shear modulus top"),getParameter<Real>("shear modulus bottom")};
  cs = {getParameter<Real>("shear wave speed top"),getParameter<Real>("shear wave speed bottom")};
  stresses = {datas[_top_dynamic_stress],datas[_bottom_dynamic_stress]};
  velocities = {datas[_top_velocities],datas[_bottom_velocities]};
  displacements = {datas[_top_displacements],datas[_bottom_displacements]};
  intfc_trac = datas[_interface_tractions];
  
}

/* -------------------------------------------------------------------------- */
void CohesiveLaw::initRegularFormulation() {
  formulation = std::make_shared<RegularCohesiveFormulation>();
}

/* -------------------------------------------------------------------------- */
void CohesiveLaw::initRestrengtheningFormulation(Real crit_op_2, Real crit_op_3) {
  formulation = std::make_shared<RestrengtheningCohesiveFormulation>(crit_op_2,crit_op_3);
}

/* -------------------------------------------------------------------------- */
void CohesiveLaw::initDualFormulation(Real int_nor_op, Real int_shr_op,
				      Real int_nor_str, Real int_shr_str) {
  formulation = std::make_shared<DualCohesiveFormulation>(int_nor_op,int_shr_op,int_nor_str,int_shr_str);
}

/* -------------------------------------------------------------------------- */
void CohesiveLaw::initMultiFormulation(std::vector<Real> op_list, std::vector<Real> str_list) {
  // Here we use only a given value of max_shr_str and res_shr_str to expand the list of the multislopes. This assumes that the interface is homogeneous.
  formulation = std::make_shared<MultiCohesiveFormulation>(op_list,str_list,max_shr_strength[0],res_shr_strength[0]);
}

/* -------------------------------------------------------------------------- */
void CohesiveLaw::initExponentialFormulation(){
  formulation = std::make_shared<ExponentialCohesiveFormulation>();
}

/* -------------------------------------------------------------------------- */
void CohesiveLaw::initInterfaceConditions() {
  
  if (this->formulation == nullptr){
    // Depreciation output
    
    std::cerr << "--- DEPRECIATION WARNING ---" << std::endl;
    std::cerr << "The formulation of the cohesive law needs to be initialized manually by calling one of the initFormulation function from CohesiveLaw" << std::endl;
    std::cerr << "The formulation has been set to the Regular Formulation with initRegularFormulation()" << std::endl;
    std::cerr << "ACTION REQUIRED: call cohesive_law.initRegularFormulation() in your main file before initInterfaceConditions (or initConstantSpeed/initLoadingFromFile if you are using a simulation driver)" << std::endl;
    std::cerr << "Not initializing the cohesive law will result in an error in the next version" << std::endl;
    std::cerr << "----------------------------" << std::endl;
    
    this->initRegularFormulation();
    
  }
  
  memcpy(&max_nor_strength[0],&nor_strength[0],nor_strength.size()*sizeof(Real));
  memcpy(&max_shr_strength[0],&shr_strength[0],shr_strength.size()*sizeof(Real));
  
  computeInitialVelocities();
}

/* -------------------------------------------------------------------------- */
void CohesiveLaw::preventSurfaceOverlapping(std::shared_ptr<ContactLaw> contactlaw) {

  allow_overlapping = false;
  contact_law = contactlaw;  
}

/* -------------------------------------------------------------------------- */
void CohesiveLaw::restart(bool pausing, UInt nele_2d) {

  std::vector<Real> * nor_strength = datas[_normal_strength];
  DataRegister::restartData(*nor_strength,"restart_normal_strength.cra",pausing, nele_2d);
  std::vector<Real> * shr_strength = datas[_shear_strength];
  DataRegister::restartData(*shr_strength,"restart_shear_strength.cra",pausing, nele_2d);
  
  if(contact_law)
    contact_law->restart(pausing,nele_2d);
}

/* -------------------------------------------------------------------------- */
// updateInterfaceConditions answers two questions.
//
// May strength and velocity be updated block by block on threads? Yes when
// canUpdatePointsConcurrently() is true and the interface has at least
// pointLoopThreshold() points: each thread then runs updateStrengthOfPoints
// and computeVelocitiesOfPoints on its block. This code reads and writes only
// the fields of its own point (and the per-point history of the contact law),
// so the order of the points does not matter. canUpdatePointsConcurrently()
// compares exact types: a new built-in law, formulation or contact law must be
// added to its list, or the laws that use it run on one thread. A point that
// fails calls cRacklet::error, which ends the process and does not throw past
// the parallel region.
//
// Otherwise updateCohesiveLaw and computeVelocities run on the calling thread,
// as they always do for a law, formulation or contact law of a user type (a
// derived class included). computeVelocities then asks the second question:
// may the velocities be computed in one pass over the points
// (hasBuiltInContactLaw())? With a contact law of a user type it makes two
// passes, so that the contact law sees every point after the first one.
void CohesiveLaw::updateInterfaceConditions() {

  UInt n_points = n_ele[0]*n_ele[1];

  if (!canUpdatePointsConcurrently() ||
      !cRacklet::internal::useThreads(n_points, pointLoopThreshold())) {
    updateCohesiveLaw();
    computeVelocities();
    return;
  }

  CrackProfile * nor_opening = datas[_normal_displacement_jumps];
  CrackProfile * shr_opening = datas[_shear_displacement_jumps];

#if defined (_OPENMP)
#pragma omp parallel
#endif
  {
    UInt begin, end;
    cRacklet::internal::pointBlockOfThisThread(n_points, begin, end);
    updateStrengthOfPoints(begin, end, nor_opening, shr_opening);
    computeVelocitiesOfPoints(begin, end);
  }
}

/* -------------------------------------------------------------------------- */
UInt CohesiveLaw::pointLoopThreshold() const {
  return cRacklet::internal::point_loop_min_points;
}

/* -------------------------------------------------------------------------- */
bool CohesiveLaw::hasBuiltInContactLaw() const {

  if (contact_law == nullptr)
    return true;
  const ContactLaw & law = *contact_law;
  return (typeid(law) == typeid(CoulombLaw) ||
	  typeid(law) == typeid(RegularizedCoulombLaw));
}

/* -------------------------------------------------------------------------- */
bool CohesiveLaw::canUpdatePointsConcurrently() const {

  // The viscoelastic formulation is always a built-in one: it can only be set
  // by the init*Formulation methods
  if (typeid(*this) == typeid(CohesiveLawViscoelastic))
    return hasBuiltInContactLaw();
  if (typeid(*this) != typeid(CohesiveLaw) || formulation == nullptr)
    return false;
  const CohesiveFormulation & form = *formulation;
  bool built_in_formulation = (typeid(form) == typeid(RegularCohesiveFormulation) ||
			       typeid(form) == typeid(RestrengtheningCohesiveFormulation) ||
			       typeid(form) == typeid(DualCohesiveFormulation) ||
			       typeid(form) == typeid(MultiCohesiveFormulation) ||
			       typeid(form) == typeid(ExponentialCohesiveFormulation));
  return built_in_formulation && hasBuiltInContactLaw();
}

/* -------------------------------------------------------------------------- */
void CohesiveLaw::computeInitialVelocities() {

  // Set the stress equals to the load
  std::vector<CrackProfile*> loads = {datas[_top_loading],datas[_bottom_loading]};
  
  for (UInt side = 0; side < 2; ++side) {
    for (UInt i = 0; i < n_ele[0]; ++i) {
      for (UInt j = 0; j < n_ele[1]; ++j) {
	for (UInt d = 0; d < dim; ++d) {
	  (*stresses[side])[(i*dim+d)+j*n_ele[0]*dim] = (*loads[side])[(i*dim+d)+j*n_ele[0]*dim];
	}
      }
    }
  }
  
  this->computeVelocities();
  
}


/* -------------------------------------------------------------------------- */
void CohesiveLaw::updateCohesiveLaw() {
  
  CrackProfile * shr_opening = datas[_shear_displacement_jumps];
  CrackProfile * nor_opening = datas[_normal_displacement_jumps];
  
  updateStrengthOfPoints(0, max_nor_strength.size(), nor_opening, shr_opening);
  
  
  /*
  CrackProfile * shr_opening = datas[_shear_displacement_jumps];
  CrackProfile * nor_opening = datas[_normal_displacement_jumps];

  UInt n_ele = max_nor_strength.size();
  Real aux;

  for (UInt i = 0; i < n_ele; ++i) {     

    if (((*nor_opening)[i]==0)&&((*shr_opening)[i]==0)&&(ind_crack[i]!=2)){

      nor_strength[i] = max_nor_strength[i];
      shr_strength[i] = max_shr_strength[i];
    }
    
    else {
      
      aux = sqrt(((*nor_opening)[i]/crit_nor_opening[i])*((*nor_opening)[i]/crit_nor_opening[i])+
		 ((*shr_opening)[i]/crit_shr_opening[i])*((*shr_opening)[i]/crit_shr_opening[i]));
      
      if ((aux>=1)||(nor_strength[i]==res_nor_strength[i])||(shr_strength[i]==res_shr_strength[i])) {
	
	bool in_contact = ((nor_strength[i] == res_nor_strength[i])&&(cRacklet::is_negative((*nor_opening)[i])));
	// the case of contact is handled by the associated ContactLaw
	
	if (!in_contact) { 
	
	  ind_crack[i] = 2;
	  nor_strength[i] = res_nor_strength[i];
	  shr_strength[i] = res_shr_strength[i];
	}
      }

      else {
	ind_crack[i] = 1;
	nor_strength[i] = max_nor_strength[i] - (max_nor_strength[i]-res_nor_strength[i])*aux;
	shr_strength[i] = max_shr_strength[i] - (max_shr_strength[i]-res_shr_strength[i])*aux;

      }
    }
    
  }    
  */
}

/* -------------------------------------------------------------------------- */
void CohesiveLaw::updateStrengthOfPoints(UInt begin, UInt end,
					 const CrackProfile * nor_opening,
					 const CrackProfile * shr_opening) {

  for (UInt i = begin; i < end; ++i) {
    
    if (((*nor_opening)[i]==0)&&((*shr_opening)[i]==0)&&(ind_crack[i]!=2)){
      
      nor_strength[i] = max_nor_strength[i];
      shr_strength[i] = max_shr_strength[i];
    }
    
    else {
      formulation->updateStrengthAndIdCrack(nor_strength[i], shr_strength[i],
					    (*nor_opening)[i], (*shr_opening)[i],
					    ind_crack[i],
					    crit_nor_opening[i], crit_shr_opening[i], 
					    max_nor_strength[i], max_shr_strength[i], 
					    res_nor_strength[i], res_shr_strength[i]);
    }
  }
}

/* -------------------------------------------------------------------------- */
void CohesiveLaw::computeVelocities(){

  // One pass without a contact law or with a built-in one: a point needs only
  // its own fields. A contact law of a user type may read other points: it
  // gets the two passes below.
  if (hasBuiltInContactLaw()) {
    velocityLoop<CohesiveLaw>(0, n_ele[0]*n_ele[1]);
    return;
  }

  CrackProfile deltaStresses(n_ele,dim);
  std::vector<Real> temp_veloc(dim);
  Real trac;
   
  deltaStresses = (*stresses[0]) - (*stresses[1]);
  
  Real cste = 1/(mu[0]/cs[0]+mu[1]/cs[1]); 
  
  (*velocities[0]) =  deltaStresses * cste;

  // Correction for the normal velocity
  for (UInt i = 0; i < n_ele[0]; ++i) {
    for (UInt j = 0; j < n_ele[1]; ++j) {
      (*velocities[0])[(i*dim+1)+j*n_ele[0]*dim] *= 1/(mu[0]*eta[0]/cs[0]+mu[1]*eta[1]/cs[1])*(1/cste); 
    }
  }
  (*velocities[1])=(*velocities[0]); 
  
  for (UInt i = 0; i < n_ele[0]; ++i) {
    for (UInt j = 0; j < n_ele[1]; ++j) {
      
      trac = (*stresses[0])[(i*dim+1)+j*n_ele[0]*dim] - mu[0]*eta[0]* (*velocities[0])[(i*dim+1)+j*n_ele[0]*dim] / cs[0];
      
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
void CohesiveLaw::computeVelocitiesOfPoints(UInt begin, UInt end){
  velocityLoop<CohesiveLaw>(begin, end);
}

/* -------------------------------------------------------------------------- */
template <class Law>
void CohesiveLaw::velocityLoop(UInt begin, UInt end){

  Law & law = static_cast<Law &>(*this);
  CrackProfile & top_stress = *stresses[0];
  CrackProfile & bot_stress = *stresses[1];
  CrackProfile & top_velo = *velocities[0];
  CrackProfile & bot_velo = *velocities[1];

  Real cste = 1/(mu[0]/cs[0]+mu[1]/cs[1]); 
  Real normal_correction = 1/(mu[0]*eta[0]/cs[0]+mu[1]*eta[1]/cs[1])*(1/cste);
  Real top_normal_impedance = mu[0]*eta[0];
  Real top_cs = cs[0];

  // The block [begin, end) row by row, x index fastest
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

      Real trac = top_stress[i*dim+1] - top_normal_impedance* top_velo[i*dim+1] / top_cs;
      
      if ((nor_strength[i] < trac)||(nor_strength[i]==0))
        law.computeIndepNormalVelocities(ix, iz);
      else {
        (*intfc_trac)[i*dim+1] = trac;
        law.computeShearVelocities(shr_strength[i], i);
      }
    }
  }
}

// The template is defined in this file: the viscoelastic law calls it with its
// own type, so that its own per-point methods are inlined
template void CohesiveLaw::velocityLoop<CohesiveLawViscoelastic>(UInt begin, UInt end);

/* -------------------------------------------------------------------------- */
void CohesiveLaw::correctVelocities(std::vector<Real> vel_correction){
  
  for (UInt i = 0; i < n_ele[0]; ++i) {
    for (UInt j = 0; j < n_ele[1]; ++j) {
      for (UInt d = 0; d < dim; ++d) {
	(*velocities[0])[(i+j*n_ele[0])*dim+d] += vel_correction[(i+j*n_ele[0])*dim+d];
      }
    }
  }

  // Change also the bottom velocities
  (*velocities[1])=(*velocities[0]); 
  
}
/* -------------------------------------------------------------------------- */
