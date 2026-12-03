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
// How to extend the cohesive law
//
// updateInterfaceConditions updates the strength of the points through the
// formulation, then their velocities and tractions, calling the contact law at
// the points where the interface is closed. It takes one of two paths.
//
// Fast path: the points are split into blocks, one per thread, and each thread
// runs updateStrengthOfPoints and then computeVelocitiesOfPoints on its block.
// updateCohesiveLaw and computeVelocities are not called. It is taken when
// canUpdatePointsConcurrently is true and the interface has at least
// pointLoopThreshold points.
// canUpdatePointsConcurrently compares exact types (typeid, so a derived class
// never counts as built-in):
//   - CohesiveLaw: the law is exactly CohesiveLaw, the formulation exactly
//     RegularCohesiveFormulation, RestrengtheningCohesiveFormulation,
//     DualCohesiveFormulation, MultiCohesiveFormulation or
//     ExponentialCohesiveFormulation, and the contact law none, CoulombLaw or
//     RegularizedCoulombLaw (see hasBuiltInContactLaw).
//   - CohesiveLawViscoelastic: the law is exactly CohesiveLawViscoelastic and
//     the contact law none or one of those two. The list of formulations does
//     not apply: this law uses its visco_formulation, which only its
//     init*Formulation methods set, always to a built-in type, so its
//     canUpdatePointsConcurrently does not check it.
// The code on this path reads and writes only the fields of its own point (and
// its per-point history), so the order of the points does not matter. A new
// built-in formulation must be added to the typeid list in
// CohesiveLaw::canUpdatePointsConcurrently; otherwise every law that uses it
// silently runs on one thread.
//
// A new formulation derives from CohesiveFormulation and overrides
// updateStrengthAndIdCrack, which updates one point. It is called for every
// point that has opened or is broken; the other points keep their maximum
// strength. A formulation may also override updateInterfaceStrength, which
// updates a block of points, to avoid a virtual call per point: the built-in
// formulations implement it with updateCohesivePoints(*this, fields).
//
// Serial path: every other case, including a fast-path law below the
// threshold. A law, formulation or contact law of a user type, even a derived
// class that changes nothing, always takes it. It runs on the calling thread:
// updateCohesiveLaw over all points, then computeVelocities over all points.
//   - The formulation is called for the points in index order. At point i the
//     strengths and crack indices of the points before i are of this step,
//     those of the points after i of the previous step; velocities and
//     tractions are all of the previous step.
//   - With no contact law or a built-in one, computeVelocities runs the fused
//     loop of computeVelocitiesOfPoints in memory order (x index fastest), as
//     on the fast path: these contact laws read only their own point.
//   - With a contact law of any other type (a class derived from CoulombLaw
//     included), computeVelocities makes upstream's two passes: it first sets
//     the velocities of every point to those of a stuck interface, then visits
//     the points with the x index in the outer loop and the z index in the
//     inner loop. At the call for point i the contact law sees
//       - at every point, the strength of this step;
//       - at the points already visited, the final velocities, tractions,
//         frictional strength and crack index of this step;
//       - at the other points, the stuck velocities of this step, the
//         tractions and frictional strength they had after their last visit,
//         and the crack index set by this step's strength update (3 is set
//         only when a point is visited);
//       - at point i itself, the final normal velocities and normal traction,
//         the stuck shear velocities, and the shear tractions, frictional
//         strength and crack index from before the visit.
//     If the contact law writes the velocities or the dynamic stresses of a
//     point not yet visited, the visit computes that point's stuck velocities
//     again from the stresses, so a written velocity is lost and a written
//     stress is used (see computeVelocities).
/* -------------------------------------------------------------------------- */
void CohesiveLaw::updateInterfaceConditions() {

  UInt n_points = n_ele[0]*n_ele[1];

  // Serial update, without any OpenMP construct (not even an inactive
  // parallel region, which costs a call to the runtime): for laws that
  // involve user code, small interfaces and small teams.
  if (!canUpdatePointsConcurrently() ||
      !cRacklet::internal::useThreads(n_points, pointLoopThreshold())) {
    updateCohesiveLaw();
    computeVelocities();
    return;
  }

  CrackProfile * nor_opening = datas[_normal_displacement_jumps];
  CrackProfile * shr_opening = datas[_shear_displacement_jumps];

  // The strength and the velocities of a point depend only on the fields of
  // that point (and on the per-point history of the contact law), so the
  // points can be updated in any order. Each thread takes one block of points
  // and runs both steps on it, so no thread waits for another in between.
#if defined (_OPENMP)
#pragma omp parallel
#endif
  {
    UInt begin, end;
    cRacklet::internal::pointBlockOfThisThread(n_points, begin, end);
    updateStrengthOfPoints(begin, end, *nor_opening, *shr_opening);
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

  updateStrengthOfPoints(0, max_nor_strength.size(), *nor_opening, *shr_opening);
}

/* -------------------------------------------------------------------------- */
void CohesiveLaw::updateStrengthOfPoints(UInt begin, UInt end,
					 const CrackProfile & nor_opening,
					 const CrackProfile & shr_opening) {

  // The fields of the points [begin, end) seen as arrays of their own
  CohesiveFields fields;
  fields.n_points = end - begin;
  fields.nor_op = &nor_opening[0] + begin;
  fields.shr_op = &shr_opening[0] + begin;
  fields.nor_str = nor_strength.data() + begin;
  fields.shr_str = shr_strength.data() + begin;
  fields.ind_crack = ind_crack.data() + begin;
  fields.crit_nor_op = crit_nor_opening.data() + begin;
  fields.crit_shr_op = crit_shr_opening.data() + begin;
  fields.max_nor_str = max_nor_strength.data() + begin;
  fields.max_shr_str = max_shr_strength.data() + begin;
  fields.res_nor_str = res_nor_strength.data() + begin;
  fields.res_shr_str = res_shr_strength.data() + begin;
  
  formulation->updateInterfaceStrength(fields);
}

/* -------------------------------------------------------------------------- */
void CohesiveLaw::computeVelocities(){

  const UInt nx = n_ele[0];
  const UInt nz = n_ele[1];

  // Without a contact law, or with a built-in one, a point needs only its own
  // fields: the fused loop sets the stuck velocities of each point just before
  // it uses them.
  if (hasBuiltInContactLaw()) {
    computeVelocitiesOfPoints(0, nx*nz);
    return;
  }

  // A contact law written by a user may read the velocities of other points.
  // Keep upstream's order for it: first the stuck velocities of every point,
  // then the points one by one, x index in the outer loop. At each call the
  // contact law then finds, at every other point, the velocities of this time
  // step: final if the point has been visited, stuck if not.
  CrackProfile & top_stress = *stresses[0];
  CrackProfile & bot_stress = *stresses[1];
  CrackProfile & top_velo = *velocities[0];
  CrackProfile & bot_velo = *velocities[1];
  Real cste = 1/(mu[0]/cs[0]+mu[1]/cs[1]);
  Real normal_correction = 1/(mu[0]*eta[0]/cs[0]+mu[1]*eta[1]/cs[1])*(1/cste);

  for (UInt i = 0; i < nx*nz; ++i) {
    for (UInt d = 0; d < dim; ++d) {
      Real velo = (top_stress[i*dim+d] - bot_stress[i*dim+d]) * cste;
      if (d == 1)
        velo *= normal_correction;
      top_velo[i*dim+d] = velo;
      bot_velo[i*dim+d] = velo;
    }
  }

  // computeVelocitiesOfPoints sets the stuck velocities of the point again
  // and then computes its final velocities. The stuck velocities are those of
  // the first pass unless the contact law wrote the velocities or the dynamic
  // stresses of the point at an earlier call: a written velocity is then
  // overwritten, and a written stress gives other stuck velocities. Upstream
  // kept a written velocity in the components where the point stayed stuck.
  for (UInt ix = 0; ix < nx; ++ix)
    for (UInt iz = 0; iz < nz; ++iz) {
      UInt i = ix + iz*nx;
      computeVelocitiesOfPoints(i, i+1);
    }
}

/* -------------------------------------------------------------------------- */
void CohesiveLaw::computeVelocitiesOfPoints(UInt begin, UInt end){

  // This loop is repeated, on purpose, in
  // CohesiveLawViscoelastic::computeVelocitiesOfPoints. The per-point methods it calls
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

      Real trac = top_stress[i*dim+1] - top_normal_impedance* top_velo[i*dim+1] / top_cs;
      
      if ((nor_strength[i] < trac)||(nor_strength[i]==0))
        computeIndepNormalVelocities(ix, iz);
      else {
        (*intfc_trac)[i*dim+1] = trac;
        computeShearVelocities(shr_strength[i], i);
      }
    }
  }
}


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
