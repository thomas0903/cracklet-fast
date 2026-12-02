/**
 * @file   cohesive_law.hh
 * @author Fabian Barras <fabian.barras@epfl.ch>
 * @author Thibault Roch <thibault.roch@epfl.ch>
 * @date   Sun Jan  6 19:35:47 2013
 *
 * @brief  Class describing a coupled slip/opening weakening cohesive interface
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
#ifndef __COHESIVE_LAW__
#define __COHESIVE_LAW__
/* -------------------------------------------------------------------------- */
#include <array>
#include <vector>
#include <math.h>
/* -------------------------------------------------------------------------- */
#include "cRacklet_common.hh"
#include "interface_law.hh"
#include "point_threads.hh"
#include "contact_law.hh"
#include "cohesive_law_formulations.hh"

/* -------------------------------------------------------------------------- */

/**
 * @class  CohesiveLaw cohesive_law.hh
 *
 * Class describing a coupled slip/opening weakening cohesive interface
 *
*/
class CohesiveLaw : public InterfaceLaw {
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:
  /// Default constructor
  CohesiveLaw();

  /// Default destructor
  virtual ~CohesiveLaw();
  
  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:
  
  // Init the various formulations for the constitutive behavior
  /** Init a regular linear slip weakening law*/
  void initRegularFormulation();
  /** Init an interfacial law that is weakening then strenghtening.
      @param crit_op_2 : (Real) Slip at which strenghtening begins 
      @param crit_op_3 : (Real) Slip at which strength is fully recovered
  */
  void initRestrengtheningFormulation(Real crit_op_2, Real crit_op_3);
  /** Init a dual-scale interface law with two linear weakening stages.
  *  Stage one weakens to intermediate strength; stage two to residual strength.
      @param int_nor_op : (Real) Intermediate normal opening 
      @param int_shr_op : (Real) Intermediate shear opening 
      @param int_nor_str : (Real) Intermediate normal strength 
      @param int_shr_str : (Real) Intermediate shear strength 
  */
  void initDualFormulation(Real int_nor_op, Real int_shr_op, 
			   Real int_nor_str, Real int_shr_str);
  /** Init a multi-stage interface law with arbitrary weakening stages.
   * Stage openings must be in ascending order.
      @param op_list   Vector of real opening values (ascending)
      @param str_list  Vector of real corresponding strengths for each stage
  */
  void initMultiFormulation(std::vector<Real> op_list, std::vector<Real> str_list);
  /** Init an exponential weakening law*/
  void initExponentialFormulation();

  
  /** Initialize interface fields */
  void initInterfaceConditions();
  /** Compute interface tractions and velocities in function of the new strength profile */
  void updateInterfaceConditions();
  /** Method used in restart framework but no history-dependant variable within this law */
  void restart(bool pausing=false, UInt nele_2d=0);
  // Prevent the overlapping of the two surfaces and associate a ContactLaw
  void preventSurfaceOverlapping(std::shared_ptr<ContactLaw> contactlaw);

  // Count the number of elements being part of the process zone (ind_crack = 1)
  UInt getNbCohesiveNodes(){return std::count(this->ind_crack.begin(),this->ind_crack.end(),1);};
  // Count the number of elements being part of the process zone (ind_crack = 2)
  UInt getNbBrokenNodes(){return std::count(this->ind_crack.begin(),this->ind_crack.end(),2);};

  /** Correct velocities by adding a field (For coupling procedure) */
  // The boolean indicate if only the top field has to be corrected... Maybe for now it is better to correct both field to avoid any discrepancy between the two fields. Ultimately it would be better to have a SINGLE boundary !
  void correctVelocities(std::vector<Real> vel_correction);
  
protected:

  /** compute velocities at t=0 */
  void computeInitialVelocities();
  /** update interface strength from cohesive law */
  virtual void updateCohesiveLaw();
  /** Compute velocities */
  virtual void computeVelocities();
  /** Update the strength of the points [begin, end) from the cohesive law */
  virtual void updateStrengthOfPoints(UInt begin, UInt end,
				      const CrackProfile & nor_opening,
				      const CrackProfile & shr_opening);
  /** Compute the velocities of the points [begin, end) */
  virtual void computeVelocitiesOfPoints(UInt begin, UInt end);
  /** True when updateInterfaceConditions runs only cRacklet code that
      updates every point from its own data, so that blocks of points may be
      updated by several threads at once: the object is exactly a
      CohesiveLaw, its formulation is a built-in one and its contact law, if
      any, is a built-in one. Code written by users (a derived law, formulation
      or contact law) may share state between points and is run on one thread. */
  virtual bool canUpdatePointsConcurrently() const;
  /** When the point loops of updateInterfaceConditions run on threads (see
      point_threads.hh): by default with the rule of the other point loops of
      the time step, so that the law and the loops around it run on the same
      teams. Only has an effect when canUpdatePointsConcurrently() is true,
      which it never is for a class derived by users: such laws always
      update their points on one thread. CohesiveLawViscoelastic, whose
      points cost about 25 times more, overrides it; it is the only built-in
      law that does (docs/design/threading.md). */
  virtual cRacklet::ThreadThreshold pointLoopThreshold() const {
    return cRacklet::point_loop_threshold;
  }
  /** True for no contact law or a built-in one (CoulombLaw, RegularizedCoulombLaw) */
  bool hasBuiltInContactLaw() const;
  /** Compute normal velocities in case of relative slip */
  inline void computeIndepNormalVelocities(UInt ix, UInt iz);
  /** Compute shear velocities with a given shear strength */
  inline void computeShearVelocities(Real strength, UInt elem);
  /** Compute shear velocities in case of relative slip with a given strength */
  inline void computeIndepShearVelocities(Real strength, UInt elem);
  /** Compute velocities in the case of contact at crack type */
  inline void computeContactVelocities(UInt ix, UInt iz);

  
  /* ------------------------------------------------------------------------ */
  /* Accessors                                                                */
  /* ------------------------------------------------------------------------ */
public:

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
protected:

  /** Normal Strength */
  std::vector<Real> nor_strength;
  /** Shear Strength */
  std::vector<Real> shr_strength;
  /** Frictional strengh (when overlapping is prevented) */
  std::vector<Real> fric_strength;
  /** Cracking index just needed to better visualization of fracture process
      Standard value: 0 = outside the crack, 1 = in the cohesive zone,
      2 = inside the crack, 3 = inside the contact zone
      Other values can be defined arbitrarily at interface creation */
  std::vector<UInt> ind_crack;

  /** Critical normal opening */
  std::vector<Real> crit_nor_opening;
  /** Critical shear opening */
  std::vector<Real> crit_shr_opening;
  /** Maximum normal strength */
  std::vector<Real> max_nor_strength;
  /** Maximum shear strength */
  std::vector<Real> max_shr_strength;
  /** Residual normal strength */
  std::vector<Real> res_nor_strength;
  /** Residual shear strength */
  std::vector<Real> res_shr_strength;

  /** Overlapping tolerance (0 = no , 1 = yes) */
  bool allow_overlapping;
  // Associated contact law
  std::shared_ptr<ContactLaw> contact_law;

  // Abstract object representing the associated formulation
  std::shared_ptr<CohesiveFormulation> formulation;
  
  /** Permanent access toward some fields registered in the DataRegister
      required to compute interface conditions */
  std::vector<Real> mu;
  std::vector<Real> cs;
  std::vector<CrackProfile*> stresses;
  std::vector<CrackProfile*> velocities;
  std::vector<CrackProfile*> displacements;
  CrackProfile * intfc_trac;
};


/* -------------------------------------------------------------------------- */
/* inline functions                                       

                    */
/* -------------------------------------------------------------------------- */

inline CohesiveLaw::~CohesiveLaw(){							  
										 
}							


#include "cohesive_law_inline_impl.hh"

#endif /* __COHESIVE_LAW__ */
