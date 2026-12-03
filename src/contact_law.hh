/**
 * @file   contact_law.hh
 * @author Fabian Barras <fabian.barras@epfl.ch>
 * @date   Mon Jan  7 10:05:32 2013
 *
 * @brief  Abstract class representing the associated contact law in case of interface overlapping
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
#ifndef __CONTACT_LAW__
#define __CONTACT_LAW__
/* -------------------------------------------------------------------------- */
#include <iostream>
#include "cRacklet_common.hh"
#include "data_register.hh"
/* -------------------------------------------------------------------------- */

/**
 * @class  ContactLaw contact_law.hh
 *
 * Abstract class representing the associated contact law in case of interface overlapping
 *
*/
class ContactLaw : public DataRegister {
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:
  
  /// Default Constructor
  ContactLaw();
  /// Default Destructor
  virtual ~ContactLaw();
  
  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:
  /// Compute the frictionnal strength with the normal compressive stress
  /// Called for each interface point i in contact, once per call of
  /// CohesiveLaw::updateInterfaceConditions and once from
  /// initInterfaceConditions: the call from initInterfaceConditions and the
  /// call of the first time step both have it = 0.
  /// A contact law of a user type (any type other than exactly CoulombLaw or
  /// RegularizedCoulombLaw) is called on one thread, for the points with the x
  /// index in the outer loop and the z index in the inner loop, as upstream
  /// did. Before the first call every point holds the strengths and the stuck
  /// velocities of this step; at the call for point i, the points already
  /// visited hold their final velocities and tractions of this step. The visit
  /// of a point computes its stuck velocities again from its stresses: a write
  /// to the velocities of a point not yet visited is lost, and a write to its
  /// dynamic stresses changes them. See the comment above
  /// CohesiveLaw::updateInterfaceConditions for the full list.
  /// The built-in laws may be called in another order and from several
  /// threads; they read only their own point.
  /// Store history per point (indexed by i), as RegularizedCoulombLaw does.
  virtual void computeFricStrength(Real & norm_comp_stress, Real & strength, UInt i, UInt it) = 0;
  /// Method used in restart framework in case of history dependant contact law
  /// pausing=true->generate restart files | pausing=false->restart simulation from existing files
  /// If 3d simulation is restarted from 2d one, specify the number of elements along x (nele_2d=nele_x)
  virtual void restart(bool pausing=false, UInt nele_2d=0)=0;
  /* ------------------------------------------------------------------------ */
  /* Accessors                                                                */
  /* ------------------------------------------------------------------------ */
public:
  
  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
protected:
 
};

/* -------------------------------------------------------------------------- */
/* inline functions                                                           */
/* -------------------------------------------------------------------------- */
inline ContactLaw::ContactLaw(){							
 										
}										
/* -------------------------------------------------------------------------- */
inline ContactLaw::~ContactLaw(){							  
										 
}										

#endif /* __CONTACT_LAW__ */
 
  
