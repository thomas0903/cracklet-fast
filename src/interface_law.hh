/**
 * @file   interface_law.hh
 * @author Fabian Barras <fabian.barras@epfl.ch>
 * @date   Sun Jan  6 19:05:32 2013
 *
 * @brief  Abstract class representing the laws governing interface conditions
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
#ifndef __INTERFACE_LAW__
#define __INTERFACE_LAW__
/* -------------------------------------------------------------------------- */
#include "crack_profile.hh"
#include "data_register.hh"
#include <iostream>
#if defined (_OPENMP)
#include <omp.h>
#endif
/* -------------------------------------------------------------------------- */

/**
 * @class  InterfaceLaw interface_law.hh
 *
 * Abstract class representing the laws governing interface conditions
 *
*/
class InterfaceLaw : public DataRegister {

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:
  
  /// Default Constructor
  InterfaceLaw();
  /// Default Destructor
  virtual ~InterfaceLaw();
  
  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:
  /// Initialize the conditions at the interface
  virtual void initInterfaceConditions() = 0;
  /// Solve the interface conditions in function of the opening profile and dynamic stress field
  virtual void updateInterfaceConditions() = 0;
  /// Method used in restart framework in case of history dependant fracture law
  /// pausing=true->generate restart files | pausing=false->restart simulation from existing files
  /// If 3d simulation is restarted from 2d one, specify the number of elements along x (nele_2d=nele_x)
  virtual void restart(bool pausing=true, UInt nele_2d=0)=0;

  /* ------------------------------------------------------------------------ */
  /* Accessors                                                                */
  /* ------------------------------------------------------------------------ */
public:
  
  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
protected:

  /// The point loops of the built-in cohesive laws run on several threads
  /// only from this many interface points on. Below it, waking the threads
  /// can cost more than the loop itself. Measured on the 3D asperity case on
  /// a 16-core x86-64 machine: from 4096 points on, the update inside a time
  /// step is faster on 2, 4 and 16 threads than on one.
  static constexpr UInt min_points_for_threads = 4096;

  /** Contiguous block [begin, end) of the n_points interface points handled
      by the calling thread: blocks of equal size in thread order inside a
      parallel region, all points outside of one. */
  static inline void getPointBlockOfThisThread(UInt n_points, UInt & begin, UInt & end);
};

/* -------------------------------------------------------------------------- */
inline void InterfaceLaw::getPointBlockOfThisThread(UInt n_points, UInt & begin, UInt & end) {
#if defined (_OPENMP)
  std::size_t nb_threads = omp_get_num_threads();
  std::size_t thread = omp_get_thread_num();
#else
  std::size_t nb_threads = 1;
  std::size_t thread = 0;
#endif
  begin = n_points * thread / nb_threads;
  end = n_points * (thread + 1) / nb_threads;
}

/* -------------------------------------------------------------------------- */
/* inline functions                                                           */
/* -------------------------------------------------------------------------- */
inline InterfaceLaw::InterfaceLaw(){							
 										
}										
/* -------------------------------------------------------------------------- */
inline InterfaceLaw::~InterfaceLaw(){							  
										 
}										

#endif /* __INTERFACE_LAW__ */
 
  
