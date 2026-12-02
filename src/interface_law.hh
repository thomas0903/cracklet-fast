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
#include "point_threads.hh"
#include <iostream>
#include <limits>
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

  /** When the point loops of the built-in cohesive laws (CohesiveLaw,
      CohesiveLawViscoelastic) run on several threads: with the rule that
      SpectralModel uses for the other point loops of the time step,
      cRacklet::point_loop_threshold (see point_threads.hh), so that the law
      and the loops around it are threaded on the same models.

      The law alone, measured on the 3D asperity case on a 16-core x86-64
      machine (EPYC Milan, GCC 13.3, default OMP_WAIT_POLICY) before the rest
      of the step ran on threads, median over 200 to 300 time steps of
      computeInterfaceFields, serial against threaded at the same team size,
      in ms:

        points    2 threads     3 threads     4 threads     16 threads
        2048      0.060/0.071   0.066/0.047   0.065/0.042   0.069/0.026
        4096      0.109/0.076   0.118/0.079   0.123/0.068   0.125/0.039
        8192      0.213/0.154   0.209/0.161   0.206/0.150   0.207/0.066
        16384     0.356/0.240   0.350/0.360   0.339/0.291   0.327/0.134
        65536     1.347/0.769   1.272/0.642   1.309/0.501   1.282/0.410

      A cohesive point costs about 10 ns, as little as moving its data to
      the cache of another core, so a small team gains little and how much
      depends on where the operating system puts the threads. The
      viscoelastic law follows the same rule: before the load reaches the
      strength its points cost the same as those of CohesiveLaw. */
  static constexpr UInt min_points_for_threads = cRacklet::point_loop_threshold.points;
  static constexpr UInt min_points_for_small_teams =
      cRacklet::point_loop_threshold.points_for_small_teams;

  /** True when a loop over n_points interface points should run on the
      threads of the next parallel region (omp_get_max_threads() of them): a
      team of four threads or more from min_points_large_team points on, a
      team of two or three threads from min_points_small_team points on. */
  static inline bool useThreadsFor(UInt n_points, UInt min_points_small_team,
                                   UInt min_points_large_team) {
    return cRacklet::useThreads(n_points, {min_points_small_team, min_points_large_team, 0});
  }

  /** Contiguous block [begin, end) of the n_points interface points handled
      by the calling thread: blocks of equal size in thread order inside a
      parallel region, all points outside of one (cRacklet::pointBlockOfThisThread). */
  static inline void getPointBlockOfThisThread(UInt n_points, UInt & begin, UInt & end) {
    cRacklet::pointBlockOfThisThread(n_points, begin, end);
  }
};

/* -------------------------------------------------------------------------- */
/* inline functions                                                           */
/* -------------------------------------------------------------------------- */
inline InterfaceLaw::InterfaceLaw(){							
 										
}										
/* -------------------------------------------------------------------------- */
inline InterfaceLaw::~InterfaceLaw(){							  
										 
}										

#endif /* __INTERFACE_LAW__ */
 
  
