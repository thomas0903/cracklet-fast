/**
 * @file   point_threads.hh
 *
 * @brief  Thresholds that decide when a loop over the interface points runs
 *         on threads
 *
 * @section LICENSE
 *
 * cRacklet - A spectral boundary integral method for interface fracture simulation
 * Copyright (©) 2012 - 2013 Fabian Barras
 *               2014 EPFL (Ecole Polytechnique Fédérale de Lausanne)
 *               Laboratory (LSMS - Laboratoire de Simulation en Mécanique des Solides)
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
#ifndef __POINT_THREADS__
#define __POINT_THREADS__
/* -------------------------------------------------------------------------- */
#include "cRacklet_common.hh"
/* -------------------------------------------------------------------------- */

/* The time step goes through the interface points several times: the
   displacement update and the jump fields, the stress, the interface law.
   SpectralModel and the interface laws decide with the same rule whether such
   a loop runs on threads, and split the points between the threads the same
   way (point_threads_internal.hh, not installed). A thread then mostly reads,
   from one loop to the next, what it wrote itself, and a serial loop never
   sits between two threaded ones: a serial loop after a threaded one has to
   fetch every field from the caches of the other cores, which made the
   serial loops of the time step 3 to 6 times slower on 16 threads than on
   one, and a law left serial between threaded loops got 2.5 times slower on
   two threads.

   The per-thread minimum applies only when idle OpenMP threads sleep, which
   the library reads from the environment once, at the first loop that needs
   it (see idleThreadsSleep in point_threads_internal.hh and
   docs/compatibility.md). It changes which thread computes which point, so
   the speed, never the results.

   point_loop_threshold, for the loops of SpectralModel and of the cohesive
   laws, was measured on the whole time step of the 3D asperity case (nez =
   nex/4, and 128x64), 16-core AMD EPYC Milan, GCC 13.3. Median time per step
   over four runs, in ms, with the rule of the previous version (cohesive law
   on threads from 4096 points on four threads or more only, the other loops
   from 4096 points and 512 per thread) / this rule:

     points   team   default          OMP_WAIT_POLICY=passive
       4096      2   0.54 / 0.52      0.58 / 0.58
       8192      2   1.14 / 1.01      1.21 / 1.15
       8192      3   1.07 / 0.92      1.21 / 1.05
      16384      2   2.30 / 2.07      2.32 / 2.24
      16384      3   2.16 / 1.87      2.29 / 2.07
       4096     16   0.62 / 0.31      0.92 / 0.79
       8192     16   0.53 / 0.54      1.29 / 1.26
      16384     16   0.93 / 0.95      1.84 / 1.68

   Elsewhere the two rules run the same code and differed by less than the
   spread between runs. On two or three threads, the law and the loops on
   threads lost at 4096 points with passive waiting (0.62 against 0.66 ms
   per step) and won from 8192 on. The effect of the per-thread minimum is
   measured in docs/compatibility.md (entry for #23). */
namespace cRacklet {

// When a loop over n points runs on the threads of a parallel region
struct ThreadThreshold {
  // on a team of two or three threads: smallest number of points
  UInt points_for_small_teams;
  // on a team of four threads or more: smallest number of points
  UInt points;
  // and, when idle threads sleep, smallest number of points per thread
  UInt points_per_thread_when_threads_sleep;
};

// The loops over the points of the time step, in SpectralModel and in the
// cohesive laws
constexpr ThreadThreshold point_loop_threshold = {8192, 4096, 512};

} // namespace cRacklet

#endif /* __POINT_THREADS__ */
