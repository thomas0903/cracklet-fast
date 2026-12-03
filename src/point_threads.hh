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
   SpectralModel and the interface laws decide with the same function whether
   such a loop runs on threads, and split the points between the threads the
   same way (point_threads_internal.hh, not installed). A thread then mostly
   reads, from one loop to the next, what it wrote itself, and with
   CohesiveLaw, whose threshold is that of the loops of SpectralModel, a
   serial loop never sits between two threaded ones: a serial loop after a
   threaded one has to fetch every field from the caches of the other cores,
   which made the serial loops of the time step 3 to 6 times slower on 16
   threads than on one, and a law left serial between threaded loops got 2.5
   times slower on two threads.

   When idle OpenMP threads sleep, which the library reads from the
   environment, a team of four threads or more also needs a minimum number of
   points per thread, since waking a thread costs about 10 microseconds.
   point_loop_threshold comes from timings of the whole time step of the 3D
   asperity case. The thresholds only decide which thread computes which
   point, so they change the speed, never the results. The measurements, and
   how to retune the thresholds: docs/design/threading.md. */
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

// The loops over the points of the time step, in SpectralModel and in
// CohesiveLaw
constexpr ThreadThreshold point_loop_threshold = {8192, 4096, 512};

} // namespace cRacklet

#endif /* __POINT_THREADS__ */
