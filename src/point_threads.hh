/**
 * @file   point_threads.hh
 *
 * @brief  When a loop over the interface points runs on threads, and which
 *         points each thread takes (private to the library, not installed)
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
#include <cstdint>
#if defined(_OPENMP)
#include <omp.h>
#endif
/* -------------------------------------------------------------------------- */
/* Each thread gets the same block of points in every loop over the interface
   points, so that it mostly reads what it wrote itself in the loop before.
   Each value is computed by one thread with the same operations, so the
   results do not depend on the number of threads. */
namespace cRacklet {
namespace internal {

// Smallest interface on which the point loops of SpectralModel and CohesiveLaw
// run on threads. They share it so that a step runs all of them on threads or
// none: a serial loop after a threaded one reads every field from the caches
// of the other cores.
constexpr UInt point_loop_min_points = 4096;

// True when a loop over n_points points should open a parallel region: false
// without OpenMP, on one thread, inside a parallel region (where a new region
// would get one thread) and below min_points
inline bool useThreads(UInt n_points, UInt min_points) {
#if defined(_OPENMP)
  return omp_get_max_threads() > 1 && !omp_in_parallel() && n_points >= min_points;
#else
  (void)n_points;
  (void)min_points;
  return false;
#endif
}

// Number of the calling thread in its team, number of threads of the team
// (0 and 1 outside of a parallel region), and the largest team of the next
// parallel region
inline UInt threadNumber() {
#if defined(_OPENMP)
  return omp_get_thread_num();
#else
  return 0;
#endif
}
inline UInt teamSize() {
#if defined(_OPENMP)
  return omp_get_num_threads();
#else
  return 1;
#endif
}
inline UInt maxTeamSize() {
#if defined(_OPENMP)
  return omp_get_max_threads();
#else
  return 1;
#endif
}

// Block [begin, end) of the n_points points of the calling thread: blocks of
// nearly equal size in thread order inside a parallel region, all the points
// outside of one
inline void pointBlockOfThisThread(UInt n_points, UInt & begin, UInt & end) {
  const std::uint64_t nb_threads = teamSize();
  const std::uint64_t thread = threadNumber();
  begin = n_points * thread / nb_threads;
  end = n_points * (thread + 1) / nb_threads;
}

} // namespace internal
} // namespace cRacklet

#endif /* __POINT_THREADS__ */
