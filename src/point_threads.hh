/**
 * @file   point_threads.hh
 *
 * @brief  When a loop over the interface points runs on threads (private to
 *         the library, not installed)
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
#if defined(_OPENMP)
#include <omp.h>
#endif
/* -------------------------------------------------------------------------- */
namespace cRacklet {
namespace internal {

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

} // namespace internal
} // namespace cRacklet

#endif /* __POINT_THREADS__ */
