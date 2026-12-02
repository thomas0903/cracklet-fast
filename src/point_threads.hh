/**
 * @file   point_threads.hh
 *
 * @brief  When a loop over the interface points runs on threads, and which
 *         points each thread takes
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
#include <cctype>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <string>
#if defined(_OPENMP)
#include <omp.h>
#endif
/* -------------------------------------------------------------------------- */

/* The time step goes through the interface points several times: the
   displacement update and the jump fields, the stress, the interface law.
   SpectralModel and the interface laws decide with the functions below
   whether such a loop runs on threads, and split the points between the
   threads the same way. A thread then mostly reads, from one loop to the
   next, what it wrote itself, and a serial loop never sits between two
   threaded ones: a serial loop after a threaded one has to fetch every field
   from the caches of the other cores, which made the serial loops of the time
   step 3 to 6 times slower on 16 threads than on one, and a law left serial
   between threaded loops got 2.5 times slower on two threads.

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
   per step) and won from 8192 on. On 16 threads at 4096 points, everything
   on threads took 0.31 ms per step against 0.62 with spinning threads, but
   1.13 ms against 0.77 when they sleep: hence the minimum number of points
   per thread when idle threads sleep. */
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

// True when idle OpenMP threads sleep instead of spinning: with
// OMP_WAIT_POLICY=passive, or with GOMP_SPINCOUNT=0 (GCC's runtime) or
// KMP_BLOCKTIME=0 (LLVM's runtime). Waking sleeping threads costs about 10
// microseconds per thread at the start of each parallel region, against a
// few microseconds in all while they spin, so small loops only pay off on
// threads that spin.
inline bool idleThreadsSleep() {
  static const bool sleep = [] {
    auto variable = [](const char * name) {
      const char * value = std::getenv(name);
      std::string text = value ? value : "";
      for (char & c : text)
        c = std::tolower(static_cast<unsigned char>(c));
      return text;
    };
    return variable("OMP_WAIT_POLICY") == "passive" || variable("GOMP_SPINCOUNT") == "0" ||
      variable("KMP_BLOCKTIME") == "0";
  }();
  return sleep;
}

// The loops over the points of the time step, in SpectralModel and in the
// cohesive laws
constexpr ThreadThreshold point_loop_threshold = {8192, 4096, 512};

// True when a loop over n_points interface points should run on the threads
// of a new parallel region (omp_get_max_threads() of them). Always false
// inside a parallel region, where a new region would get one thread.
inline bool useThreads(UInt n_points, ThreadThreshold threshold) {
#if defined(_OPENMP)
  const std::uint64_t team_size = omp_get_max_threads();
  if (team_size < 2 || omp_in_parallel())
    return false;
  if (team_size < 4)
    return n_points >= threshold.points_for_small_teams;
  if (n_points < threshold.points)
    return false;
  return !idleThreadsSleep() ||
    n_points >= threshold.points_per_thread_when_threads_sleep * team_size;
#else
  (void)n_points;
  (void)threshold;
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

// Contiguous block [begin, end) of the n_points interface points handled by
// the calling thread: blocks of equal size in thread order inside a parallel
// region, all the points outside of one.
inline void pointBlockOfThisThread(UInt n_points, UInt & begin, UInt & end) {
  const std::uint64_t nb_threads = teamSize();
  const std::uint64_t thread = threadNumber();
  begin = n_points * thread / nb_threads;
  end = n_points * (thread + 1) / nb_threads;
}

} // namespace cRacklet

#endif /* __POINT_THREADS__ */
