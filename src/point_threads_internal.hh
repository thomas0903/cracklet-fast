/**
 * @file   point_threads_internal.hh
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
#ifndef __POINT_THREADS_INTERNAL__
#define __POINT_THREADS_INTERNAL__
/* -------------------------------------------------------------------------- */
#include "point_threads.hh"
#include <cctype>
#include <cstdint>
#include <cstdlib>
#include <initializer_list>
#include <string>
#if defined(_OPENMP)
#include <omp.h>
#endif
/* -------------------------------------------------------------------------- */
namespace cRacklet {
namespace internal {

/* True when idle OpenMP threads sleep instead of spinning. Waking sleeping
   threads costs about 10 microseconds per thread at the start of each
   parallel region, against a few microseconds in all while they spin, so
   small loops only pay off on threads that spin.

   Read once, at the first call, from the environment, the way the OpenMP
   runtimes read it at their start (case and surrounding blanks ignored):
    - OMP_WAIT_POLICY=passive;
    - GOMP_SPINCOUNT=0 (GCC's runtime);
    - KMP_BLOCKTIME=0, also written 0ms, 0us or 0s (LLVM's runtime).
   Not detected: a program that calls kmp_set_blocktime(), a variable changed
   after the first call, the shorter spinning of GCC's runtime when there are
   more threads than CPUs, and threads that fall asleep after spinning for
   a while (between time steps that leave long gaps between parallel
   regions). Such runs get the rule for spinning threads, which costs speed
   only (docs/design/threading.md#idle-threads-that-sleep). */
inline bool idleThreadsSleep() {
  static const bool sleep = [] {
    // value of the variable, lower case, without surrounding blanks
    auto variable = [](const char * name) {
      const char * value = std::getenv(name);
      std::string text = value ? value : "";
      for (char & c : text)
        c = std::tolower(static_cast<unsigned char>(c));
      const std::string blanks = " \t\n\r\f\v";
      const std::size_t first = text.find_first_not_of(blanks);
      if (first == std::string::npos)
        return std::string();
      const std::size_t last = text.find_last_not_of(blanks);
      return text.substr(first, last - first + 1);
    };
    // a number that is zero, followed by one of the units, if any
    auto isZero = [](const std::string & text, std::initializer_list<const char *> units) {
      const std::size_t digits = text.find_first_not_of("0");
      if (digits == 0 || text.empty())
        return false;
      if (digits == std::string::npos)
        return true;
      for (const char * unit : units)
        if (text.substr(digits) == unit)
          return true;
      return false;
    };
    return variable("OMP_WAIT_POLICY") == "passive" ||
      isZero(variable("GOMP_SPINCOUNT"), {}) ||
      isZero(variable("KMP_BLOCKTIME"), {"ms", "us", "s"});
  }();
  return sleep;
}

// True when a loop over n_points interface points should run on the threads
// of a new parallel region (omp_get_max_threads() of them). Always false
// inside a parallel region, where a new region would get one thread.
// idleThreadsSleep() is consulted only on teams of four threads or more and
// from threshold.points points on, so the environment is read at the first
// loop of that kind.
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
// region, all the points outside of one. Every point loop of the time step
// uses this split, so that a thread finds in its cache what it wrote in the
// loop before (docs/design/threading.md).
inline void pointBlockOfThisThread(UInt n_points, UInt & begin, UInt & end) {
  const std::uint64_t nb_threads = teamSize();
  const std::uint64_t thread = threadNumber();
  begin = n_points * thread / nb_threads;
  end = n_points * (thread + 1) / nb_threads;
}

} // namespace internal
} // namespace cRacklet

#endif /* __POINT_THREADS_INTERNAL__ */
