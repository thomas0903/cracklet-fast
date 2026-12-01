/**
 * @file   crack_profile.cc
 * @author Fabian Barras <fabian.barras@epfl.ch>
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @date   Sun Jan  6 08:49:36 2013
 *
 * @brief  Implementation of the CrackProfile Class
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
#include "crack_profile.hh"
#include <vector>
#include <complex>
#include <fftw3.h>
#include <math.h>
#include <string.h>
#include <cstdint>
#include <mutex>
#if defined (_OPENMP)
#include <omp.h>
#endif
/* -------------------------------------------------------------------------- */
namespace {

// FFTW's planner keeps global state (wisdom, the thread count given to new
// plans) and only fftw_execute is thread-safe. Planning, destroying plans
// and the global FFTW set-up and clean-up therefore all happen under this
// lock, and FFTW is cleaned up when the last profile with plans goes away,
// so that one model's destructor cannot invalidate the plans of another
// model still alive in the same process (a Python script that assigns a new
// model to a variable destroys the old one after building the new one).
std::mutex fftw_planner_mutex;
UInt fftw_profiles_alive = 0;

// Number of threads for the FFTs of a profile with nex x nez points.
//
// The real values are interleaved, {x,y,z} for each point, and each
// component has its own block of the spectrum. On one thread, a single plan
// transforms all the components (upstream's plan). FFTW splits such a plan
// between the components only, so it never uses more than 3 threads, and its
// multi-threaded backward transform is slower than the serial one. With more
// than one thread, each component therefore gets its own plan, which FFTW
// splits along the grid between all the threads, and the components are
// transformed one after the other.
//
// Threads are only used on planes (nex > 1 and nez > 1) of at least 2^18
// points whose sides are both powers of two:
//  - Results. With FFTW 3.3.10, the multi-threaded plans give bitwise the
//    same result as the serial plan on grids whose sides are powers of two
//    (checked from 64x16 to 4096x4096 on 1 to 16 threads), and different
//    bits on other grids (300x100, 640x160, 1000x1000 on 16 threads). A run
//    has to give the same bits for any number of threads, so those grids
//    keep the serial plan. The unit tests check both kinds of grids.
//  - Speed. A multi-threaded transform runs several OpenMP parallel
//    regions. When idle threads sleep (OMP_WAIT_POLICY=passive), waking them
//    costs more than the threads save on smaller grids. Time per step of the
//    four transforms (forward and backward, top and bottom) inside
//    SpectralModel time steps of the 3D asperity case; FFTW 3.3.10, 16-core
//    AMD EPYC Milan; serial / threads (default wait policy) / threads
//    (passive wait policy):
//      256x64     16 threads   0.45 / 0.34 / 4.9 ms
//      512x128    16 threads   2.5  / 0.71 / 5.7 ms
//      512x256    16 threads   5.4  / 1.3  / 6.7 ms
//      512x512     4 threads  11.1  / 4.6  / 9.3 ms
//      512x512    16 threads  11.2  / 2.4  / 8.1 ms
//      1024x1024   4 threads  70    / 23   / 31 ms
//      1024x1024  16 threads  70    / 10   / 22 ms
//    Along a line (nez = 1) the gain measured outside a model was small
//    (65536x1: 2.8 ms serial, 1.9 ms at best, on 8 threads), so lines stay
//    serial too.
#if defined (_OPENMP)
bool isPowerOfTwo(UInt value) { return value != 0 && (value & (value - 1)) == 0; }
#endif

UInt fftThreads(UInt nex, UInt nez) {
#if defined (_OPENMP)
  const UInt max_threads = omp_get_max_threads();
  const std::uint64_t n_points = std::uint64_t(nex)*nez;
  const bool grid_is_a_plane = (nex > 1 && nez > 1);

  if (max_threads > 1 && grid_is_a_plane && isPowerOfTwo(nex) && isPowerOfTwo(nez) &&
      n_points >= (1u << 18))
    return max_threads;
#else
  (void)nex; (void)nez;
#endif
  return 1;
}

} // namespace

/* -------------------------------------------------------------------------- */
CrackProfile CrackProfile::getStridedPart(UInt stride, UInt start) const {

  UInt total_lgth = heights.size()/stride;

  CrackProfile results(n,total_lgth);

  for (UInt i = 0; i < total_lgth; ++i) {
    results.heights[i] = heights[i*stride + start];
  }

 return results;

}

/* -------------------------------------------------------------------------- */
void CrackProfile::initFFT(bool forward_fft, UInt dim) {

  if(heights.size()==0)
    cRacklet::error("CrackProfile with size 0 cannot be initialized");

  // the plans of a previous set-up point to buffers that may be gone
  finalizeFFT();

  // FFTW takes the grid in row-major order, slowest index first: {nez, nex}
  int N[2];
  N[0]=n[1];
  N[1]=n[0];

  UInt n_fft_per_dim = n[1]*(n[0]/2+1);

  fft_threads = fftThreads(n[0], n[1]);

  std::lock_guard<std::mutex> lock(fftw_planner_mutex);

  data_fft = new fftw_complex[n_fft_per_dim*3];

#if defined (_OPENMP)
  // fftw_init_threads does nothing after its first call, and the thread
  // count applies to the plans made after it: both are set right before
  // planning.
  fftw_init_threads();
  fftw_plan_with_nthreads(fft_threads);
#endif

  // one plan for all the components, or one per component (see fftThreads)
  const bool plan_per_component = (fft_threads > 1);
  const UInt n_plans = plan_per_component ? dim : 1;
  const int n_components_per_plan = plan_per_component ? 1 : dim;
  for (UInt d = 0; d < n_plans; ++d) {
    Real * values = &heights[d];
    fftw_complex * spectrum = data_fft + d*n_fft_per_dim;
    if (forward_fft)
      plans.push_back(fftw_plan_many_dft_r2c(2, N, n_components_per_plan, values, NULL, dim, 1,
                                             spectrum, NULL, 1, n_fft_per_dim, FFTW_ESTIMATE));
    else
      plans.push_back(fftw_plan_many_dft_c2r(2, N, n_components_per_plan, spectrum, NULL, 1, n_fft_per_dim,
                                             values, NULL, dim, 1, FFTW_ESTIMATE));
  }

#if defined (_OPENMP)
  // leave FFTW's global default as it found it
  fftw_plan_with_nthreads(1);
#endif

  ++fftw_profiles_alive;
}

/* -------------------------------------------------------------------------- */
void CrackProfile::finalizeFFT() {

  if(data_fft==NULL)
    return;

  std::lock_guard<std::mutex> lock(fftw_planner_mutex);

  for (fftw_plan & plan : plans)
    fftw_destroy_plan(plan);
  plans.clear();
  delete[] data_fft;
  data_fft=NULL;
  fft_threads=1;

  --fftw_profiles_alive;
  if (fftw_profiles_alive==0) {
#if defined (_OPENMP)
    fftw_cleanup_threads();
#endif
    fftw_cleanup();
  }
}

/* -------------------------------------------------------------------------- */
void CrackProfile::squareRoot() {

  for (UInt i = 0; i < heights.size(); ++i) {
    heights[i] = sqrt(heights[i]);
  }
}

/* -------------------------------------------------------------------------- */
void CrackProfile::stridedFFT(Real * output, UInt dim){

  for (fftw_plan & plan : plans)
    fftw_execute(plan);

  // copy the spectrum of each component without its mean (mode 0)
  UInt n_fft_per_dim = n[1]*(n[0]/2+1);
  UInt n_modes_out = n_fft_per_dim-1;

  for (UInt d = 0; d < dim; ++d) {
    memcpy(output + 2*d*n_modes_out, data_fft[d*n_fft_per_dim+1], sizeof(Real)*2*n_modes_out);
  }
}

/* -------------------------------------------------------------------------- */
void CrackProfile::backwardFFT(Real * input, UInt dim) {

  UInt n_fft_per_dim = n[1]*(n[0]/2+1);

  memcpy(data_fft, input, sizeof(Real)*3*n_fft_per_dim*2);

  backwardFFT();
}

/* -------------------------------------------------------------------------- */
void CrackProfile::backwardFFT() {

  if(data_fft==NULL)
    cRacklet::error("CrackProfile::backwardFFT called before initFFT(false, dim)");

  for (fftw_plan & plan : plans)
    fftw_execute(plan);
}
