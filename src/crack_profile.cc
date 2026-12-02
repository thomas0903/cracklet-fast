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

// How the FFTs of a profile are computed.
//
// The real values are interleaved, {x,y,z} for each point, and each
// component has its own block of the spectrum, rows of nex/2+1 modes, one
// row per z. Two methods compute the same transform:
//
//  - whole_grid: one FFTW plan transforms all the components of the whole
//    grid, on one thread. This is upstream's plan, used on lines and small
//    grids.
//
//  - rows_then_columns: on larger planes, the 2D transform is done as 1D
//    transforms, first along x on every row (real to complex), then along z
//    on every column of modes (complex to complex), in our own OpenMP loop;
//    the backward transform runs the same steps in reverse order. The rows
//    are cut into blocks of 4 or 8 rows and the columns into blocks of 8
//    columns (see rowsPerBlock), the same blocks for any number of
//    threads, and each block is transformed by a serial FFTW plan made for
//    it. Threads only share out whole blocks, so each value goes through
//    exactly the same operations whatever the number of threads and the
//    OpenMP schedule: the results cannot depend on them. FFTW's own
//    multi-threaded plans do not have that property on every grid size
//    (with FFTW 3.3.10, 300x100, 640x160 and 1000x1000 give other bits on
//    16 threads than on one), and they scale worse.
//
// FFTW's plan for the whole grid also works row by row and then column by
// column, so with FFTW 3.3.10 both methods give the same bits on most grids
// (from 256x256 to 2048x2048, odd and prime sides included); on wide grids
// with few rows (512x128, 768x128, 1024x64, 4096x64) up to a thousandth of
// the values differ, by at most 3e-16 of the largest value. Which method a
// profile uses depends on its grid size only, never on the threads.
//
// The blocks pay off from 2^16 points. Time per step of the four transforms
// (forward and backward, top and bottom) inside SpectralModel time steps of
// the 3D asperity case, FFTW 3.3.10, 16-core AMD EPYC Milan, whole grid
// (as before) / rows then columns, with the default OpenMP wait policy and
// with OMP_WAIT_POLICY=passive, where idle threads sleep:
//                         default               passive
//   256x64     1 thread   0.48 / 0.52 ms        0.49 / 0.54 ms
//   256x64    16 threads  0.62 / 0.24 ms        0.61 / 1.75 ms
//   512x128    1 thread   2.38 / 2.43 ms        2.39 / 2.43 ms
//   512x128   16 threads  2.51 / 0.52 ms        2.52 / 1.96 ms
//   1000x1000 16 threads  73   / 10.2 ms        72   / 17.7 ms
//   1024x1024  1 thread   71.0 / 71.6 ms        72.1 / 71.6 ms
//   1024x1024 16 threads  10.6 / 9.7  ms        28.7 / 18.6 ms
//   2048x2048  1 thread   369  / 368  ms
//   2048x2048 16 threads  57   / 50   ms        76   / 60   ms
// (the whole-grid times on 16 threads for 1024x1024 and 2048x2048 are those
// of FFTW's multi-threaded plans, used until then on such grids; 1024x1024
// on one thread is the mean of five runs). Below 2^16 points the blocks are
// slower on one thread and lose when threads sleep, so those grids keep the
// plan for the whole grid; above, the one-thread times agree within the
// spread between runs (1 to 3%).
const std::uint64_t min_points_for_rows_then_columns = 1u << 16;

// The blocks of the rows_then_columns method. A plan made on one block runs
// on the others with fftw_execute_dft_r2c and its siblings, which requires
// the same memory alignment as the block it was made on. Every block must
// therefore start at the same address modulo 64 bytes as the first, which
// covers every SIMD alignment FFTW uses. A row of values takes 3*8*nex
// bytes, so blocks of 4 rows keep that alignment when nex is even and
// blocks of 8 rows in any case; a row of modes takes 16*(nex/2+1) bytes and
// a column 16 bytes, both fine with these block sizes. The components of
// each row of a block are transformed together, while the row is in cache.
// On one thread these sizes make the method as fast as FFTW's plan for the
// whole grid.
UInt rowsPerBlock(UInt nex) { return nex % 2 == 0 ? 4 : 8; }
const UInt columns_per_block = 8;

// Where the plans of the rows_then_columns method are in CrackProfile::plans:
// for each component, the plan for a full block of rows and the one for the
// last, partial block, then the same for the columns. A plan is NULL when
// its block does not exist (no partial block, or fewer rows than a block).
UInt rowPlan(UInt component, bool partial) { return 2*component + partial; }
UInt columnPlan(UInt dim, UInt component, bool partial) { return 2*dim + 2*component + partial; }

bool useRowsThenColumns(UInt nex, UInt nez) {
  const std::uint64_t n_points = std::uint64_t(nex)*nez;
  return nex > 1 && nez > 1 && n_points >= min_points_for_rows_then_columns;
}

// Number of threads for the FFTs: the threads only change the speed, never
// the results, so this may depend on anything.
UInt fftThreads(UInt nex, UInt nez, bool rows_then_columns) {
#if defined (_OPENMP)
  if (rows_then_columns) {
    const std::uint64_t min_points_per_thread = 1u << 12;
    const std::uint64_t n_points = std::uint64_t(nex)*nez;
    const std::uint64_t max_threads = omp_get_max_threads();
    return std::max<std::uint64_t>(1, std::min(max_threads, n_points/min_points_per_thread));
  }
#else
  (void)nex; (void)nez; (void)rows_then_columns;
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

  const UInt nex = n[0];
  const UInt nez = n[1];
  // modes kept along x by the real-to-complex transform
  const UInt n_modes_x = nex/2+1;
  const UInt n_fft_per_dim = nez*n_modes_x;

  const bool rows_then_columns = useRowsThenColumns(nex, nez);
  fft_method = rows_then_columns ? FFTMethod::rows_then_columns : FFTMethod::whole_grid;
  fft_threads = fftThreads(nex, nez, rows_then_columns);

  std::lock_guard<std::mutex> lock(fftw_planner_mutex);

  data_fft = new fftw_complex[n_fft_per_dim*3];

  if (!rows_then_columns) {
    // FFTW takes the grid in row-major order, slowest index first: {nez, nex}
    int N[2];
    N[0]=nez;
    N[1]=nex;
    if (forward_fft)
      plans.push_back(fftw_plan_many_dft_r2c(2, N, dim, &heights[0], NULL, dim, 1, data_fft, NULL, 1, n_fft_per_dim, FFTW_ESTIMATE));
    else
      plans.push_back(fftw_plan_many_dft_c2r(2, N, dim, data_fft, NULL, 1, n_fft_per_dim, &heights[0], NULL, dim, 1, FFTW_ESTIMATE));
  } else {
    plans.assign(4*dim, NULL);
    int length_x = nex;
    int length_z = nez;
    const UInt rows_per_block = rowsPerBlock(nex);
    const UInt n_full_row_blocks = nez/rows_per_block;
    const UInt n_full_column_blocks = n_modes_x/columns_per_block;
    for (UInt d = 0; d < dim; ++d) {
      for (bool partial : {false, true}) {
        // rows: values interleaved with the other components, one row of
        // modes per row of values
        const UInt first_row = partial ? n_full_row_blocks*rows_per_block : 0;
        const int n_rows = partial ? nez - first_row : (n_full_row_blocks > 0 ? rows_per_block : 0);
        if (n_rows > 0) {
          Real * values = &heights[first_row*nex*dim + d];
          fftw_complex * spectrum = data_fft + d*n_fft_per_dim + first_row*n_modes_x;
          plans[rowPlan(d, partial)] = forward_fft
            ? fftw_plan_many_dft_r2c(1, &length_x, n_rows, values, NULL, dim, nex*dim,
                                     spectrum, NULL, 1, n_modes_x, FFTW_ESTIMATE)
            : fftw_plan_many_dft_c2r(1, &length_x, n_rows, spectrum, NULL, 1, n_modes_x,
                                     values, NULL, dim, nex*dim, FFTW_ESTIMATE);
        }
        // columns of modes, transformed in place
        const UInt first_column = partial ? n_full_column_blocks*columns_per_block : 0;
        const int n_columns = partial ? n_modes_x - first_column : (n_full_column_blocks > 0 ? columns_per_block : 0);
        if (n_columns > 0) {
          fftw_complex * columns = data_fft + d*n_fft_per_dim + first_column;
          plans[columnPlan(dim, d, partial)] =
            fftw_plan_many_dft(1, &length_z, n_columns, columns, NULL, n_modes_x, 1,
                               columns, NULL, n_modes_x, 1,
                               forward_fft ? FFTW_FORWARD : FFTW_BACKWARD, FFTW_ESTIMATE);
        }
      }
    }
  }

  ++fftw_profiles_alive;
}

/* -------------------------------------------------------------------------- */
void CrackProfile::finalizeFFT() {

  if(data_fft==NULL)
    return;

  std::lock_guard<std::mutex> lock(fftw_planner_mutex);

  for (fftw_plan & plan : plans)
    if (plan)
      fftw_destroy_plan(plan);
  plans.clear();
  delete[] data_fft;
  data_fft=NULL;
  fft_method=FFTMethod::whole_grid;
  fft_threads=1;

  --fftw_profiles_alive;
  if (fftw_profiles_alive==0)
    fftw_cleanup();
}

/* -------------------------------------------------------------------------- */
void CrackProfile::squareRoot() {

  for (UInt i = 0; i < heights.size(); ++i) {
    heights[i] = sqrt(heights[i]);
  }
}

/* -------------------------------------------------------------------------- */
void CrackProfile::stridedFFT(Real * output, UInt dim){

  if (fft_method == FFTMethod::rows_then_columns)
    transformRowsThenColumns(true);
  else
    fftw_execute(plans[0]);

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

  if (fft_method == FFTMethod::rows_then_columns)
    transformRowsThenColumns(false);
  else
    fftw_execute(plans[0]);
}

/* -------------------------------------------------------------------------- */
void CrackProfile::transformRowsThenColumns(bool forward_fft) {

  const UInt nex = n[0];
  const UInt nez = n[1];
  const UInt dim = heights.size()/(nex*nez);
  const UInt n_modes_x = nex/2+1;
  const UInt n_fft_per_dim = nez*n_modes_x;
  const UInt rows_per_block = rowsPerBlock(nex);
  const UInt n_row_blocks = (nez + rows_per_block - 1)/rows_per_block;
  const UInt n_column_blocks = (n_modes_x + columns_per_block - 1)/columns_per_block;
  Real * values = heights.data();

  // one block of rows, all the components
  auto transformRows = [&](UInt block) {
    const UInt first_row = block*rows_per_block;
    const bool partial = first_row + rows_per_block > nez;
    for (UInt d = 0; d < dim; ++d) {
      Real * row_values = values + first_row*nex*dim + d;
      fftw_complex * row_modes = data_fft + d*n_fft_per_dim + first_row*n_modes_x;
      if (forward_fft)
        fftw_execute_dft_r2c(plans[rowPlan(d, partial)], row_values, row_modes);
      else
        fftw_execute_dft_c2r(plans[rowPlan(d, partial)], row_modes, row_values);
    }
  };
  // one block of columns of one component
  auto transformColumns = [&](UInt task) {
    const UInt d = task/n_column_blocks;
    const UInt first_column = (task%n_column_blocks)*columns_per_block;
    const bool partial = first_column + columns_per_block > n_modes_x;
    fftw_complex * columns = data_fft + d*n_fft_per_dim + first_column;
    fftw_execute_dft(plans[columnPlan(dim, d, partial)], columns, columns);
  };

  // The loops below only decide which thread transforms which block; each
  // block goes through the same plan whatever the thread count. Called from
  // inside a parallel region, the transform runs on the calling thread.
#pragma omp parallel num_threads(fft_threads) if (fft_threads > 1)
  {
    if (forward_fft) {
#pragma omp for schedule(static)
      for (UInt block = 0; block < n_row_blocks; ++block)
        transformRows(block);
#pragma omp for schedule(static)
      for (UInt task = 0; task < dim*n_column_blocks; ++task)
        transformColumns(task);
    } else {
#pragma omp for schedule(static)
      for (UInt task = 0; task < dim*n_column_blocks; ++task)
        transformColumns(task);
#pragma omp for schedule(static)
      for (UInt block = 0; block < n_row_blocks; ++block)
        transformRows(block);
    }
  }
}
