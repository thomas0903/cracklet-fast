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

// How the FFTs of a profile are computed (docs/design/fft.md has the
// measurements behind these choices).
//
// The real values are interleaved, {x,y,z} for each point, and each
// component has its own block of the spectrum, rows of nex/2+1 modes, one
// row per z. Two methods compute the same transform:
//
//  - whole_grid: one FFTW plan transforms all the components of the whole
//    grid, on one thread. This is upstream's plan, used on lines and on
//    grids of fewer than 2^16 points.
//
//  - rows_then_columns: on planes of at least 2^16 points, the 2D transform
//    is done as 1D transforms, first along x on every row (real to complex),
//    then along z on every column of modes (complex to complex), in our own
//    OpenMP loop; the backward transform runs the same steps in reverse
//    order. The rows are cut into blocks of 4 or 8 rows and the columns into
//    blocks of 8 columns, the same blocks for any number of threads, and
//    each block is transformed by a serial FFTW plan made for it. Threads
//    only share out whole blocks, so each value goes through exactly the
//    same operations whatever the number of threads and the OpenMP schedule:
//    the results cannot depend on them. FFTW's own multi-threaded plans do
//    not have that property on every grid size (with FFTW 3.3.10, 300x100,
//    640x160 and 1000x1000 give other bits on 16 threads than on one), and
//    they scale worse.
//
// FFTW's plan for the whole grid also works row by row and then column by
// column, so with FFTW 3.3.10 both methods give the same bits on most grids;
// on wide grids with few rows (512x128, 768x128, 1024x64, 4096x64) some
// values differ, by at most 3e-16 of the largest value. Which method a
// profile uses therefore depends on its grid size only, never on the
// threads. Below 2^16 points the blocks are slower on one thread and lose
// when idle threads sleep (OMP_WAIT_POLICY=passive), so those grids keep the
// plan for the whole grid. Above, one thread costs up to 2.5% more in the
// FFTs than the plan for the whole grid, the price of results that do not
// depend on the thread count.
const std::uint64_t min_points_for_rows_then_columns = 1u << 16;

// The blocks of the rows_then_columns method. A plan made on one block runs
// on the other blocks of its component with fftw_execute_dft_r2c and its
// siblings. FFTW allows that only for arrays with the same alignment as the
// arrays the plan was made on (the same fftw_alignment_of) and with the same
// in-place or out-of-place status: the row plans are made and run out of
// place, the column plans in place. Each component gets its own plans, made
// on its own first block, and every other block of that component starts a
// multiple of 64 bytes further, which covers every alignment FFTW checks:
//  - a block of rows of values starts first_row*nex*dim*8 bytes after the
//    first, a multiple of 64 when first_row is a multiple of 8, or of 4 with
//    an even nex, whatever the number of components dim;
//  - a block of rows of modes starts first_row*(nex/2+1)*16 bytes after the
//    first, a multiple of 64 since first_row is a multiple of 4;
//  - a block of columns starts first_column*16 bytes after the first, a
//    multiple of 64 since first_column is a multiple of 8.
// The components of each row of a block are transformed together, while the
// row is in cache.
UInt rowsPerBlock(UInt nex) { return nex % 2 == 0 ? 4 : 8; }
const UInt columns_per_block = 8;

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

  std::lock_guard<std::mutex> lock(fftw_planner_mutex);

  // The plans of a previous set-up point to buffers that may be gone. New
  // plans follow at once, so FFTW is not cleaned up in between.
  if (data_fft != NULL)
    releaseFFTSetUp();

  const UInt nex = n[0];
  const UInt nez = n[1];
  // modes kept along x by the real-to-complex transform
  const UInt n_modes_x = nex/2+1;
  const UInt n_fft_per_dim = nez*n_modes_x;

  const bool rows_then_columns = useRowsThenColumns(nex, nez);
  fft_method = rows_then_columns ? FFTMethod::rows_then_columns : FFTMethod::whole_grid;
  fft_threads = fftThreads(nex, nez, rows_then_columns);

  data_fft = new fftw_complex[n_fft_per_dim*3];

  if (!rows_then_columns) {
    // FFTW takes the grid in row-major order, slowest index first: {nez, nex}
    int N[2];
    N[0]=nez;
    N[1]=nex;
    if (forward_fft)
      whole_grid_plan = fftw_plan_many_dft_r2c(2, N, dim, &heights[0], NULL, dim, 1, data_fft, NULL, 1, n_fft_per_dim, FFTW_ESTIMATE);
    else
      whole_grid_plan = fftw_plan_many_dft_c2r(2, N, dim, data_fft, NULL, 1, n_fft_per_dim, &heights[0], NULL, dim, 1, FFTW_ESTIMATE);
  } else {
    int length_x = nex;
    int length_z = nez;
    const UInt rows_per_block = rowsPerBlock(nex);
    const UInt n_full_rows = (nez/rows_per_block)*rows_per_block;
    const UInt n_full_columns = (n_modes_x/columns_per_block)*columns_per_block;

    // n_rows rows from first_row: values interleaved with the other
    // components, one row of modes per row of values
    auto planRows = [&](UInt d, UInt first_row, int n_rows) -> fftw_plan {
      if (n_rows == 0)
        return NULL;
      Real * values = &heights[first_row*nex*dim + d];
      fftw_complex * modes = data_fft + d*n_fft_per_dim + first_row*n_modes_x;
      if (forward_fft)
        return fftw_plan_many_dft_r2c(1, &length_x, n_rows, values, NULL, dim, nex*dim,
                                      modes, NULL, 1, n_modes_x, FFTW_ESTIMATE);
      return fftw_plan_many_dft_c2r(1, &length_x, n_rows, modes, NULL, 1, n_modes_x,
                                    values, NULL, dim, nex*dim, FFTW_ESTIMATE);
    };
    // n_columns columns of modes from first_column, transformed in place
    auto planColumns = [&](UInt d, UInt first_column, int n_columns) -> fftw_plan {
      if (n_columns == 0)
        return NULL;
      fftw_complex * columns = data_fft + d*n_fft_per_dim + first_column;
      return fftw_plan_many_dft(1, &length_z, n_columns, columns, NULL, n_modes_x, 1,
                                columns, NULL, n_modes_x, 1,
                                forward_fft ? FFTW_FORWARD : FFTW_BACKWARD, FFTW_ESTIMATE);
    };

    component_plans.resize(dim);
    for (UInt d = 0; d < dim; ++d) {
      ComponentPlans & component = component_plans[d];
      component.full_rows = planRows(d, 0, n_full_rows > 0 ? rows_per_block : 0);
      component.partial_rows = planRows(d, n_full_rows, nez - n_full_rows);
      component.full_columns = planColumns(d, 0, n_full_columns > 0 ? columns_per_block : 0);
      component.partial_columns = planColumns(d, n_full_columns, n_modes_x - n_full_columns);
    }
  }

  ++fftw_profiles_alive;
}

/* -------------------------------------------------------------------------- */
void CrackProfile::finalizeFFT() {

  if(data_fft==NULL)
    return;

  std::lock_guard<std::mutex> lock(fftw_planner_mutex);

  releaseFFTSetUp();
  if (fftw_profiles_alive==0)
    fftw_cleanup();
}

/* -------------------------------------------------------------------------- */
void CrackProfile::releaseFFTSetUp() {

  auto destroy = [](fftw_plan & plan) {
    if (plan)
      fftw_destroy_plan(plan);
    plan = NULL;
  };
  destroy(whole_grid_plan);
  for (ComponentPlans & component : component_plans) {
    destroy(component.full_rows);
    destroy(component.partial_rows);
    destroy(component.full_columns);
    destroy(component.partial_columns);
  }
  component_plans.clear();
  delete[] data_fft;
  data_fft=NULL;
  fft_method=FFTMethod::whole_grid;
  fft_threads=1;

  --fftw_profiles_alive;
}

/* -------------------------------------------------------------------------- */
void CrackProfile::squareRoot() {

  for (UInt i = 0; i < heights.size(); ++i) {
    heights[i] = sqrt(heights[i]);
  }
}

/* -------------------------------------------------------------------------- */
void CrackProfile::stridedFFT(Real * output, UInt dim){

  if(data_fft==NULL)
    cRacklet::error("CrackProfile::stridedFFT called before initFFT(true, dim)");

  if (fft_method == FFTMethod::rows_then_columns) {
    // the copy below, done by the threads of the transform
    transformRowsThenColumns(true, output, dim);
    return;
  }

  fftw_execute(whole_grid_plan);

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
    fftw_execute(whole_grid_plan);
}

/* -------------------------------------------------------------------------- */
void CrackProfile::transformRowsThenColumns(bool forward_fft, Real * spectrum_out,
                                            UInt n_components) {

  const UInt nex = n[0];
  const UInt nez = n[1];
  // the plans were made for this many components (see initFFT)
  const UInt dim = component_plans.size();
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
      const ComponentPlans & component = component_plans[d];
      fftw_plan plan = partial ? component.partial_rows : component.full_rows;
      Real * row_values = values + first_row*nex*dim + d;
      fftw_complex * row_modes = data_fft + d*n_fft_per_dim + first_row*n_modes_x;
      if (forward_fft)
        fftw_execute_dft_r2c(plan, row_values, row_modes);
      else
        fftw_execute_dft_c2r(plan, row_modes, row_values);
    }
  };
  // one block of columns of one component
  auto transformColumns = [&](UInt task) {
    const UInt d = task/n_column_blocks;
    const UInt first_column = (task%n_column_blocks)*columns_per_block;
    const bool partial = first_column + columns_per_block > n_modes_x;
    const ComponentPlans & component = component_plans[d];
    fftw_complex * columns = data_fft + d*n_fft_per_dim + first_column;
    fftw_execute_dft(partial ? component.partial_columns : component.full_columns, columns, columns);
  };
  // the spectrum without its mean, in pieces of modes_per_copy modes: the
  // copy of a plane of 2^16 points or more took a quarter of the time step of
  // the main thread on 16 threads when it ran after the transform
  const UInt n_modes_out = n_fft_per_dim - 1;
  const UInt modes_per_copy = 4096;
  const UInt n_copies_per_component = (n_modes_out + modes_per_copy - 1)/modes_per_copy;
  auto copySpectrum = [&](UInt task) {
    const UInt d = task/n_copies_per_component;
    const UInt first_mode = (task%n_copies_per_component)*modes_per_copy;
    const UInt n_modes = std::min(modes_per_copy, n_modes_out - first_mode);
    memcpy(spectrum_out + 2*(d*n_modes_out + first_mode), data_fft[d*n_fft_per_dim + 1 + first_mode],
           sizeof(Real)*2*n_modes);
  };

  // The loops below only decide which thread transforms which block; each
  // block goes through the same plan whatever the thread count. Called from
  // inside a parallel region, the transform runs on the calling thread. The
  // region takes the whole team even when fft_threads is smaller (a plane of
  // fewer than 4096 points per thread): GCC's OpenMP runtime ends the threads
  // that a smaller team leaves out and starts new ones for the next full
  // team, which costs more than threads without a block to transform.
#pragma omp parallel if (fft_threads > 1)
  {
    if (forward_fft) {
#pragma omp for schedule(static)
      for (UInt block = 0; block < n_row_blocks; ++block)
        transformRows(block);
#pragma omp for schedule(static)
      for (UInt task = 0; task < dim*n_column_blocks; ++task)
        transformColumns(task);
      if (spectrum_out) {
#pragma omp for schedule(static)
        for (UInt task = 0; task < n_components*n_copies_per_component; ++task)
          copySpectrum(task);
      }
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
