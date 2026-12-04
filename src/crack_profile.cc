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
#include "point_threads.hh"
#include <vector>
#include <complex>
#include <fftw3.h>
#include <math.h>
#include <string.h>
#include <cstdint>
#if defined (_OPENMP)
#include <omp.h>
#endif
/* -------------------------------------------------------------------------- */
namespace {

// Profiles with an FFT set-up: releasing the last one cleans up FFTW
UInt fftw_profiles_alive = 0;

// Planes of 2^16 points or more are transformed as 1D FFTs: along x on blocks
// of rows (real to complex), then along z on blocks of columns of modes, each
// block by a serial plan made for it; the backward FFT runs the steps in
// reverse. Threads share out whole blocks, so the results do not depend on the
// number of threads, which FFTW's threaded plans do not ensure on every grid.
// The method depends on the grid only. Lines and smaller planes keep the plan
// for the whole grid, which is faster there.
const std::uint64_t min_points_for_rows_then_columns = 1u << 16;

// A plan made on the first block of a component runs on its other blocks,
// which FFTW allows only at the alignment of the first. Each block starts a
// multiple of 64 bytes after it: blocks of rows of values by
// first_row*nex*dim*8 bytes (first_row a multiple of 8, or of 4 with an even
// nex), of rows of modes by first_row*(nex/2+1)*16, of columns by
// first_column*16 (first_column a multiple of 8).
UInt rowsPerBlock(UInt nex) { return nex % 2 == 0 ? 4 : 8; }
const UInt columns_per_block = 8;

bool useRowsThenColumns(UInt nex, UInt nez) {
  const std::uint64_t n_points = std::uint64_t(nex)*nez;
  return nex > 1 && nez > 1 && n_points >= min_points_for_rows_then_columns;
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

  if(data_fft)
    releaseFFTSetUp();
  
  int * N;
  N = new int[2];
  
  N[0]=n[1];
  N[1]=n[0];

  UInt n_fft_per_dim = n[1]*(n[0]/2+1);
  
  data_fft = new fftw_complex[n_fft_per_dim*3];
  ++fftw_profiles_alive;
 
  if (useRowsThenColumns(n[0], n[1]))
    planRowsThenColumns(forward_fft, dim);
  else if (forward_fft)
    plan = fftw_plan_many_dft_r2c(2, N, dim, &heights[0], NULL, dim, 1, data_fft, NULL, 1, n_fft_per_dim, FFTW_ESTIMATE);
  else
    plan = fftw_plan_many_dft_c2r(2, N, dim, data_fft, NULL, 1, n_fft_per_dim, &heights[0], NULL, dim, 1, FFTW_ESTIMATE);

  delete[] N;
  
}

/* -------------------------------------------------------------------------- */
void CrackProfile::planRowsThenColumns(bool forward_fft, UInt dim) {

  const UInt nex = n[0];
  const UInt nez = n[1];
  const UInt n_modes_x = nex/2+1;
  const UInt n_fft_per_dim = nez*n_modes_x;
  int length_x = nex;
  int length_z = nez;
  const UInt rows_per_block = rowsPerBlock(nex);
  const UInt n_full_rows = (nez/rows_per_block)*rows_per_block;
  const UInt n_full_columns = (n_modes_x/columns_per_block)*columns_per_block;

  // n_rows rows of values of component d from first_row, out of place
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
  // n_columns columns of modes of component d from first_column, in place
  auto planColumns = [&](UInt d, UInt first_column, int n_columns) -> fftw_plan {
    if (n_columns == 0)
      return NULL;
    fftw_complex * columns = data_fft + d*n_fft_per_dim + first_column;
    return fftw_plan_many_dft(1, &length_z, n_columns, columns, NULL, n_modes_x, 1,
                              columns, NULL, n_modes_x, 1,
                              forward_fft ? FFTW_FORWARD : FFTW_BACKWARD, FFTW_ESTIMATE);
  };

  // Each component gets plans of its own. Its values start at &heights[d]
  // and its modes d*n_fft_per_dim into the spectrum, at an alignment that
  // differs from one component to the next, and FFTW runs a plan on other
  // arrays only at the alignment of those it was made for.
  component_plans.resize(dim);
  for (UInt d = 0; d < dim; ++d) {
    ComponentPlans & component = component_plans[d];
    component.full_rows = planRows(d, 0, n_full_rows > 0 ? rows_per_block : 0);
    component.partial_rows = planRows(d, n_full_rows, nez - n_full_rows);
    component.full_columns = planColumns(d, 0, n_full_columns > 0 ? columns_per_block : 0);
    component.partial_columns = planColumns(d, n_full_columns, n_modes_x - n_full_columns);
  }
}

/* -------------------------------------------------------------------------- */
void CrackProfile::finalizeFFT() {
  
  if(data_fft) {
    releaseFFTSetUp();
    if (fftw_profiles_alive==0)
      fftw_cleanup();
  }
}

/* -------------------------------------------------------------------------- */
void CrackProfile::releaseFFTSetUp() {

  auto destroy = [](fftw_plan & a_plan) {
    if (a_plan)
      fftw_destroy_plan(a_plan);
    a_plan = NULL;
  };
  destroy(plan);
  for (ComponentPlans & component : component_plans) {
    destroy(component.full_rows);
    destroy(component.partial_rows);
    destroy(component.full_columns);
    destroy(component.partial_columns);
  }
  component_plans.clear();
  delete[] data_fft;
  data_fft=NULL;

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

  if (usesBlockedFFT()) {
    transformRowsThenColumns(true, output, dim);
    return;
  }

  fftw_execute(this->plan);
   
  UInt n_fft_per_dim = n[1]*(n[0]/2+1);
  UInt n_modes_out = n_fft_per_dim-1;

  for (UInt d = 0; d < dim; ++d) {
    memcpy(output + 2*d*n_modes_out, data_fft[d*n_fft_per_dim+1], sizeof(Real)*2*n_modes_out);
  }
}

/* -------------------------------------------------------------------------- */
void CrackProfile::backwardFFT(Real * input, UInt dim) {

  if(data_fft==NULL)
    cRacklet::error("CrackProfile::backwardFFT called before initFFT(false, dim)");

  UInt n_fft_per_dim = n[1]*(n[0]/2+1);

  memcpy(data_fft, input, sizeof(Real)*3*n_fft_per_dim*2);

  backwardFFT();
}

/* -------------------------------------------------------------------------- */
void CrackProfile::backwardFFT() {

  if(data_fft==NULL)
    cRacklet::error("CrackProfile::backwardFFT called before initFFT(false, dim)");

  if (usesBlockedFFT())
    transformRowsThenColumns(false);
  else
    fftw_execute(this->plan);
}

/* -------------------------------------------------------------------------- */
void CrackProfile::transformRowsThenColumns(bool forward_fft, Real * spectrum_out,
                                            UInt n_components) {

  const UInt nex = n[0];
  const UInt nez = n[1];
  const UInt dim = component_plans.size();
  const UInt n_modes_x = nex/2+1;
  const UInt n_fft_per_dim = nez*n_modes_x;
  const UInt rows_per_block = rowsPerBlock(nex);
  const UInt n_row_blocks = (nez + rows_per_block - 1)/rows_per_block;
  const UInt n_column_blocks = (n_modes_x + columns_per_block - 1)/columns_per_block;
  Real * values = heights.data();

  // one block of rows, all the components while the rows are in cache
  auto transformRows = [&](UInt block) {
    const UInt first_row = block*rows_per_block;
    const bool partial = first_row + rows_per_block > nez;
    for (UInt d = 0; d < dim; ++d) {
      const ComponentPlans & component = component_plans[d];
      fftw_plan block_plan = partial ? component.partial_rows : component.full_rows;
      Real * row_values = values + first_row*nex*dim + d;
      fftw_complex * row_modes = data_fft + d*n_fft_per_dim + first_row*n_modes_x;
      if (forward_fft)
        fftw_execute_dft_r2c(block_plan, row_values, row_modes);
      else
        fftw_execute_dft_c2r(block_plan, row_modes, row_values);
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
  // the spectrum without its mean, in pieces of modes_per_copy modes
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

  // The threads only decide which thread transforms which block. Inside a
  // parallel region the transform runs on the calling thread.
#pragma omp parallel if (cRacklet::internal::useThreads(nex*nez, min_points_for_rows_then_columns))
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
