/**
 * @file   crack_profile.hh
 * @author Fabian Barras <fabian.barras@epfl.ch>
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @date   Sun Jan  6 08:49:36 2013
 *
 * @brief  Class dealing with real paramters along a crack-profile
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
#ifndef __CRACK_PROFILE_H__
#define __CRACK_PROFILE_H__
/* -------------------------------------------------------------------------- */
#include <vector>
#include <fftw3.h>
#include <complex>
#include <algorithm>
#include <utility>
#include "cRacklet_common.hh"
#if defined (_OPENMP)
#include <omp.h>
#endif
/* -------------------------------------------------------------------------- */


class CrackProfile {
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:
  
  CrackProfile();
  CrackProfile(std::vector<UInt> size, UInt total_lgth);
  // A profile owns its FFT set-up (the spectrum buffer and the plans, see
  // initFFT) and releases it once: in finalizeFFT, in initFFT, which
  // replaces it, when it is assigned to, or in its destructor. A copy gets the values and the shape, not the FFT
  // set-up: call initFFT on it if it needs transforms. Assigning to a
  // profile finalizes its own FFT set-up first. Moving keeps the FFT set-up,
  // since the plans follow the values they transform, and leaves the
  // moved-from profile without one.
  CrackProfile(const CrackProfile & other);
  CrackProfile & operator=(const CrackProfile & other);
  CrackProfile(CrackProfile && other) noexcept;
  CrackProfile & operator=(CrackProfile && other);
  virtual ~CrackProfile();
  
  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:

  // resize the profile
  void SetGridSize(std::vector<UInt> a, UInt dim);
  // initialize fftw library objects (only needed if fft transforms are wanted)
  // crack_profile in initialized to perform eihter forward (forward_fft=true)
  // or backward ((forward_fft=false) operations. A previous set-up of this
  // profile is released first, without the fftw_cleanup that finalizeFFT
  // runs after the last set-up: new plans follow at once. The number of threads of the transforms is
  // fixed here, from omp_get_max_threads() at this call (see
  // getFFTThreads): set the number of threads before initFFT, or before
  // SpectralModel::initModel, which calls it.
  void initFFT(bool forward_fft, UInt dim);
  // finalize and free fftw library objects. Calling it again does nothing.
  // When the last profile with FFTs in the process is finalized, this calls
  // fftw_cleanup, which also discards the plans and the wisdom that the host
  // program made with FFTW itself; upstream cRacklet did the same when a
  // SpectralModel was destroyed. The destructor calls finalizeFFT, so a
  // profile needs no call before it is destroyed, and destroying the last
  // profile that has an FFT set-up calls fftw_cleanup as well. Upstream's
  // CrackProfile left FFTW untouched when it was destroyed without
  // finalizeFFT.
  void finalizeFFT();
  // get the total number of data stored
  UInt size() const {return heights.size();}
  // get the shape of stored data
  std::vector<UInt> shape() const {return n;}
  // return a profile made of strided values
  CrackProfile getStridedPart(UInt stride, UInt start) const;
  // return the value of maximum height
  Real getMaxValue() const {return *(max_element(heights.begin(), heights.end()));}
  // take the square root of each components
  void squareRoot();

  // The FFT buffers. With n_modes = nez*(nex/2+1), the modes of one
  // component in the half spectrum of the real-to-complex transform:
  //  - the values, getValues(): the dim components of each point next to
  //    each other, {x,y,z}, rows of nex points one after the other. Owned
  //    by the profile.
  //  - the spectrum, getSpectrum(): 3*n_modes complex values, 6*n_modes
  //    Reals, stored as {re,im} pairs, component after component, each
  //    component starting with its mean (mode 0). initFFT allocates it for
  //    three components whatever dim, and the transforms use the first dim
  //    of them only. The profile owns it, and finalizeFFT frees it.
  // The plans are made on these two buffers: the plan for the whole grid
  // keeps their addresses, and the plans for blocks of rows and columns run
  // on other blocks of the same buffers, which FFTW allows only at the
  // alignment the plan was made on (see crack_profile.cc). Writing values in
  // place keeps the plans valid; resizing the values through getValues() or
  // SetGridSize may move them and requires new plans: call initFFT again.

  // Forward transform of the values to getSpectrum(), then a copy of the
  // spectrum of each of the first dim components without its mean to
  // output: dim*(n_modes-1) complex values, 2*dim*(n_modes-1) Reals,
  // component after component. output belongs to the caller. The profile
  // must have been initialized with initFFT(true, dim).
  void stridedFFT(Real * output, UInt dim);
  // Copies a complete spectrum, laid out as getSpectrum() and with the means
  // set by the caller, from input to getSpectrum(), then transforms it back
  // to the values. input holds 6*n_modes Reals, three components whatever
  // dim (dim is not used), stays with the caller and is not modified. The
  // profile must have been initialized with initFFT(false, dim).
  void backwardFFT(Real * input, UInt dim);
  // Backward transform of the spectrum already written to getSpectrum(),
  // means included, to the values. The buffer content is destroyed by the
  // transform. The profile must have been initialized with
  // initFFT(false, dim).
  void backwardFFT();
  // number of OpenMP threads each FFT of this profile runs on: 1 before
  // initFFT, without OpenMP, or when the grid is too small to gain from more.
  // initFFT fixes it from omp_get_max_threads() at that moment. A program
  // that raises the number of threads afterwards (omp_set_num_threads) keeps
  // the old number for these transforms until initFFT runs again; a lower
  // number takes effect, since each transform runs in a parallel region of
  // the current team. The number of threads never changes the results, only
  // the speed. The transforms of two profiles can run at the same time from
  // two threads; a transform started inside a parallel region runs on the
  // thread that calls it (OpenMP does not nest parallel regions by default)
  // and gives the same results, so running the two sides side by side only
  // pays when this is 1.
  UInt getFFTThreads() const {return fft_threads;}
  // the spectrum buffer described above (output of the forward FFT, input of
  // the backward FFT): [component][mode][re,im], means included.
  // NULL until initFFT has been called and after finalizeFFT.
  Real * getSpectrum() {return reinterpret_cast<Real *>(data_fft);}
  // return the array of values (resizing it requires a new initFFT, see above)
  std::vector<Real> & getValues(){return heights;}
  const std::vector<Real> & getValues() const {return heights;}
  // access to the i-th value in the array
  inline Real & operator[](UInt i);
  inline const Real & operator[](UInt i) const;
  // sum components by components
  inline CrackProfile operator+(const CrackProfile& q) const;
  inline void operator+=(const CrackProfile& q);
  // substraction components by components
  inline CrackProfile operator-(const CrackProfile& q) const;
  inline void operator-=(const CrackProfile& q);
  // multiplication components by components
  inline CrackProfile operator*(const CrackProfile& q) const;
  inline void operator*=(const Real q);
  // multiplication each components with a real
  inline CrackProfile operator*(const Real q) const;
  
  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
private:
  // array of values for the profile itself
  std::vector<Real> heights;
  // number of elements in each grid direction
  std::vector<UInt> n; //{nex,nez}
  // fftw library complex data (output of forward fft or input of backward fft)
  fftw_complex * data_fft;
  // How the transforms are computed (see crack_profile.cc): with one FFTW
  // plan for the whole grid, or with 1D plans over blocks of rows and then
  // blocks of columns, run by our own OpenMP loop.
  enum class FFTMethod { whole_grid, rows_then_columns };
  FFTMethod fft_method;
  // the plan of the whole_grid method (NULL otherwise)
  fftw_plan whole_grid_plan;
  // The plans of the rows_then_columns method for one component: for a full
  // block of rows or columns, and for the last, partial block. A plan is NULL
  // when its block does not exist (no partial block, or fewer rows or
  // columns than a full block).
  struct ComponentPlans {
    fftw_plan full_rows = NULL;
    fftw_plan partial_rows = NULL;
    fftw_plan full_columns = NULL;
    fftw_plan partial_columns = NULL;
  };
  // one entry per component with the rows_then_columns method, empty otherwise
  std::vector<ComponentPlans> component_plans;
  // number of threads the transforms run on
  UInt fft_threads;
  // run the transforms of the rows_then_columns method
  // For a forward transform with spectrum_out, also copies the spectrum of
  // each of the first n_components components without its mean to
  // spectrum_out, as stridedFFT does, on the threads of the transform.
  void transformRowsThenColumns(bool forward_fft, Real * spectrum_out = NULL,
                                UInt n_components = 0);
  // take over the FFT set-up of other, leaving other without one
  void takeFFTSetUp(CrackProfile & other) noexcept;
  // destroy the plans, free the spectrum and count one set-up less, without
  // cleaning up FFTW. The profile must have a set-up, and the caller holds
  // the planner lock (see crack_profile.cc).
  void releaseFFTSetUp();
};


/* -------------------------------------------------------------------------- */
/* inline functions                                                           */
/* -------------------------------------------------------------------------- */
inline CrackProfile::CrackProfile(){

  data_fft=NULL;
  fft_method=FFTMethod::whole_grid;
  whole_grid_plan=NULL;
  fft_threads=1;
}

/* -------------------------------------------------------------------------- */
inline CrackProfile::~CrackProfile() {

  finalizeFFT();
}

/* -------------------------------------------------------------------------- */
inline CrackProfile::CrackProfile(std::vector<UInt> a, UInt total_lgth) : CrackProfile() {
  
  n = a;
  heights.resize(total_lgth);
}

/* -------------------------------------------------------------------------- */
inline CrackProfile::CrackProfile(const CrackProfile & other) : CrackProfile() {

  heights = other.heights;
  n = other.n;
}

/* -------------------------------------------------------------------------- */
inline CrackProfile & CrackProfile::operator=(const CrackProfile & other) {

  if (this != &other) {
    finalizeFFT();
    heights = other.heights;
    n = other.n;
  }
  return *this;
}

/* -------------------------------------------------------------------------- */
inline CrackProfile::CrackProfile(CrackProfile && other) noexcept :
  heights(std::move(other.heights)), n(std::move(other.n)) {

  takeFFTSetUp(other);
}

/* -------------------------------------------------------------------------- */
inline CrackProfile & CrackProfile::operator=(CrackProfile && other) {

  if (this != &other) {
    finalizeFFT();
    heights = std::move(other.heights);
    n = std::move(other.n);
    takeFFTSetUp(other);
  }
  return *this;
}

/* -------------------------------------------------------------------------- */
inline void CrackProfile::takeFFTSetUp(CrackProfile & other) noexcept {

  data_fft = other.data_fft;
  fft_method = other.fft_method;
  whole_grid_plan = other.whole_grid_plan;
  component_plans = std::move(other.component_plans);
  fft_threads = other.fft_threads;

  other.data_fft = NULL;
  other.fft_method = FFTMethod::whole_grid;
  other.whole_grid_plan = NULL;
  other.component_plans.clear();
  other.fft_threads = 1;
}

/* -------------------------------------------------------------------------- */
inline void CrackProfile::SetGridSize(std::vector<UInt> a, UInt dim){
  
  UInt total_n_ele=1;

  for (UInt i = 0; i < a.size(); ++i) {
    total_n_ele *= a[i]; 
  }

  n = a;

  heights.resize(total_n_ele*dim);
  
}

/* -------------------------------------------------------------------------- */
inline Real & CrackProfile::operator[](UInt i){
  return heights[i];
};

/* -------------------------------------------------------------------------- */
inline const Real & CrackProfile::operator[](UInt i) const{
  return heights[i];
};

/* -------------------------------------------------------------------------- */
inline CrackProfile CrackProfile::operator+(const CrackProfile& q) const{
  
  UInt total_lgth = heights.size();

  CrackProfile results(n,total_lgth);
  
  for (UInt i = 0 ; i < total_lgth ; ++i){
    results.heights[i] = heights[i] + q.heights[i];
  }
  return results;
};

/* -------------------------------------------------------------------------- */
inline void CrackProfile::operator+=(const CrackProfile& q) {

  UInt total_size = heights.size();
  
  if(q.heights.size()!=total_size)
    cRacklet::error("CrackProfile should be of same size for += operation");
  else{  
    for (UInt i = 0 ; i < total_size; ++i){
      heights[i] = heights[i] + q.heights[i];
    }
  }
};

/* -------------------------------------------------------------------------- */
inline CrackProfile CrackProfile::operator-(const CrackProfile& q) const{
  
  UInt total_lgth = heights.size();

  CrackProfile results(n,total_lgth);
  
  for (UInt i = 0 ; i < total_lgth ; ++i){
    results.heights[i] = heights[i] - q.heights[i];
  }
  return results;
};

/* -------------------------------------------------------------------------- */
inline void CrackProfile::operator-=(const CrackProfile& q) {

  UInt total_size = heights.size();
  
  if(q.heights.size()!=total_size)
    cRacklet::error("CrackProfile should be of same size for -= operation");
  else{  
    for (UInt i = 0 ; i < total_size; ++i){
      heights[i] = heights[i] - q.heights[i];
    }
  }
};

/* -------------------------------------------------------------------------- */
inline CrackProfile CrackProfile::operator*(const CrackProfile& q) const{
   
  UInt total_lgth = heights.size();

  CrackProfile results(n,total_lgth);
  
  for (UInt i = 0 ; i < total_lgth ; ++i){
    results.heights[i] = heights[i] * q.heights[i];
  }

  return results;
};

/* -------------------------------------------------------------------------- */
inline void CrackProfile::operator*=(const Real q) {

  UInt total_size = heights.size();
  
  for (UInt i = 0 ; i < total_size; ++i){
    heights[i] = heights[i]*q;
  }
};


/* -------------------------------------------------------------------------- */
inline CrackProfile CrackProfile::operator*(const Real q) const{

  UInt total_lgth = heights.size();

  CrackProfile results(n,total_lgth);
  
  for (UInt i = 0 ; i < total_lgth ; ++i){
    results.heights[i] = heights[i] * q;
  }
 
  return results;
};

#endif /* __CRACK_PROFILE_H__ */
