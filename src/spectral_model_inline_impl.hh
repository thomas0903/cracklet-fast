/**
 * @file   spectral_model_inline_impl.hh
 * @author Fabian Barras <fabian.barras@epfl.ch>
 * @author Thibault Roch <thibault.roch@epfl.ch>
 * @date   Fri Nov  9 19:10:51 2012
 *
 * @brief  Implementation of the inline functions for the SpectralModel class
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
#include <fstream>
#include <iostream>
/* -------------------------------------------------------------------------- */
inline SpectralModel::SpectralModel(){

  ntim = 0;
  nu.resize(2);
  mu.resize(2);
  rho.resize(2);
  cs.resize(2);
  t_cut.resize(2);
  ksi = 0;
  interface_law=NULL;
}

/* -------------------------------------------------------------------------- */
inline SpectralModel::SpectralModel(UInt nele_x, UInt nb_time_steps,
				    Real dom_size_x, Real nu,
				    Real E, Real cs, UInt tcut, 
				    const std::string & simulation_summary,
				    const std::string output_dir) :
  SpectralModel(std::vector<UInt> {nele_x,1},
		nb_time_steps,std::vector<Real> {dom_size_x,0.},
		nu,nu,E,E,cs,cs,tcut,tcut,
		simulation_summary,output_dir){
}

/* -------------------------------------------------------------------------- */
inline SpectralModel::SpectralModel(UInt nele_x, UInt nb_time_steps,
				    Real dom_size_x,
				    Real nu_top, Real nu_bot, 
				    Real E_top, Real E_bot,
				    Real cs_top, Real cs_bot,
				    UInt tcut_top, UInt tcut_bot, 
				    const std::string & simulation_summary,
				    const std::string output_dir) :
  SpectralModel(std::vector<UInt> {nele_x,1},
		nb_time_steps,std::vector<Real> {dom_size_x,0.},
		nu_top,nu_bot,E_top,E_bot,
		cs_top,cs_bot,tcut_top,tcut_bot,
		simulation_summary,output_dir){
  
}

/* -------------------------------------------------------------------------- */

inline SpectralModel::SpectralModel(std::vector<UInt> nele, UInt nb_time_steps, 
				    std::vector<Real> dom_size,
				    Real nu, Real E,
				    Real cs, UInt tcut, 
				    const std::string & simulation_summary,
				    const std::string output_dir) :
  SpectralModel(nele,nb_time_steps,
		dom_size,
		nu,nu,E,E,cs,cs,tcut,tcut,
		simulation_summary,output_dir){
}

/* -------------------------------------------------------------------------- */
inline SpectralModel::SpectralModel(std::vector<UInt> nele, UInt nb_time_steps, 
				    std::vector<Real> dom_size,
				    Real nu_top, Real nu_bot, 
				    Real E_top, Real E_bot,
				    Real cs_top, Real cs_bot,
				    UInt tcut_top, UInt tcut_bot, 
				    const std::string & simulation_summary,
				    const std::string output_dir) {

  n_ele.resize(2);
  n_ele = nele;
  ntim = nb_time_steps;
  X = dom_size;
  if(n_ele[1]==1){interface_dim=1;}
  else{interface_dim=2;}
  nu.resize(2);
  nu[0] = nu_top;
  nu[1] = nu_bot;
  mu.resize(2);
  mu[0] = E_top/(2*(1+nu_top));
  mu[1] = E_bot/(2*(1+nu_bot));
  rho.resize(2);
  rho[0] = mu[0]/(cs_top*cs_top);
  rho[1] = mu[1]/(cs_bot*cs_bot);
  ksi = cs_top/cs_bot;
  cs.resize(2);
  cs[0] = cs_top;
  cs[1] = cs_bot;
  t_cut.resize(2);
  t_cut[0] = tcut_top;
  t_cut[1] = tcut_bot;
  dx.resize(2);
  q0.resize(2);
  nele_fft.resize(2);
  this->data_initialize(output_dir, simulation_summary);
  interface_law=NULL;
}

/* -------------------------------------------------------------------------- */

template<>
inline void SpectralModel::initFrequency<1>() {

  q00.resize(total_nele_fft-1);
  
  for (UInt k = 0; k < nele_fft[0]-1; ++k) {
    q00[k]=(Real)(k+1)*q0[0];
  }
}

/* -------------------------------------------------------------------------- */
template<>
inline void SpectralModel::initFrequency<2>() {

  q00.resize(total_nele_fft-1);
  kk.resize(total_nele_fft-1);
  mm.resize(total_nele_fft-1);

  for (UInt m = 0; m < nele_fft[1]; ++m) {
    for (UInt k = 0; k < nele_fft[0]; ++k) {
      if (k==0 && m==0){continue;}

      if (m<=nele_fft[1]/2) {
      q00[k+nele_fft[0]*m-1] = sqrt((Real)k*q0[0]*(Real)k*q0[0]+(Real)m*q0[1]*(Real)m*q0[1]);
      kk[k+nele_fft[0]*m-1]=(Real)k*q0[0];
      mm[k+nele_fft[0]*m-1]=(Real)m*q0[1];
      }
      else {
	q00[k+nele_fft[0]*m-1] = sqrt((Real)k*q0[0]*(Real)k*q0[0]+(Real)(nele_fft[1]-m)*q0[1]*(Real)(nele_fft[1]-m)*q0[1]);
	kk[k+nele_fft[0]*m-1]=(Real)k*q0[0];
	mm[k+nele_fft[0]*m-1]=-(Real)(nele_fft[1]-m)*q0[1];
      }
    }
  }
}
/* -------------------------------------------------------------------------- */
namespace cRacklet {
  // Product of a complex number by i and by -i
  inline std::complex<Real> timesI(std::complex<Real> z) { return {-z.imag(), z.real()}; }
  inline std::complex<Real> timesMinusI(std::complex<Real> z) { return {z.imag(), -z.real()}; }
}

/* -------------------------------------------------------------------------- */
template<>
inline void SpectralModel::computeConvolutions<1>(Real * F_it, UInt side) {

  /* Traction spectrum of a 2D interface. For each mode with wavenumber q,
     with sigma = +1 on top and -1 at the bottom, D = 2 - eta, U1, U2 the
     current displacement spectrum and Cab(u) the convolution of the history
     of u with the kernel Hab (computed by ModalConvolutionEngine):

       F1 = mu*q * ( -sigma*C11(u1) + i*(C12(u2) + D*U2) )
       F2 = mu*q * ( -sigma*C22(u2) - i*(C12(u1) + D*U1) )
       F3 = mu*q * ( -sigma*C33(u3) )

     F_it is laid out as [component][mode][re|im] with the mean (mode 0) first. */

  using Engine = ModalConvolutionEngine;
  const Engine & convolutions = (side == 0) ? *convolutions_top : *convolutions_bot;
  const Real * U = (side == 0) ? U_top : U_bot;
  const Real sigma = (side == 0) ? 1. : -1.;
  const Real D = 2 - eta[side];
  const UInt nb_modes = total_nele_fft-1;

  auto displacement = [&](UInt component, UInt mode) {
    const Real * value = U + 2*(component*nb_modes + mode);
    return std::complex<Real>(value[0], value[1]);
  };
  auto setTraction = [&](UInt component, UInt mode, std::complex<Real> value) {
    Real * traction = F_it + 2*(component*total_nele_fft + mode + 1);
    traction[0] = value.real();
    traction[1] = value.imag();
  };

#pragma omp for schedule(static) nowait
  for (UInt mode = 0; mode < nb_modes; ++mode) {
    const Real mu_q = mu[side]*q00[mode];
    const std::complex<Real> U1 = displacement(0, mode);
    const std::complex<Real> U2 = displacement(1, mode);

    const std::complex<Real> F1 = mu_q * (-sigma*convolutions.convolution(mode, Engine::_h11_uL)
                                          + cRacklet::timesI(convolutions.convolution(mode, Engine::_h12_u2) + D*U2));
    const std::complex<Real> F2 = mu_q * (-sigma*convolutions.convolution(mode, Engine::_h22_u2)
                                          + cRacklet::timesMinusI(convolutions.convolution(mode, Engine::_h12_uL) + D*U1));
    const std::complex<Real> F3 = mu_q * (-sigma*convolutions.convolution(mode, Engine::_h33_uT));

    setTraction(0, mode, F1);
    setTraction(1, mode, F2);
    setTraction(2, mode, F3);
  }
}
/* -------------------------------------------------------------------------- */
template<>
inline void SpectralModel::computeConvolutions<2>(Real * F_it, UInt side) {

  /* Traction spectrum of a 3D interface. For each mode with wavevector (k, m),
     q = |(k, m)|, c = k/q and s = m/q, the in-plane displacement is split into
     its components along and across the wavevector,

       uL = c*u1 + s*u3,   uT = -s*u1 + c*u3,

     the 2D formula is applied to (uL, u2, uT) and the result is rotated back.
     With the notation of computeConvolutions<1>:

       FL = mu*q * ( -sigma*C11(uL) + i*(C12(u2) + D*U2) )
       FT = mu*q * ( -sigma*C33(uT) )
       F2 = mu*q * ( -sigma*C22(u2) - i*(C12(uL) + D*UL) )
       F1 = c*FL - s*FT
       F3 = s*FL + c*FT

     Expanding F1 and F3 gives the eight convolution products of the Cartesian
     formula (C11(u1), C11(u3), C33(u1), C33(u3), C12(u1), C12(u3), ...). */

  using Engine = ModalConvolutionEngine;
  const Engine & convolutions = (side == 0) ? *convolutions_top : *convolutions_bot;
  const Real * U = (side == 0) ? U_top : U_bot;
  const Real sigma = (side == 0) ? 1. : -1.;
  const Real D = 2 - eta[side];
  const UInt nb_modes = total_nele_fft-1;

  auto displacement = [&](UInt component, UInt mode) {
    const Real * value = U + 2*(component*nb_modes + mode);
    return std::complex<Real>(value[0], value[1]);
  };
  auto setTraction = [&](UInt component, UInt mode, std::complex<Real> value) {
    Real * traction = F_it + 2*(component*total_nele_fft + mode + 1);
    traction[0] = value.real();
    traction[1] = value.imag();
  };

#pragma omp for schedule(static) nowait
  for (UInt mode = 0; mode < nb_modes; ++mode) {
    const Real mu_q = mu[side]*q00[mode];
    const Real c = cos_angle[mode];
    const Real s = sin_angle[mode];
    const std::complex<Real> UL = c*displacement(0, mode) + s*displacement(2, mode);
    const std::complex<Real> U2 = displacement(1, mode);

    const std::complex<Real> FL = mu_q * (-sigma*convolutions.convolution(mode, Engine::_h11_uL)
                                          + cRacklet::timesI(convolutions.convolution(mode, Engine::_h12_u2) + D*U2));
    const std::complex<Real> FT = mu_q * (-sigma*convolutions.convolution(mode, Engine::_h33_uT));
    const std::complex<Real> F2 = mu_q * (-sigma*convolutions.convolution(mode, Engine::_h22_u2)
                                          + cRacklet::timesMinusI(convolutions.convolution(mode, Engine::_h12_uL) + D*UL));

    setTraction(0, mode, c*FL - s*FT);
    setTraction(1, mode, F2);
    setTraction(2, mode, s*FL + c*FT);
  }
}
/* -------------------------------------------------------------------------- */
inline SpectralModel::~SpectralModel(){

  for (UInt side = 0; side < 2; ++side) {
    displacements[side].finalizeFFT();
    stresses[side].finalizeFFT();
  }

  this->data_finalize();
  
  delete displ_jump;
  delete veloc_jump;

  delete[] U_top;
  delete[] U_bot;
  delete[] F_top;
  delete[] F_bot;

};
