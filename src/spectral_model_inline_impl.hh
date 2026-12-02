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
