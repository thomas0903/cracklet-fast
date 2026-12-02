/**
 * @file   spectral_model.cc
 * @author Fabian Barras <fabian.barras@epfl.ch>
 * @author Thibault Roch <thibault.roch@epfl.ch>
 * @date   Fri Nov  9 19:10:51 2012
 *
 * @brief  Implementation of the SpectralModel class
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
#include "spectral_model.hh"
#include "modal_convolution_engine.hh"
#include "preintegrated_kernels.hh"
#include <vector>
#include <fstream>
#include <iostream>
#include <sstream>
#include <cstdint>
#include <gsl/gsl_sf_bessel.h>
#include <complex>
#include <fftw3.h>
#include <math.h>
#include <sys/stat.h>
#include <algorithm>
#if defined(_OPENMP)
#include <omp.h>
#endif
/* -------------------------------------------------------------------------- */
InterfaceFields::InterfaceFields(const std::vector<CrackProfile> * in_fields, UInt dimension) {

  this->init(&((*in_fields)[0]), &((*in_fields)[1]), dimension);
}

/* -------------------------------------------------------------------------- */
InterfaceFields::InterfaceFields(const CrackProfile* in_fields_top,
				 const CrackProfile* in_fields_bot, UInt dimension) {
  
  
  this->init(in_fields_top, in_fields_bot, dimension);
}

/* -------------------------------------------------------------------------- */
void InterfaceFields::init(const CrackProfile* in_fields_top,
			   const CrackProfile* in_fields_bot, UInt dimension) {

  fields.resize(2);
  fields[0] = in_fields_top;
  fields[1] = in_fields_bot;  
  dim = dimension;
  delta_fields.resize(2);
}

/* -------------------------------------------------------------------------- */
void InterfaceFields::computeJumpFields() {

  const std::vector<Real> & top = fields[0]->getValues();
  const std::vector<Real> & bot = fields[1]->getValues();
  const UInt n_values = top.size();
  const UInt n_points = n_values/dim;

  // The storage is allocated once and then reused: the delta fields are
  // registered in the DataRegister and may be viewed from Python, so their
  // arrays have to stay where they are.
  if (fields_jump.size() != n_values || delta_fields[0].size() != n_points ||
      delta_fields[1].size() != n_points) {
    fields_jump = CrackProfile(fields[0]->shape(), n_values);
    delta_fields[0] = CrackProfile(fields[0]->shape(), n_points);
    delta_fields[1] = CrackProfile(fields[0]->shape(), n_points);
  }

  Real * jump = fields_jump.getValues().data();
  Real * shear_jump = delta_fields[0].getValues().data();
  Real * normal_jump = delta_fields[1].getValues().data();

  // Each interface point is independent of the others.
  for (UInt p = 0; p < n_points; ++p) {
    for (UInt d = 0; d < dim; ++d) {
      jump[p*dim+d] = top[p*dim+d] - bot[p*dim+d];
    }
    // Products and sums are written as separate statements, as in the other
    // per-step loops of this file. Clang (default -ffp-contract=on) only fuses
    // a*b+c into a multiply-add inside one expression, so this keeps the
    // rounding of the former operator-by-operator code. GCC may still fuse
    // across statements when the target has FMA (not baseline x86-64).
    const Real jump_x_squared = jump[p*dim]*jump[p*dim];
    const Real jump_z_squared = jump[p*dim+2]*jump[p*dim+2];
    shear_jump[p] = std::sqrt(jump_x_squared + jump_z_squared);
    normal_jump[p] = jump[p*dim+1];
  }
}

/* -------------------------------------------------------------------------- */
void SpectralModel::initModel(Real reset_beta, bool blank) {

  dim = 3;
  
  //elements
  total_n_ele = n_ele[0]*n_ele[1];

  dx[0] = X[0]/(Real)(n_ele[0]);
  q0[0] = 2*M_PI/(dx[0]*(Real)n_ele[0]);
  nele_fft[0]=n_ele[0]/2+1;
  nele_fft[1]=n_ele[1];
  
  //for 2D 
  if (n_ele[1]==1) {dxmin=dx[0]; dx[1] = 1.; q0[1]=0.;}
  else if (n_ele[0]==1)
    cRacklet::error("1D Interface are build along x-axis by convention");
  //3D
  else{
    dx[1] = X[1]/(Real)(n_ele[1]);
    q0[1] = 2*M_PI/(dx[1]*(Real)n_ele[1]);
    dxmin=std::min(dx[0],dx[1]);
  }

  if(reset_beta>0.)
    resetStableTimeStep(reset_beta);
  else
    beta=CS_DT_OVER_DX;

  //modes
  total_nele_fft=nele_fft[0]*nele_fft[1];

  it = 0;

  nb_kernels = 4;

  displacements.resize(2);
  velocities.resize(2);
  stresses.resize(2);
  loads.resize(2);
  eta.resize(2);

  loading_ratio.resize(total_n_ele,1.0);

  if(!blank) {
    for (UInt i = 0; i < 2; ++i) {
      displacements[i].SetGridSize(n_ele, dim);
      velocities[i].SetGridSize(n_ele, dim);
      stresses[i].SetGridSize(n_ele, dim);
      loads[i].SetGridSize(n_ele, dim);
      eta[i] = sqrt(2*(1-nu[i])/(1-2*nu[i]));

      displacements[i].initFFT(true,dim);
      stresses[i].initFFT(false,dim);
    }

    intfc_trac.SetGridSize(n_ele, dim);
  }

  displ_jump = new InterfaceFields(&displacements, dim);
  veloc_jump = new InterfaceFields(&velocities, dim);
  
  /* -------------------------------------------------------------------------- */
  //set the modes q0, k and m
  if(interface_dim==2)
    initFrequency<2>();
  else if(interface_dim==1)
    initFrequency<1>();

  if(!blank) {
    U_top = new Real[2*(total_nele_fft-1)*dim]();
    U_bot = new Real[2*(total_nele_fft-1)*dim]();
  }
  
  this->nb_kernels = 4;

  initConvolutionManagers(blank);

  if(!blank) {
    registerModelFields();
    printSelf();
  }
}

/* -------------------------------------------------------------------------- */
void SpectralModel::registerModelFields() {

  this->registerData(_top_displacements, &(displacements[0]));
  this->registerData(_bottom_displacements, &(displacements[1]));
  this->registerData(_shear_displacement_jumps, &(displ_jump->delta_fields[0]));
  this->registerData(_normal_displacement_jumps, &(displ_jump->delta_fields[1])); 
  this->registerData(_top_velocities, &(velocities[0]));
  this->registerData(_bottom_velocities, &(velocities[1]));
  this->registerData(_shear_velocity_jumps, &(veloc_jump->delta_fields[0]));
  this->registerData(_normal_velocity_jumps, &(veloc_jump->delta_fields[1]));
  this->registerData(_top_dynamic_stress, &(stresses[0]));
  this->registerData(_bottom_dynamic_stress, &(stresses[1]));
  this->registerData(_interface_tractions, &intfc_trac);
  this->registerData(_top_loading, &(loads[0]));
  this->registerData(_bottom_loading, &(loads[1]));

  this->registerParameter("shear modulus top", mu[0]);
  this->registerParameter("shear modulus bottom", mu[1]);
  this->registerParameter("poisson ratio top", nu[0]);
  this->registerParameter("poisson ratio bottom", nu[1]);
  this->registerParameter("shear wave speed top", cs[0]);
  this->registerParameter("shear wave speed bottom", cs[1]);
  this->registerParameter("delta x", dx[0]);
  this->registerParameter("delta z", dx[1]);
  this->registerParameter("Domain length X", X[0]);
  this->registerParameter("Domain length Z", X[1]);
  this->registerParameter("beta", beta);
  this->registerParameter("delta min", dxmin);
  
}

/* -------------------------------------------------------------------------- */
void SpectralModel::resetStableTimeStep(Real new_beta) {

  this->beta = new_beta;
  std::cout << "!! Stable time step reinitialized to beta = " << beta << std::endl;
}

/* -------------------------------------------------------------------------- */
void SpectralModel::initConvolutionManagers(bool blank){

  std::stringstream nuk;
  UInt nu_int;
  std::string name1 = "nu_.";
  std::vector<std::string> name3((nb_kernels-1)*2);;
  name3 = {"_h11.dat","_h11b.dat","_h22.dat","_h22b.dat","_k12.dat","_k12b.dat",};

  // Check if the materials are the same on top and bottom, and if so only one occurence of the kernel is required
  
  if((nu[0] == nu[1])&&(mu[0]==mu[1])){
      name3 = {"_h11.dat","_h11.dat","_h22.dat","_h22.dat","_k12.dat","_k12.dat",};
    }

  std::string name2;
 
  std::vector<Real> kside = {1, ksi};
  std::vector<Real> mod_numb[2];
  std::vector<UInt> history_lengths[2];
  std::shared_ptr<PreintegratedKernels> kernels[2];
  Real nu_f;
  Idx size = 0; // memory in bytes

  // Direction of the wavevector of each mode (see ModalConvolutionEngine)
  cos_angle.assign(total_nele_fft-1, 1.);
  sin_angle.assign(total_nele_fft-1, 0.);
  if (interface_dim==2) {
    for (UInt m = 0; m < total_nele_fft-1; ++m) {
      cos_angle[m] = kk[m]/q00[m];
      sin_angle[m] = mm[m]/q00[m];
    }
  }

  for (UInt side = 0; side < 2; ++side) {
    mod_numb[side].resize(total_nele_fft-1);
    
    for (UInt m = 0; m < total_nele_fft-1; ++m) {
      mod_numb[side][m] = q00[m]/kside[side];
    }

    history_lengths[side] = ModalConvolutionEngine::historyLengths(t_cut[side], ntim, beta*dxmin,
                                                                    mod_numb[side]);

    // A homogeneous model has the same kernel rows on both sides: one table is enough
    bool same_kernels_as_top = (side == 1) && (nu[0] == nu[1]) && (mu[0] == mu[1])
      && (mod_numb[1] == mod_numb[0]) && (history_lengths[1] == history_lengths[0]);

    if (same_kernels_as_top)
      kernels[side] = kernels[0];
    else {
      size += PreintegratedKernels::memoryInBytes(mod_numb[side], history_lengths[side], nb_kernels, 0);
      if (!blank)
        kernels[side] = std::make_shared<PreintegratedKernels>(beta*dxmin, mod_numb[side],
                                                               history_lengths[side], nb_kernels, 0);
    }
    size += ModalConvolutionEngine::memoryInBytes(history_lengths[side]);

    for (UInt i = 0; i < (nb_kernels-1); ++i) {
      
      nuk.seekp(std::ios_base::beg);
      nu_int = (UInt)(nu[side]*1000);
      nu_int = 0.1*(nu_int+1);
      nuk << nu_int;
      name2 = nuk.str();
      std::string f90file = name1+name2+name3[2*i+side];
      auto functor = std::make_unique<ConvolutionManager::KernelFunctor>();
      nu_f = functor->loadKernelFromFile(f90file);
      
      if (fabs(nu_f - nu[side]) > 1e-4) { 
	std::stringstream err;
	err << "WARNING !!! nu read from " << f90file
	    << " is not consistent with the input parameters"
	    << std::endl;
	cRacklet::error(err);
      }
      std::cout << "Convolution kernel correctly loaded from " << f90file << std::endl;
      if (kernels[side] && !same_kernels_as_top)
        kernels[side]->setFunctor(i, std::move(functor));
    }
    if (kernels[side] && !same_kernels_as_top)
      kernels[side]->setFunctor(ModalConvolutionEngine::_h33,
                                std::make_unique<ConvolutionManager::H_33>());

    if (!blank) {
      ModalConvolutionEngine *& convolutions = (side == 0) ? convolutions_top : convolutions_bot;
      convolutions = new ModalConvolutionEngine(kernels[side], history_lengths[side],
                                                cos_angle, sin_angle);
    }
  }
  
  if(blank)
    std::cout << "Required memory size would be: " << size*1e-6 << " MB " << std::endl;
}

/* -------------------------------------------------------------------------- */
// Restart file of the convolution history of one side (same name as upstream's
// SpectralConvolutionManager::restart)
static std::string convolutionRestartFile(UInt side) {

  std::stringstream filename;
  filename << DataRegister::output_dir << DataRegister::restart_dir << "restart_U_" << side << ".cra";
  return filename.str();
}

/* -------------------------------------------------------------------------- */
void SpectralModel::restartModel(bool from_2dto3d) {

  UInt nx;
  // The modes of a 2D model are the modes (k, 0) of the 3D one, scaled by nz
  UInt nb_2d_modes;
  Real scaling_2d;
  
  if(from_2dto3d) {
    nx = n_ele[0];
    nb_2d_modes = nele_fft[0]-1;
    scaling_2d = nele_fft[1];
  } else {
    nx = 0;
    nb_2d_modes = 0;
    scaling_2d = 1.;
  } 
  
  this->restart(false,nx);

  if(interface_law)
    interface_law->restart(false,nx);
  
  UInt step_top = convolutions_top->readRestart(convolutionRestartFile(0), nb_2d_modes, scaling_2d);
  UInt step_bot = convolutions_bot->readRestart(convolutionRestartFile(1), nb_2d_modes, scaling_2d);

  if(step_top==step_bot)
    it = step_top+1;
  else
    cRacklet::error("Mismatching restarting time step between top and bottom material");

  displ_jump->computeJumpFields(); 
  veloc_jump->computeJumpFields();
}

/* -------------------------------------------------------------------------- */
void SpectralModel::pauseModel() {

  std::stringstream dir;
  dir << this->output_dir << restart_dir;
  
  mkdir((dir.str()).c_str(),0777);

  this->restart(true);

  if(interface_law)
    interface_law->restart(true);
  
  convolutions_top->writeRestart(convolutionRestartFile(0));
  convolutions_bot->writeRestart(convolutionRestartFile(1));
}
/* -------------------------------------------------------------------------- */
void SpectralModel::setLoadingCase(Real load, Real psi, Real phi, bool write) {

  if(write==true)
    printSelfLoad(load, psi, phi);
  
  uniform_loading.resize(dim);
  
  psi *= M_PI/180;
  phi *= M_PI/180;

  uniform_loading[0] = load*sin(psi)*cos(phi);
  
  uniform_loading[1] = load*cos(psi);

  uniform_loading[2] = load*sin(psi)*sin(phi);
}

/* -------------------------------------------------------------------------- */
void SpectralModel::setLoadingShape(std::vector<Real> shape) {
  loading_ratio = shape;
}
/* -------------------------------------------------------------------------- */
void SpectralModel::incrementLoad(Real increment, UInt loading_direction) {
  
  // loads are stored as [(x+z*n_ele[0])*dim + direction]; walk them in memory order
  for (UInt side = 0; side < 2; ++side) {
    for (UInt p = 0; p < total_n_ele; ++p) {
      loads[side][p*dim+loading_direction] += increment;
    }
  }
}


/* -------------------------------------------------------------------------- */
void SpectralModel::updateLoads(Real * loading_per_dim) {
    
  for (UInt side = 0; side < 2; ++side) {
    for (UInt p = 0; p < total_n_ele; ++p) {
      for (UInt j = 0; j < dim; ++j) {
	loads[side][p*dim+j] = *(loading_per_dim+j)*loading_ratio[p];
      }
    }
  }
}

/* -------------------------------------------------------------------------- */
void SpectralModel::setLoadingFromVector(std::vector<Real> loading) {
    
  for (UInt side = 0; side < 2; ++side) {
    for (UInt k = 0; k < total_n_ele*dim; ++k) {
      loads[side][k] = loading[k];
    }
  }
}

/* -------------------------------------------------------------------------- */
void SpectralModel::perturbLoadingFromVector(std::vector<Real> perturbation) {

  for (UInt side = 0; side < 2; ++side) {
    for (UInt k = 0; k < total_n_ele*dim; ++k) {
      loads[side][k] += perturbation[k];
    }
  }
}

/* -------------------------------------------------------------------------- */
void SpectralModel::updateLoads() {

  updateLoads(&uniform_loading[0]);
}

/* -------------------------------------------------------------------------- */
void SpectralModel::sinusoidalLoading(Real min) {
  
  Real ratio;

  for (UInt x = 0; x < n_ele[0]; ++x) {
    ratio = sin(Real(x)/n_ele[0]*M_PI)*(1-min) + min;
    for (UInt z = 0; z < n_ele[1]; ++z) {
      loading_ratio[x+z*n_ele[0]] = ratio;
    }
  }
}

/* -------------------------------------------------------------------------- */
void SpectralModel::readSpatialLoadingFromFile(std::string loading_file) {

  std::ifstream fin(loading_file);
  
  for (UInt x = 0; x < n_ele[0]; ++x) {
    for (UInt z = 0; z < n_ele[1]; ++z) {
      fin >> loading_ratio[x+z*n_ele[0]];
    }
  }
}

/* -------------------------------------------------------------------------- */
void SpectralModel::initInterfaceFields() {
  
  veloc_jump->computeJumpFields();
  interface_law->initInterfaceConditions();
  veloc_jump->computeJumpFields();
}

/* -------------------------------------------------------------------------- */
void SpectralModel::updateDisplacements() {

  Real dt = dxmin*beta/(std::max(cs[0],cs[1]));
  
  for (UInt i = 0; i < 2; ++i) {
    Real * displ = displacements[i].getValues().data();
    const Real * veloc = velocities[i].getValues().data();
    const UInt n_values = displacements[i].size();
    for (UInt k = 0; k < n_values; ++k) {
      // separate statements, see InterfaceFields::computeJumpFields
      const Real increment = veloc[k]*dt;
      displ[k] = displ[k] + increment;
    }
  } 
  displ_jump->computeJumpFields(); 
}

/* -------------------------------------------------------------------------- */
void SpectralModel::setDisplacements(std::vector<Real> displ,UInt side) {
  
  for (UInt k = 0; k < total_n_ele*dim; ++k) {
    displacements[side][k] = displ[k];
  }  
}

/* -------------------------------------------------------------------------- */
void SpectralModel::setVelocities(std::vector<Real> vel,UInt side) {
  
  for (UInt k = 0; k < total_n_ele*dim; ++k) {
    velocities[side][k] = vel[k];
  }
}

/* -------------------------------------------------------------------------- */
void SpectralModel::computeInterfaceFields(){

  interface_law->updateInterfaceConditions();
  veloc_jump->computeJumpFields();
}

/* -------------------------------------------------------------------------- */
void SpectralModel::fftOnDisplacements() {

  Real *it_U;
  for (UInt side = 0; side < 2; ++side){
    if (side==0)
      it_U = U_top;
    else
      it_U = U_bot;
    displacements[side].stridedFFT(it_U, dim);
  }
  // Store the new spectra in the convolution histories of both sides
  ModalConvolutionEngine::push({convolutions_top, convolutions_bot}, {U_top, U_bot});
}

/* -------------------------------------------------------------------------- */
namespace cRacklet {
  // Product of a complex number by i and by -i
  inline std::complex<Real> timesI(std::complex<Real> z) { return {-z.imag(), z.real()}; }
  inline std::complex<Real> timesMinusI(std::complex<Real> z) { return {z.imag(), -z.real()}; }
}

/* -------------------------------------------------------------------------- */
template<>
void SpectralModel::assembleTractionSpectrum<1>(Real * F_it, UInt side,
                                                  UInt first_mode, UInt end_mode) {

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

  for (UInt mode = first_mode; mode < end_mode; ++mode) {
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
void SpectralModel::assembleTractionSpectrum<2>(Real * F_it, UInt side,
                                                  UInt first_mode, UInt end_mode) {

  /* Traction spectrum of a 3D interface. For each mode with wavevector (k, m),
     q = |(k, m)|, c = k/q and s = m/q, the in-plane displacement is split into
     its components along and across the wavevector,

       uL = c*u1 + s*u3,   uT = -s*u1 + c*u3,

     the 2D formula is applied to (uL, u2, uT) and the result is rotated back.
     With the notation of assembleTractionSpectrum<1>:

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

  for (UInt mode = first_mode; mode < end_mode; ++mode) {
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
SpectralModel::~SpectralModel(){

  for (UInt side = 0; side < 2; ++side) {
    displacements[side].finalizeFFT();
    stresses[side].finalizeFFT();
  }

  this->data_finalize();
  
  delete displ_jump;
  delete veloc_jump;

  delete[] U_top;
  delete[] U_bot;

  delete convolutions_top;
  delete convolutions_bot;

};

/* -------------------------------------------------------------------------- */
void SpectralModel::computeStress() {
  
  Real normalize = 1/(Real)total_n_ele; //manuel FFTW

  // Traction spectra of both sides, in one parallel loop over the modes if
  // the model is large enough (about 50 operations per mode)
  const bool parallel_spectra =
    2*(Idx)(total_nele_fft-1)*50 >= ModalConvolutionEngine::parallel_work_threshold;
  (void)parallel_spectra; // only read by OpenMP
#pragma omp parallel if(parallel_spectra)
  {
    // Each thread takes an equal share of the modes of each side. The two sides
    // are written into separate buffers (the input of each side's backward FFT)
    // and every mode is written by one thread only.
    Idx thread = 0, nb_threads = 1;
#if defined(_OPENMP)
    thread = omp_get_thread_num();
    nb_threads = omp_get_num_threads();
#endif
    const Idx nb_modes = total_nele_fft-1;
    const UInt first_mode = nb_modes*thread/nb_threads;
    const UInt end_mode = nb_modes*(thread+1)/nb_threads;
    for (UInt side = 0; side < 2; ++side) {
      Real * F_it = stresses[side].getSpectrum();
      if (interface_dim==2)
        assembleTractionSpectrum<2>(F_it, side, first_mode, end_mode);
      else if (interface_dim==1)
        assembleTractionSpectrum<1>(F_it, side, first_mode, end_mode);
    }
  }

  for (UInt side = 0; side < 2; ++side) {
   
    Real * F_it = stresses[side].getSpectrum();

    for (UInt d = 0; d < dim; ++d) {
      for (UInt img = 0; img < 2; ++img) {
	*(F_it+d*(total_nele_fft*2)+img)=0.0;
      }
    }

    stresses[side].backwardFFT();

    // normalization of the FFT and addition of the load in one pass
    Real * stress = stresses[side].getValues().data();
    const Real * load = loads[side].getValues().data();
    const UInt n_values = stresses[side].size();
    for (UInt k = 0; k < n_values; ++k) {
      // separate statements, see InterfaceFields::computeJumpFields
      const Real dynamic_stress = stress[k]*normalize;
      stress[k] = dynamic_stress + load[k];
    }
  }  
}

/* -------------------------------------------------------------------------- */
void SpectralModel::increaseTimeStep() {

 displ_jump->computeJumpFields();
 veloc_jump->computeJumpFields();
 computeAll(it*beta*dxmin/(std::max(cs[0],cs[1])));
 ++it;

 if((it>ntim+1)&&(ntim!=0))
   std::cout << "!!! WARNING! The number of simulation time steps exceed user prediction !!!"
	     << std::endl;
}

/* -------------------------------------------------------------------------- */
void SpectralModel::printSelfLoad(Real load, Real psi, Real phi) {

  out_summary << "/* -------------------------------------------------------------------------- */ " 
	      << std::endl
	      << " LOADING CONDITIONS" << std::endl
	      << "* Loading: " << load << std::endl
	      << "* Psi angle: " << psi << std::endl			      
	      << "* Phi angle: " << phi << std::endl
	      << std::endl;

  out_parameters << "tau_0 " << load << std::endl
		 << "psi " << psi << std::endl
		 << "phi " << phi << std::endl;
}

/* -------------------------------------------------------------------------- */
void SpectralModel::printSelf() {
  
  Real X1;
  if(interface_dim==1){X1=0;}
  else{X1=X[1];}

  out_summary << "/* -------------------------------------------------------------------------- */ "
  << std::endl
  << " MODEL VARIABLES " << std::endl
  << "* Number of elements x: " << n_ele[0] << std::endl
  << "* Number of elements z: " << n_ele[1] << std::endl
  << "* Number of time steps: " << ntim << std::endl
  << "* Stable time step parameter (beta) " << beta << std::endl
  << "* Domain size X: " << X[0] << std::endl
  << "* Domain size Z: " << X1 << std::endl
  << "* Young modulus of top material: " << 2*mu[0]*(1+nu[0]) << std::endl
  << "* Young modulus of bottom material: " << 2*mu[1]*(1+nu[1]) << std::endl
  << "* Poisson ratio of top material: " << nu[0] << std::endl
  << "* Poisson ratio of bottom material: " << nu[1] << std::endl
  << "* Shear wave speed ratio: " << ksi << std::endl
  << std::endl;	

  out_parameters << "nb_ele_x " << n_ele[0] << std::endl
		 << "nb_ele_z " << n_ele[1] << std::endl
		 << "nb_t_step "<< ntim << std::endl
		 << "beta " << beta << std::endl
		 << "dom_size_x " << X[0] << std::endl
		 << "dom_size_z " << X1 << std::endl
		 << "E_top " << 2*mu[0]*(1+nu[0]) << std::endl
		 << "E_bot " << 2*mu[1]*(1+nu[1]) << std::endl
		 << "nu_top "<< nu[0] << std::endl
		 << "nu_bot "<< nu[1] << std::endl
		 << "cs_top " << cs[0] << std::endl
		 << "cs_bot " << cs[1] << std::endl;
}
