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
/* -------------------------------------------------------------------------- */
namespace {

// Run body(begin, end) on the points [begin, end) of each block of points.
// The loops over the interface points are written for a block of points;
// here a single block holds all of them.
template <class Body>
void forEachPointBlock(UInt n_points, Body body) {
  body(0, n_points);
}

// Allocate the jump fields once, before any thread writes to them: the delta
// fields are registered in the DataRegister and may be viewed from Python,
// so their arrays have to stay where they are.
void allocateJumpFields(InterfaceFields & jumps) {

  const UInt n_values = jumps.fields[0]->getValues().size();
  const UInt n_points = n_values/jumps.dim;

  if (jumps.fields_jump.size() != n_values || jumps.delta_fields[0].size() != n_points ||
      jumps.delta_fields[1].size() != n_points) {
    jumps.fields_jump = CrackProfile(jumps.fields[0]->shape(), n_values);
    jumps.delta_fields[0] = CrackProfile(jumps.fields[0]->shape(), n_points);
    jumps.delta_fields[1] = CrackProfile(jumps.fields[0]->shape(), n_points);
  }
}

// Jump fields of the points [begin, end) (allocated by allocateJumpFields)
void computeJumpFieldsOfPoints(InterfaceFields & jumps, UInt begin, UInt end) {

  const UInt dim = jumps.dim;
  const Real * top = jumps.fields[0]->getValues().data();
  const Real * bot = jumps.fields[1]->getValues().data();
  Real * jump = jumps.fields_jump.getValues().data();
  Real * shear_jump = jumps.delta_fields[0].getValues().data();
  Real * normal_jump = jumps.delta_fields[1].getValues().data();

  for (UInt p = begin; p < end; ++p) {
    for (UInt d = 0; d < dim; ++d) {
      jump[p*dim+d] = top[p*dim+d] - bot[p*dim+d];
    }
    // Separate statements keep the rounding of the CrackProfile operators:
    // clang fuses a*b+c into a multiply-add only within one expression.
    const Real jump_x_squared = jump[p*dim]*jump[p*dim];
    const Real jump_z_squared = jump[p*dim+2]*jump[p*dim+2];
    shear_jump[p] = std::sqrt(jump_x_squared + jump_z_squared);
    normal_jump[p] = jump[p*dim+1];
  }
}

} // namespace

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

  allocateJumpFields(*this);
  const UInt n_points = fields[0]->getValues().size()/dim;

  forEachPointBlock(n_points, [&](UInt begin, UInt end) {
    computeJumpFieldsOfPoints(*this, begin, end);
  });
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
    h11u1 = new Real[2*(total_nele_fft-1)];
    h22u2 = new Real[2*(total_nele_fft-1)];
    h33u3 = new Real[2*(total_nele_fft-1)];
    h12u1 = new Real[2*(total_nele_fft-1)];
    h12u2 = new Real[2*(total_nele_fft-1)];

    U_top = new Real[2*(total_nele_fft-1)*dim]();
    U_bot = new Real[2*(total_nele_fft-1)*dim]();
  }
  else
    h11u1 = NULL;
  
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
  std::vector<Real> mod_numb;
  Real nu_f;

  SpectralConvolutionManager ** convo_manager;
  Idx size = 0;
 
  for (UInt side = 0; side < 2; ++side) {
    mod_numb.resize(total_nele_fft-1);
    
    for (UInt m = 0; m < total_nele_fft-1; ++m) {
      mod_numb[m] = q00[m]/kside[side];
    }

    if (side==0)
      convo_manager = &convo_manager_top;
    else
      convo_manager = &convo_manager_bot;

    (*convo_manager) = new SpectralConvolutionManager(beta*dxmin, mod_numb, dim, nb_kernels);
    size += (*convo_manager)->init(t_cut[side],ntim,blank);

    for (UInt i = 0; i < (nb_kernels-1); ++i) {
      
      // A new stream for each name: one rewound with seekp kept the end of a
      // longer name written before
      std::stringstream nuk;
      nu_int = (UInt)(nu[side]*1000);
      nu_int = 0.1*(nu_int+1);
      nuk << nu_int;
      name2 = nuk.str();
      std::string f90file = name1+name2+name3[2*i+side];
      nu_f = (*convo_manager)->loadKernel(f90file,i);
      
      if (fabs(nu_f - nu[side]) > 1e-4) { 
	std::stringstream err;
	err << "WARNING !!! nu read from " << f90file
	    << " is not consistent with the input parameters"
	    << std::endl;
	cRacklet::error(err);
      }
      std::cout << "Convolution kernel correctly loaded from " << f90file << std::endl;
    }
    ConvolutionManager::KernelFunctor ** funct = (*convo_manager)->getKernelFunctor(3);
    (*funct) = new ConvolutionManager::H_33();
  }
  
  if(blank)
    std::cout << "Required memory size would be: " << size*sizeof(Real)*1e-6 << " MB " << std::endl;
}

/* -------------------------------------------------------------------------- */
void SpectralModel::restartModel(bool from_2dto3d) {

  std::vector<UInt> nfft;
  UInt nx;
  
  if(from_2dto3d) {
    nfft = nele_fft;
    nx = n_ele[0];
  } else {
    nfft = {0,0};
    nx = 0;
  } 
  
  this->restart(false,nx);

  if(interface_law)
    interface_law->restart(false,nx);
  
  UInt step_top = convo_manager_top->restart(0,false,nfft);
  UInt step_bot = convo_manager_bot->restart(1,false,nfft);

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
  
  convo_manager_top->restart(0,true);
  convo_manager_bot->restart(1,true);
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
namespace {
// Stops with an error if the vector given to setter holds fewer than
// nb_needed values. A longer vector is accepted: only its first nb_needed
// values are read.
void checkVectorSize(const std::string & setter, const std::vector<Real> & values,
		     UInt nb_needed, const std::string & content) {
  if (values.size() >= nb_needed)
    return;
  std::stringstream err;
  err << setter << " needs a vector of at least " << nb_needed << " values ("
      << content << "), but got a vector of size " << values.size();
  cRacklet::error(err);
}
} // namespace

/* -------------------------------------------------------------------------- */
void SpectralModel::setLoadingShape(std::vector<Real> shape) {
  // updateLoads reads one value per element. Before initModel, which pads
  // loading_ratio with ones up to the number of elements, any size works.
  if (!loads.empty())
    checkVectorSize("SpectralModel::setLoadingShape", shape, total_n_ele,
		    "one per element");
  loading_ratio = shape;
}
/* -------------------------------------------------------------------------- */
void SpectralModel::incrementLoad(Real increment, UInt loading_direction) {
  
  // loads are stored as [(x+z*n_ele[0])*dim + direction]; walk them in memory order
  forEachPointBlock(total_n_ele, [&](UInt begin, UInt end) {
    for (UInt side = 0; side < 2; ++side) {
      for (UInt p = begin; p < end; ++p) {
        loads[side][p*dim+loading_direction] += increment;
      }
    }
  });
}


/* -------------------------------------------------------------------------- */
void SpectralModel::updateLoads(Real * loading_per_dim) {
    
  forEachPointBlock(total_n_ele, [&](UInt begin, UInt end) {
    for (UInt side = 0; side < 2; ++side) {
      for (UInt p = begin; p < end; ++p) {
        for (UInt j = 0; j < dim; ++j) {
          loads[side][p*dim+j] = *(loading_per_dim+j)*loading_ratio[p];
        }
      }
    }
  });
}

/* -------------------------------------------------------------------------- */
void SpectralModel::setLoadingFromVector(std::vector<Real> loading) {
    
  checkVectorSize("SpectralModel::setLoadingFromVector", loading, total_n_ele*dim,
		  "three components per element");
  for (UInt x = 0; x < n_ele[0]; ++x) {
    for (UInt z = 0; z < n_ele[1]; ++z) {
      for (UInt side = 0; side < 2; ++side) {
	for (UInt j = 0; j < dim; ++j) {
	  loads[side][(x*dim+j)+z*n_ele[0]*dim] = loading[(x*dim+j)+z*n_ele[0]*dim];
	}
      }
    }
  }
}

/* -------------------------------------------------------------------------- */
void SpectralModel::perturbLoadingFromVector(std::vector<Real> perturbation) {

  checkVectorSize("SpectralModel::perturbLoadingFromVector", perturbation,
		  total_n_ele*dim, "three components per element");
  for (UInt x = 0; x < n_ele[0]; ++x) {
    for (UInt z = 0; z < n_ele[1]; ++z) {
      for (UInt side = 0; side < 2; ++side) {
	for (UInt j = 0; j < dim; ++j) {
	  loads[side][(x*dim+j)+z*n_ele[0]*dim] += perturbation[(x*dim+j)+z*n_ele[0]*dim];
	}
      }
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

  allocateJumpFields(*displ_jump);

  // displacements and jumps of each block of points in one pass
  forEachPointBlock(total_n_ele, [&](UInt begin, UInt end) {
    for (UInt i = 0; i < 2; ++i) {
      Real * displ = displacements[i].getValues().data();
      const Real * veloc = velocities[i].getValues().data();
      for (UInt k = begin*dim; k < end*dim; ++k) {
        // separate statements, see computeJumpFieldsOfPoints
        const Real increment = veloc[k]*dt;
        displ[k] = displ[k] + increment;
      }
    }
    computeJumpFieldsOfPoints(*displ_jump, begin, end);
  });
}

/* -------------------------------------------------------------------------- */
void SpectralModel::setDisplacements(std::vector<Real> displ,UInt side) {
  
  checkVectorSize("SpectralModel::setDisplacements", displ, total_n_ele*dim,
		  "three components per element");
  for (UInt i = 0; i < n_ele[0]; ++i) {
    for (UInt j = 0; j < n_ele[1]; ++j) {
      for (UInt d = 0; d < dim; ++d) {
	displacements[side][(i+j*n_ele[0])*dim+d] = displ[(i+j*n_ele[0])*dim+d];
      }
    }
  }  
}

/* -------------------------------------------------------------------------- */
void SpectralModel::setVelocities(std::vector<Real> vel,UInt side) {
  
  checkVectorSize("SpectralModel::setVelocities", vel, total_n_ele*dim,
		  "three components per element");
  for (UInt i = 0; i < n_ele[0]; ++i) {
    for (UInt j = 0; j < n_ele[1]; ++j) {
      for (UInt d = 0; d < dim; ++d) {
	velocities[side][(i+j*n_ele[0])*dim+d] = vel[(i+j*n_ele[0])*dim+d];
      }
    }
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
  SpectralConvolutionManager * convo_manager;
  std::vector<Real> U_t(2*(total_nele_fft-1)*dim);
  for (UInt side = 0; side < 2; ++side){
    if (side==0) {
      it_U = U_top;
      convo_manager = convo_manager_top;}
    else {
      it_U = U_bot;
      convo_manager = convo_manager_bot;}
    displacements[side].stridedFFT(it_U, dim);
    convo_manager->storeFields(it_U);
  }
}

/* -------------------------------------------------------------------------- */
void SpectralModel::computeStress() {
  
  Real normalize = 1/(Real)total_n_ele; //manuel FFTW

  for (UInt side = 0; side < 2; ++side) {
   
    // The traction spectrum goes into the input of the side's backward FFT
    Real * F_it = stresses[side].getSpectrum();

    if (interface_dim==2)
      computeConvolutions<2>(F_it, side);
    else if (interface_dim==1)
      computeConvolutions<1>(F_it, side);

    for (UInt d = 0; d < dim; ++d) {
      for (UInt img = 0; img < 2; ++img) {
	*(F_it+d*(total_nele_fft*2)+img)=0.0;
      }
    }

    stresses[side].backwardFFT();
  }

  // normalization of the FFT and addition of the load in one pass
  auto addLoadsOfPoints = [&](UInt begin, UInt end) {
    for (UInt side = 0; side < 2; ++side) {
      Real * stress = stresses[side].getValues().data();
      const Real * load = loads[side].getValues().data();
      for (UInt k = begin*dim; k < end*dim; ++k) {
        // separate statements, see computeJumpFieldsOfPoints
        const Real dynamic_stress = stress[k]*normalize;
        stress[k] = dynamic_stress + load[k];
      }
    }
  };

  forEachPointBlock(total_n_ele, addLoadsOfPoints);
}

/* -------------------------------------------------------------------------- */
void SpectralModel::increaseTimeStep() {

 allocateJumpFields(*displ_jump);
 allocateJumpFields(*veloc_jump);
 forEachPointBlock(total_n_ele, [&](UInt begin, UInt end) {
   computeJumpFieldsOfPoints(*displ_jump, begin, end);
   computeJumpFieldsOfPoints(*veloc_jump, begin, end);
 });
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
