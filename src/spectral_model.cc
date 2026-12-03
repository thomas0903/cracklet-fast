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
#include "point_threads_internal.hh"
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
/* -------------------------------------------------------------------------- */
namespace {

/* Which stages of the time step run on threads: docs/design/threading.md.

   The loops over the interface points of this file use point_loop_threshold,
   which CohesiveLaw uses too: with that law, either every point loop of the
   step runs on threads or none does, and each thread finds in its cache the
   points it wrote in the loop before
   (docs/design/threading.md#one-rule-for-the-point-loops).
   CohesiveLawViscoelastic and RateAndStateLaw have thresholds of their own.

   The transforms of the two sides run side by side, one on each of two
   threads, from 4096 points. On four threads or more, when idle threads
   sleep, they also need 512 points per thread, as the point loops do
   (docs/design/threading.md#thresholds). From 4096 points, running them side
   by side takes time off the step already on two threads
   (docs/design/threading.md#measured-transforms-and-serial-loops). */
using cRacklet::ThreadThreshold;
using cRacklet::internal::pointBlockOfThisThread;
using cRacklet::internal::useThreads;

// Threshold of every loop over the interface points in this file
constexpr ThreadThreshold points_threshold = cRacklet::point_loop_threshold;
// The transforms of both sides at the same time, one on each of two threads
constexpr ThreadThreshold transforms_threshold = {4096, 4096, 512};
// Work of assembleTractionSpectrum per mode and side, about 50 floating-point
// operations. computeStress compares the work of the traction spectra with
// the work threshold of the convolution engine (in multiply-adds) to decide
// whether they run on threads.
constexpr Idx traction_work_per_mode = 50;

// True when the FFTs of the top and bottom profiles (n_points points each)
// should run at the same time, one on each of two threads. Only when each
// side's transform runs on one thread (getFFTThreads() == 1): a transform that
// splits its blocks over the threads would get one thread inside a parallel
// region.
bool transformSidesConcurrently(const CrackProfile & top, const CrackProfile & bot,
                                UInt n_points) {
  return top.getFFTThreads() == 1 && bot.getFFTThreads() == 1 &&
    useThreads(n_points, transforms_threshold);
}

// Run body(begin, end) on the block of points of each thread of a new
// parallel region if useThreads(n_points, threshold), else on all the points
template <class Body>
void forEachPointBlock(UInt n_points, ThreadThreshold threshold, Body body) {
  if (useThreads(n_points, threshold)) {
#pragma omp parallel
    {
      UInt begin, end;
      pointBlockOfThisThread(n_points, begin, end);
      body(begin, end);
    }
  }
  else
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

  // Each interface point is independent of the others.
  for (UInt p = begin; p < end; ++p) {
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

// Name of the file of the pre-computed kernel H11, H22 or K12 of a half-space
// of Poisson ratio nu: nu_.35_h11.dat for nu = 0.35. The bottom side of a
// model with two different materials reads the files with a "b" before the
// extension (nu_.35_h11b.dat), as upstream.
std::string kernelFileName(Real nu, ModalConvolutionEngine::Kernel kernel, UInt side,
                           bool same_materials) {

  const char * kernel_name = (kernel == ModalConvolutionEngine::_h11) ? "h11"
    : (kernel == ModalConvolutionEngine::_h22) ? "h22" : "k12";
  // Hundredths of nu. The +1 keeps a ratio that roundoff put just below a
  // hundredth on that hundredth: 0.3499999999 gives 349 thousandths, still 35.
  UInt nu_digits = (UInt)(nu*1000);
  nu_digits = 0.1*(nu_digits+1);

  std::ostringstream name;
  name << "nu_." << nu_digits << "_" << kernel_name;
  if (side == 1 && !same_materials)
    name << "b";
  name << ".dat";
  return name.str();
}

// Reads the kernel files of one side and checks that they are those of its
// Poisson ratio nu. If table is not null, gives it their kernels and H33.
void loadKernelFunctors(Real nu, UInt side, bool same_materials, PreintegratedKernels * table) {

  using Engine = ModalConvolutionEngine;
  for (Engine::Kernel kernel : {Engine::_h11, Engine::_h22, Engine::_h12}) {
    const std::string file_name = kernelFileName(nu, kernel, side, same_materials);
    auto functor = std::make_unique<ConvolutionManager::KernelFunctor>();
    const Real nu_of_file = functor->loadKernelFromFile(file_name);

    if (fabs(nu_of_file - nu) > 1e-4) {
      std::stringstream err;
      err << "WARNING !!! nu read from " << file_name
          << " is not consistent with the input parameters"
          << std::endl;
      cRacklet::error(err);
    }
    std::cout << "Convolution kernel correctly loaded from " << file_name << std::endl;
    if (table)
      table->setFunctor(kernel, std::move(functor));
  }
  if (table)
    table->setFunctor(Engine::_h33, std::make_unique<ConvolutionManager::H_33>());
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

  forEachPointBlock(n_points, points_threshold, [&](UInt begin, UInt end) {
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
    U_top = new Real[2*(total_nele_fft-1)*dim]();
    U_bot = new Real[2*(total_nele_fft-1)*dim]();
  }
  
  this->nb_kernels = 4;

  initConvolutionEngines(blank);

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
void SpectralModel::initConvolutionEngines(bool blank) {

  const UInt nb_modes = total_nele_fft-1;
  const bool same_materials = (nu[0] == nu[1]) && (mu[0] == mu[1]);
  // Modal number of a mode of wavenumber q on each side: q, then q/ksi
  const std::vector<Real> kside = {1, ksi};
  std::vector<Real> mod_numb[2];
  std::vector<UInt> history_lengths[2];
  std::shared_ptr<PreintegratedKernels> kernels[2];
  Idx size = 0; // memory in bytes

  // Direction of the wavevector of each mode (see ModalConvolutionEngine)
  cos_angle.assign(nb_modes, 1.);
  sin_angle.assign(nb_modes, 0.);
  if (interface_dim==2) {
    for (UInt m = 0; m < nb_modes; ++m) {
      cos_angle[m] = kk[m]/q00[m];
      sin_angle[m] = mm[m]/q00[m];
    }
  }

  for (UInt side = 0; side < 2; ++side) {
    mod_numb[side].resize(nb_modes);
    for (UInt m = 0; m < nb_modes; ++m) {
      mod_numb[side][m] = q00[m]/kside[side];
    }

    history_lengths[side] = ModalConvolutionEngine::historyLengths(t_cut[side], ntim, beta*dxmin,
                                                                    mod_numb[side]);

    // A homogeneous model has the same kernel rows on both sides: one table is enough
    bool same_kernels_as_top = (side == 1) && same_materials
      && (mod_numb[1] == mod_numb[0]) && (history_lengths[1] == history_lengths[0]);

    if (same_kernels_as_top)
      kernels[side] = kernels[0];
    else if (!blank)
      kernels[side] = std::make_shared<PreintegratedKernels>(beta*dxmin, mod_numb[side],
                                                             history_lengths[side], nb_kernels, 0);

    // Only a blank run prints the memory it would need
    if (blank) {
      if (!same_kernels_as_top)
        size += PreintegratedKernels::memoryInBytes(mod_numb[side], history_lengths[side],
                                                    nb_kernels, 0);
      size += ModalConvolutionEngine::memoryInBytes(history_lengths[side]);
    }

    // The kernel files of each side are read also when the table of the top
    // side is reused, and in a blank run (no table): the check of nu and the
    // lines printed stay those of upstream
    loadKernelFunctors(nu[side], side, same_materials,
                       same_kernels_as_top ? nullptr : kernels[side].get());

    // A bottom side with the kernels of the top side starts without an engine
    // of its own: while its displacements are the mirror image of those of
    // the top side, its convolutions are the mirror image of the top ones
    // (see fftOnDisplacements)
    if (!blank && !same_kernels_as_top) {
      ModalConvolutionEngine *& convolutions = (side == 0) ? convolutions_top : convolutions_bot;
      convolutions = new ModalConvolutionEngine(kernels[side], history_lengths[side],
                                                cos_angle, sin_angle);
    }
  }

  if(blank)
    std::cout << "Required memory size would be: " << size*1e-6 << " MB " << std::endl;
}

/* -------------------------------------------------------------------------- */
namespace {
// Restart file of the convolution history of one side (same name as upstream's
// SpectralConvolutionManager::restart)
std::string convolutionRestartFile(UInt side) {

  std::stringstream filename;
  filename << DataRegister::output_dir << DataRegister::restart_dir << "restart_U_" << side << ".cra";
  return filename.str();
}
} // namespace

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
  UInt step_bot = step_top;
  // A bottom history that is the mirror image of the top one needs no engine
  if (!convolutions_bot &&
      !convolutions_top->restartFileIsMirrorImage(convolutionRestartFile(1), nb_2d_modes, scaling_2d))
    createBottomEngine();
  if (convolutions_bot)
    step_bot = convolutions_bot->readRestart(convolutionRestartFile(1), nb_2d_modes, scaling_2d);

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
  if (convolutions_bot)
    convolutions_bot->writeRestart(convolutionRestartFile(1));
  else
    convolutions_top->writeRestart(convolutionRestartFile(1), true);
}

/* -------------------------------------------------------------------------- */
void SpectralModel::createBottomEngine() {

  // Same kernel table, history lengths and angles as the top engine (see
  // initConvolutionEngines)
  convolutions_bot = new ModalConvolutionEngine(convolutions_top->getKernels(),
                                                convolutions_top->getHistoryLengths(),
                                                cos_angle, sin_angle);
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
// nb_needed values. A longer vector is accepted, as upstream did: only its
// first nb_needed values are read.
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
  forEachPointBlock(total_n_ele, points_threshold, [&](UInt begin, UInt end) {
    for (UInt side = 0; side < 2; ++side) {
      for (UInt p = begin; p < end; ++p) {
        loads[side][p*dim+loading_direction] += increment;
      }
    }
  });
}


/* -------------------------------------------------------------------------- */
void SpectralModel::updateLoads(Real * loading_per_dim) {
    
  forEachPointBlock(total_n_ele, points_threshold, [&](UInt begin, UInt end) {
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
  forEachPointBlock(total_n_ele, points_threshold, [&](UInt begin, UInt end) {
    for (UInt side = 0; side < 2; ++side) {
      for (UInt k = begin*dim; k < end*dim; ++k) {
        loads[side][k] = loading[k];
      }
    }
  });
}

/* -------------------------------------------------------------------------- */
void SpectralModel::perturbLoadingFromVector(std::vector<Real> perturbation) {

  checkVectorSize("SpectralModel::perturbLoadingFromVector", perturbation,
		  total_n_ele*dim, "three components per element");
  forEachPointBlock(total_n_ele, points_threshold, [&](UInt begin, UInt end) {
    for (UInt side = 0; side < 2; ++side) {
      for (UInt k = begin*dim; k < end*dim; ++k) {
        loads[side][k] += perturbation[k];
      }
    }
  });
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

  // The jumps of a point only depend on the displacements of that point, so
  // each thread updates both for its block of points without waiting for
  // the others.
  forEachPointBlock(total_n_ele, points_threshold, [&](UInt begin, UInt end) {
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
  for (UInt k = 0; k < total_n_ele*dim; ++k) {
    displacements[side][k] = displ[k];
  }  
}

/* -------------------------------------------------------------------------- */
void SpectralModel::setVelocities(std::vector<Real> vel,UInt side) {
  
  checkVectorSize("SpectralModel::setVelocities", vel, total_n_ele*dim,
		  "three components per element");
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

  Real * const spectra[2] = {U_top, U_bot};
  if (transformSidesConcurrently(displacements[0], displacements[1], total_n_ele)) {
    // A full team, although only two threads work: GCC's OpenMP runtime ends
    // the threads that a smaller team leaves out and starts new ones for the
    // next full team, which slows down the convolution push after this loop
    // (docs/design/threading.md#measured-full-team).
#pragma omp parallel for schedule(static)
    for (UInt side = 0; side < 2; ++side)
      displacements[side].stridedFFT(spectra[side], dim);
  }
  else {
    for (UInt side = 0; side < 2; ++side)
      displacements[side].stridedFFT(spectra[side], dim);
  }
  // Without an engine of its own, the bottom side has received the mirror
  // image of every top spectrum so far (see ModalConvolutionEngine). The
  // first spectrum that is not gives it an engine holding the mirror image of
  // the top history, which computes what an engine of its own from the start
  // would have computed, and from then on the model has two engines, as when
  // the materials differ.
  using Engine = ModalConvolutionEngine;
  if (!convolutions_bot && !Engine::isMirrorImage(U_top, U_bot, total_nele_fft-1)) {
    createBottomEngine();
    // Before the first push a new engine already holds that (the cohesive
    // laws leave the mirror at the first push). Later, the run's memory
    // grows by the new engine at this step. After the first block of steps
    // the library says so, since a job sized for one engine, running for a
    // while already, would end here; a switch within the first block (the
    // viscoelastic law at the third push) comes while a job is still
    // starting, and its output stays that of upstream.
    if (convolutions_top->getNbPushes() > 0) {
      convolutions_bot->setToMirrorImageOf(*convolutions_top);
      if (convolutions_top->getNbPushes() > Engine::block_length)
        std::cerr << "The bottom side gets a convolution engine of its own at step " << it
                  << ": " << convolutions_bot->memoryInBytes()*1e-6 << " MB more" << std::endl;
    }
  }
  // Store the new spectra in the convolution histories of both sides
  if (convolutions_bot)
    ModalConvolutionEngine::push({convolutions_top, convolutions_bot}, {U_top, U_bot});
  else
    ModalConvolutionEngine::push({convolutions_top}, {U_top});
}

/* -------------------------------------------------------------------------- */
namespace {
// Product of a complex number by i and by -i
inline std::complex<Real> timesI(std::complex<Real> z) { return {-z.imag(), z.real()}; }
inline std::complex<Real> timesMinusI(std::complex<Real> z) { return {z.imag(), -z.real()}; }
} // namespace

/* -------------------------------------------------------------------------- */
template <UInt interface_dim, bool mirror_of_top>
void SpectralModel::assembleTractionSpectrum(Real * F_it, UInt side,
                                             UInt first_mode, UInt end_mode) {

  /* Traction spectrum, mode by mode. With sigma = +1 on top and -1 at the
     bottom, D = 2 - eta, U1, U2, U3 the current displacement spectrum and
     Cab(u) the convolution of the history of u with the kernel Hab (computed
     by ModalConvolutionEngine), a 2D interface (wavenumber q) gets

       F1 = mu*q * ( -sigma*C11(u1) + i*(C12(u2) + D*U2) )
       F2 = mu*q * ( -sigma*C22(u2) - i*(C12(u1) + D*U1) )
       F3 = mu*q * ( -sigma*C33(u3) )

     On a 3D interface, for a mode with wavevector (k, m), q = |(k, m)|,
     c = k/q and s = m/q, the in-plane displacement is split into its
     components along and across the wavevector,

       uL = c*u1 + s*u3,   uT = -s*u1 + c*u3,

     the 2D formula is applied to (uL, u2, uT) and the result is rotated back:

       FL = mu*q * ( -sigma*C11(uL) + i*(C12(u2) + D*U2) )
       FT = mu*q * ( -sigma*C33(uT) )
       F2 = mu*q * ( -sigma*C22(u2) - i*(C12(uL) + D*UL) )
       F1 = c*FL - s*FT
       F3 = s*FL + c*FT

     Expanding F1 and F3 gives the eight convolution products of the Cartesian
     formula (C11(u1), C11(u3), C33(u1), C33(u3), C12(u1), C12(u3), ...). The
     2D formula is the case c = 1, s = 0, written without the rotation.

     F_it is laid out as [component][mode][re|im] with the mean (mode 0) first. */

  using Engine = ModalConvolutionEngine;
  // With mirror_of_top, the bottom side has no engine and the mirror image of
  // the top history: its convolutions of uL and uT are the mirror image of
  // the top ones and those of u2 are the same (see ModalConvolutionEngine).
  // A template parameter, so that a model with two engines runs the code it
  // ran before this option existed.
  const Engine & convolutions = (side == 0 || mirror_of_top) ? *convolutions_top : *convolutions_bot;
  auto convolution = [&](UInt mode, Engine::Convolution which) {
    const std::complex<Real> value = convolutions.convolution(mode, which);
    if constexpr (mirror_of_top) {
      if (which != Engine::_h12_u2 && which != Engine::_h22_u2)
        return std::complex<Real>(Engine::mirroredAlongInterface(value.real()),
                                  Engine::mirroredAlongInterface(value.imag()));
    }
    return value;
  };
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
    const std::complex<Real> U2 = displacement(1, mode);
    std::complex<Real> UL = displacement(0, mode);
    if constexpr (interface_dim == 2)
      UL = cos_angle[mode]*UL + sin_angle[mode]*displacement(2, mode);

    const std::complex<Real> FL = mu_q * (-sigma*convolution(mode, Engine::_h11_uL)
                                          + timesI(convolution(mode, Engine::_h12_u2) + D*U2));
    const std::complex<Real> FT = mu_q * (-sigma*convolution(mode, Engine::_h33_uT));
    const std::complex<Real> F2 = mu_q * (-sigma*convolution(mode, Engine::_h22_u2)
                                          + timesMinusI(convolution(mode, Engine::_h12_uL) + D*UL));

    if constexpr (interface_dim == 2) {
      const Real c = cos_angle[mode];
      const Real s = sin_angle[mode];
      setTraction(0, mode, c*FL - s*FT);
      setTraction(2, mode, s*FL + c*FT);
    } else {
      setTraction(0, mode, FL);
      setTraction(2, mode, FT);
    }
    setTraction(1, mode, F2);
  }
}

/* -------------------------------------------------------------------------- */
SpectralModel::~SpectralModel(){

  // (displacements and stresses are empty until initModel)
  for (CrackProfile & displacement : displacements)
    displacement.finalizeFFT();
  for (CrackProfile & stress : stresses)
    stress.finalizeFFT();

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

  const Idx nb_modes = total_nele_fft-1;

  // Traction spectra of both sides for the modes [first_mode, end_mode). The
  // two sides are written into separate buffers (the input of each side's
  // backward FFT).
  // (the bottom side without an engine takes the mirror image of the top
  // convolutions, see fftOnDisplacements)
  const bool bottom_mirrors_top = (convolutions_bot == NULL);
  auto computeSpectra = [&](UInt first_mode, UInt end_mode) {
    for (UInt side = 0; side < 2; ++side) {
      Real * F_it = stresses[side].getSpectrum();
      const bool mirror_of_top = (side == 1) && bottom_mirrors_top;
      if (interface_dim==2 && !mirror_of_top)
        assembleTractionSpectrum<2, false>(F_it, side, first_mode, end_mode);
      else if (interface_dim==2)
        assembleTractionSpectrum<2, true>(F_it, side, first_mode, end_mode);
      else if (interface_dim==1 && !mirror_of_top)
        assembleTractionSpectrum<1, false>(F_it, side, first_mode, end_mode);
      else if (interface_dim==1)
        assembleTractionSpectrum<1, true>(F_it, side, first_mode, end_mode);
    }
  };

  // Each thread takes an equal share of the modes, so that every mode is
  // written by one thread only. Only for the parallel regions opened below:
  // called by one thread of a team of the caller, it would write that
  // thread's share of the modes and leave the others as the last backward
  // FFT left them.
  auto computeSpectraOfThisThread = [&]() {
    const Idx thread = cRacklet::internal::threadNumber();
    const Idx nb_threads = cRacklet::internal::teamSize();
    computeSpectra(nb_modes*thread/nb_threads, nb_modes*(thread+1)/nb_threads);
  };

  // Stress of one side in space, without the load
  auto transformSide = [&](UInt side) {
    Real * F_it = stresses[side].getSpectrum();

    for (UInt d = 0; d < dim; ++d) {
      for (UInt img = 0; img < 2; ++img) {
	*(F_it+d*(total_nele_fft*2)+img)=0.0;
      }
    }

    stresses[side].backwardFFT();
  };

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

  const bool parallel_points = useThreads(total_n_ele, points_threshold);
  // false below transforms_threshold (4096 points), on one thread, and when a
  // side's transform splits its blocks over the threads
  const bool sides_concurrently =
    transformSidesConcurrently(stresses[0], stresses[1], total_n_ele);

  if (sides_concurrently) {
    // The stage in one parallel region: the threads share the modes, the
    // sides' transforms run on two of them, and the threads share the points
    // if there are enough of them.
#pragma omp parallel
    {
      computeSpectraOfThisThread();
      // each transform reads the modes of all threads
#pragma omp barrier
#pragma omp for schedule(static)
      for (UInt side = 0; side < 2; ++side)
        transformSide(side);
      // (implicit barrier at the end of the for)
      if (parallel_points) {
        UInt begin, end;
        pointBlockOfThisThread(total_n_ele, begin, end);
        addLoadsOfPoints(begin, end);
      }
    }
    if (!parallel_points)
      addLoadsOfPoints(0, total_n_ele);
    return;
  }

  // Parallel loop over the modes if the spectra of the two sides are as much
  // work as a phase of the convolution engine that runs on threads
  const bool parallel_spectra =
    2*nb_modes*traction_work_per_mode >= ModalConvolutionEngine::parallel_work_threshold
    && cRacklet::internal::maxTeamSize() > 1;
  if (parallel_spectra) {
#pragma omp parallel
    computeSpectraOfThisThread();
  }
  else
    computeSpectra(0, nb_modes);

  // Called outside a parallel region, so that a transform that splits its
  // blocks over the threads gets them
  for (UInt side = 0; side < 2; ++side)
    transformSide(side);

  forEachPointBlock(total_n_ele, points_threshold, addLoadsOfPoints);
}

/* -------------------------------------------------------------------------- */
void SpectralModel::increaseTimeStep() {

 allocateJumpFields(*displ_jump);
 allocateJumpFields(*veloc_jump);
 forEachPointBlock(total_n_ele, points_threshold, [&](UInt begin, UInt end) {
   computeJumpFieldsOfPoints(*displ_jump, begin, end);
   computeJumpFieldsOfPoints(*veloc_jump, begin, end);
 });
 // The energy integrators stay serial: on threads they need one more
 // barrier, which costs more than they save when idle threads sleep
 // (docs/design/threading.md#measured-energy-integrators).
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
