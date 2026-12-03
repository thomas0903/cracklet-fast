/**
 * @file   spectral_model.hh
 * @author Fabian Barras <fabian.barras@epfl.ch>
 * @author Thibault Roch <thibault.roch@epfl.ch>
 * @date   Fri Nov  9 19:10:51 2012
 *
 * @brief  Class performing the core operations of the spectral method
 *
 * @section LICENSE
 *
 * cRacklet - A spectral boundary integral method for interface fracture
 * simulation Copyright (©) 2012 - 2013 Fabian Barras 2014 EPFL (Ecole
 * Polytechnique Fédérale de Lausanne) Laboratory (LSMS - Laboratoire de
 * Simulation en Mécanique des Solides)
 *
 * cRacklet is the result of a collaboration between the Computational Solid
 * Mechanics Laboratory (LSMS) of Ecole Polytechnique Fédérale de Lausanne
 * (EPFL), Switzerland and the Department of Aerospace Engineering of the
 * University of Illinois at Urbana-Champaign, United States of America.
 *
 * cRacklet is free software: you can redistribute it and/or modify it under the
 * terms of the GNU General Public License as published by the Free Software
 * Foundation, either version 3 of the License, or (at your option) any later
 * version.
 *
 * cRacklet is distributed in the hope that it will be useful, but WITHOUT ANY
 * WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR
 * A PARTICULAR PURPOSE. See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along with
 * this program. If not, see <http://www.gnu.org/licenses/>.
 */
/* -------------------------------------------------------------------------- */
#ifndef __SPECTRAL_MODEL_H__
#define __SPECTRAL_MODEL_H__
/* -------------------------------------------------------------------------- */
#include "cRacklet_common.hh"
#include "cohesive_law.hh"
#include "contact_law.hh"
#include "crack_profile.hh"
#include "data_register.hh"
#include "interface_law.hh"
#include "rate_and_state_law.hh"
#include "spectral_convolution_manager.hh"
#include <complex>
#include <fstream>
#include <iostream>
#include <math.h>
#include <vector>
/* -------------------------------------------------------------------------- */
// Private to the library (src/modal_convolution_engine.hh)
class ModalConvolutionEngine;
/* -------------------------------------------------------------------------- */

// Structure used to compute field variation across the interface
struct InterfaceFields {

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
  InterfaceFields(const std::vector<CrackProfile> *in_fields, UInt dimension);
  InterfaceFields(const CrackProfile *in_fields_top,
                  const CrackProfile *in_fields_bot, UInt dimension);

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
  // Initialization of fields
  void init(const CrackProfile *in_fields_top,
            const CrackProfile *in_fields_bot, UInt dimension);
  // Compute delta_fields from fields values
  void computeJumpFields();

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
  // Interface fields[0] = top, fields[1] = bot
  std::vector<const CrackProfile *> fields;
  // Field jump through interface {spatial coordinates}
  CrackProfile fields_jump;
  // Field jump through interface {shear, normal}
  std::vector<CrackProfile> delta_fields;
  // Dimension
  UInt dim;
};

/**
 * @class  SpectralModel spectral_model.hh
 *
 * This class is the core of cRacklet and contains the methods processing the
 * different steps required to solve the elastodynamic response of the two
 * semi-infinite half space.
 *
 */
class SpectralModel : public DataRegister {
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:
  /// Default Constructor
  SpectralModel();
  /** Constructor for 2D interface, same material on top and bottom
      @param nele_x : (Int) Number of discretization points
      @param nb_time_steps : (Int) Number of time steps
      @param dom_size_x : (Real) Size of the interface
      @param nu : (Real) Poisson ratio of the bulk
      @param E : (Real) Young Modulus of the bulk
      @param cs : (Real) Shear wave speed of the bulk material
      @param tcut : (Int) cut-off of the material kernels
      @param simulation_summary : (string) text summarizing the simulation
      @param output_dir : (string) Output directory. By default, its the
     executable directory
  */
  SpectralModel(UInt nele_x, UInt nb_time_steps, Real dom_size_x, Real nu,
                Real E, Real cs, UInt tcut,
                const std::string &simulation_summary,
                const std::string output_dir = "./");
  /** Constructor for 2D interface, bi-material interface
      @param nele_x : (Int) Number of discretization points
      @param nb_time_steps : (Int) Number of time steps
      @param dom_size_x : (Real) Size of the interface
      @param nu_top : (Real) Poisson ratio of the bulk material on top
      @param nu_bot : (Real) Poisson ratio of the bulk material on bottom
      @param E_top : (Real) Young Modulus of the bulk material on top
      @param E_bot : (Real) Young Modulus of the bulk material on bottom
      @param cs_top : (Real) Shear wave speed of the bulk material material on
     top
      @param cs_bot : (Real) Shear wave speed of the bulk material material on
     bottom
      @param tcut_top : (Int) cut-off of the kernels for the  material on top
      @param tcut_bot : (Int) cut-off of the kernels for the  material on bottom
      @param simulation_summary : (string) text summarizing the simulation
      @param output_dir : (string) Output directory. By default, its the
     executable directory
  */
  SpectralModel(UInt nele_x, UInt nb_time_steps, Real dom_size_x, Real nu_top,
                Real nu_bot, Real E_top, Real E_bot, Real cs_top, Real cs_bot,
                UInt tcut_top, UInt tcut_bot,
                const std::string &simulation_summary,
                const std::string output_dir = "./");
  /** Constructor for 3D interface, same material on top and bottom
      @param nele : (array<Int>) Number of discretization points in the x and y
     direction
      @param nb_time_steps : (Int) Number of time steps
      @param dom_size : (array<Real>) Size of the interface in x and y direction
      @param nu : (Real) Poisson ratio of the bulk
      @param E : (Real) Young Modulus of the bulk
      @param cs : (Real) Shear wave speed of the bulk material
      @param tcut : (Int) cut-off of the material kernels
      @param simulation_summary : (string) text summarizing the simulation
      @param output_dir : (string) Output directory. By default, its the
     executable directory
  */
  SpectralModel(std::vector<UInt> nele, UInt nb_time_steps,
                std::vector<Real> dom_size, Real nu, Real E, Real cs, UInt tcut,
                const std::string &simulation_summary,
                const std::string output_dir = "./");
  /** Constructor for 2D interface, bi-material interface
      @param nele : (array<Int>) Number of discretization points in the x and y
     direction
      @param nb_time_steps : (Int) Number of time steps
      @param dom_size : (array<Real>) Size of the interface in x and y direction
      @param nu_top : (Real) Poisson ratio of the bulk material on top
      @param nu_bot : (Real) Poisson ratio of the bulk material on bottom
      @param E_top : (Real) Young Modulus of the bulk material on top
      @param E_bot : (Real) Young Modulus of the bulk material on bottom
      @param cs_top : (Real) Shear wave speed of the bulk material material on
     top
      @param cs_bot : (Real) Shear wave speed of the bulk material material on
     bottom
      @param tcut_top : (Int) cut-off of the kernels for the  material on top
      @param tcut_bot : (Int) cut-off of the kernels for the  material on bottom
      @param simulation_summary : (string) text summarizing the simulation
      @param output_dir : (string) Output directory. By default, its the
     executable directory
  */
  SpectralModel(std::vector<UInt> nele, UInt nb_time_steps,
                std::vector<Real> dom_size, Real nu_top, Real nu_bot,
                Real E_top, Real E_bot, Real cs_top, Real cs_bot, UInt tcut_top,
                UInt tcut_bot, const std::string &simulation_summary,
                const std::string output_dir = "./");

  /// Default Destructor
  virtual ~SpectralModel();

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
private:
  // Store pointer of the model fields into the data register
  void registerModelFields();
  // Re-set beta parameters (the default value is set in cRacklet_common.hh)
  void resetStableTimeStep(Real new_beta);
  // Compute the modal numbers (i.e frequencies)
  template <UInt interface_dim> void initFrequency();
  // Create the convolution engines of the two sides: mode directions, history
  // lengths, kernel tables and kernel files. If blank is true, create no table
  // and no engine (the rest is done as in a normal run) and print the memory
  // they would need
  void initConvolutionEngines(bool blank);
  // Write the traction spectrum of one side for the modes [first_mode, end_mode)
  // from its convolution integrals and its current displacement spectrum.
  // mirror_of_top: the bottom side, which has no engine of its own and takes
  // the mirror image of the top convolutions (see fftOnDisplacements)
  template <UInt interface_dim, bool mirror_of_top>
  void assembleTractionSpectrum(Real *F_it, UInt side, UInt first_mode, UInt end_mode);
  // Create the engine of the bottom side, when it has the kernels of the top
  // side (see initConvolutionEngines), as an empty engine like the top one
  void createBottomEngine();

public:
  /** Initialization of the model. Specify a beta only to modify stable time
     step parameter
      @param beta : (Real) Pre-factor of the stable time step. Default value in
     cRacklet_commom.hh
      @param blank : (bool) Set to true to run a blank initialization predicting
     the memory requirement
  */
  void initModel(Real beta = 0.0, bool blank = false);
  /// Create restarting files enabling to continue the current simulation later
  void pauseModel();
  /** Restart a previous simulation from restarting file. Should be call after
     model initalization See ../tests/bima_fract/test_bima_fract_restart.cc for
     a practical example
      @param from_2dto3d : (bool) Set to true to restart from 2D to 3D
     simulation (see ../tests/bima_fract_3d/test_alu_homa3d_restart.cc)
  */
  void restartModel(bool from_2dto3d = false);
  // Set a sinusoidal load distribution
  void sinusoidalLoading(Real min);
  // Read a spatial loading from file
  void readSpatialLoadingFromFile(std::string loading_file);
  /** Definition of the loading case
      @param load_in : (Real) Norm of the loading vector
      @param psi : (Real) Angle of the loading with respect to the x axis
      @param phi : (Real) Angle of the loading with respect to the y axis
      @param write : (bool) By default is true. Save a file with the loading
  */
  void setLoadingCase(Real load_in, Real psi, Real phi, bool write = true);
  /** Set loading from vector, the vector should have a size 3*nb_el
      @param loading : (array<Real>) loading
  */
  void setLoadingFromVector(std::vector<Real> loading);
  /** Spatial enveloppe to modifiy the loading shape
      @param shape : (array<Real>) spatial profile of the loading
  */
  void perturbLoadingFromVector(std::vector<Real> perturbation);
  /** Spatially perturb the loading such that loading(dim,x,z) +=
     perturation(dim,x,z)
      @param shape : (array<Real>) spatial profile of the loading perturbation
  */
  void setLoadingShape(std::vector<Real> shape);
  // Increment uniformly the load in a given direction
  void incrementLoad(Real increment, UInt loading_direction);
  // Set loading case using a pre-computed loading file
  // Real setLoadingCase(std::string loading_file, Real psi, Real phi);
  /// Update loading case
  void updateLoads();
  // Update point-wise loading conidtions using an uniform constant value per
  // dimension
  void updateLoads(Real *loading_per_dim);
  // update loading case from pre-computed loading condition
  // UInt readUpdateLoads(Real start=0.0);
  /** Set the initial values of interface fields (strength,traction,velocities)
      using the interface conditions given in the associated InterfaceLaw
  */
  void initInterfaceFields();
  /// Launch the registered computers for current time step and increases time
  /// step number
  void increaseTimeStep();
  /// Update displacements with velocities
  void updateDisplacements();
  /// Set fields to a given value (for coupling)
  void setDisplacements(std::vector<Real> displ, UInt side);
  void setVelocities(std::vector<Real> vel, UInt side);
  /** Compute interface fields (strength,traction,velocities)
      using the interface conditions given in the associated InterfaceLaw
  */
  void computeInterfaceFields();
  /// Compute FFT on displacement fields
  void fftOnDisplacements();

  /// Compute stresses convolution terms by Backward FFT
  void computeStress();
  /** dump the load parameters to simulation summary file
      @param load : (Real) Norm of the loading vector
      @param psi : (Real) Angle of the loading with respect to the x axis
      @param phi : (Real) Angle of the loading with respect to the y axis
  */
  void printSelfLoad(Real load, Real psi, Real phi);
  /// dump the model parameters to simulation summary file
  void printSelf();

  /* ------------------------------------------------------------------------ */
  /* Accessors                                                                */
  /* ------------------------------------------------------------------------ */

  /// Return the current simulation time
  Real getTime() { return it * beta * dxmin / (std::max(cs[0], cs[1])); }
  /// Return the current simulation time step
  UInt getCurrentTimeStep() { return it; }
  /// Return stable time step ratio beta
  Real getBeta() { return beta; }
  /// Return minimum distance between discretization points
  Real getDxMin() { return dxmin; }
  /// Return wave speeds
  std::vector<Real> getShearWaveSpeeds() { return cs; }
  /// Return plane discretization
  std::vector<Real> getElementSize() { return dx; }
  /// Return the number of elements
  std::vector<UInt> getNbElements() { return n_ele; }
  /// Return the number of time steps
  Real getNbTimeSteps() { return ntim; }
  /// Return model dimension
  UInt getDim() { return dim; }
  /// Return uniform loading vector used to set average interface loading
  /// conditions (size=dim)
  std::vector<Real> &getUniformLoading() { return uniform_loading; }
  /// Return spatial variations of the loading conditions (size=total_n_ele)
  std::vector<Real> &getLoadingRatio() { return loading_ratio; }
  /// Get reference to the FractureLaw
  InterfaceLaw &getInterfaceLaw() { return *interface_law; }

  /* ------------------------------------------------------------------------ */
  /* Setters                                                                  */
  /* ------------------------------------------------------------------------ */

  /** Set reference to the FractureLaw
      @param itf_law : (shared pointer to InterfaceLaw)
   */
  void setInterfaceLaw(std::shared_ptr<InterfaceLaw> itf_law) {
    this->interface_law = itf_law;
  };

  //

public:
  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */

private:
  // Total number of elements (nex*nez)
  UInt total_n_ele;
  // Size of the domain
  std::vector<Real> X;
  // frequency
  std::vector<Real> q00;
  // frequency k
  std::vector<Real> kk;
  // frequency m
  std::vector<Real> mm;
  // Number of time steps
  UInt ntim;
  // Poisson ratios of top and bottom material
  std::vector<Real> nu;
  // Top and bottom wave speed
  std::vector<Real> cs;
  // Top and bottom shear modulus
  std::vector<Real> mu;
  // Top and bottom density
  std::vector<Real> rho;
  // Time cut for tob and bottom domains
  std::vector<UInt> t_cut;
  // Associated interface law describing the mechanics between the two
  // semi-infinite half spaces
  std::shared_ptr<InterfaceLaw> interface_law;
  // Dimension of interface
  UInt interface_dim;
  // Space step dx[0] = dx, dx[1] = dz (if 2d then dz is set to 0)
  std::vector<Real> dx;
  // Fundamental mode number
  std::vector<Real> q0;
  // number of spectral modes by direction for 3d nele_fft(nex, nez/2+1)
  std::vector<UInt> nele_fft;
  // total number of modes
  UInt total_nele_fft;
  // Displacements
  std::vector<CrackProfile> displacements;
  // Velocities
  std::vector<CrackProfile> velocities;
  // Displacement jumps along the interface
  InterfaceFields *displ_jump = NULL;
  // Velocity jumps along the interface
  InterfaceFields *veloc_jump = NULL;
  // Stresses
  std::vector<CrackProfile> stresses;
  // Loads
  std::vector<CrackProfile> loads;
  // Space-wise ratio of loading compare to global average conditions
  std::vector<Real> loading_ratio;
  // Tractions at the interface
  CrackProfile intfc_trac;
  // Uniform loading condition per dimension applied along the interface
  std::vector<Real> uniform_loading;
  // Objects computing the convolution integrals of the top and bottom
  // half-spaces. The bottom one is NULL while the bottom side uses the mirror
  // image of the top history (see fftOnDisplacements).
  ModalConvolutionEngine *convolutions_top = NULL;
  ModalConvolutionEngine *convolutions_bot = NULL;
  // The unit tests (tests/unit/test_spectral_model_mirror.cc) see through it
  // whether the bottom side has an engine, since nothing else shows it
  friend class SpectralModelTestAccess;
  // Cosine and sine of the angle between each mode's wavevector and the x axis
  // (k/q and m/q; 1 and 0 for a 2D interface)
  std::vector<Real> cos_angle;
  std::vector<Real> sin_angle;
  // Arrays allocated to store Fourier decomposition of the current
  // displacements field
  Real *U_top = NULL, *U_bot = NULL;
  // Number of convolution kernel per domain used by the model
  UInt nb_kernels;
  // Plan for the Fastest Fourier Transform in the West
  fftw_plan *plan;
};

#include "spectral_model_inline_impl.hh"

#endif /* __SPECTRAL_MODEL_H__ */
