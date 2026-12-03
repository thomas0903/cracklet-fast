/**
 * @file   rate_and_state_law.hh
 * @author Fabian Barras <fabian.barras@epfl.ch>
 * @author Thibault Roch <thibault.roch@epfl.ch>
 * @date   Fri Feb 24 16:41:05 2017
 *
 * @brief  Class describing a rate and state friction law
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
#ifndef __RATE_AND_STATE_LAW__
#define __RATE_AND_STATE_LAW__
/* -------------------------------------------------------------------------- */
#include "cRacklet_common.hh"
#include "interface_law.hh"
#include "point_threads.hh"
#include "crack_profile.hh"
#include <vector>
#include <math.h>
/* -------------------------------------------------------------------------- */
/**
 * @class  RateAndStateLaw rate_and_state_law.hh
 *
 * Class describing a rate and state friction law
 *
*/
class RateAndStateLaw : public InterfaceLaw {

  #include "rate_and_state_formulations.hh"
  
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:  
  /// Default constructor
  RateAndStateLaw()
    
    :InterfaceLaw() {

    UInt total_n_ele = n_ele[0]*n_ele[1];
   
    phi.resize(total_n_ele,0.0);
    cf.resize(total_n_ele,0.0);
    fric_strength.resize(total_n_ele);

    D.resize(total_n_ele);
    f_0.resize(total_n_ele);
    a.resize(total_n_ele);
    b.resize(total_n_ele);
    v_star.resize(total_n_ele);
    phi_star.resize(total_n_ele);
   
    this->registerData(_state_variable, &(phi));
    this->registerData(_friction_coefficient, &(cf));
    this->registerData(_frictional_strength, &fric_strength);
    this->registerData(_rands_D, &D);
    this->registerData(_rands_f_0, &f_0);
    this->registerData(_rands_a, &a);
    this->registerData(_rands_b, &b);
    this->registerData(_rands_v_star, &v_star);
    this->registerData(_rands_phi_star, &phi_star);
    
    sigma_0 = DataRegister::getParameter<Real>("sigma_0");

    shear_velo_jump = datas[_shear_velocity_jumps];
    dot_u_top = datas[_top_velocities];
    dot_u_bot = datas[_bottom_velocities];
    stresses = datas[_top_dynamic_stress];
    intfc_trac = datas[_interface_tractions];
    
    Real mu_top = this->getParameter<Real>("shear modulus top");
    Real mu_bot = this->getParameter<Real>("shear modulus bottom");
    Real cs_top = this->getParameter<Real>("shear wave speed top");
    Real cs_bot = this->getParameter<Real>("shear wave speed bottom");
    Real beta = this->getParameter<Real>("beta");
    Real dxmin = this->getParameter<Real>("delta min");
    
    if ((mu_top==mu_bot)&&(cs_top==cs_bot)) {
      c_s = cs_top;
      accoust = mu_top/c_s;
    }
    else
      cRacklet::error("Rate and state law is only implemented for homogeneous elastic properties");
    
    delta_t = beta*dxmin/c_s;
    V_0.resize(2*total_n_ele,0.);
  };

  /// Default destructor
  virtual ~RateAndStateLaw();
  
  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:
  
  /** Init the state evolution law
   */
  void initStateEvolution();
  /** Init Regularized state evolution
   */
  void initRegularizedStateEvolution(Real v0);
  /** Init the slip state evolution law
   */
  void initSlipStateEvolution();
    /** Init state evolution using phi (log(v0*theta/Dc)) instead of theta
   */
  void initExpStateEvolution(Real v0);
  /** Init state evolution using the hybrid formulation: aging-law update in
      theta when healing is slow (v*theta/D < 1), positivity-preserving
      exponential update otherwise
   */
  void initHybridStateEvolution();
  /** Init a given R&S formulation and state evolution
      standard rate and state formulation */
  void initStandardFormulation();
  /** Init formulation with a unique velocity-weakening branch
   */
  void initVelocityWeakeningFormulation();
  /** Init rate and state formulation with a regularized stick-to-slip transition
   */
  void initRegularizedFormulation(Real v0);
  /** Init rate and state formulation with a regularized stick-to-slip transition and weakening behavior at high velocities
   */
  void initRegularizedWeakeningFormulation(Real v0);
  /** Define the velocity prediction for each component (used before searching the initial steady state)
      @param v_0_pred : predictor of the velocity
   */ 
  void setVelocityPredictor(std::vector<Real> v_0_pred);
  /** Set the initial steady state velocity, if know a priori, for example in case of a restart. 
      @param v_0 : its two shear components (x, z), the same for every element
   */
  void setV0(std::vector<Real> v_0);
  /** Save the initial V0 profile
   */
  void saveV0();
  /** Initialize interface fields
   */
  void initInterfaceConditions();
  /** Compute the interface conditions but do not update them! (Used in pseudo-velocity driven systems).
      Uses the same per-element internal time-step refinement as updateInterfaceConditions().
   */
  std::vector<Real> computeNextAverageVelocity();
  /** Update the strength of the material in function of the opening profile
   */
  void updateInterfaceConditions();
  /** perturbe the state variable by adding \f$ \epsilon sin\left(2\pi k \frac{x}{X}\right) \f$
      @param epsilon : perturbation amplitude
      @param k : perturbation spatial frequency
   */
  void perturbState(Real epsilon, Real k);
  /** perturbe the state variable by adding a vector to it
      @param perturbation : perturbation vector
   */
  void perturbState(std::vector<Real> perturbation);
  /** set the state variable such that frictional strengths equate current interface tractions (if possible)
   */
  void setStableState();
  /** perturbe the velocity adding a vector to it
      @param perturbation : perturbation vector
      @param dir : direction of the perturbation (_x or _z)
   */
  void perturbVelocity(std::vector<Real> perturbation,UInt dir);
  /** insert a perturbation in the velocity field and compute the state variable such that the interface is in equilibrium
   */
  void insertPerturbationPatch(std::vector<UInt> patch_limits, Real new_rate);
  /** insert gaussian perturbation in the velocity field 
   */
  void insertGaussianPerturbation(Real std_dev, Real amplitude);
  /** insert circular gaussian perturbation in the velocity field 
   */
  void insertCircularGaussianPerturbation(std::vector<Real> std_devs, Real amplitude, std::vector<Real> rel_locs);
  /** insert circular gaussian perturbation in the state field 
   */
  void insertCircularGaussianPerturbationState(std::vector<Real> std_devs, Real amplitude, std::vector<Real> rel_locs);
  /** insert a skewed perturbation in the velocity field. The maximum of the perturbation is givenby the amplitude
   */
  void insertSkewedPerturbation(Real std_dev, Real amplitude, Real alpha, Real rel_loc = 0.5);
  /** insert a skewed perturbation in the velocity field. The maximum of the perturbation is givenby the amplitude
   */
  void insertSkewedPerturbation(std::vector<Real> std_dev, std::vector<Real> amplitude, std::vector<Real> alpha, std::vector<Real> rel_loc);
  /** insert gaussian noise in the state field
   */
  void addGaussianNoiseToStateField(Real std_dev);
  /** insert perturbation from a given file to the state field
   */
  void insertPerturbationFromFile(std::string input_file);
  /** Method used in restart framework
   */
  void restart(bool pausing=false, UInt nele_2d=0);

  /** Scale the radiation damping by a factor!
   */
  void scaleRadiationDamping(Real factor){accoust=accoust*factor;};
  /** Disable the radiation damping term!
   */
  void disableRadiationDamping(){scaleRadiationDamping(0);};
  
protected:
  /** When the element loops run on several threads: on a team of four
      threads or more from min_elements_for_threads elements on, on a team of
      two or three threads from min_elements_for_small_teams elements on.

      An element costs about 100 ns (Newton iterations), ten times a point of
      a cohesive law, so the threads pay off on much smaller interfaces.
      Measured on a 16-core x86-64 machine (EPYC Milan, GCC 13.3, default
      OMP_WAIT_POLICY), 3D rate and state interface, median over 200 time
      steps of computeInterfaceFields inside the steps, serial against
      threaded at the same team size, in ms:

        elements  2 threads     3 threads     4 threads     16 threads
        256       0.036/0.035   0.035/0.028   0.037/0.023   0.040/0.020
        1024      0.125/0.104   0.132/0.078   0.118/0.065   0.134/0.045
        4096      0.411/0.282   0.413/0.226   0.422/0.191   0.424/0.121
        16384     1.590/0.986   1.606/0.758   1.594/0.757   1.594/0.445

      Threads won at every size; a team of two or three threads waits for
      1024 elements, four times the smallest interface where it won, to stay
      clear of a loss: with a small team, how much threads gain depends on
      where the operating system puts them, and a cohesive law measured the
      same way lost up to 50% in some runs.

      When idle threads sleep (OMP_WAIT_POLICY=passive, see point_threads.hh)
      a team of four threads or more also needs 64 elements per thread. Solve
      time of the rate_state_2d benchmark case (256 elements, 20001 steps,
      median of three runs) with the elements serial / on threads, in s:
      4 threads 3.58 / 3.18, 8 threads 2.75 / 3.55, 16 threads 2.75 / 5.32. */
  static constexpr UInt min_elements_for_threads = 256;
  static constexpr UInt min_elements_for_small_teams = 1024;
  static constexpr cRacklet::ThreadThreshold element_loop_threshold = {
      min_elements_for_small_teams, min_elements_for_threads, 64};

private:
  /** initialize interface at an homogeneous the steady-state sliding conditions */ 
  void computeSteadyStateSliding();
  /** magnitude of the shear part of the top dynamic stress at element i */
  inline Real shearStressMagnitude(UInt i) const;
  /** Loop invariants of the Newton iterations, computed once per time step
      and passed by value, so that they stay in registers */
  struct NewtonConstants {
    Real impedance_jacobian; // radiation damping part of the jacobian
    Real two_sigma_0;
  };
  /** Outcome of the update of one element over one time step */
  enum class ElementUpdate { converged, negative_state, solver_failure };
  /** Update element i over a time step split into nb_t_stp internal sub-steps,
      starting from phi[i]. If it converges, write the velocities, the
      traction, cf and the frictional strength of element i and its new state
      variable into phi_after_step[i]. Only the fields of element i are read
      and written, so different elements can be updated at the same time.
      A non-positive state variable stops the update and returns
      negative_state, with that state and the slip rate in failed_state and
      failed_slip_rate. A solver failure raises cRacklet::error if report is
      true and returns solver_failure silently otherwise. report is a template
      parameter so that the silent version, used in the parallel loop, holds
      none of the code that builds error messages, and the definition is
      inline so that the compiler puts it into the loop: an element costs
      about 100 ns, and a call per element made one thread slower than the
      former serial loop. */
  template <bool report>
  ElementUpdate updateElement(UInt i, UInt nb_t_stp, Real sub_delta_t,
                              NewtonConstants newton,
                              long double & failed_state, Real & failed_slip_rate);
  /** Slip rate of element i at the end of the next time step, refining the
      internal time step of this element alone until its state variable stays
      positive (used by computeNextAverageVelocity). If report is true, warn
      about each refinement and raise cRacklet::error on a solver failure. If
      report is false, stop at the first refinement or failure, set
      needs_report and return 0. */
  template <bool report>
  Real computeNextSlipRate(UInt i, NewtonConstants newton, bool & needs_report);


  /* ------------------------------------------------------------------------ */
  /* Accessors                                                                */
  /* ------------------------------------------------------------------------ */

public:

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
private:
   // Rate and state parameters
  std::vector<Real> D;
  std::vector<Real> f_0;
  std::vector<Real> a;
  std::vector<Real> b;
  std::vector<Real> v_star;
  std::vector<Real> phi_star;
  // State variable
  std::vector<Real> phi;
  // Friction coefficient
  std::vector<Real> cf;
  // Absract object respresenting the associated time evolution of the state variable
  std::shared_ptr<StateEvolution> state_evol;
  // Abstract object representing the associated rate and state formulation
  std::shared_ptr<RandSFormulation> formulation;
  // Frictional strengh
  std::vector<Real> fric_strength;
  // Vector of the initial steady-state sliding velocity
  std::vector<Real> V_0;
  // State variable at the end of the time step being computed by
  // updateInterfaceConditions, copied into phi once every element succeeded
  std::vector<Real> phi_after_step;
  
  CrackProfile * shear_velo_jump;
  CrackProfile * dot_u_top;
  CrackProfile * dot_u_bot;
  CrackProfile * stresses;
  CrackProfile * intfc_trac;
  
  Real sigma_0;
  Real c_s;
  Real accoust;
  Real delta_t;
};


/* -------------------------------------------------------------------------- */
/* inline functions                                                           */
/* -------------------------------------------------------------------------- */

inline RateAndStateLaw::~RateAndStateLaw(){
  }

/* -------------------------------------------------------------------------- */
inline Real RateAndStateLaw::shearStressMagnitude(UInt i) const {
  Real tau_x = (*stresses)[i * 3 + 0];
  Real tau_z = (*stresses)[i * 3 + 2];
  // Separate statements, as in the former field-wise computation. Clang only
  // contracts within one expression, so it keeps the two roundings. GCC may
  // still fuse a product and the sum on targets with FMA (not baseline
  // x86-64); the result then differs from upstream at roundoff level.
  Real tau_x_squared = tau_x * tau_x;
  Real tau_z_squared = tau_z * tau_z;
  return sqrt(tau_x_squared + tau_z_squared);
}

#endif /* __RATE_AND_STATE_LAW__ */
