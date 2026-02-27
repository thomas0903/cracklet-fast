/**
 * @file   rate_and_state_law.hh
 * @author Fabian Barras <fabian.barras@epfl.ch>
 * @author Thibault Roch <thibault.roch@epfl.ch>
 * @date   Fri Feb 24 16:41:05 2017
 *
 * @brief  Implementation of the RateAndStateLaw class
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
#include "rate_and_state_law.hh"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <math.h>
#include <random>
/* -------------------------------------------------------------------------- */
namespace {
  // Constants for updateInterfaceConditionsWhole() function
  // TODO : implement accessors/make cleaner implementation?
  constexpr Real NEWTON_STEP_FRACTION = 0.1;      // Damping factor for NR step
  constexpr UInt MAX_NEWTON_ITERATIONS = 100000;  // Convergence iteration limit
  constexpr UInt MAX_REFINEMENT_DEPTH = 8;        // Max time-step doublings (2^8)
  constexpr Real SHEAR_STRESS_TOLERANCE = 1e-14;  // Min shear stress
}
/* -------------------------------------------------------------------------- */
void RateAndStateLaw::initStateEvolution() {
  state_evol = std::make_shared<StateEvolution>();
}

/* -------------------------------------------------------------------------- */
void RateAndStateLaw::initRegularizedStateEvolution(Real v0) {
  state_evol = std::make_shared<RegularizedStateEvolution>(v0);
}

/* -------------------------------------------------------------------------- */
void RateAndStateLaw::initSlipStateEvolution() {
  state_evol = std::make_shared<SlipStateEvolution>();
}

/* -------------------------------------------------------------------------- */
void RateAndStateLaw::initExpStateEvolution(Real v0) {
  state_evol = std::make_shared<ExpStateEvolution>(v0);
}

/* -------------------------------------------------------------------------- */
void RateAndStateLaw::initHybridStateEvolution() {
  state_evol = std::make_shared<HybridStateEvolution>();
}
/* -------------------------------------------------------------------------- */
void RateAndStateLaw::initStandardFormulation() {
  formulation = std::make_shared<RandSFormulation>();
}

/* -------------------------------------------------------------------------- */
void RateAndStateLaw::initVelocityWeakeningFormulation() {
  formulation = std::make_shared<WeakeningRandSFormulation>();
}

/* -------------------------------------------------------------------------- */
void RateAndStateLaw::initRegularizedFormulation(Real v0) {
  formulation = std::make_shared<RegularizedRandSFormulation>(v0);
}

/* -------------------------------------------------------------------------- */
void RateAndStateLaw::initRegularizedWeakeningFormulation(Real v0) {
  formulation = std::make_shared<RegularizedWeakeningRandSFormulation>(v0);
}

/* -------------------------------------------------------------------------- */
void RateAndStateLaw::setVelocityPredictor(std::vector<Real> v_0_pred) {

  for (UInt h = 0; h < n_ele[0]; ++h) {
    for (UInt j = 0; j < n_ele[1]; ++j) {
      for (UInt dir = 0; dir < dim; ++dir) {
        UInt i = h + j * n_ele[0];
        (*dot_u_top)[i * dim + dir] = 0.5 * v_0_pred[dir];
        (*dot_u_bot)[i * dim + dir] = -0.5 * v_0_pred[dir];
      }
    }
  }
}
/* -------------------------------------------------------------------------- */
void RateAndStateLaw::setV0(std::vector<Real> v_0) {

  std::cout << "SETTING V0" << std::endl;

  for (UInt h = 0; h < n_ele[0]; ++h) {
    for (UInt j = 0; j < n_ele[1]; ++j) {
      for (UInt dir = 0; dir < dim; ++dir) {
        UInt i = h + j * n_ele[0];
        V_0[i * 2 + dir] = v_0[dir];
      }
    }
  }

  Real V_norm = sqrt(V_0[0] * V_0[0] + V_0[1] * V_0[1]);
  std::cout << "Steady-state initial velocity of the first element V=" << V_norm
            << std::endl;
  DataRegister::out_parameters << std::setprecision(15) << "V0 " << V_norm
                               << std::endl;

  saveV0();
}
/* -------------------------------------------------------------------------- */
void RateAndStateLaw::saveV0() {

  std::cout << "Saving V0 to a file" << std::endl;

  std::string output_v0 = output_dir + "v0_profile.cra";
  std::ofstream outFile(output_v0);
  for (std::vector<Real>::iterator it = V_0.begin(); it != V_0.end(); ++it) {
    outFile << *it << "\n";
  }
}
/* -------------------------------------------------------------------------- */
void RateAndStateLaw::initInterfaceConditions() { computeSteadyStateSliding(); }

/* -------------------------------------------------------------------------- */
void RateAndStateLaw::computeSteadyStateSliding() {

  UInt n_ele = D.size();

  CrackProfile tau_x = stresses->getStridedPart(3, 0);
  CrackProfile tau_z = stresses->getStridedPart(3, 2);

  CrackProfile shear_stress = tau_x * tau_x + tau_z * tau_z;
  shear_stress.squareRoot();

  for (UInt i = 0; i < n_ele; ++i) {

    Real stress = shear_stress[i];
    Real rate = (*shear_velo_jump)[i];
    Real converg = 1.0;
    Real delta_v = 0.0;
    Real delta_cf, K;
    Real n = 0;
    std::vector<Real> shear_ratio = {tau_x[i] / stress, tau_z[i] / stress};

    while ((!cRacklet::has_converged(converg))) {

      rate += delta_v;

      if (rate == 0.)
        phi[i] = 0.;
      else
        phi[i] = state_evol->getSteadyState(rate, D[i]);
      cf[i] = (*formulation)(rate, phi[i], a[i], b[i], D[i], f_0[i], v_star[i],
                             phi_star[i]);
      delta_cf = stress / sigma_0 - cf[i];
      K = formulation->getSteadyTangent(rate, phi[i], a[i], b[i], D[i], f_0[i],
                                        v_star[i], phi_star[i]);

      delta_v = delta_cf / K;
      if ((delta_v > 0))
        delta_v = std::min(std::abs(delta_v), 0.1 * std::abs(rate));
      else
        delta_v = -std::min(std::abs(delta_v), 0.1 * std::abs(rate));
      converg = delta_v / rate;
      n += 1;
    }

    for (UInt s = 0; s < 2; ++s) {
      (*dot_u_top)[i * 3 + 2 * s] = 0.;
      (*dot_u_bot)[i * 3 + 2 * s] = 0.;
      (*intfc_trac)[3 * i + 2 * s] = stress * shear_ratio[s];

      V_0[i * 2 + s] = rate * shear_ratio[s];
    }

    fric_strength[i] = sigma_0 * cf[i];
  }
  Real V_norm = sqrt(V_0[0] * V_0[0] + V_0[1] * V_0[1]);
  std::cout << "Steady-state initial velocity of the first element V=" << V_norm
            << " [m/s] with friction coefficient cf=" << cf[0] << std::endl;
  DataRegister::out_parameters << "V0 " << V_norm << std::endl;

  saveV0();
}

/* -------------------------------------------------------------------------- */
std::vector<Real> RateAndStateLaw::computeNextAverageVelocity() {

  std::vector<Real> av_vel;
  av_vel.resize(2);

  UInt n_ele = D.size();

  CrackProfile tau_x = stresses->getStridedPart(3, 0);
  CrackProfile tau_z = stresses->getStridedPart(3, 2);

  CrackProfile shear_stress = tau_x * tau_x + tau_z * tau_z;
  shear_stress.squareRoot();

  for (UInt i = 0; i < n_ele; ++i) {

    Real V0 =
        sqrt(V_0[i * 2 + 0] * V_0[i * 2 + 0] + V_0[i * 2 + 1] * V_0[i * 2 + 1]);

    Real delta_cf, K;
    Real gamma = 0.1;
    UInt nb_t_stp = 1;
    bool is_good = false;
    Real stress, rate;
    std::vector<Real> shear_ratio = {tau_x[i] / shear_stress[i],
                                     tau_z[i] / shear_stress[i]};

    while (!is_good) {

      stress = shear_stress[i];
      rate = (*shear_velo_jump)[i] + V0;
      Real new_phi = phi[i];

      for (UInt t = 0; t < nb_t_stp; ++t) {

        Real converg_v = 1.0;
        Real converg_cf = 1.0;
        Real delta_v = 0.0;
        UInt n = 0;

        while ((!cRacklet::has_converged(converg_v)) &&
               (!cRacklet::has_converged(converg_cf))) { //&&(is_good)) {

          rate += delta_v;

          cf[i] = (*formulation)(rate, new_phi, a[i], b[i], D[i], f_0[i],
                                 v_star[i], phi_star[i]);
          delta_cf =
              stress / sigma_0 - cf[i] - accoust * (rate - V0) / (2 * sigma_0);
          K = accoust / (2 * sigma_0) +
              formulation->getTangent(rate, new_phi, a[i], b[i], D[i], f_0[i],
                                      v_star[i], phi_star[i]);
          delta_v = delta_cf / K;
          if ((delta_v > 0))
            delta_v = std::min(std::abs(delta_v), gamma * std::abs(rate));
          else
            delta_v = -std::min(std::abs(delta_v), gamma * std::abs(rate));
          converg_v = delta_v / rate;
          converg_cf = delta_cf;
          n += 1;
        }
        new_phi +=
            (*state_evol)(rate, new_phi, D[i], delta_t / (Real)(nb_t_stp));
      }

      if (new_phi < 0) {
        nb_t_stp *= 2;
        is_good = false;
      } else {
        is_good = true;
      }

      if (nb_t_stp > 1) {
        std::cerr << "WARNING ! Negative Phi values have been observed ! "
                  << "Internal time step is locally refined, leading to "
                     "potential instabilities. Rafined to nb_t_stp="
                  << nb_t_stp << std::endl;
      }

      if (nb_t_stp > pow(2, 5)) {
        std::cerr << "ERROR ! Too many sub time steps required to converge ! "
                  << "Aborting simulation. " << std::endl;
        abort();
      }
    }

    if (phi[i] < 0) {
      std::cout << "Phi: " << phi[i] << " V: " << rate << std::endl;
      abort();
    }

    for (UInt s = 0; s < 2; ++s) {
      av_vel[s] += 0.5 * (rate * shear_ratio[s] - V_0[i * 2 + s]);
    }
  }

  for (UInt s = 0; s < 2; ++s) {
    av_vel[s] /= n_ele;
  }

  return av_vel;
}
/* -------------------------------------------------------------------------- */
void RateAndStateLaw::updateInterfaceConditionsWhole() {
  // Update interface conditions using adaptive global time-stepping.
  //
  // Algorithm: Rate-and-state friction with operator-splitting integration.
  // If any element produces negative state variable (phi <= 0), the entire
  // interface time-step is globally refined (doubled) and recomputed. This
  // ensures all nodes remain physically valid (phi > 0) throughout integration.
  //
  // Time integration scheme:
  //   1. Newton-Raphson solve: implicit coupling of slip rate and state (phi)
  //   2. State evolution: explicit ODE integration of phi via state_evol operator
  // Operator order preserves stability for semi-implicit integration.

  UInt n_ele = D.size();

  CrackProfile tau_x = stresses->getStridedPart(3, 0);
  CrackProfile tau_z = stresses->getStridedPart(3, 2);

  CrackProfile shear_stress = tau_x * tau_x + tau_z * tau_z;
  shear_stress.squareRoot();
  bool is_good = false;
  bool reset_flag = false;
  
  // Save initial state before entering refinement loop
  std::vector<Real> initial_phi = phi;
  std::vector<Real> initial_cf = cf;
  std::vector<Real> initial_fric_strength = fric_strength;
  UInt nb_t_stp = 1;

  // Outer loop: Detect negative state variables (phi) at any node and globally
  // refine time-stepping across the entire interface until physically valid
  // (phi > 0) at all nodes.
  while (!is_good) {
    // Reset to initial conditions for retry with larger nb_t_stp
    // (if previous iteration triggered refinement)
    phi = initial_phi;
    cf = initial_cf;
    fric_strength = initial_fric_strength;

    // Process each element on the interface
    for (UInt element_idx = 0; element_idx < n_ele; ++element_idx) {
      // Compute nodal velocity magnitude from 2D components
      Real nodal_velocity_magnitude = 
          sqrt(V_0[element_idx * 2 + 0] * V_0[element_idx * 2 + 0] +
               V_0[element_idx * 2 + 1] * V_0[element_idx * 2 + 1]);

      Real friction_residual, friction_jacobian;
      // Newton-Raphson damping: limits step size to fraction of current rate
      // for improved convergence stability with stiff friction laws
      Real stress, slip_rate;
      
      // Compute shear stress direction (normalized components)
      Real shear_stress_magnitude = shear_stress[element_idx];
      std::vector<Real> shear_stress_direction = 
          {tau_x[element_idx] / shear_stress_magnitude,
           tau_z[element_idx] / shear_stress_magnitude};

      stress = shear_stress_magnitude;
      slip_rate = (*shear_velo_jump)[element_idx] + nodal_velocity_magnitude;
      long double updated_state_variable = phi[element_idx];

      for (UInt sub_timestep = 0; sub_timestep < nb_t_stp; ++sub_timestep) {
        Real velocity_convergence = 1.0;
        Real friction_convergence = 1.0;
        Real velocity_step = 0.0;
        UInt newton_iteration_count = 0;

        // Newton-Raphson solver: Find equilibrium (slip_rate, state) pair.
        // Dual convergence: both velocity rate and friction coefficient must
        // satisfy tolerance to ensure mechanical equilibrium.
        while ((!cRacklet::has_converged(velocity_convergence)) &&
               (!cRacklet::has_converged(friction_convergence))) {

          slip_rate += velocity_step;

          // Evaluate friction coefficient from rate-and-state constitutive law
          cf[element_idx] = (*formulation)(slip_rate, updated_state_variable, 
                                           a[element_idx], b[element_idx], 
                                           D[element_idx], f_0[element_idx],
                                           v_star[element_idx], phi_star[element_idx]);
          
          // Compute normalized stress deficit and elastic coupling damping
          Real normalized_stress = stress / sigma_0;
          Real impedance_damping = accoust * (slip_rate - nodal_velocity_magnitude) / (2 * sigma_0);
          friction_residual = normalized_stress - cf[element_idx] - impedance_damping;
          
          // Compute friction law Jacobian (slope) for Newton linearization
          friction_jacobian = accoust / (2 * sigma_0) +
              formulation->getTangent(slip_rate, updated_state_variable, 
                                     a[element_idx], b[element_idx], 
                                     D[element_idx], f_0[element_idx],
                                     v_star[element_idx], phi_star[element_idx]);
          
          // Newton step with damping to prevent overshooting
          velocity_step = friction_residual / friction_jacobian;
          if ((velocity_step > 0))
            velocity_step = std::min(std::abs(velocity_step), NEWTON_STEP_FRACTION * std::abs(slip_rate));
          else
            velocity_step = -std::min(std::abs(velocity_step), NEWTON_STEP_FRACTION * std::abs(slip_rate));
          
          velocity_convergence = velocity_step / slip_rate;
          friction_convergence = friction_residual;
          newton_iteration_count += 1;
          if (newton_iteration_count > MAX_NEWTON_ITERATIONS) {
            std::cerr
                << "ERROR ! No convergence in the rate and state solver ! "
                << "Aborting simulation. " << std::endl;
            std::cerr << "Element: " << element_idx
                      << " Velocity convergence: " << velocity_convergence
                      << " Friction convergence: " << friction_convergence
                      << " Velocity step: " << velocity_step << " Slip rate: " << slip_rate
                      << " Stress: " << stress << " Cf: " << cf[element_idx]
                      << " phi: " << updated_state_variable << std::endl;
            abort();
          }
        }
        // Explicit time integration of state evolution law
        updated_state_variable +=
            (*state_evol)(slip_rate, updated_state_variable, D[element_idx], 
                         delta_t / (Real)(nb_t_stp));
        
        // Check for negative state variable: triggers global time-step refinement
        if (updated_state_variable <= 0) {
          nb_t_stp *= 2;
          reset_flag = true;
          std::cerr << "WARNING ! Negative state variable (phi) detected! "
                    << "Element " << element_idx << ": phi=" << updated_state_variable
                    << " slip_rate=" << slip_rate << std::endl;
          std::cerr << "Global time-step refinement triggered. New nb_t_stp=" 
                    << nb_t_stp << " (may cause instabilities)" << std::endl;
          break;
        }
      }

      // Accept converged state if physically valid
      if (updated_state_variable > 0) {
        phi[element_idx] = updated_state_variable;
      }

      // Check refinement depth limit
      if (nb_t_stp > (1U << MAX_REFINEMENT_DEPTH)) {  // 1U << 8 = 256
        std::cerr << "ERROR ! Refinement depth limit exceeded (>2^8)! "
                  << "Time-stepping cannot converge. Aborting simulation." << std::endl;
        abort();
      }
      
      // Exit element loop if refinement was triggered: restart entire interface
      // with larger nb_t_stp
      if (reset_flag) {
        break;
      }

      // Update interface kinematics: compute relative slip velocity and
      // interface traction based on converged slip rate; accounts for elastic
      // coupling via acoustic impedance.
      const Real component_count = 2;  // 2D shear components
      for (UInt component = 0; component < component_count; ++component) {
        // Velocity: offset by slip velocity relative to steady-state V_0
        (*dot_u_top)[element_idx * 3 + 2 * component] =
            0.5 * (slip_rate * shear_stress_direction[component] - V_0[element_idx * 2 + component]);
        (*dot_u_bot)[element_idx * 3 + 2 * component] =
            -0.5 * (slip_rate * shear_stress_direction[component] - V_0[element_idx * 2 + component]);
        
        // Traction: shear stress with acoustic damping term
        (*intfc_trac)[3 * element_idx + 2 * component] =
            stress * shear_stress_direction[component] -
            accoust * (slip_rate * shear_stress_direction[component] - V_0[element_idx * 2 + component]) / 2;
      }

      // Cache frictional strength
      fric_strength[element_idx] = sigma_0 * cf[element_idx];
    }

    // If no elements triggered refinement, interface computation is successful
    is_good = true;
  }
}

/* --------------------------------------------------------------------------
 */
void RateAndStateLaw::updateInterfaceConditions() {

  UInt n_ele = D.size();

  CrackProfile tau_x = stresses->getStridedPart(3, 0);
  CrackProfile tau_z = stresses->getStridedPart(3, 2);

  CrackProfile shear_stress = tau_x * tau_x + tau_z * tau_z;
  shear_stress.squareRoot();

  for (UInt i = 0; i < n_ele; ++i) {
    Real V0 =
        sqrt(V_0[i * 2 + 0] * V_0[i * 2 + 0] + V_0[i * 2 + 1] * V_0[i * 2 + 1]);

    Real delta_cf, K;
    Real gamma = 0.1;
    UInt nb_t_stp = 1;
    bool is_good = false;
    Real stress, rate;
    std::vector<Real> shear_ratio = {tau_x[i] / shear_stress[i],
                                     tau_z[i] / shear_stress[i]};

    while (!is_good) {

      stress = shear_stress[i];
      rate = (*shear_velo_jump)[i] + V0;
      long double new_phi = phi[i];

      for (UInt t = 0; t < nb_t_stp; ++t) {

        Real converg_v = 1.0;
        Real converg_cf = 1.0;
        Real delta_v = 0.0;
        UInt n = 0;

        while ((!cRacklet::has_converged(converg_v)) &&
               (!cRacklet::has_converged(converg_cf))) { //&&(is_good)) {

          rate += delta_v;

          cf[i] = (*formulation)(rate, new_phi, a[i], b[i], D[i], f_0[i],
                                 v_star[i], phi_star[i]);
          delta_cf =
              stress / sigma_0 - cf[i] - accoust * (rate - V0) / (2 * sigma_0);
          K = accoust / (2 * sigma_0) +
              formulation->getTangent(rate, new_phi, a[i], b[i], D[i], f_0[i],
                                      v_star[i], phi_star[i]);
          delta_v = delta_cf / K;
          if ((delta_v > 0))
            delta_v = std::min(std::abs(delta_v), gamma * std::abs(rate));
          else
            delta_v = -std::min(std::abs(delta_v), gamma * std::abs(rate));
          converg_v = delta_v / rate;
          converg_cf = delta_cf;
          n += 1;
          if (n > 100000) {
            std::cerr
                << "ERROR ! No convergence in the rate and state solver ! "
                << "Aborting simulation. " << std::endl;
            std::cerr << "Convergence on velocity: " << converg_v
                      << " Convergence on friction: " << converg_cf
                      << " Delta_v: " << delta_v << " Rate: " << rate
                      << " Stress: " << stress << " Cf: " << cf[i]
                      << " phi: " << new_phi << std::endl;
            abort();
          }
        }
        new_phi +=
            (*state_evol)(rate, new_phi, D[i], delta_t / (Real)(nb_t_stp));
        if (new_phi <= 0) {
          nb_t_stp *= 2;
          is_good = false;
          std::cerr << "WARNING ! Negative Phi values have been observed ! "
                    << "Situated at element " << i << " with phi=" << new_phi
                    << " and rate=" << rate << std::endl;
          std::cerr << "Internal time step is locally refined, leading to "
                       "potential instabilities. Rafined to nb_t_stp="
                    << nb_t_stp << std::endl;
          break;
        }
      }
      if (new_phi <= 0) {
        // nb_t_stp *= 2;
        is_good = false;
      } else {
        is_good = true;
        phi[i] = new_phi;
      }
      if (nb_t_stp > pow(2, 8)) {
        std::cerr << "ERROR ! Too many sub time steps required to converge ! "
                     "(>2^8) "
                  << "Aborting simulation. " << std::endl;
        abort();
      }
    }

    if (phi[i] < 0) {
      std::cout << "Phi: " << phi[i] << " V: " << rate << std::endl;
      abort();
    }

    for (UInt s = 0; s < 2; ++s) {
      (*dot_u_top)[i * 3 + 2 * s] =
          0.5 * (rate * shear_ratio[s] - V_0[i * 2 + s]);
      (*dot_u_bot)[i * 3 + 2 * s] =
          -0.5 * (rate * shear_ratio[s] - V_0[i * 2 + s]);
      (*intfc_trac)[3 * i + 2 * s] =
          stress * shear_ratio[s] -
          accoust * (rate * shear_ratio[s] - V_0[i * 2 + s]) / 2;
    }

    fric_strength[i] = sigma_0 * cf[i];
  }
}

/* --------------------------------------------------------------------------
 */
void RateAndStateLaw::perturbState(Real epsilon, Real k) {

  UInt n_ele = D.size();

  for (UInt i = 0; i < n_ele; ++i) {
    phi[i] += epsilon * sin(k * i * 2 * M_PI / (Real)(n_ele));
  }
}

/* --------------------------------------------------------------------------
 */
void RateAndStateLaw::perturbState(std::vector<Real> perturbation) {

  UInt n_ele = D.size();

  for (UInt i = 0; i < n_ele; ++i) {
    phi[i] += perturbation[i];
  }
}

/* --------------------------------------------------------------------------
 */
void RateAndStateLaw::perturbVelocity(std::vector<Real> perturbation,
                                      UInt dir) {

  std::cout << "Adding a perturbation to the velocity field" << std::endl;

  UInt n_ele = D.size();
  // Get the stresses for the component of choice (includes the far field and
  // the convolution)
  CrackProfile shear_stresses = stresses->getStridedPart(3, dir);

  UInt idx_V0 = 0;
  // If dir is _z, then the correction for V_0 is 1 and not 2
  if (dir == 2) {
    idx_V0 = 1;
  }

  for (UInt i = 0; i < n_ele; ++i) {

    // Get the actual velocity jump and add V_0
    Real new_rate = (*dot_u_top)[i * 3 + dir] - (*dot_u_bot)[i * 3 + dir] +
                    V_0[i * 2 + idx_V0] + perturbation[i];

    (*dot_u_top)[i * 3 + dir] = 0.5 * (new_rate - V_0[i * 2 + idx_V0]);
    (*dot_u_bot)[i * 3 + dir] = -0.5 * (new_rate - V_0[i * 2 + idx_V0]);

    Real tractions =
        shear_stresses[i] - accoust * (new_rate - V_0[i * 2 + idx_V0]) / 2;

    phi[i] =
        formulation->getStableState(tractions, sigma_0, new_rate, a[i], b[i],
                                    D[i], f_0[i], v_star[i], phi_star[i]);

    if (phi[i] < 0)
      cRacklet::error("The amplitude of the perturbation patch implies "
                      "negative value of phi !");
  }
}

/* --------------------------------------------------------------------------
 */
void RateAndStateLaw::setStableState() {

  UInt n_ele = D.size();
  CrackProfile *stresses = datas[_top_dynamic_stress];

  for (UInt i = 0; i < n_ele; ++i) {

    Real slip_rate = 2 * (*dot_u_top)[i * 3 + 2] + V_0[i * 2 + 1];
    Real tractions = (*stresses)[i * 3 + 2] - accoust * (*dot_u_top)[i * 3 + 2];

    phi[i] =
        formulation->getStableState(tractions, sigma_0, slip_rate, a[i], b[i],
                                    D[i], f_0[i], v_star[i], phi_star[i]);
    if (phi[0] < 0)
      cRacklet::error("The current amplitude of the sliding velocity implies "
                      "negative value of phi !");
  }
}
/* --------------------------------------------------------------------------
 */
void RateAndStateLaw::insertPerturbationPatch(std::vector<UInt> patch_limits,
                                              Real new_rate) {

  UInt n_ele = D.size();
  CrackProfile *stresses = datas[_top_dynamic_stress];

  if (patch_limits[1] > (n_ele - 1))
    cRacklet::error("Perturbation patch exceeds the size of the interface");

  for (UInt i = patch_limits[0]; i < patch_limits[1]; ++i) {

    (*dot_u_top)[i * 3 + 2] = 0.5 * (new_rate - V_0[i * 2 + 1]);
    (*dot_u_bot)[i * 3 + 2] = -0.5 * (new_rate - V_0[i * 2 + 1]);

    Real tractions =
        (*stresses)[i * 3 + 2] - accoust * (new_rate - V_0[i * 2 + 1]) / 2;

    phi[i] =
        formulation->getStableState(tractions, sigma_0, new_rate, a[i], b[i],
                                    D[i], f_0[i], v_star[i], phi_star[i]);
    if (phi[0] < 0)
      cRacklet::error("The amplitude of the perturbation patch implies "
                      "negative value of phi !");
  }
}

/* --------------------------------------------------------------------------
 */
void RateAndStateLaw::insertGaussianPerturbation(Real std_dev, Real amplitude) {

  UInt n_ele = D.size();
  Real mu = n_ele / 2.;
  CrackProfile *stresses = datas[_top_dynamic_stress];

  for (UInt i = 0; i < n_ele; ++i) {

    Real gauss = exp(-0.5 * ((i - mu) / std_dev) * ((i - mu) / std_dev));
    Real new_rate = amplitude * gauss + V_0[i * 2 + 1];

    (*dot_u_top)[i * 3 + 2] = 0.5 * (new_rate - V_0[i * 2 + 1]);
    (*dot_u_bot)[i * 3 + 2] = -0.5 * (new_rate - V_0[i * 2 + 1]);

    Real tractions =
        (*stresses)[i * 3 + 2] - accoust * (new_rate - V_0[i * 2 + 1]) / 2;

    phi[i] =
        formulation->getStableState(tractions, sigma_0, new_rate, a[i], b[i],
                                    D[i], f_0[i], v_star[i], phi_star[i]);
    if (phi[0] < 0)
      cRacklet::error("The amplitude of the gaussian perturbation implies "
                      "negative value of phi !");
  }
}

/* --------------------------------------------------------------------------
 */
void RateAndStateLaw::insertCircularGaussianPerturbation(
    std::vector<Real> std_devs, Real amplitude,
    std::vector<Real> rel_locs = {0.5, 0.5}) {

  Real mu1 = n_ele[0] * rel_locs[0];
  Real mu2 = n_ele[1] * rel_locs[1];
  CrackProfile *stresses = datas[_top_dynamic_stress];

  for (UInt h = 0; h < n_ele[0]; ++h) {
    for (UInt j = 0; j < n_ele[1]; ++j) {

      Real gauss =
          exp(-0.5 * (((h - mu1) / std_devs[0]) * ((h - mu1) / std_devs[0]) +
                      ((j - mu2) / std_devs[1]) * ((j - mu2) / std_devs[1])));
      UInt i = h + j * n_ele[0];
      Real new_rate = amplitude * gauss + V_0[i * 2 + 1];

      (*dot_u_top)[i * dim + 2] = 0.5 * (new_rate - V_0[i * 2 + 1]);
      (*dot_u_bot)[i * dim + 2] = -0.5 * (new_rate - V_0[i * 2 + 1]);

      Real tractions =
          (*stresses)[i * 3 + 2] - accoust * (new_rate - V_0[i * 2 + 1]) / 2;

      phi[i] =
          formulation->getStableState(tractions, sigma_0, new_rate, a[i], b[i],
                                      D[i], f_0[i], v_star[i], phi_star[i]);
      if (phi[0] < 0)
        cRacklet::error("The amplitude of the gaussian perturbation implies "
                        "negative value of phi !");
    }
  }
}

/* --------------------------------------------------------------------------
 */
void RateAndStateLaw::insertSkewedPerturbation(Real std_dev, Real amplitude,
                                               Real alpha, Real rel_loc) {

  UInt n_ele = D.size();
  Real mu = n_ele * rel_loc;
  CrackProfile *stresses = datas[_top_dynamic_stress];

  std::vector<Real> skew_perturbation(n_ele);

  for (UInt i = 0; i < n_ele; ++i) {
    Real normal_pdf = exp(-0.5 * ((i - mu) / std_dev) * ((i - mu) / std_dev));
    Real skew_cdf = 0.5 * (1 + erf(alpha * (i - mu) / std_dev / sqrt(2)));
    skew_perturbation[i] = normal_pdf * skew_cdf;
  }

  // Compute max of the distribution

  Real max_skew =
      *std::max_element(skew_perturbation.begin(), skew_perturbation.end());

  // Second loop, add the perturbation
  for (UInt i = 0; i < n_ele; ++i) {

    Real new_rate = amplitude * skew_perturbation[i] / max_skew + V_0[1];

    (*dot_u_top)[i * 3 + 2] = 0.5 * (new_rate - V_0[1]);
    (*dot_u_bot)[i * 3 + 2] = -0.5 * (new_rate - V_0[1]);

    Real tractions = (*stresses)[i * 3 + 2] - accoust * (new_rate - V_0[1]) / 2;

    phi[i] =
        formulation->getStableState(tractions, sigma_0, new_rate, a[i], b[i],
                                    D[i], f_0[i], v_star[i], phi_star[i]);
    if (phi[0] < 0)
      cRacklet::error("The amplitude of the gaussian perturbation implies "
                      "negative value of phi !");
  }
}

/* --------------------------------------------------------------------------
 */
void RateAndStateLaw::insertSkewedPerturbation(std::vector<Real> std_dev,
                                               std::vector<Real> amplitude,
                                               std::vector<Real> alpha,
                                               std::vector<Real> rel_loc) {

  // This function adds several perturbations on top of each other

  UInt n_ele = D.size();
  std::vector<Real> mu = rel_loc;
  std::transform(mu.begin(), mu.end(), mu.begin(),
                 [n_ele](Real &c) { return c * n_ele; });
  CrackProfile *stresses = datas[_top_dynamic_stress];

  std::vector<Real> total_skew_perturbation(n_ele);

  for (UInt j = 0; j < std_dev.size(); ++j) {
    std::vector<Real> skew_perturbation(n_ele);
    for (UInt i = 0; i < n_ele; ++i) {
      Real normal_pdf =
          exp(-0.5 * ((i - mu[j]) / std_dev[j]) * ((i - mu[j]) / std_dev[j]));
      Real skew_cdf =
          0.5 * (1 + erf(alpha[j] * (i - mu[j]) / std_dev[j] / sqrt(2)));
      skew_perturbation[i] = normal_pdf * skew_cdf;
    }
    Real max_skew =
        *std::max_element(skew_perturbation.begin(), skew_perturbation.end());

    // Normalize the perturbation
    std::transform(skew_perturbation.begin(), skew_perturbation.end(),
                   skew_perturbation.begin(),
                   [j, amplitude, max_skew](Real &c) {
                     return c * amplitude[j] / max_skew;
                   });

    // Add to the total profile
    std::transform(total_skew_perturbation.begin(),
                   total_skew_perturbation.end(), skew_perturbation.begin(),
                   total_skew_perturbation.begin(), std::plus<Real>());
  }

  // Second loop, add the perturbation
  for (UInt i = 0; i < n_ele; ++i) {

    Real new_rate = total_skew_perturbation[i] + V_0[1];

    (*dot_u_top)[i * 3 + 2] = 0.5 * (new_rate - V_0[1]);
    (*dot_u_bot)[i * 3 + 2] = -0.5 * (new_rate - V_0[1]);

    Real tractions = (*stresses)[i * 3 + 2] - accoust * (new_rate - V_0[1]) / 2;

    phi[i] =
        formulation->getStableState(tractions, sigma_0, new_rate, a[i], b[i],
                                    D[i], f_0[i], v_star[i], phi_star[i]);
    if (phi[0] < 0)
      cRacklet::error("The amplitude of the gaussian perturbation implies "
                      "negative value of phi !");
  }
}

/* --------------------------------------------------------------------------
 */
void RateAndStateLaw::addGaussianNoiseToStateField(Real std_dev) {

  UInt n_ele = D.size();

  Real mean = 0.0;
  std::default_random_engine generator;
  std::normal_distribution<Real> dist(mean, std_dev);

  for (UInt i = 0; i < n_ele; ++i) {
    phi[i] += dist(generator) * phi[i];
  }
}

/* --------------------------------------------------------------------------
 */
void RateAndStateLaw::insertPerturbationFromFile(std::string input_file) {

  UInt n_ele = D.size();

  std::ifstream fin(input_file); // opening the perturbation file

  Real pert;

  for (UInt i = 0; i < n_ele; ++i) {
    fin >> pert;
    phi[i] += pert * phi[i];
  }
}

/* --------------------------------------------------------------------------
 */

void RateAndStateLaw::restart(bool pausing, UInt nele_2d) {

  std::vector<Real> *state = datas[_state_variable];
  DataRegister::restartData(*state, "restart_state.cra", pausing, nele_2d);
  DataRegister::restartData(V_0, "restart_V0.cra", pausing, nele_2d);
}

/* --------------------------------------------------------------------------
 */
