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
#include "point_threads.hh"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <math.h>
#include <random>
#include <type_traits>
/* -------------------------------------------------------------------------- */
namespace {
// Constants for updateInterfaceConditions()
// TODO : implement accessors/make cleaner implementation?
constexpr Real NEWTON_STEP_FRACTION = 0.1;     // Damping factor for NR step
constexpr UInt MAX_NEWTON_ITERATIONS = 100000; // Convergence iteration limit
// Max doublings of the internal time step: per element and for the interface
constexpr UInt MAX_LOCAL_REFINEMENT_DEPTH = 5;
constexpr UInt MAX_INTERFACE_REFINEMENT_DEPTH = 8;

// Smallest interface on which the element loop runs on threads. An element
// costs much more than a point of a cohesive law (Newton iterations), so
// threads pay off on smaller interfaces than in the other point loops.
constexpr UInt element_loop_threshold = 256;
} // namespace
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

  // One value per component, the same for every element
  if (v_0_pred.size() < dim) {
    std::stringstream err;
    err << "RateAndStateLaw::setVelocityPredictor needs a vector of at least "
        << dim << " values (one per component), but got a vector of size "
        << v_0_pred.size();
    cRacklet::error(err);
  }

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

  // V_0 holds the two shear components (x, z) of each element
  if (v_0.size() < 2) {
    std::stringstream err;
    err << "RateAndStateLaw::setV0 needs a vector of at least 2 values (the "
        << "shear components x and z), but got a vector of size " << v_0.size();
    cRacklet::error(err);
  }

  std::cout << "SETTING V0" << std::endl;

  for (UInt h = 0; h < n_ele[0]; ++h) {
    for (UInt j = 0; j < n_ele[1]; ++j) {
      for (UInt dir = 0; dir < 2; ++dir) {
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
void RateAndStateLaw::initInterfaceConditions() {

  if (this->formulation == nullptr)
    cRacklet::error("The rate and state formulation has not been initialized!");
  else if (this->state_evol == nullptr)
    cRacklet::error("The evolution law has not been initialized!");

  computeSteadyStateSliding();
}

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
    UInt nb_t_stp = 1;
    bool is_good = false;
    Real stress, rate;
    Real new_phi = phi[i];
    std::vector<Real> shear_ratio = {tau_x[i] / shear_stress[i],
                                     tau_z[i] / shear_stress[i]};

    while (!is_good) {

      stress = shear_stress[i];
      rate = (*shear_velo_jump)[i] + V0;
      new_phi = phi[i];
      bool substep_failed = false;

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

          if (!std::isfinite(delta_cf) || !std::isfinite(rate)) {
            std::stringstream msg;
            msg << "Non-finite value in the rate and state solver! Element: "
                << i << " slip_rate=" << rate << " cf=" << cf[i]
                << " residual=" << delta_cf;
            cRacklet::error(msg);
          }

          K = accoust / (2 * sigma_0) +
              formulation->getTangent(rate, new_phi, a[i], b[i], D[i], f_0[i],
                                      v_star[i], phi_star[i]);
          delta_v = delta_cf / K;
          if ((delta_v > 0))
            delta_v = std::min(std::abs(delta_v),
                               NEWTON_STEP_FRACTION * std::abs(rate));
          else
            delta_v = -std::min(std::abs(delta_v),
                                NEWTON_STEP_FRACTION * std::abs(rate));
          converg_v = delta_v / rate;
          converg_cf = delta_cf;
          n += 1;
          if (n > MAX_NEWTON_ITERATIONS) {
            std::stringstream msg;
            msg << "No convergence in the rate and state solver ! Element: "
                << i << " Velocity convergence: " << converg_v
                << " Friction convergence: " << converg_cf
                << " Velocity step: " << delta_v << " Slip rate: " << rate
                << " Stress: " << stress << " Cf: " << cf[i]
                << " phi: " << new_phi;
            cRacklet::error(msg);
          }
        }
        new_phi +=
            (*state_evol)(rate, new_phi, D[i], delta_t / (Real)(nb_t_stp));

        if (!std::isfinite(new_phi)) {
          std::stringstream msg;
          msg << "Non-finite state variable after evolution! Element: " << i
              << " phi=" << new_phi << " slip_rate=" << rate;
          cRacklet::error(msg);
        }

        if (new_phi <= 0) {
          substep_failed = true;
          break;
        }
      }

      if (!substep_failed) {
        is_good = true;
      } else {
        nb_t_stp *= 2;
        if (nb_t_stp > (1U << MAX_LOCAL_REFINEMENT_DEPTH)) {
          cRacklet::error("Too many internal sub time steps required to "
                          "converge ! Aborting simulation. ");
        }
        std::cerr << "WARNING ! Negative state variable (phi) detected! "
                  << "Element " << i << ": phi=" << new_phi
                  << " slip_rate=" << rate << std::endl;
        std::cerr << "Internal time step is locally refined. New nb_t_stp="
                  << nb_t_stp << " (may cause instabilities)" << std::endl;
      }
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
void RateAndStateLaw::updateInterfaceConditions() {
  // Update interface conditions using internal time-stepping.
  //
  // Algorithm: Rate-and-state friction with operator-splitting integration.
  // If any element produces a non-positive state variable (phi <= 0), the
  // internal time step is refined (doubled) for the whole interface and the
  // update is recomputed. This ensures all nodes remain physically valid
  // (phi > 0) throughout integration. The simulation time step is never
  // modified.
  //
  // Time integration scheme:
  //   1. Newton-Raphson solve: implicit coupling of slip rate and state (phi)
  //   2. State evolution: explicit ODE integration of phi via state_evol
  //   operator
  // Operator order preserves stability for semi-implicit integration.
  //
  // The elements of a pass are updated on threads. After a failed pass, its
  // failed element of lowest index, the one a serial loop stops at, is updated
  // again alone to print the warning or raise the error, so the output does
  // not depend on the number of threads.

  UInt n_ele = D.size();
  phi_after_step.resize(n_ele);

  bool is_good = false;
  bool reset_flag = false;

  UInt nb_t_stp = 1;

  // Outer loop: Detect negative state variables (phi) at any node and refine
  // the internal time step over the entire interface until physically valid
  // (phi > 0) at all nodes.
  while (!is_good) {
    reset_flag = false;

    // Updates element_idx from phi[element_idx] and returns false if it fails.
    // Apart from nb_t_stp and the constants of the law, it reads only fields
    // of element_idx, which the threads and the replay below rely on. It
    // writes only outputs of element_idx: phi_after_step, cf (before reading
    // it), the velocities and the traction of both sides and fric_strength.
    // A failed pass therefore leaves phi as it was, and the next pass writes
    // every output again. A failure is silent without report, so that
    // elements can be updated on threads; with report it prints the warning
    // and doubles nb_t_stp, or raises the error. The replay of the lowest
    // failed element runs the same code on the same inputs and so fails
    // again. report is std::true_type or std::false_type, so that each call
    // gets its own copy, which the compiler inlines.
    auto updateElement = [&](UInt element_idx, auto report) {
      // Compute nodal velocity magnitude from 2D components
      Real nodal_velocity_magnitude =
          sqrt(V_0[element_idx * 2 + 0] * V_0[element_idx * 2 + 0] +
               V_0[element_idx * 2 + 1] * V_0[element_idx * 2 + 1]);

      Real friction_residual, friction_jacobian;
      Real stress, slip_rate;

      // Compute shear stress direction (normalized components)
      const Real tau_x = (*stresses)[element_idx * 3 + 0];
      const Real tau_z = (*stresses)[element_idx * 3 + 2];
      // Two statements, so that Clang does not fuse a product into the sum
      const Real tau_x_squared = tau_x * tau_x;
      const Real tau_z_squared = tau_z * tau_z;
      Real shear_stress_magnitude = sqrt(tau_x_squared + tau_z_squared);
      std::array<Real, 2> shear_stress_direction = {
          tau_x / shear_stress_magnitude,
          tau_z / shear_stress_magnitude};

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

          cf[element_idx] =
              (*formulation)(slip_rate, updated_state_variable, a[element_idx],
                             b[element_idx], D[element_idx], f_0[element_idx],
                             v_star[element_idx], phi_star[element_idx]);

          // Compute normalized stress deficit and elastic coupling damping
          Real normalized_stress = stress / sigma_0;
          Real impedance_damping =
              accoust * (slip_rate - nodal_velocity_magnitude) / (2 * sigma_0);
          friction_residual =
              normalized_stress - cf[element_idx] - impedance_damping;

          if (!std::isfinite(friction_residual) || !std::isfinite(slip_rate)) {
            if (!report)
              return false;
            std::stringstream msg;
            msg << "Non-finite value in the rate and state solver! Element: "
                << element_idx << " slip_rate=" << slip_rate
                << " cf=" << cf[element_idx]
                << " residual=" << friction_residual;
            cRacklet::error(msg);
          }

          // Compute friction law Jacobian (slope) for Newton linearization
          friction_jacobian =
              accoust / (2 * sigma_0) +
              formulation->getTangent(
                  slip_rate, updated_state_variable, a[element_idx],
                  b[element_idx], D[element_idx], f_0[element_idx],
                  v_star[element_idx], phi_star[element_idx]);

          // Newton step with damping to prevent overshooting
          velocity_step = friction_residual / friction_jacobian;
          if ((velocity_step > 0))
            velocity_step =
                std::min(std::abs(velocity_step),
                         NEWTON_STEP_FRACTION * std::abs(slip_rate));
          else
            velocity_step =
                -std::min(std::abs(velocity_step),
                          NEWTON_STEP_FRACTION * std::abs(slip_rate));

          velocity_convergence = velocity_step / slip_rate;
          friction_convergence = friction_residual;
          newton_iteration_count += 1;
          if (newton_iteration_count > MAX_NEWTON_ITERATIONS) {
            if (!report)
              return false;
            std::stringstream msg;
            msg << "No convergence in the rate and state solver ! Element: "
                << element_idx
                << " Velocity convergence: " << velocity_convergence
                << " Friction convergence: " << friction_convergence
                << " Velocity step: " << velocity_step
                << " Slip rate: " << slip_rate << " Stress: " << stress
                << " Cf: " << cf[element_idx]
                << " phi: " << updated_state_variable;
            cRacklet::error(msg);
          }
        }
        // Explicit time integration of state evolution law
        updated_state_variable +=
            (*state_evol)(slip_rate, updated_state_variable, D[element_idx],
                          delta_t / (Real)(nb_t_stp));

        if (!std::isfinite(updated_state_variable)) {
          if (!report)
            return false;
          std::stringstream msg;
          msg << "Non-finite state variable after evolution! Element: "
              << element_idx << " phi=" << updated_state_variable
              << " slip_rate=" << slip_rate;
          cRacklet::error(msg);
        }

        // Check for negative state variable: triggers internal time-step
        // refinement
        if (updated_state_variable <= 0) {
          if (!report)
            return false;
          nb_t_stp *= 2;
          reset_flag = true;
          std::cerr << "WARNING ! Negative state variable (phi) detected! "
                    << "Element " << element_idx
                    << ": phi=" << updated_state_variable
                    << " slip_rate=" << slip_rate << std::endl;
          std::cerr << "Internal time-step refinement triggered for the whole "
                       "interface. New nb_t_stp="
                    << nb_t_stp << " (may cause instabilities)" << std::endl;
          break;
        }
      }

      // Check internal time-step refinement depth limit
      if (nb_t_stp > (1U << MAX_INTERFACE_REFINEMENT_DEPTH)) { // 1U << 8 = 256
        cRacklet::error("Internal time-step refinement limit exceeded (>2^8)! "
                        "Time-stepping cannot converge. Aborting simulation.");
      }

      // Exit element loop if refinement was triggered: restart entire interface
      // with larger nb_t_stp
      if (reset_flag) {
        return false;
      }

      // Accept converged state if physically valid
      if (updated_state_variable > 0) {
        phi_after_step[element_idx] = updated_state_variable;
      }

      // Update interface kinematics: compute relative slip velocity and
      // interface traction based on converged slip rate; accounts for elastic
      // coupling via acoustic impedance.
      const Real component_count = 2; // 2D shear components
      for (UInt component = 0; component < component_count; ++component) {
        // Velocity: offset by slip velocity relative to steady-state V_0
        (*dot_u_top)[element_idx * 3 + 2 * component] =
            0.5 * (slip_rate * shear_stress_direction[component] -
                   V_0[element_idx * 2 + component]);
        (*dot_u_bot)[element_idx * 3 + 2 * component] =
            -0.5 * (slip_rate * shear_stress_direction[component] -
                    V_0[element_idx * 2 + component]);

        // Traction: shear stress with acoustic damping term
        (*intfc_trac)[3 * element_idx + 2 * component] =
            stress * shear_stress_direction[component] -
            accoust *
                (slip_rate * shear_stress_direction[component] -
                 V_0[element_idx * 2 + component]) /
                2;
      }

      // Cache frictional strength
      fric_strength[element_idx] = sigma_0 * cf[element_idx];
      return true;
    };

    // The failed element of lowest index. In the block of a thread, an
    // element after a failed one cannot change it and is skipped. A thread
    // writes the shared minimum only if its block failed, so that a pass
    // without failure writes no variable that other threads read.
    UInt first_failed_element = n_ele;
#if defined (_OPENMP)
#pragma omp parallel \
    if (cRacklet::internal::useThreads(n_ele, element_loop_threshold))
#endif
    {
      UInt first_failed_in_block = n_ele;
#if defined (_OPENMP)
#pragma omp for schedule(static) nowait
#endif
      for (UInt element_idx = 0; element_idx < n_ele; ++element_idx)
        if (element_idx < first_failed_in_block &&
            !updateElement(element_idx, std::false_type()))
          first_failed_in_block = element_idx;
      if (first_failed_in_block < n_ele) {
#if defined (_OPENMP)
#pragma omp critical
#endif
        first_failed_element =
            std::min(first_failed_element, first_failed_in_block);
      }
#if defined (_OPENMP)
#pragma omp barrier
#endif

      // After a successful pass, each thread copies the elements it updated
      if (first_failed_element == n_ele) {
#if defined (_OPENMP)
#pragma omp for schedule(static) nowait
#endif
        for (UInt element_idx = 0; element_idx < n_ele; ++element_idx)
          phi[element_idx] = phi_after_step[element_idx];
      }
    }

    // Refines the internal time step or raises the error. A replay that
    // succeeded would end the step without committing phi.
    if (first_failed_element < n_ele && updateElement(first_failed_element, std::true_type()))
      cRacklet::error("RateAndStateLaw: an element that failed on the threads succeeded alone");

    // If no elements triggered refinement, interface computation is successful
    if (!reset_flag) {
      is_good = true;
    }
  }
}
/* -------------------------------------------------------------------------- */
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

  if (perturbation.size() < n_ele) {
    std::stringstream err;
    err << "RateAndStateLaw::perturbState needs a vector of at least " << n_ele
        << " values (one per element), but got a vector of size "
        << perturbation.size();
    cRacklet::error(err);
  }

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
    if (phi[i] < 0)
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
    if (phi[i] < 0)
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
    if (phi[i] < 0)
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
      if (phi[i] < 0)
        cRacklet::error("The amplitude of the gaussian perturbation implies "
                        "negative value of phi !");
    }
  }
  std::cout << "Perturbation added to the state variable field" << std::endl;
  std::cout << "Max value of phi: "
            << (*std::max_element(phi.begin(), phi.end())) << std::endl;
  std::cout << "Min value of phi: "
            << (*std::min_element(phi.begin(), phi.end())) << std::endl;
}

/* --------------------------------------------------------------------------
 */
void RateAndStateLaw::insertCircularGaussianPerturbationState(
    std::vector<Real> std_devs, Real amplitude,
    std::vector<Real> rel_locs = {0.5, 0.5}) {

  Real mu1 = n_ele[0] * rel_locs[0];
  Real mu2 = n_ele[1] * rel_locs[1];

  for (UInt h = 0; h < n_ele[0]; ++h) {
    for (UInt j = 0; j < n_ele[1]; ++j) {

      Real gauss =
          exp(-0.5 * (((h - mu1) / std_devs[0]) * ((h - mu1) / std_devs[0]) +
                      ((j - mu2) / std_devs[1]) * ((j - mu2) / std_devs[1])));
      UInt i = h + j * n_ele[0];
      phi[i] -= phi[i] * amplitude * gauss;

      if (phi[i] < 0)
        cRacklet::error("The amplitude of the gaussian perturbation implies "
                        "negative value of phi !");
    }
  }
  std::cout << "Perturbation added to the state variable field" << std::endl;
  std::cout << "Max value of phi: "
            << (*std::max_element(phi.begin(), phi.end())) << std::endl;
  std::cout << "Min value of phi: "
            << (*std::min_element(phi.begin(), phi.end())) << std::endl;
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
    if (phi[i] < 0)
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
    if (phi[i] < 0)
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

  if (!fin.is_open()) {
    cRacklet::error("Could not open the perturbation file: " + input_file);
  }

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
  // V_0 holds two values (x, z) per element
  DataRegister::restartData(V_0, "restart_V0.cra", pausing, 2 * nele_2d);
}

/* --------------------------------------------------------------------------
 */
