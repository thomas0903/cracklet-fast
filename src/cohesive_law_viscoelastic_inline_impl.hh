/**
 * @file   cohesive_law_viscoelastic_inline.cc
 * @author Thibault Roch <thibault.roch@epfl.ch>
 * @date   Wed Nov 18 18:56:06 2020
 *
 * @brief  Implementation of the inline functions of the CohesiveLawViscoelastic
 * class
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
#include <math.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <vector>

#include "cRacklet_common.hh"
/* -------------------------------------------------------------------------- */
// visco_formulation is set only by the init*Formulation methods, always to one
// of the three built-in types, which they record in visco_type. Naming the
// class in the call (formulation.Class::getStrength) tells the compiler which
// function is meant, so the call is not virtual and can be inlined into the
// Newton loops, which call these functions several times per point.
inline Real CohesiveLawViscoelastic::viscoStrength(Real strength_v0, Real rate,
                                                   Real vel_lim) {
  ViscoelasticFormulation & formulation = *visco_formulation;
  switch (visco_type) {
  case FormulationType::quadratic:
    return static_cast<ViscoelasticQuadraticFormulation &>(formulation)
        .ViscoelasticQuadraticFormulation::getStrength(strength_v0, rate, vel_lim);
  case FormulationType::power_law:
    return static_cast<ViscoelasticPowerLawFormulation &>(formulation)
        .ViscoelasticPowerLawFormulation::getStrength(strength_v0, rate, vel_lim);
  default:
    return formulation.ViscoelasticFormulation::getStrength(strength_v0, rate,
                                                            vel_lim);
  }
}

/* -------------------------------------------------------------------------- */
inline Real CohesiveLawViscoelastic::viscoTangent(Real strength_v0, Real rate,
                                                  Real vel_lim) {
  ViscoelasticFormulation & formulation = *visco_formulation;
  switch (visco_type) {
  case FormulationType::quadratic:
    return static_cast<ViscoelasticQuadraticFormulation &>(formulation)
        .ViscoelasticQuadraticFormulation::getTangent(strength_v0, rate, vel_lim);
  case FormulationType::power_law:
    return static_cast<ViscoelasticPowerLawFormulation &>(formulation)
        .ViscoelasticPowerLawFormulation::getTangent(strength_v0, rate, vel_lim);
  default:
    return formulation.ViscoelasticFormulation::getTangent(strength_v0, rate,
                                                           vel_lim);
  }
}

/* -------------------------------------------------------------------------- */
void CohesiveLawViscoelastic::computeIndepNormalVelocities(UInt ix, UInt iz) {
  std::array<Real, 2> temp_veloc;
  std::array<Real, 2> cmpted_stress;
  Real delta_overlap;

  UInt i = ix + iz * n_ele[0];

  for (UInt side = 0; side < 2; ++side) {
    cmpted_stress[side] = (*stresses[side])[i * dim + 1];
  }

  // Rate of the current velocities, updated after each accepted Newton step
  Real accepted_rate =
      (*velocities[0])[i * dim + 1] - (*velocities[1])[i * dim + 1];
  Real trial_rate = 0.;
  temp_veloc[0] = (*velocities[0])[i * dim + 1];
  temp_veloc[1] = (*velocities[1])[i * dim + 1];

  Real converg_v = 1.0;
  Real delta_v_0 = 0.0;
  Real delta_v_1 = 0.0;
  Real residual_0, residual_1;
  Real m = 0;
  Real tangent;
  Real trial_strength = 0.;
  Real max_rate = std::numeric_limits<Real>::max();
  if (visco_formulation->isLimiting()) {
    max_rate = lim_velocity[i];
  }
  Real det_J;
  // Quantities that do not change during the Newton iterations
  const Real strength_v0 = max_nor_strength[i] * (1 - this->op_eq[i]);
  const Real vel_lim = lim_velocity[i];
  const Real alpha_0 = mu[0] * eta[0] / cs[0];
  const Real alpha_1 = mu[1] * eta[1] / cs[1];

  // Newton method for the normal velocities v_0 = temp_veloc[0] (top) and
  // v_1 = temp_veloc[1] (bottom). With the rate r = v_0 - v_1, the strength
  // S(r) and its tangent S'(r) of the formulation, and the stresses s_0, s_1
  // (cmpted_stress), the residuals are
  //   residual_0 = s_0 - S(r) - alpha_0 v_0   (top traction equals S)
  //   residual_1 = S(r) - s_1 - alpha_1 v_1   (bottom traction equals S)
  // Their Jacobian with respect to (v_0, v_1) has the determinant
  //   det_J = S'(r) (alpha_0 + alpha_1) + alpha_0 alpha_1
  // and the Newton step v_k -= delta_v_k solves it with
  //   delta_v_0 = (-S'(r) (residual_0 + residual_1) - alpha_1 residual_0) / det_J
  //   delta_v_1 = (-S'(r) (residual_0 + residual_1) - alpha_0 residual_1) / det_J
  // where residual_0 + residual_1 = s_0 - s_1 - alpha_0 v_0 - alpha_1 v_1 does
  // not depend on S. The step is halved until the strength at the trial rate
  // is at most twice the accepted one and, for a limiting formulation, the
  // trial rate is below the limiting velocity. The solve stops when the step
  // is below the tolerance of has_converged relative to max(1, rate).
  Real accepted_strength = viscoStrength(strength_v0, accepted_rate, vel_lim);
  while ((!cRacklet::has_converged(converg_v))) {
    tangent = viscoTangent(strength_v0, accepted_rate, vel_lim);

    det_J = tangent * (alpha_0 + alpha_1) + alpha_0 * alpha_1;

    residual_0 = cmpted_stress[0] - accepted_strength - temp_veloc[0] * alpha_0;
    residual_1 = accepted_strength - cmpted_stress[1] - temp_veloc[1] * alpha_1;

    delta_v_0 = -tangent * (cmpted_stress[0] - cmpted_stress[1] -
                            temp_veloc[0] * alpha_0 - temp_veloc[1] * alpha_1) -
                alpha_1 * (residual_0);
    delta_v_0 /= det_J;
    delta_v_1 = -tangent * (cmpted_stress[0] - cmpted_stress[1] -
                            temp_veloc[0] * alpha_0 - temp_veloc[1] * alpha_1) -
                alpha_0 * (residual_1);
    delta_v_1 /= det_J;

    trial_rate = (temp_veloc[0] - delta_v_0) - (temp_veloc[1] - delta_v_1);
    trial_strength = viscoStrength(strength_v0, trial_rate, vel_lim);
    while (trial_strength > 2. * accepted_strength || trial_rate >= max_rate) {
      delta_v_0 /= 2.;
      delta_v_1 /= 2.;
      trial_rate = (temp_veloc[0] - delta_v_0) - (temp_veloc[1] - delta_v_1);
      trial_strength = viscoStrength(strength_v0, trial_rate, vel_lim);
    }

    temp_veloc[0] -= delta_v_0;
    temp_veloc[1] -= delta_v_1;

    accepted_rate = temp_veloc[0] - temp_veloc[1];

    // Here we add a fictional minimum for the rate as being 1 to avoid problems
    // when the rate is equal to 0
    converg_v = std::max(std::abs(delta_v_0), std::abs(delta_v_1)) /
                std::max(1., accepted_rate);

    m += 1;

    if (m > 5000) {
      // Several threads can fail at once: one at a time prints its
      // diagnostics and stops the program
#if defined(_OPENMP)
#pragma omp critical(cracklet_viscoelastic_failure)
#endif
      {
        std::cout << "Strength : " << accepted_strength << std::endl;
        std::cout << "Tangent : " << tangent << std::endl;
        std::cout << "Rate : " << accepted_rate << std::endl;
        std::cout << "op_eq : " << this->op_eq[i] << std::endl;
        std::cout << "Normal..." << std::endl;
        std::cout << "Delta v : " << delta_v_0 << ", " << delta_v_1 << std::endl;
        std::cout << "Delta s : " << residual_0 << ", " << residual_1 << std::endl;
        std::cout << "Error v : " << converg_v << std::endl;
        cRacklet::error("Solution has not been found");
      }
    }

    // The trial step is accepted. trial_rate came from the same two
    // subtractions as accepted_rate, so trial_strength is the strength at
    // accepted_rate.
    accepted_strength = trial_strength;
  }

  Real dt = dxmin * beta / (std::max(cs[0], cs[1]));

  delta_overlap = (*displacements[0])[i * dim + 1] -
                  (*displacements[1])[i * dim + 1] + dt * accepted_rate;

  if (cRacklet::is_negative(delta_overlap) && (!allow_overlapping)) {
    computeContactVelocities(ix, iz);
  } else {
    this->prev_nor_vel[i] = accepted_rate;

    (*velocities[0])[i * dim + 1] = temp_veloc[0];
    (*velocities[1])[i * dim + 1] = temp_veloc[1];
    // The traction is the strength at the converged rate. The shear solve
    // (computeIndepShearVelocities) uses the strength from the start of its
    // last iteration instead.
    (*intfc_trac)[i * dim + 1] = accepted_strength;
    computeShearVelocities(shr_strength[i], i);
  }
}

/* -------------------------------------------------------------------------- */
void CohesiveLawViscoelastic::computeContactVelocities(UInt ix, UInt iz) {
  Real aux;
  Real temp_velot;
  Real temp_trac;
  // Without a contact law a closed crack carries no shear strength
  // (frictionless contact), as in CohesiveLaw::computeContactVelocities.
  Real strength = 0.;
  std::array<Real, 2> cmpted_stress;

  UInt i = ix + iz * n_ele[0];

  for (UInt side = 0; side < 2; ++side) {
    cmpted_stress[side] = (*stresses[side])[i * dim + 1];
  }

  aux = ((*displacements[0])[i * dim + 1] - (*displacements[1])[i * dim + 1]) /
        (dxmin * beta);
  temp_velot = 1 / (eta[0] / cs[0] + eta[1] / cs[1] / (mu[0] / mu[1])) *
               ((cmpted_stress[0] - cmpted_stress[1]) / mu[0] -
                aux * eta[1] / cs[1] / (mu[0] / mu[1]));
  (*velocities[0])[i * dim + 1] = temp_velot;
  (*velocities[1])[i * dim + 1] = temp_velot + aux;

  temp_trac = cmpted_stress[0] - eta[0] * mu[0] * temp_velot / cs[0];
  (*intfc_trac)[i * dim + 1] = temp_trac;

  if (contact_law != nullptr) {
    contact_law->computeFricStrength(temp_trac, strength, i, it);
  }

  computeShearVelocities(strength, i);

  ind_crack[i] = 3;
  fric_strength[i] = strength;
}

/* -------------------------------------------------------------------------- */
void CohesiveLawViscoelastic::computeShearVelocities(Real strength, UInt i) {
  std::array<Real, 2> trac;
  Real shr_trac;

  for (UInt j = 0; j < 2; ++j) {
    trac[j] = (*stresses[0])[i * dim + 2 * j] -
              mu[0] * (*velocities[0])[i * dim + 2 * j] / cs[0];
  }

  shr_trac = sqrt((trac[0] * trac[0]) + (trac[1] * trac[1]));

  if ((strength < shr_trac) || (strength == 0))
    computeIndepShearVelocities(strength, i);
  else {
    for (UInt j = 0; j < (dim - 1); ++j) {
      (*intfc_trac)[i * dim + 2 * j] = trac[j];
    }
  }
}

/* -------------------------------------------------------------------------- */
void CohesiveLawViscoelastic::computeIndepShearVelocities(Real strength,
                                                          UInt i) {
  // The shear strength comes from the formulation below: the argument
  // strength, which decided that the point slips, is not used here.
  std::array<Real, 4> cmpted_stress;
  std::array<Real, 2> dyn_stress;
  std::array<Real, 2> shr_veloc;

  for (UInt side = 0; side < 2; ++side) {
    for (UInt j = 0; j < 2; ++j) {
      cmpted_stress[2 * side + j] = (*stresses[side])[i * dim + 2 * j];
    }
    dyn_stress[side] =
        sqrt(cmpted_stress[2 * side] * cmpted_stress[2 * side] +
             cmpted_stress[2 * side + 1] * cmpted_stress[2 * side + 1]);
  }

  // Rate at which the strength is evaluated: at first the rate of the last
  // shear solve at this point, then the rate of the velocities after each
  // accepted Newton step
  Real accepted_rate = this->prev_shr_vel[i];

  // Quantities that do not change during the Newton iterations
  const Real strength_v0 = max_shr_strength[i] * (1 - this->op_eq[i]);
  const Real vel_lim = lim_velocity[i];

  if (dyn_stress[0] == 0) {
    for (UInt j = 0; j < 2; ++j) {
      (*intfc_trac)[i * dim + 2 * j] = 0;
      (*velocities[0])[i * dim + 2 * j] = 0;
      (*velocities[1])[i * dim + 2 * j] = 0;
    }
  } else {
    for (UInt side = 0; side < 2; ++side) {
      Real vel_0 = (*velocities[side])[i * dim];
      Real vel_1 = (*velocities[side])[i * dim + 2];
      shr_veloc[side] = sqrt(vel_0 * vel_0 + vel_1 * vel_1);
    }

    Real converg_v = 1.0;
    Real delta_v_0 = 0.0;
    Real delta_v_1 = 0.0;
    Real residual_0, residual_1;
    Real m = 0;
    Real tangent;
    Real trial_strength = 0.;
    Real trial_rate = 0.;
    Real max_rate = std::numeric_limits<Real>::max();
    if (visco_formulation->isLimiting()) {
      max_rate = lim_velocity[i];
    }
    Real det_J;
    const Real alpha_0 = mu[0] / cs[0];
    const Real alpha_1 = mu[1] / cs[1];

    // Newton method for the magnitudes v_0 = shr_veloc[0] (top) and
    // v_1 = shr_veloc[1] (bottom) of the shear velocities, with the
    // magnitudes s_0, s_1 of the shear stresses (dyn_stress) and
    // alpha_k = mu_k / cs_k. The residuals, the Newton step, the halving and
    // the stopping test are those of computeIndepNormalVelocities:
    //   residual_0 = s_0 - S(r) - alpha_0 v_0
    //   residual_1 = S(r) - s_1 - alpha_1 v_1
    //   det_J = S'(r) (alpha_0 + alpha_1) + alpha_0 alpha_1
    // The first iteration evaluates S and S' at the rate of the last shear
    // solve at this point, while v_0 and v_1 start from the current velocities,
    // which computeVelocitiesOfPoints set to those of a stuck interface.
    Real accepted_strength = viscoStrength(strength_v0, accepted_rate, vel_lim);
    // Strength at the rate on entry to the iteration: the traction is
    // projected with its value from the last iteration
    Real entry_strength;
    while ((!cRacklet::has_converged(converg_v))) {
      entry_strength = accepted_strength;

      tangent = viscoTangent(strength_v0, accepted_rate, vel_lim);

      det_J = tangent * (alpha_0 + alpha_1) + alpha_0 * alpha_1;

      residual_0 = dyn_stress[0] - accepted_strength - shr_veloc[0] * alpha_0;
      residual_1 = accepted_strength - dyn_stress[1] - shr_veloc[1] * alpha_1;

      delta_v_0 = -tangent * (dyn_stress[0] - dyn_stress[1] -
                              shr_veloc[0] * alpha_0 - shr_veloc[1] * alpha_1) -
                  alpha_1 * (residual_0);
      delta_v_0 /= det_J;
      delta_v_1 = -tangent * (dyn_stress[0] - dyn_stress[1] -
                              shr_veloc[0] * alpha_0 - shr_veloc[1] * alpha_1) -
                  alpha_0 * (residual_1);
      delta_v_1 /= det_J;

      trial_rate = (shr_veloc[0] - delta_v_0) - (shr_veloc[1] - delta_v_1);
      trial_strength = viscoStrength(strength_v0, trial_rate, vel_lim);
      while (trial_strength > 2. * accepted_strength || trial_rate >= max_rate) {
        delta_v_0 /= 2.;
        delta_v_1 /= 2.;
        trial_rate = (shr_veloc[0] - delta_v_0) - (shr_veloc[1] - delta_v_1);
        trial_strength = viscoStrength(strength_v0, trial_rate, vel_lim);
      }

      shr_veloc[0] -= delta_v_0;
      shr_veloc[1] -= delta_v_1;

      accepted_rate = shr_veloc[0] - shr_veloc[1];

      // Here we add a fictional minimum for the rate as being 1 to avoid
      // problems when the rate is equal to 0
      converg_v = std::max(std::abs(delta_v_0), std::abs(delta_v_1)) /
                  std::max(1., accepted_rate);

      m += 1;

      if (m > 500) {
        // Several threads can fail at once: one at a time prints its
        // diagnostics and stops the program
#if defined(_OPENMP)
#pragma omp critical(cracklet_viscoelastic_failure)
#endif
        {
          std::cout << "Shear..." << std::endl;
          std::cout << "Delta v : " << delta_v_0 << ", " << delta_v_1
                    << std::endl;
          std::cout << "Delta s : " << residual_0 << ", " << residual_1
                    << std::endl;
          std::cout << "Error v : " << converg_v << std::endl;
          cRacklet::error("Solution has not been found");
        }
      }

      // The trial step is accepted (see computeIndepNormalVelocities)
      accepted_strength = trial_strength;
    }

    // The traction is projected with entry_strength, the strength at the rate
    // on entry to the last iteration, before its final step. The normal solve
    // uses the strength at the converged rate instead.
    for (UInt j = 0; j < 2; ++j) {
      (*velocities[0])[i * dim + 2 * j] =
          shr_veloc[0] * cmpted_stress[j] / dyn_stress[0];
      (*velocities[1])[i * dim + 2 * j] =
          shr_veloc[1] * cmpted_stress[2 + j] / dyn_stress[1];
      (*intfc_trac)[i * dim + 2 * j] =
          entry_strength * cmpted_stress[j] / dyn_stress[0];
    }
  }
  this->prev_shr_vel[i] = accepted_rate;
}
