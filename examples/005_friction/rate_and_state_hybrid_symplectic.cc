/**
 * @file   rate_and_state_hybrid_symplectic.cc
 * @author Gaëtan Cortes <gaetan.cortes@epfl.ch>
 * @date   Wed Dec 17 12:00:00 2025
 *
 * @brief  Same as rate_and_state_hybrid.cc with a symplectic staggering.
 *
 * The interface velocity is solved before the displacements are advanced
 * (u^{n+1} = u^n + dt v^{n+1}), instead of updating the displacements with
 * the previous velocity. All other settings are identical.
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
#include "cohesive_law.hh"
#include "data_dumper.hh"
#include "interfacer.hh"
#include "rate_and_state_law.hh"
#include "regularized_coulomb_law.hh"
#include "simulation_driver.hh"
#include "spectral_model.hh"
#include <iostream>
#include <stdio.h>
#include <string>
#include <vector>
#include <filesystem>

/* -------------------------------------------------------------------------- */

int main(int argc, char *argv[]) {

  // Note : Construct the pre-integrated material kernels before running this
  // simulation Use "invert_serial.f" to construct kernel files

  std::cout << "./rate_and_state_hybrid_symplectic [ <state_law> <beta> "
               "<nb_elements> <output_folder_name>='./' ]"
            << std::endl;

  std::string sim_name = "RSF-Hybrid";
  std::string output_folder = "classic_simulation/";
  std::string state_law = "classic"; // classic, exponential, hybrid
  Real load = 0.5e6;
  Real dom_size = 800;
  Real beta = 0.1;
  UInt nb_elements = 1000;

  if (argc > 1)
    state_law = argv[1];
  if (argc > 2)
    beta = std::atof(argv[2]);
  if (argc > 3)
    nb_elements = std::atoi(argv[3]);
  if (argc > 4)
    output_folder = argv[4];

  std::filesystem::create_directories(output_folder);

  // Geometry description
  Real mu = 3.6e9;
  Real nu = 0.33;
  Real E = 2 * mu * (1 + nu);
  Real cs = 2738.6;
  // Cut of the loaded material kernels
  UInt tcut = 100;

  // Time settings
  UInt nb_time_steps = int(30000 * 0.1 / beta);
  UInt freq = nb_time_steps / 1000;

  // Loading case
  Real psi = 90;
  Real phi = 90;

  /* --------------------------------------------------------------------------
   */

   DataRegister::readInputFile("input_rate_and_state.cra");
  SpectralModel model(nb_elements, nb_time_steps, dom_size, nu, E, cs, tcut, sim_name,
                      output_folder);

  //model.readInputFile("input_rate_and_state.cra");
  
  model.initModel(beta);

  Real v0 = DataRegister::getParameter<Real>("v0");

  std::cout << "Input parameters summary : " << std::endl
            << "Output directory : " << output_folder << std::endl
            << "beta : " << beta << std::endl
            << "v0 : " << v0 << std::endl
            << "state law : " << state_law << std::endl;

  DataRegister::out_parameters << "beta " << beta << std::endl;

  Interfacer<_weakening_rate_and_state> interfacer(model);
  RateAndStateLaw &r_and_s =
      dynamic_cast<RateAndStateLaw &>((model.getInterfaceLaw()));

  if (state_law == "classic")
    r_and_s.initStateEvolution();
  else if (state_law == "exponential")
    r_and_s.initExpStateEvolution(v0);
  else if (state_law == "hybrid")
    r_and_s.initHybridStateEvolution();
  else
    cRacklet::error("Unknown state evolution law: " + state_law);

  interfacer.createUniformInterface();

  r_and_s.setVelocityPredictor({0., 0., v0});

  model.setLoadingCase(load, psi, phi);
  model.updateLoads();

  DataDumper dumper(model);

  dumper.initVectorDumper("STD_top_z_vel.cra", _top_velocities, 2);
  dumper.initVectorDumper("STD_traction_z.cra", _interface_tractions, 2);
  dumper.initDumper("STD_state_variable.cra", _state_variable);
  dumper.initDumper("STD_friction_coefficient.cra", _friction_coefficient);
  dumper.initDumper("STD_frictional_strength.cra", _frictional_strength);

  UInt t = 0;

  while (t < nb_time_steps) {
    if (t == 5) {
      r_and_s.insertPerturbationFromFile("noise_field_" +
                                         std::to_string(nb_elements) + ".dat");
        std::cout << "Perturbation inserted at time step 5" << std::endl;
    }
    // Symplectic ordering: the stress (hence the interface velocity) is
    // evaluated at the current displacement, then the displacements are
    // advanced with that new velocity (u^{n+1} = u^n + dt v^{n+1}).
    model.fftOnDisplacements();
    model.computeStress();

    if (t == 0) {
      model.initInterfaceFields();
    } else
      model.computeInterfaceFields();

    model.updateDisplacements();
    model.increaseTimeStep();

    if (t % freq == 0) {
      std::cout << "Time step : " << t << " / " << nb_time_steps << std::endl;
      dumper.dumpAll();
    }
    ++t;
  }
  std::cout << "Simulation completed !" << std::endl;
  return 0;
}
