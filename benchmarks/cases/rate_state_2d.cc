/**
 * @file   rate_state_2d.cc
 *
 * @brief  2D mode-III rate-and-state friction along PMMA: steady sliding at
 *         3e-4 is destabilised by a state perturbation at step 5.
 *
 * Follows tests/friction/test_rate_and_state_PMMA.cc (512 elements, 20001
 * steps). Differences:
 *  - grid and number of steps come from the command line; the standard tier
 *    runs 256 elements for the test's 20001 steps
 *  - the test prints the maximum slip rate to stdout every 50 steps; this
 *    case prints nothing during the run
 */
/* -------------------------------------------------------------------------- */
#include "bench_common.hh"
#include "interfacer.hh"
#include "rate_and_state_law.hh"
#include "spectral_model.hh"
/* -------------------------------------------------------------------------- */

int main(int argc, char *argv[]) {
  bench::Options opt = bench::parseOptions(argc, argv, {"rate_state_2d", 512, 1, 20001});
  bench::Phases phases;
  const UInt nx = opt.nx;

  Real dom_size = 0.5;
  Real nu = 0.33, E = 7.98e8, cs = 500;
  UInt tcut = 100;
  Real load = 0.36e6, psi = 90, phi = 90;

  // Perturbation of the state variable
  Real k = 1.0, epsilon = 1e-7;

  SpectralModel model(nx, 0, dom_size, nu, E, cs, tcut,
                      "Benchmark rate_state_2d", opt.out);
  model.initModel();

  DataRegister::registerParameter<Real>("D_hom", 5e-7);
  DataRegister::registerParameter<Real>("f_0_hom", 0.285);
  DataRegister::registerParameter<Real>("a_hom", 0.005);
  DataRegister::registerParameter<Real>("b_hom", 0.075);
  DataRegister::registerParameter<Real>("v_star_hom", 1e-7);
  DataRegister::registerParameter<Real>("phi_star_hom", 0.00033);
  DataRegister::registerParameter<Real>("sigma_0", 1e6);

  Interfacer<_rate_and_state> interfacer(model);
  RateAndStateLaw &r_and_s = dynamic_cast<RateAndStateLaw &>(model.getInterfaceLaw());
  r_and_s.initStateEvolution();
  interfacer.createUniformInterface();

  model.setLoadingCase(load, psi, phi);
  model.updateLoads();
  r_and_s.setVelocityPredictor({0., 0., 3e-4});

  UInt probe = 3 * nx / 4;
  bench::ObservableLog log(opt);
  log.column("time", [&] { return model.getTime(); });
  log.column("max_shear_velocity_jump", [&] { return bench::fieldMax(_shear_velocity_jumps); });
  log.column("shear_velocity_jump_x0", [&] { return bench::fieldValue(_shear_velocity_jumps, 0); });
  log.column("min_state", [&] { return bench::fieldMin(_state_variable); });
  log.column("mean_state", [&] { return bench::fieldMean(_state_variable); });
  log.column("probe_state", [&] { return bench::fieldValue(_state_variable, probe); });
  log.column("probe_shear_traction", [&] { return bench::fieldValue(_interface_tractions, 3 * probe + 2); });
  phases.end("setup");

  for (UInt t = 0; t < opt.steps; ++t) {
    model.updateDisplacements();
    model.fftOnDisplacements();
    model.computeStress();
    if (t == 0)
      model.initInterfaceFields();
    else
      model.computeInterfaceFields();
    model.increaseTimeStep();
    if (t == 5)
      r_and_s.perturbState(epsilon, k);
    log.record(t + 1);
  }
  phases.end("solve");

  if (opt.dump)
    bench::FieldWriter(opt).write({{_top_displacements, "top_displacements"},
                                   {_bottom_displacements, "bottom_displacements"},
                                   {_top_velocities, "top_velocities"},
                                   {_bottom_velocities, "bottom_velocities"},
                                   {_interface_tractions, "interface_tractions"},
                                   {_frictional_strength, "frictional_strength"},
                                   {_state_variable, "state_variable"},
                                   {_friction_coefficient, "friction_coefficient"}});
  phases.end("dump");
  phases.report();
  return 0;
}
