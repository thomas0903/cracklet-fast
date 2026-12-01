/**
 * @file   rate_state_3d.cc
 *
 * @brief  3D mode-III regularized rate-and-state friction: steady sliding at
 *         v0 with a circular Gaussian slip-rate perturbation at step 5.
 *
 * C++ port of examples/python/003-mode-III-RAS-3D (128x128, 100 steps).
 * Differences:
 *  - C++ instead of Python, with the parameters of input_rate_and_state.cra
 *    set in code
 *  - grid and number of steps come from the command line; as in the example,
 *    the number of steps caps every mode history
 *  - the perturbation keeps the width it has in the example at 128x128
 *    (0.256 m) at every resolution; the example's width in elements is
 *    Nx/500/dx, which changes with the grid
 *  - the domain keeps square elements when nz != nx
 *  - the example writes six ASCII DataDumper files (state variable, friction
 *    coefficient, frictional strength, three top velocity components) every
 *    10 steps and plots the result; this case writes none of them
 */
/* -------------------------------------------------------------------------- */
#include "bench_common.hh"
#include "interfacer.hh"
#include "rate_and_state_law.hh"
#include "spectral_model.hh"
/* -------------------------------------------------------------------------- */

int main(int argc, char *argv[]) {
  bench::Options opt = bench::parseOptions(argc, argv, {"rate_state_3d", 128, 128, 100});
  bench::Phases phases;
  const UInt nx = opt.nx, nz = opt.nz;

  Real dom_sizex = 2.0;
  Real dom_sizez = dom_sizex * nz / nx; // square elements
  Real mu = 9e9, nu = 0.33, cs = 2738.6;
  Real E = 2 * mu * (1 + nu);
  UInt tcut = 100;
  Real load = 0.36e6, psi = 90, phi = 90;

  Real v0 = 1e-7;
  Real perturbation_width = 0.256;     // standard deviation [m]
  Real perturbation_amplitude = 0.01;  // peak slip rate

  DataRegister::registerParameter<Real>("D_hom", 5e-7);
  DataRegister::registerParameter<Real>("a_hom", 0.005);
  DataRegister::registerParameter<Real>("b_hom", 0.075);
  DataRegister::registerParameter<Real>("v_star_hom", 1e-7);
  DataRegister::registerParameter<Real>("phi_star_hom", 0.00033);
  DataRegister::registerParameter<Real>("sigma_0", 1e6);
  DataRegister::registerParameter<Real>("f_0_hom", 0.28);
  DataRegister::registerParameter<Real>("v0", v0);

  SpectralModel model({nx, nz}, opt.steps, {dom_sizex, dom_sizez}, nu, E, cs,
                      tcut, "Benchmark rate_state_3d", opt.out);
  model.initModel(0.1);

  Interfacer<_regularized_rate_and_state> interfacer(model);
  RateAndStateLaw &r_and_s = dynamic_cast<RateAndStateLaw &>(model.getInterfaceLaw());
  r_and_s.initRegularizedStateEvolution(v0);
  interfacer.createUniformInterface();
  r_and_s.setVelocityPredictor({0., 0., v0});

  model.setLoadingCase(load, psi, phi);
  model.updateLoads();

  std::vector<Real> dx = model.getElementSize();
  std::vector<Real> std_devs = {perturbation_width / dx[0], perturbation_width / dx[1]};

  UInt centre = opt.index(nx / 2, nz / 2);
  UInt off_centre = opt.index(3 * nx / 4, nz / 2);
  bench::ObservableLog log(opt);
  log.column("time", [&] { return model.getTime(); });
  log.column("max_shear_velocity_jump", [&] { return bench::fieldMax(_shear_velocity_jumps); });
  log.column("centre_shear_velocity_jump", [&] { return bench::fieldValue(_shear_velocity_jumps, centre); });
  log.column("off_centre_shear_velocity_jump", [&] { return bench::fieldValue(_shear_velocity_jumps, off_centre); });
  log.column("min_state", [&] { return bench::fieldMin(_state_variable); });
  log.column("mean_state", [&] { return bench::fieldMean(_state_variable); });
  log.column("centre_state", [&] { return bench::fieldValue(_state_variable, centre); });
  log.column("centre_frictional_strength", [&] { return bench::fieldValue(_frictional_strength, centre); });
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
      r_and_s.insertCircularGaussianPerturbation(std_devs, perturbation_amplitude, {0.5, 0.5});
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
