/**
 * @file   mode2_rate_state.cc
 *
 * @brief  Mode-II rate-and-state friction on a homogeneous interface: steady
 *         sliding destabilised by a perturbation of the state variable at
 *         step 5, in 2D or in 3D.
 *
 * One of the two programs the upstream maintainers run in production:
 * examples/005_friction/mode_II_rate_and_state.cc with its open-ended loop
 * replaced by a number of time steps. With nz = 1 (no --nz) this is that
 * example in 2D. With --nz it is its 3D analogue at the size of a production
 * run's grid: single material, nb_time_steps = 0 so every mode keeps its full
 * cut-off history, tcut = 100, beta = 0.2 (the default of
 * SpectralModel::initModel).
 *
 * Common to both, as in the example: PMMA-like solid (mu 3 GPa, rho 1200,
 * nu 0.33), domain 0.5 m, uniform shear load 0.35 MPa along x (psi 90,
 * phi 0), the standard rate-and-state law (_rate_and_state,
 * initStateEvolution()), velocity predictor along x before the steady state
 * is computed, state perturbation after step 5.
 *
 * The example reads its law parameters from input_PMMA.dat, which is not in
 * the upstream repository. This case uses the PMMA parameters of
 * input_pulse_PMMA.dat in the same directory (D 5e-7 m, f0 0.28, a 0.005,
 * b 0.075, v* 1e-7 m/s, phi* 3.3e-4 s, sigma0 1 MPa, velocity predictor
 * 1e-7 m/s) and k = 1; tests/friction/test_rate_and_state_PMMA.cc uses the
 * same D, a, b, v*, phi* and k (with f0 0.285). The steady state at 0.35 MPa
 * is then sliding at about 6e-4 m/s on the velocity-weakening branch.
 *
 * The closest 3D program upstream is examples/python/003-mode-III-RAS-3D
 * (mode_III_RAS_3D.py, the source of rate_state_3d): mode III, the
 * regularised law, beta 0.1, histories capped at the number of steps, and a
 * Gaussian perturbation of the slip rate (insertCircularGaussianPerturbation)
 * at step 5. This case keeps what the maintainers named instead: mode II, the
 * standard law, beta 0.2, full histories, and a perturbation of the state.
 *
 * Differences from the example:
 *  - the example perturbs the state by epsilon sin(2 pi k x / L) with
 *    epsilon = 1e-7 s, a relative change of about 1e-4. From there the
 *    instability needs far more steps than a benchmark can afford to leave
 *    the quasi-static phase, so this case starts it closer to instability:
 *    in 2D it calls perturbState with epsilon = 0.99 times the mean state at
 *    step 5 (k = 1 as before); in 3D, where perturbState(epsilon, k) would
 *    run along the flattened element index, it lowers the state in a
 *    circular Gaussian patch in the centre (insertCircularGaussianPerturbation
 *    State, standard deviation 0.1 m, by 99% at the centre). What follows is
 *    a slow acceleration, not a dynamic rupture: in 2D the slip rate rises to
 *    about 1e-2 m/s over the whole interface by about step 6000 at 512
 *    elements, and the interface then slides uniformly at about 9.9e-3 m/s;
 *    in 3D at 256x256 the patch first slips at about 1 cm/s, then the slip
 *    rate grows slowly over a widening region (after 1000 steps maximum
 *    4.2 mm/s, mean 2.2 mm/s). The work per step (one Newton solve per
 *    element) is that of a production run either way.
 *  - the example's loop runs until the slip rate at x = L/4 passes the
 *    velocity of minimum friction; this case runs --steps steps
 *  - the example writes five binary DataDumper files every 200 steps and
 *    prints progress; this case writes none of them and prints nothing
 *  - 3D: square elements (domain 0.5 m x 0.5 m for a square grid)
 */
/* -------------------------------------------------------------------------- */
#include "bench_common.hh"
#include "interfacer.hh"
#include "rate_and_state_law.hh"
#include "spectral_model.hh"
#include <memory>
/* -------------------------------------------------------------------------- */

int main(int argc, char *argv[]) {
  bench::Options defaults{"mode2_rate_state", 512, 1, 20000};
  defaults.any_dim = true;
  bench::Options opt = bench::parseOptions(argc, argv, defaults);
  opt.name += opt.is3d() ? "_3d" : "_2d";
  bench::Phases phases;
  const UInt nx = opt.nx, nz = opt.nz;

  Real mu = 3e9, rho = 1200, nu = 0.33;
  Real E = 2 * mu * (1 + nu);
  Real cs = std::sqrt(mu / rho);
  UInt tcut = 100;
  Real load = 0.35e6, psi = 90, phi = 0;

  Real dom_sizex = 0.5;
  Real dom_sizez = dom_sizex * nz / nx; // square elements in 3D

  // Perturbation: relative depth of the dip in the state variable, and in 3D
  // the standard deviation of the Gaussian patch.
  Real perturbation_depth = 0.99;
  Real perturbation_width = 0.1; // [m]

  std::unique_ptr<SpectralModel> model;
  if (opt.is3d())
    model = std::make_unique<SpectralModel>(std::vector<UInt>{nx, nz}, 0,
                                            std::vector<Real>{dom_sizex, dom_sizez}, nu, E, cs, tcut,
                                            "Benchmark " + opt.name, opt.out);
  else
    model = std::make_unique<SpectralModel>(nx, 0, dom_sizex, nu, E, cs, tcut,
                                            "Benchmark " + opt.name, opt.out);
  model->initModel();

  // In the example: model.readInputFile("input_PMMA.dat"), see above.
  DataRegister::registerParameter<Real>("D_hom", 5e-7);
  DataRegister::registerParameter<Real>("f_0_hom", 0.28);
  DataRegister::registerParameter<Real>("a_hom", 0.005);
  DataRegister::registerParameter<Real>("b_hom", 0.075);
  DataRegister::registerParameter<Real>("v_star_hom", 1e-7);
  DataRegister::registerParameter<Real>("phi_star_hom", 0.00033);
  DataRegister::registerParameter<Real>("sigma_0", 1e6);
  Real k = 1.0;
  Real v_predictor = 1e-7;

  Real theta = 5. / 18.;
  DataRegister::registerParameter("theta", theta);

  Interfacer<_rate_and_state> interfacer(*model);
  RateAndStateLaw &r_and_s = dynamic_cast<RateAndStateLaw &>(model->getInterfaceLaw());
  r_and_s.initStateEvolution();
  interfacer.createUniformInterface();

  model->setLoadingCase(load, psi, phi);
  model->updateLoads();
  r_and_s.setVelocityPredictor({v_predictor, 0., 0.});

  std::vector<Real> dx = model->getElementSize();
  UInt centre = opt.index(nx / 2, nz / 2);
  UInt quarter = opt.index(nx / 4, nz / 2); // the example's observation point
  bench::ObservableLog log(opt);
  log.column("time", [&] { return model->getTime(); });
  log.column("max_shear_velocity_jump", [&] { return bench::fieldMax(_shear_velocity_jumps); });
  log.column("quarter_shear_velocity_jump", [&] { return bench::fieldValue(_shear_velocity_jumps, quarter); });
  log.column("centre_shear_velocity_jump", [&] { return bench::fieldValue(_shear_velocity_jumps, centre); });
  log.column("mean_shear_velocity_jump", [&] { return bench::fieldMean(_shear_velocity_jumps); });
  log.column("min_state", [&] { return bench::fieldMin(_state_variable); });
  log.column("mean_state", [&] { return bench::fieldMean(_state_variable); });
  log.column("quarter_state", [&] { return bench::fieldValue(_state_variable, quarter); });
  log.column("quarter_shear_traction", [&] { return bench::fieldValue(_interface_tractions, 3 * quarter); });
  phases.end("setup");

  bench::TailTimer tail(opt.steps);
  for (UInt t = 0; t < opt.steps; ++t) {
    tail.beforeStep(t);
    model->updateDisplacements();
    model->fftOnDisplacements();
    model->computeStress();
    if (t == 0)
      model->initInterfaceFields();
    else
      model->computeInterfaceFields();
    model->increaseTimeStep();
    if (t == 5) {
      if (opt.is3d())
        r_and_s.insertCircularGaussianPerturbationState(
            {perturbation_width / dx[0], perturbation_width / dx[1]}, perturbation_depth, {0.5, 0.5});
      else
        r_and_s.perturbState(perturbation_depth * bench::fieldMean(_state_variable), k);
    }
    log.record(t + 1);
  }
  phases.add("tail", tail.seconds());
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
