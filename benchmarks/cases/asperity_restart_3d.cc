/**
 * @file   asperity_restart_3d.cc
 *
 * @brief  3D single-material mode-I fracture towards a tougher circular
 *         asperity, started from a 2D simulation and paused/restarted once.
 *
 * Follows examples/003_3d_asperity/single_asp_3d.cc (toughness ratio 3,
 * asperity centre at 2.25 Griffith lengths) and adds a 3D pause/restart in the
 * style of tests/asperity_3d/test_asperity_restart.cc:
 *
 *   phase 1  2D model, crack grown artificially to 1.75 Griffith lengths
 *            (SimulationDriver::launchCrack), then pauseModel()
 *   phase 2  3D model restarted from the 2D files (restartModel(true)),
 *            runs steps/2 steps, then pauseModel() into restart_3d/
 *   phase 3  new 3D model restarted from restart_3d/ (restartModel()),
 *            runs the remaining steps
 *
 * Unlike the example, the 3D phases always run the requested number of steps
 * instead of stopping when the crack reaches 55% of the domain. The 2D phase
 * runs on as many threads as the 3D phases. --steps counts the 3D steps only;
 * the 2D phase length depends on --nx (about 0.175 * nx * 100 steps) and is
 * reported as launch_2d_s; solve_s covers phases 2 and 3 including their
 * model construction and restart file I/O.
 */
/* -------------------------------------------------------------------------- */
#include "bench_common.hh"
#include "cohesive_law.hh"
#include "interfacer.hh"
#include "simulation_driver.hh"
#include "spectral_model.hh"
#include <memory>
/* -------------------------------------------------------------------------- */

int main(int argc, char *argv[]) {
  bench::Options opt = bench::parseOptions(argc, argv, {"asperity_restart_3d", 64, 16, 400});
  bench::Phases phases;
  const UInt nx = opt.nx, nz = opt.nz;

  Real nu = 0.35, E = 5.3e9, cs = 1263;
  UInt tcut = 100;
  Real load = 1e6, psi = 0, phi = 0;

  Real crit_n_open = 0.02e-3 * std::sqrt(10.);
  Real crit_s_open = 0.02e-3 * std::sqrt(10.);
  Real max_n_str = 5e6 / std::sqrt(10.);
  Real max_s_str = 5e6 / std::sqrt(10.);
  Real G_length = crit_n_open * max_n_str / (load * load * M_PI) * E / (1 - nu * nu);

  Real dom_sizex = 10 * G_length;
  Real dom_sizez = dom_sizex * nz / nx; // square elements, 2.5 G_length at nz = nx/4
  Real dx = dom_sizex / nx;
  Real dz = dom_sizez / nz;
  Real crack_size = 2 * dx;

  Real ratio = 3.;
  Real asper_radius = 0.5 * G_length;
  Real asperx = 2.25 * G_length;
  Real asperz = 0.5 * dom_sizez;

  const std::string name = "Benchmark asperity_restart_3d";
  const std::string dir_2d = opt.out + "2d_outputs/";
  bench::makeDirectories(dir_2d);

  // Phase 1: 2D crack launch, paused into 2d_outputs/restart_files/
  {
    SpectralModel model(nx, 0, dom_sizex, nu, E, cs, tcut, name, dir_2d);
    SimulationDriver driver(model);
    Interfacer<_linear_coupled_cohesive> interfacer(model);
    DataRegister::registerParameter("critical_normal_opening", crit_n_open);
    DataRegister::registerParameter("critical_shear_opening", crit_s_open);
    DataRegister::registerParameter("max_normal_strength", max_n_str);
    DataRegister::registerParameter("max_shear_strength", max_s_str);
    interfacer.createUniformInterface();
    interfacer.createThroughCrack(0., crack_size);
    interfacer.createThroughWall(0.95 * dom_sizex, dom_sizex);
    CohesiveLaw &cohesive_law = dynamic_cast<CohesiveLaw &>(model.getInterfaceLaw());
    cohesive_law.preventSurfaceOverlapping(nullptr);
    cohesive_law.initRegularFormulation();
    driver.initConstantLoading(load, psi, phi);
    driver.launchCrack(0., 1.75 * G_length, 0.025);
    model.pauseModel();
  }
  phases.end("launch_2d");

  // One 3D model at a time; the observables read whichever is alive.
  std::unique_ptr<SpectralModel> model;
  UInt probe_x = (asperx - asper_radius) / dx;
  UInt probe_z = asperz / dz;
  UInt probe = opt.index(probe_x, probe_z);
  bench::ObservableLog log(opt);
  log.column("time", [&] { return model->getTime(); });
  log.column("tip_x_asperity_row", [&] { return Real(model->getCrackTipPosition(0, nx, probe_z)); });
  log.column("tip_x_row0", [&] { return Real(model->getCrackTipPosition(0, nx, 0)); });
  log.column("probe_normal_traction", [&] { return bench::fieldValue(_interface_tractions, 3 * probe + 1); });
  log.column("probe_normal_strength", [&] { return bench::fieldValue(_normal_strength, probe); });
  log.column("probe_normal_jump", [&] { return bench::fieldValue(_normal_displacement_jumps, probe); });
  log.column("max_normal_velocity_jump", [&] { return bench::fieldMax(_normal_velocity_jumps); });

  const UInt pause_step = opt.steps / 2;
  for (UInt phase = 2; phase <= 3; ++phase) {
    // Destroy the previous model first: its destructor clears the global
    // DataRegister that the new model fills in its constructor.
    model.reset();
    model = std::make_unique<SpectralModel>(std::vector<UInt>{nx, nz}, 0,
                                            std::vector<Real>{dom_sizex, dom_sizez},
                                            nu, E, cs, tcut, name, opt.out);
    SimulationDriver driver(*model);
    Interfacer<_linear_coupled_cohesive> interfacer(*model);
    interfacer.createRightPropagatingCrackRoundAsp(
        crack_size, crit_n_open, crit_s_open, max_n_str, max_s_str,
        asper_radius, {asperx, asperz}, std::sqrt(ratio), std::sqrt(ratio));
    interfacer.createThroughWall(0.95 * dom_sizex, dom_sizex);
    CohesiveLaw &cohesive_law = dynamic_cast<CohesiveLaw &>(model->getInterfaceLaw());
    cohesive_law.preventSurfaceOverlapping(nullptr);
    cohesive_law.initRegularFormulation();
    driver.initConstantLoading(load, psi, phi);

    // The model constructor resets restart_dir, so set it afterwards.
    if (phase == 2) {
      DataRegister::restart_dir = "2d_outputs/restart_files/";
      model->restartModel(true);
    } else {
      DataRegister::restart_dir = "restart_3d/";
      model->restartModel();
    }

    UInt first = phase == 2 ? 0 : pause_step;
    UInt last = phase == 2 ? pause_step : opt.steps;
    for (UInt t = first; t < last; ++t) {
      driver.solveStep();
      log.record(t + 1);
    }

    if (phase == 2) {
      DataRegister::restart_dir = "restart_3d/";
      model->pauseModel();
    }
  }
  phases.end("solve");

  if (opt.dump)
    bench::FieldWriter(opt).write(bench::cohesiveFields());
  phases.end("dump");
  phases.report();
  return 0;
}
