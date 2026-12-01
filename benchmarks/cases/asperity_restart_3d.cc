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
 * --steps counts the 3D steps only. The 2D phase length depends on --nx
 * (about 0.175 * nx * 100 steps) and is reported as launch_2d_s; solve_s
 * covers phases 2 and 3 including their model construction and restart file
 * I/O.
 *
 * Differences from single_asp_3d.cc:
 *  - the toughness ratio (3), the asperity position (2.25 Griffith lengths)
 *    and the loading angle (0) are fixed instead of read from the command line
 *  - the 3D phase is split in two by the extra 3D pause and restart
 *  - the 3D phases run the requested number of steps instead of stopping when
 *    the crack tip reaches 55% of the domain
 *  - the 2D phase runs on as many threads as the 3D phases (the example tries
 *    to run it on one thread, but that code compiles away, see README.md)
 *  - nz may differ from nx/4; the elements stay square
 *  - without --output: no DataDumper output (the example writes the normal
 *    velocity jump and the crack state over the whole interface every 10
 *    steps and an observation-point file every other step), no crack tip
 *    search every step, and no progress printout
 * With --output the 3D phases write the example's files and search the crack
 * tip every step as the example does; phase 3 writes its files with the
 * suffix _after_restart, since DataDumper would overwrite the phase 2 files.
 * The progress printout is left out in both modes.
 */
/* -------------------------------------------------------------------------- */
#include "bench_common.hh"
#include "cohesive_law.hh"
#include "data_dumper.hh"
#include "interfacer.hh"
#include "simulation_driver.hh"
#include "spectral_model.hh"
#include <memory>
/* -------------------------------------------------------------------------- */

int main(int argc, char *argv[]) {
  bench::Options defaults{"asperity_restart_3d", 64, 16, 400};
  defaults.has_output = true;
  bench::Options opt = bench::parseOptions(argc, argv, defaults);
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
  UInt x_tip = 0; // crack tip searched every step with --output, as in the example
  bench::ObservableLog log(opt);
  log.column("time", [&] { return model->getTime(); });
  log.column("tip_x_asperity_row", [&] { return Real(model->getCrackTipPosition(0, nx, probe_z)); });
  log.column("tip_x_row0", [&] { return Real(model->getCrackTipPosition(0, nx, 0)); });
  log.column("probe_normal_traction", [&] { return bench::fieldValue(_interface_tractions, 3 * probe + 1); });
  log.column("probe_normal_strength", [&] { return bench::fieldValue(_normal_strength, probe); });
  log.column("probe_normal_jump", [&] { return bench::fieldValue(_normal_displacement_jumps, probe); });
  log.column("max_normal_velocity_jump", [&] { return bench::fieldMax(_normal_velocity_jumps); });

  // Observation points of the example: every 5th element from the asperity
  // edge over 2.5 Griffith lengths, on four rows between 1.25 and 2 G_length.
  std::vector<UInt> obs_points;
  for (Real z : {1.25, 1.5, 1.75, 2.0}) {
    UInt iz = z * G_length / dz;
    for (UInt ix = (asperx - asper_radius) / dx; dx * ix < asperx - asper_radius + 2.5 * G_length; ix += 5)
      obs_points.push_back(iz * nx + ix);
  }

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

    DataDumper dumper(*model);
    const std::string suffix = phase == 2 ? "" : "_after_restart";
    if (opt.output) {
      dumper.initPointsDumper("mid-points_fields" + suffix + ".cra",
                              {_interface_tractions, _normal_strength, _normal_displacement_jumps,
                               _normal_velocity_jumps},
                              obs_points, _binary);
      dumper.initDumper("ST_Diagram_nor_velo_jump" + suffix + ".cra", _normal_velocity_jumps, 1.0, 1, 0, _binary);
      dumper.initDumper("ST_Diagram_id" + suffix + ".cra", _id_crack, 1.0, 1, 0, _binary);
    }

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
      if (opt.output) {
        x_tip = model->getCrackTipPosition(0, nx);
        if (t % 10 == 0)
          dumper.dumpAll();
        else
          dumper.dump("mid-points_fields" + suffix + ".cra");
      }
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
