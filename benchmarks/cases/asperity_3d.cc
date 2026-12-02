/**
 * @file   asperity_3d.cc
 *
 * @brief  Headline 3D case: bimaterial interface (aluminium/Homalite-like),
 *         coupled linear cohesive law, a circular asperity ahead of a
 *         right-propagating crack, regularized Coulomb contact.
 *
 * Follows tests/asperity_3d/test_asperity.cc (64x16, 600 steps). Differences:
 *  - grid and number of steps come from the command line; as in the test, the
 *    number of steps is passed to SpectralModel, which caps every mode
 *    history at that length
 *  - the test prints seven values to stdout every 10% of the steps; this case
 *    prints nothing during the run and logs its observables only with --dump
 */
/* -------------------------------------------------------------------------- */
#include "bench_common.hh"
#include "cohesive_law.hh"
#include "interfacer.hh"
#include "regularized_coulomb_law.hh"
#include "spectral_model.hh"
/* -------------------------------------------------------------------------- */

int main(int argc, char *argv[]) {
  bench::Options opt = bench::parseOptions(
      argc, argv, {"asperity_3d", 64, 16, 600});
  bench::Phases phases;
  const UInt nx = opt.nx, nz = opt.nz;

  Real dom_sizex = 1.0;
  Real dom_sizez = dom_sizex / 4;
  Real crack_size = 0.2 * dom_sizex;
  Real nu_top = 0.33, nu_bot = 0.35;
  Real E_top = 71e9, E_bot = 53e9;
  Real cs_top = 3100, cs_bot = 1263;
  UInt tcut = 100;

  Real load = 3e6, psi = 0, phi = 0;

  Real crit_n_open = 0.02e-3, crit_s_open = 0.02e-3;
  Real max_s_str = 5e6, max_n_str = 5e6;
  Real asperity_ratio = 1.5;

  Real regularized_time_scale = 0.1;
  Real coef_frict = 0.25;
  auto contact_law = std::make_shared<RegularizedCoulombLaw>(
      coef_frict, regularized_time_scale, nx * nz);

  SpectralModel model({nx, nz}, opt.steps, {dom_sizex, dom_sizez}, nu_top,
                      nu_bot, E_top, E_bot, cs_top, cs_bot, tcut, tcut,
                      "Benchmark asperity_3d", opt.out);
  model.initModel(0.37);
  model.setLoadingCase(load, psi, phi);

  Interfacer<_linear_coupled_cohesive> interfacer(model);
  interfacer.createRightPropagatingCrackRoundAsp(
      crack_size, crit_n_open, crit_s_open, max_n_str, max_s_str,
      dom_sizez / 8, {0.4 * dom_sizex, 0.5 * dom_sizez}, asperity_ratio);
  interfacer.createThroughWall(0.8, 1.0);

  CohesiveLaw &cohesive_law = dynamic_cast<CohesiveLaw &>(model.getInterfaceLaw());
  cohesive_law.preventSurfaceOverlapping(contact_law);
  cohesive_law.initRegularFormulation();

  model.updateLoads();
  model.initInterfaceFields();

  std::vector<UInt> left = bench::leftHalf(opt);
  std::vector<Real> dx = model.getElementSize();
  Integrator E_s(left, _shear_fracture_energy, 0., dx[0] * dx[1]);
  Integrator E_n(left, _normal_fracture_energy, 0., dx[0] * dx[1]);
  Integrator E_fr(left, _frictional_energy, 0., dx[0] * dx[1]);
  model.registerComputer("efrac_shear_left", &E_s);
  model.registerComputer("efrac_normal_left", &E_n);
  model.registerComputer("efric_left", &E_fr);

  // Probe at the centre of the interface, as in the upstream test.
  UInt probe = opt.index(nx / 2 - 1, nz / 2 - 1);
  UInt mid_row = nz / 2;
  bench::ObservableLog log(opt);
  log.column("time", [&] { return model.getTime(); });
  log.column("tip_x_mid_row", [&] { return Real(model.getCrackTipPosition(0, nx, mid_row)); });
  log.column("E_shear", [&] { return E_s.getIntegration(); });
  log.column("E_normal", [&] { return E_n.getIntegration(); });
  log.column("E_friction", [&] { return E_fr.getIntegration(); });
  log.column("probe_shear_jump", [&] { return bench::fieldValue(_shear_displacement_jumps, probe); });
  log.column("probe_normal_jump", [&] { return bench::fieldValue(_normal_displacement_jumps, probe); });
  log.column("probe_shear_strength", [&] { return bench::fieldValue(_shear_strength, probe); });
  log.column("probe_normal_strength", [&] { return bench::fieldValue(_normal_strength, probe); });
  log.column("max_normal_velocity_jump", [&] { return bench::fieldMax(_normal_velocity_jumps); });
  phases.end("setup");

  for (UInt t = 0; t < opt.steps; ++t) {
    model.updateDisplacements();
    model.fftOnDisplacements();
    model.computeStress();
    model.computeInterfaceFields();
    model.increaseTimeStep();
    log.record(t + 1);
  }
  phases.end("solve");

  if (opt.dump)
    bench::FieldWriter(opt).write(bench::cohesiveFields());
  phases.end("dump");
  phases.report();
  return 0;
}
