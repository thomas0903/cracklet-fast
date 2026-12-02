/**
 * @file   bimaterial_3d.cc
 *
 * @brief  3D bimaterial (aluminium/Homalite) mixed-mode fracture from a
 *         centred through crack, coupled cohesive law, regularized Coulomb
 *         contact.
 *
 * Follows tests/bima_fract_3d/test_alu_homa3d.cc (16x8, 200 steps).
 * Differences:
 *  - grid and number of steps come from the command line; as in the test, the
 *    number of steps caps every mode history
 *  - the seed crack is 1/8 of the domain length, which is the test's 2
 *    elements at 16x8, so that refining the grid does not shrink it
 *  - the test prints seven values to stdout every 10% of the steps; this case
 *    prints nothing during the run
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
      argc, argv, {"bimaterial_3d", 16, 8, 200});
  bench::Phases phases;
  const UInt nx = opt.nx, nz = opt.nz;

  Real dom_sizex = 1.0;
  Real dom_sizez = 1.0;
  Real crack_size = dom_sizex / 8;
  Real nu_top = 0.33, nu_bot = 0.35;
  Real E_top = 71e9, E_bot = 5.3e9;
  Real cs_top = 3100, cs_bot = 1263;
  UInt tcut = 100;

  Real load = 3e6, psi = 75, phi = 45;

  Real crit_n_open = 0.02e-3, crit_s_open = 0.02e-3;
  Real max_s_str = 5e6, max_n_str = 5e6;

  Real regularized_time_scale = 0.1;
  Real coef_frict = 0.25;
  auto contact_law = std::make_shared<RegularizedCoulombLaw>(
      coef_frict, regularized_time_scale, nx * nz);

  SpectralModel model({nx, nz}, opt.steps, {dom_sizex, dom_sizez}, nu_top,
                      nu_bot, E_top, E_bot, cs_top, cs_bot, tcut, tcut,
                      "Benchmark bimaterial_3d", opt.out);
  model.initModel(0.37);
  model.setLoadingCase(load, psi, phi);

  Interfacer<_linear_coupled_cohesive> interfacer(model);
  interfacer.createThroughCenteredCrack(crack_size, crit_n_open, crit_s_open,
                                        max_n_str, max_s_str);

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

  UInt probe = opt.index(3 * nx / 4, 0);
  bench::ObservableLog log(opt);
  log.column("time", [&] { return model.getTime(); });
  log.column("tip_x_row0", [&] { return Real(model.getCrackTipPosition(nx / 2, nx, 0)); });
  log.column("E_shear", [&] { return E_s.getIntegration(); });
  log.column("E_normal", [&] { return E_n.getIntegration(); });
  log.column("E_friction", [&] { return E_fr.getIntegration(); });
  log.column("probe_shear_jump", [&] { return bench::fieldValue(_shear_displacement_jumps, probe); });
  log.column("probe_normal_jump", [&] { return bench::fieldValue(_normal_displacement_jumps, probe); });
  log.column("probe_shear_strength", [&] { return bench::fieldValue(_shear_strength, probe); });
  log.column("max_shear_velocity_jump", [&] { return bench::fieldMax(_shear_velocity_jumps); });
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
