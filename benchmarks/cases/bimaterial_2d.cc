/**
 * @file   bimaterial_2d.cc
 *
 * @brief  2D bimaterial (aluminium/Homalite) mixed-mode fracture from a
 *         centred crack, coupled cohesive law, regularized Coulomb contact,
 *         fracture, friction and radiated energy integrators.
 *
 * Follows tests/bima_fract/test_bima_fract.cc (2048 elements, 3500 steps).
 * Differences:
 *  - grid and number of steps come from the command line; as in the test, the
 *    number of steps caps every mode history
 *  - the test writes the integrators to energetics.cra (text, DataDumper) and
 *    prints eight values to stdout every 1% of the steps; this case does
 *    neither
 */
/* -------------------------------------------------------------------------- */
#include "bench_common.hh"
#include "cohesive_law.hh"
#include "interfacer.hh"
#include "regularized_coulomb_law.hh"
#include "spectral_model.hh"
/* -------------------------------------------------------------------------- */

int main(int argc, char *argv[]) {
  bench::Options opt = bench::parseOptions(argc, argv, {"bimaterial_2d", 2048, 1, 3500});
  bench::Phases phases;
  const UInt nx = opt.nx;

  Real dom_size = 1.0;
  Real crack_size = 0.05;
  Real nu_top = 0.33, nu_bot = 0.35;
  Real E_top = 71e9, E_bot = 5.3e9;
  Real cs_top = 3100, cs_bot = 1263;
  UInt tcut = 100;

  Real load = 3e6, psi = 75, phi = 0;

  Real crit_n_open = 0.02e-3, crit_s_open = 0.02e-3;
  Real max_s_str = 5e6, max_n_str = 5e6;

  Real regularized_time_scale = 0.1;
  Real coef_frict = 0.25;
  auto contact_law = std::make_shared<RegularizedCoulombLaw>(
      coef_frict, regularized_time_scale, nx);

  SpectralModel model(nx, opt.steps, dom_size, nu_top, nu_bot, E_top, E_bot,
                      cs_top, cs_bot, tcut, tcut, "Benchmark bimaterial_2d",
                      opt.out);
  model.initModel(0.4);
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
  std::vector<UInt> all(nx);
  for (UInt i = 0; i < nx; ++i)
    all[i] = i;
  std::vector<Real> dx = model.getElementSize();
  Integrator E_s(left, _shear_fracture_energy, 0., dx[0] * dx[1]);
  Integrator E_n(left, _normal_fracture_energy, 0., dx[0] * dx[1]);
  Integrator E_fr(left, _frictional_energy, 0., dx[0] * dx[1]);
  Integrator E_q(all, _radiated_energy, 0., dx[0] * dx[1]);
  model.registerComputer("efrac_shear_left", &E_s);
  model.registerComputer("efrac_normal_left", &E_n);
  model.registerComputer("efric_left", &E_fr);
  model.registerComputer("radiated_energy", &E_q);

  UInt probe = 3 * nx / 4;
  bench::ObservableLog log(opt);
  log.column("time", [&] { return model.getTime(); });
  log.column("tip_x_right", [&] { return Real(model.getCrackTipPosition(nx / 2, nx)); });
  log.column("E_shear", [&] { return E_s.getIntegration(); });
  log.column("E_normal", [&] { return E_n.getIntegration(); });
  log.column("E_friction", [&] { return E_fr.getIntegration(); });
  log.column("E_radiated", [&] { return E_q.getIntegration(); });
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
