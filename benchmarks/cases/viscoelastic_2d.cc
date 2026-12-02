/**
 * @file   viscoelastic_2d.cc
 *
 * @brief  2D fracture with the viscoelastic coupled cohesive law under a
 *         far-field load ramped every step, regularized Coulomb contact.
 *
 * Follows tests/cohesive_law_viscoelastic/test_cohesive_viscoelastic.cc
 * (8 elements, 10000 steps). Differences:
 *  - grid and number of steps come from the command line, and the
 *    parameters of input_viscoelastic.cra are set in code
 *  - the load ramp is per step, as in the test, so a finer grid sees a faster
 *    ramp in physical time
 *  - the test calls setLoadingCase with its default write=true every step,
 *    which appends the loading to Simulation_Summary.cra and Parameters.cra
 *    (flushed each time); this case passes write=false
 *  - the test writes the crack state (text, DataDumper) and prints to stdout
 *    every 100 steps; this case does neither
 */
/* -------------------------------------------------------------------------- */
#include "bench_common.hh"
#include "cohesive_law_viscoelastic.hh"
#include "interfacer.hh"
#include "regularized_coulomb_law.hh"
#include "spectral_model.hh"
/* -------------------------------------------------------------------------- */

int main(int argc, char *argv[]) {
  bench::Options opt = bench::parseOptions(argc, argv, {"viscoelastic_2d", 8, 1, 10000});
  bench::Phases phases;
  const UInt nx = opt.nx;

  Real dom_size = 0.00025;
  Real E = 5.3e9, nu = 0.35, cs = 1263;
  UInt tcut = 100;
  Real load = 0.75e3, psi = 45, phi = 45;

  DataRegister::registerParameter<Real>("critical_normal_opening", 0.02e-3);
  DataRegister::registerParameter<Real>("critical_shear_opening", 0.02e-3);
  DataRegister::registerParameter<Real>("max_normal_strength", 9e6);
  DataRegister::registerParameter<Real>("max_shear_strength", 9e6);
  DataRegister::registerParameter<Real>("lim_velocity", 5e-2);

  Real dx = dom_size / nx;
  Real propagation_domain = 0.75 * dom_size;

  Real regularized_time_scale = 0.1;
  Real coef_frict = 0.25;
  auto contact_law = std::make_shared<RegularizedCoulombLaw>(
      coef_frict, regularized_time_scale, nx);

  SpectralModel model(nx, 0, dom_size, nu, E, cs, tcut,
                      "Benchmark viscoelastic_2d", opt.out);
  model.initModel(0.1);
  model.setLoadingCase(0, psi, phi);

  Interfacer<_viscoelastic_coupled_cohesive> interfacer(model);
  interfacer.createUniformInterface();

  CohesiveLawViscoelastic &cohesive_law =
      dynamic_cast<CohesiveLawViscoelastic &>(model.getInterfaceLaw());
  cohesive_law.preventSurfaceOverlapping(contact_law);
  cohesive_law.initLinearFormulation();

  interfacer.createThroughCrack(0, 2 * dx);
  interfacer.createThroughWall(propagation_domain, dom_size);

  model.updateLoads();
  model.initInterfaceFields();

  UInt probe = std::min<UInt>(3, nx - 1);
  bench::ObservableLog log(opt);
  log.column("time", [&] { return model.getTime(); });
  log.column("tip_x", [&] { return Real(model.getCrackTipPosition(0, nx)); });
  log.column("probe_shear_jump", [&] { return bench::fieldValue(_shear_displacement_jumps, probe); });
  log.column("probe_normal_jump", [&] { return bench::fieldValue(_normal_displacement_jumps, probe); });
  log.column("probe_normal_strength", [&] { return bench::fieldValue(_normal_strength, probe); });
  log.column("max_normal_velocity_jump", [&] { return bench::fieldMax(_normal_velocity_jumps); });
  phases.end("setup");

  const UInt top = 250000;
  for (UInt t = 0; t < opt.steps; ++t) {
    UInt load_factor = std::min(84 * t, top);
    model.setLoadingCase(load_factor * load, psi, phi, false);
    model.updateLoads();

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
