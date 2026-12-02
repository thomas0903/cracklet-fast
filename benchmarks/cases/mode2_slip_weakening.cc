/**
 * @file   mode2_slip_weakening.cc
 *
 * @brief  Mode-II rupture on a homogeneous interface with the linear
 *         slip-weakening (cohesive) law, in 2D or in 3D.
 *
 * One of the two programs the upstream maintainers run in production:
 * examples/005_friction/mode_II_slip_weakening.cc. With nz = 1 (no --nz) this
 * is that example in 2D. With --nz it is its 3D analogue at the size of a
 * production run's grid: same material, law, load and domain length, single
 * material, nb_time_steps = 0 so every mode keeps its full cut-off history,
 * tcut = 100, beta = 0.2 (the default of SpectralModel::initModel).
 *
 * Common to both: PMMA-like solid (mu 3 GPa, rho 1200, nu 0.35), uniform
 * shear load 1 MPa along x (psi 90, phi 0), linear coupled cohesive law with
 * peak strength 5 MPa and critical opening 0.02 mm, preventSurfaceOverlapping
 * (nullptr) and initRegularFormulation() as in the example, domain 15 Griffith
 * lengths along x.
 *
 * 2D, differences from the example:
 *  - grid and number of steps come from the command line (the example takes
 *    them from argv as well); the steps of launchCrack count towards --steps
 *  - the example calls launchCrack(L/2, 1.75 G/2, 0.075), which grows the
 *    seed crack to 0.875 Griffith lengths G in total, below the critical
 *    length G of this load: with upstream at 1024 elements the crack stops
 *    once the launch ends and the slip rates die away. This case launches it
 *    to 1.75 G, so that it runs on by itself to the edge of the domain
 *  - the example searches the crack tip every step and stops early when it
 *    reaches 90% of the domain; this case always runs --steps steps, so that a run never ends at a
 *    different step in upstream and in the fork (the standard tier is sized
 *    so that the tip gets there near the end of the run)
 *  - the example writes four text DataDumper files every 10 steps and prints
 *    progress; this case writes none of them and prints nothing
 *
 * 3D, the analogue: square elements (domain 15 x 15 Griffith lengths for a
 * square grid). launchCrack grows a crack along x through the whole width in
 * z, which would leave the problem uniform in z. Instead the run starts from
 * a broken circular patch of radius one Griffith length in the centre
 * (strength set to the residual strength, as createThroughCrack does), above
 * the critical size, so the crack grows on its own from the first step: as
 * mode II along x and mode III along z.
 */
/* -------------------------------------------------------------------------- */
#include "bench_common.hh"
#include "cohesive_law.hh"
#include "interfacer.hh"
#include "simulation_driver.hh"
#include "spectral_model.hh"
#include <memory>
/* -------------------------------------------------------------------------- */

namespace {

/// Break the elements within `radius` of the domain centre: strength set to
/// the residual strength and crack state to 2, as createThroughCrack does
/// along a band.
void createCircularCrack(const bench::Options &opt, const std::vector<Real> &dx, Real radius) {
  std::vector<Real> &nor_strength = *DataRegister::readData(_normal_strength).vec_double;
  std::vector<Real> &shr_strength = *DataRegister::readData(_shear_strength).vec_double;
  const std::vector<Real> &res_nor = *DataRegister::readData(_residual_normal_strength).vec_double;
  const std::vector<Real> &res_shr = *DataRegister::readData(_residual_shear_strength).vec_double;
  std::vector<UInt> &id_crack = *DataRegister::readData(_id_crack).vec_uint;
  for (UInt ix = 0; ix < opt.nx; ++ix) {
    for (UInt iz = 0; iz < opt.nz; ++iz) {
      Real x = (Real(ix) + 0.5 - 0.5 * opt.nx) * dx[0];
      Real z = (Real(iz) + 0.5 - 0.5 * opt.nz) * dx[1];
      if (x * x + z * z <= radius * radius) {
        UInt i = opt.index(ix, iz);
        nor_strength[i] = res_nor[i];
        shr_strength[i] = res_shr[i];
        id_crack[i] = 2;
      }
    }
  }
}

Real fractionInState(UInt state) {
  Real count = 0;
  bench::visitField(_id_crack, [&](const auto &ids) {
    for (auto id : ids)
      count += id == state;
    count /= ids.size();
  });
  return count;
}

} // namespace

int main(int argc, char *argv[]) {
  bench::Options defaults{"mode2_slip_weakening", 1024, 1, 4000};
  defaults.any_dim = true;
  bench::Options opt = bench::parseOptions(argc, argv, defaults);
  opt.name += opt.is3d() ? "_3d" : "_2d";
  bench::Phases phases;
  const UInt nx = opt.nx, nz = opt.nz;

  Real mu = 3e9, rho = 1200, nu = 0.35;
  Real E = 2 * mu * (1 + nu);
  Real cs = std::sqrt(mu / rho);
  UInt tcut = 100;

  Real load = 1e6, psi = 90.0, phi = 0.0;

  Real crit_n_open = 0.02e-3, crit_s_open = 0.02e-3;
  Real max_n_str = 5e6, max_s_str = 5e6;
  Real G_length = crit_n_open * max_n_str / (load * load * M_PI) * E / (1 - nu * nu);

  Real dom_sizex = 15 * G_length;
  Real dom_sizez = dom_sizex * nz / nx; // square elements in 3D

  std::unique_ptr<SpectralModel> model;
  if (opt.is3d())
    model = std::make_unique<SpectralModel>(std::vector<UInt>{nx, nz}, 0,
                                            std::vector<Real>{dom_sizex, dom_sizez}, nu, E, cs, tcut,
                                            "Benchmark " + opt.name, opt.out);
  else
    model = std::make_unique<SpectralModel>(nx, 0, dom_sizex, nu, E, cs, tcut,
                                            "Benchmark " + opt.name, opt.out);
  SimulationDriver driver(*model);

  Interfacer<_linear_coupled_cohesive> interfacer(*model);
  DataRegister::registerParameter("critical_normal_opening", crit_n_open);
  DataRegister::registerParameter("critical_shear_opening", crit_s_open);
  DataRegister::registerParameter("max_normal_strength", max_n_str);
  DataRegister::registerParameter("max_shear_strength", max_s_str);
  interfacer.createUniformInterface();
  std::vector<Real> dx = model->getElementSize();
  if (opt.is3d())
    createCircularCrack(opt, dx, G_length);
  else
    interfacer.createThroughCrack((dom_sizex - 2 * dx[0]) / 2., (dom_sizex + 2 * dx[0]) / 2.);

  CohesiveLaw &cohesive_law = dynamic_cast<CohesiveLaw &>(model->getInterfaceLaw());
  cohesive_law.preventSurfaceOverlapping(nullptr);
  cohesive_law.initRegularFormulation(); // linear slip weakening

  driver.initConstantLoading(load, psi, phi);

  UInt centre = opt.index(nx / 2, nz / 2);
  bench::ObservableLog log(opt);
  log.column("time", [&] { return model->getTime(); });
  log.column("crack_tip_x", [&] { return Real(model->getCrackTipPosition(nx / 2, nx, nz / 2)); });
  log.column("broken_fraction", [&] { return fractionInState(2); });
  log.column("process_zone_fraction", [&] { return fractionInState(1); });
  log.column("max_shear_velocity_jump", [&] { return bench::fieldMax(_shear_velocity_jumps); });
  log.column("centre_shear_jump", [&] { return bench::fieldValue(_shear_displacement_jumps, centre); });
  log.column("mean_shear_jump", [&] { return bench::fieldMean(_shear_displacement_jumps); });
  phases.end("setup");

  bench::TailTimer tail(opt.steps);
  if (!opt.is3d()) // grows the seed crack at 0.075 cs to 1.75 Griffith lengths, then lets it go
    driver.launchCrack(dom_sizex / 2., 1.75 * G_length, 0.075, false);
  if (model->getCurrentTimeStep() > opt.steps) {
    std::cerr << "bench: the crack launch alone took " << model->getCurrentTimeStep()
              << " steps, more than --steps " << opt.steps << std::endl;
    return 2;
  }
  for (UInt t = model->getCurrentTimeStep(); t < opt.steps; ++t) {
    tail.beforeStep(t);
    driver.solveStep();
    log.record(t + 1);
  }
  phases.add("tail", tail.seconds());
  phases.end("solve");

  if (opt.dump)
    bench::FieldWriter(opt).write(bench::cohesiveFields());
  phases.end("dump");
  phases.report();
  return 0;
}
