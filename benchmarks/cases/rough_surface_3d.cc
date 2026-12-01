/**
 * @file   rough_surface_3d.cc
 *
 * @brief  3D onset of frictional slip across a field of microcontacts:
 *         cohesive interface whose strength is masked by a contact map, far
 *         field shear load with a smooth bump, ramped after 10% of the steps.
 *
 * Follows examples/007_rough_surfaces/onset_of_sliding.cc (upstream: 512x512).
 * The 512x512 contact map microcontacts_profile.txt is resampled
 * (nearest neighbour) to the requested grid and loaded with
 * Interfacer::insertPatternfromFile; at 512x512 the map is used as is. This
 * is the closest case in the repository to the long production runs (the JOSS
 * paper ran it with 2^24 points): homogeneous material, ntim = 0 so every mode
 * keeps its full cut-off history, default beta, tcut 100.
 *
 * With --output the case also writes the example's binary space-time dumps
 * (shear velocity jump and shear strength, every 50 steps once the load ramp
 * has started) through DataDumper, as a production run does.
 *
 * Differences from the example:
 *  - the example increments t twice per loop iteration, so it runs
 *    nb_time_steps/2 solver steps; this case runs one solver step per
 *    iteration, so its 2000 steps are 2000 solver steps (the example run with
 *    nb_time_steps = 4000)
 *  - for the same reason the load here ramps from 1e6 to 3e6 as intended,
 *    where the example as written reaches 2e6, and the space-time dumps come
 *    every 50 solver steps instead of every 25
 *  - grid and number of steps come from the command line; the contact map is
 *    resampled, and the domain keeps square elements when nz != nx
 *  - the example prints progress every 1% of the steps (a division by zero
 *    below 100 steps); this case prints nothing during the run
 */
/* -------------------------------------------------------------------------- */
#include "bench_common.hh"
#include "cohesive_law.hh"
#include "data_dumper.hh"
#include "interfacer.hh"
#include "simulation_driver.hh"
#include "spectral_model.hh"
/* -------------------------------------------------------------------------- */

namespace {

const char *contact_map_file = "microcontacts_profile.txt";
const UInt contact_map_size = 512;

/// Resample the 512x512 contact map to nx x nz; returns the written file name.
std::string resampleContactMap(const bench::Options &opt) {
  std::ifstream in(contact_map_file);
  std::vector<Real> map(contact_map_size * contact_map_size);
  for (Real &v : map)
    in >> v;
  if (!in) {
    std::cerr << "bench: cannot read " << contact_map_file << std::endl;
    std::exit(1);
  }
  // insertPatternfromFile reads one line per x with nz values along z.
  std::string name = opt.out + "contact_map.txt";
  std::ofstream out(name);
  out << std::setprecision(17);
  for (UInt ix = 0; ix < opt.nx; ++ix) {
    UInt mx = ix * contact_map_size / opt.nx;
    for (UInt iz = 0; iz < opt.nz; ++iz) {
      UInt mz = iz * contact_map_size / opt.nz;
      out << map[mx * contact_map_size + mz] << (iz + 1 < opt.nz ? ' ' : '\n');
    }
  }
  return name;
}

/// Far-field load shape: cosine bump centred on the domain, floor at `min`.
void createSineLoading(std::vector<Real> &loading, UInt nx, UInt nz, Real min) {
  for (UInt x = 0; x < nx; ++x) {
    for (UInt z = 0; z < nz; ++z) {
      Real rx = (Real(x) - nx / 2) / nx;
      Real rz = (Real(z) - nz / 2) / nz;
      Real radius = std::sqrt(rx * rx + rz * rz);
      loading[x + z * nx] = std::max(0., std::cos(radius * M_PI)) * (1.0 - min) + min;
    }
  }
}

} // namespace

int main(int argc, char *argv[]) {
  bench::Options defaults{"rough_surface_3d", 128, 128, 400};
  defaults.has_output = true;
  bench::Options opt = bench::parseOptions(argc, argv, defaults);
  bench::Phases phases;
  const UInt nx = opt.nx, nz = opt.nz;

  Real mu = 3e9, rho = 1200, nu = 0.33;
  Real E = 2 * mu * (1 + nu);
  Real cs = std::sqrt(mu / rho);
  UInt tcut = 100;

  Real tau0 = 1e6, tauf = 3e6;
  Real dtau = (tauf - tau0) / (0.9 * opt.steps);
  Real psi = 90.0, phi = 0.0;

  Real crit_n_open = 0.02e-3, crit_s_open = 0.02e-3;
  Real max_n_str = 5e6, max_s_str = 5e6;
  DataRegister::registerParameter("critical_normal_opening", crit_n_open);
  DataRegister::registerParameter("critical_shear_opening", crit_s_open);
  DataRegister::registerParameter("max_normal_strength", max_n_str);
  DataRegister::registerParameter("max_shear_strength", max_s_str);

  Real G_length = crit_n_open * max_n_str / (tau0 * tau0 * M_PI) * E / (1 - nu * nu);
  Real dom_sizex = 3 * G_length;
  Real dom_sizez = dom_sizex * nz / nx;

  SpectralModel model({nx, nz}, 0, {dom_sizex, dom_sizez}, nu, nu, E, E, cs,
                      cs, tcut, tcut, "Benchmark rough_surface_3d", opt.out);
  SimulationDriver driver(model);

  Interfacer<_linear_coupled_cohesive> interfacer(model);
  interfacer.createUniformInterface();
  interfacer.insertPatternfromFile(resampleContactMap(opt));

  createSineLoading(model.getLoadingRatio(), nx, nz, 0.1);
  driver.initConstantLoading(tau0, psi, phi);

  DataDumper dumper(model);
  if (opt.output) {
    dumper.initDumper("ST_Diagram_shear_velocity_jump.cra", _shear_velocity_jumps, 1.0, 1, 0, _binary);
    dumper.initDumper("ST_Diagram_shear_strength.cra", _shear_strength, 1.0, 1, 0, _binary);
  }

  UInt centre = opt.index(nx / 2, nz / 2);
  bench::ObservableLog log(opt);
  log.column("time", [&] { return model.getTime(); });
  log.column("mean_shear_strength", [&] { return bench::fieldMean(_shear_strength); });
  log.column("mean_top_loading", [&] { return bench::fieldMean(_top_loading); });
  log.column("max_shear_velocity_jump", [&] { return bench::fieldMax(_shear_velocity_jumps); });
  log.column("mean_shear_jump", [&] { return bench::fieldMean(_shear_displacement_jumps); });
  log.column("centre_shear_jump", [&] { return bench::fieldValue(_shear_displacement_jumps, centre); });
  log.column("broken_fraction", [&] {
    Real broken = 0;
    bench::visitField(_id_crack, [&](const auto &ids) {
      for (auto id : ids)
        broken += id == 2;
      broken /= ids.size();
    });
    return broken;
  });
  phases.end("setup");

  for (UInt t = 0; t < opt.steps; ++t) {
    driver.solveStep();
    if (t > 0.1 * opt.steps) {
      if (opt.output && t % 50 == 0)
        dumper.dumpAll();
      model.incrementLoad(dtau, 0);
    }
    log.record(t + 1);
  }
  phases.end("solve");

  if (opt.dump)
    bench::FieldWriter(opt).write(bench::cohesiveFields());
  phases.end("dump");
  phases.report();
  return 0;
}
