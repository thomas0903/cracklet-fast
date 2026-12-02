/**
 * @file   restart_driver.cc
 *
 * @brief  Small simulations that pause into restart files or continue from
 *         them, for tools/compat/cross_restart.py
 *
 * Usage:
 *   restart_driver CASE pause   OUT_DIR [STEPS]
 *   restart_driver CASE restart OUT_DIR RESTART_DIR [STEPS]
 *
 * pause runs STEPS time steps from the initial state and calls pauseModel(),
 * which writes the restart files to OUT_DIR/restart_files/. restart builds the
 * same model, calls restartModel() on the files in RESTART_DIR (a path
 * relative to OUT_DIR, as cRacklet appends it to the output directory) and
 * runs STEPS more steps. Both phases write every registered field at their
 * end to OUT_DIR/fields/<name>.f64 (raw little-endian doubles) with
 * OUT_DIR/fields/<name>.json giving the shape, the format of the benchmark
 * harness. Both phases also run dumpers of every kind (text and binary,
 * whole field, strided, vector component, points, energy integrators), which
 * write their files to OUT_DIR.
 *
 * Cases (all small, a few seconds each):
 *   cohesive_contact_2d   bimaterial, linear slip weakening, regularized Coulomb contact
 *   cohesive_contact_3d   the same in 3D
 *   cohesive_2d_to_3d     pause a 2D run, continue it as a 3D run (restartModel(true))
 *   viscoelastic_2d       viscoelastic cohesive law with contact
 *   viscoelastic_3d       the same in 3D
 *   rate_state_2d         rate and state friction (aging law), PMMA parameters
 *   rate_state_3d         the same in 3D
 *
 * The source uses only the API of upstream cRacklet 64520a3, so it builds
 * against upstream and against the fork.
 */
/* -------------------------------------------------------------------------- */
#include "spectral_model.hh"
#include "simulation_driver.hh"
#include "interfacer.hh"
#include "cohesive_law.hh"
#include "cohesive_law_viscoelastic.hh"
#include "rate_and_state_law.hh"
#include "regularized_coulomb_law.hh"
#include "data_dumper.hh"
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <sys/stat.h>
#include <vector>
/* -------------------------------------------------------------------------- */

static const std::vector<std::pair<DataFields, const char *>> field_names = {
  {_top_displacements, "top_displacements"},
  {_bottom_displacements, "bottom_displacements"},
  {_normal_displacement_jumps, "normal_displacement_jumps"},
  {_shear_displacement_jumps, "shear_displacement_jumps"},
  {_top_velocities, "top_velocities"},
  {_bottom_velocities, "bottom_velocities"},
  {_normal_velocity_jumps, "normal_velocity_jumps"},
  {_shear_velocity_jumps, "shear_velocity_jumps"},
  {_interface_tractions, "interface_tractions"},
  {_top_loading, "top_loading"},
  {_bottom_loading, "bottom_loading"},
  {_top_dynamic_stress, "top_dynamic_stress"},
  {_bottom_dynamic_stress, "bottom_dynamic_stress"},
  {_normal_strength, "normal_strength"},
  {_shear_strength, "shear_strength"},
  {_maximum_normal_strength, "maximum_normal_strength"},
  {_maximum_shear_strength, "maximum_shear_strength"},
  {_frictional_strength, "frictional_strength"},
  {_id_crack, "id_crack"},
  {_critical_normal_opening, "critical_normal_opening"},
  {_critical_shear_opening, "critical_shear_opening"},
  {_dynamic_friction_coefficient, "dynamic_friction_coefficient"},
  {_static_friction_coefficient, "static_friction_coefficient"},
  {_critical_int_opening, "critical_int_opening"},
  {_int_friction_coefficient, "int_friction_coefficient"},
  {_residual_normal_strength, "residual_normal_strength"},
  {_residual_shear_strength, "residual_shear_strength"},
  {_lim_velocity, "lim_velocity"},
  {_state_variable, "state_variable"},
  {_friction_coefficient, "friction_coefficient"},
  {_rands_D, "rands_D"},
  {_rands_f_0, "rands_f_0"},
  {_rands_a, "rands_a"},
  {_rands_b, "rands_b"},
  {_rands_v_star, "rands_v_star"},
  {_rands_phi_star, "rands_phi_star"},
};

/* -------------------------------------------------------------------------- */
// Write every registered field as <dir>/<name>.f64 and <dir>/<name>.json
static void writeFields(const std::string & dir) {
  mkdir(dir.c_str(), 0777);
  for (auto & f : field_names) {
    DataTypes data = DataRegister::readData(f.first);
    std::vector<Real> values;
    if (data.crack_prof)
      values = data.crack_prof->getValues();
    else if (data.vec_double)
      values = *data.vec_double;
    else if (data.vec_uint)
      values.assign(data.vec_uint->begin(), data.vec_uint->end());
    else
      continue;
    std::ofstream bin(dir + "/" + f.second + ".f64", std::ios::binary);
    bin.write(reinterpret_cast<const char *>(values.data()), values.size() * sizeof(Real));
    std::ofstream meta(dir + "/" + f.second + ".json");
    meta << "{\"shape\": [" << values.size() << "]}\n";
  }
}

/* -------------------------------------------------------------------------- */
// Dumpers of every kind. Integrators are only set up for cohesive laws, whose
// strength fields they read.
static void initDumpers(DataDumper & dumper, UInt nx, UInt nz, bool cohesive, bool rate_state) {
  dumper.initDumper("st_shear_jump.cra", _shear_displacement_jumps);
  dumper.initDumper("st_normal_velocity.bin", _normal_velocity_jumps, 1.0, 1, 0, _binary);
  dumper.initDumper("st_tractions_strided.cra", _interface_tractions, 0.5, 2, 1);
  dumper.initDumper("st_tractions_strided.bin", _interface_tractions, 0.5, 2, 1, _binary);
  dumper.initVectorDumper("st_top_velocity_x.cra", _top_velocities, _x);
  dumper.initVectorDumper("st_top_velocity_y.bin", _top_velocities, _y, 1.0, 1, 0, _binary);
  std::vector<UInt> points = {0, nx / 4, nx / 2, (nz / 2) * nx + nx / 3};
  if (cohesive) {
    // The default fields include the strengths of cohesive laws. The format
    // argument of this overload is ignored (upstream as well): the file is text.
    dumper.initPointsDumper("points.cra", points, _binary);
    dumper.initPointsDumper("points.bin", standard_fields_history, points, _binary);
  }
  else {
    std::vector<DataFields> fields = {_interface_tractions, _shear_velocity_jumps, _top_velocities};
    if (rate_state) {
      fields.push_back(_state_variable);
      fields.push_back(_friction_coefficient);
    }
    dumper.initPointsDumper("points.cra", fields, points);
    dumper.initPointsDumper("points.bin", fields, points, _binary);
  }
  if (cohesive) {
    dumper.initDumper("st_id_crack.cra", _id_crack);
    dumper.initDumper("st_shear_strength.bin", _shear_strength, 1.0, 1, 0, _binary);
    std::vector<UInt> integration_points;
    for (UInt i = 0; i < nx * nz; i += 2)
      integration_points.push_back(i);
    dumper.initIntegratorsDumper("energies.cra", integration_points);
  }
  if (rate_state) {
    dumper.initDumper("st_state.cra", _state_variable);
    dumper.initDumper("st_friction.bin", _friction_coefficient, 1.0, 1, 0, _binary);
  }
}

/* -------------------------------------------------------------------------- */
static int usage() {
  std::cerr << "usage: restart_driver CASE pause OUT_DIR [STEPS]\n"
            << "       restart_driver CASE restart OUT_DIR RESTART_DIR [STEPS]\n";
  return 2;
}

/* -------------------------------------------------------------------------- */
int main(int argc, char * argv[]) {

  if (argc < 4)
    return usage();
  const std::string name = argv[1];
  const std::string phase = argv[2];
  std::string out = argv[3];
  if (out.back() != '/')
    out += '/';
  const bool pausing = (phase == "pause");
  if (!pausing && phase != "restart")
    return usage();
  if (!pausing && argc < 5)
    return usage();
  std::string restart_files = pausing ? "" : argv[4];
  if (!restart_files.empty() && restart_files.back() != '/')
    restart_files += '/';
  const int steps_arg = pausing ? 4 : 5;
  const UInt steps = (argc > steps_arg) ? std::atoi(argv[steps_arg]) : 60;
  mkdir(out.c_str(), 0777);

  // cohesive_2d_to_3d pauses a 2D model and continues it as a 3D one: its name
  // ends with "_3d", but only its restart phase is 3D
  const bool two_to_three = (name == "cohesive_2d_to_3d");
  const bool is_3d = two_to_three ? !pausing
                                  : (name.size() > 3 && name.compare(name.size() - 3, 3, "_3d") == 0);
  const bool from_2d = (two_to_three && !pausing);
  const UInt nx = 32;
  const UInt nz = is_3d ? 8 : 1;

  std::unique_ptr<SpectralModel> model;
  std::unique_ptr<SimulationDriver> driver;
  std::shared_ptr<ContactLaw> contact;
  RateAndStateLaw * rate_state = nullptr;
  bool cohesive = false;

  if (name.rfind("cohesive", 0) == 0) {
    // Bimaterial aluminium-homalite interface, as tests/bima_fract_3d
    const Real dom_x = 1.0, dom_z = 0.25;
    if (is_3d)
      model.reset(new SpectralModel({nx, nz}, 0, {dom_x, dom_z}, 0.33, 0.35, 71e9, 5.3e9,
                                    3100, 1263, 100, 100, "compat " + name, out));
    else
      model.reset(new SpectralModel(nx, 0, dom_x, 0.33, 0.35, 71e9, 5.3e9, 3100, 1263, 100,
                                    100, "compat " + name, out));
    driver.reset(new SimulationDriver(*model, 0.37));
    Interfacer<_linear_coupled_cohesive> interfacer(*model);
    interfacer.createThroughCenteredCrack(4 * dom_x / nx, 0.02e-3, 0.02e-3, 5e6, 5e6);
    contact = std::make_shared<RegularizedCoulombLaw>(0.25, 0.1, nx * 8);
    CohesiveLaw & law = dynamic_cast<CohesiveLaw &>(model->getInterfaceLaw());
    law.preventSurfaceOverlapping(contact);
    law.initRegularFormulation();
    driver->initConstantLoading(3e6, 75, 45);
    cohesive = true;
  }
  else if (name.rfind("viscoelastic", 0) == 0) {
    const Real dom_x = 0.1, dom_z = 0.025;
    if (is_3d)
      model.reset(new SpectralModel({nx, nz}, 0, {dom_x, dom_z}, 0.35, 5.3e9, 1263, 100,
                                    "compat " + name, out));
    else
      model.reset(new SpectralModel(nx, 0, dom_x, 0.35, 5.3e9, 1263, 100, "compat " + name, out));
    driver.reset(new SimulationDriver(*model, 0.1));
    DataRegister::registerParameter("critical_normal_opening", 0.02e-3);
    DataRegister::registerParameter("critical_shear_opening", 0.02e-3);
    DataRegister::registerParameter("max_normal_strength", 5e6);
    DataRegister::registerParameter("max_shear_strength", 5e6);
    DataRegister::registerParameter("lim_velocity", 5e-2);
    Interfacer<_viscoelastic_coupled_cohesive> interfacer(*model);
    interfacer.createUniformInterface();
    contact = std::make_shared<RegularizedCoulombLaw>(0.25, 0.1, nx * nz);
    CohesiveLawViscoelastic & law = dynamic_cast<CohesiveLawViscoelastic &>(model->getInterfaceLaw());
    law.preventSurfaceOverlapping(contact);
    law.initLinearFormulation();
    interfacer.createThroughCrack(0, 0.03);
    interfacer.createThroughWall(0.075, dom_x);
    driver->initConstantLoading(3e6, 45, 45);
    cohesive = true;
  }
  else if (name.rfind("rate_state", 0) == 0) {
    // PMMA parameters of tests/friction/test_rate_and_state_PMMA
    const Real dom_x = 0.5, dom_z = 0.125;
    if (is_3d)
      model.reset(new SpectralModel({nx, nz}, 0, {dom_x, dom_z}, 0.33, 7.98e8, 500, 100,
                                    "compat " + name, out));
    else
      model.reset(new SpectralModel(nx, 0, dom_x, 0.33, 7.98e8, 500, 100, "compat " + name, out));
    model->initModel();
    DataRegister::registerParameter("D_hom", 5e-7);
    DataRegister::registerParameter("f_0_hom", 0.285);
    DataRegister::registerParameter("a_hom", 0.005);
    DataRegister::registerParameter("b_hom", 0.075);
    DataRegister::registerParameter("v_star_hom", 1e-7);
    DataRegister::registerParameter("phi_star_hom", 0.00033);
    DataRegister::registerParameter("sigma_0", 1e6);
    Interfacer<_rate_and_state> interfacer(*model);
    rate_state = &dynamic_cast<RateAndStateLaw &>(model->getInterfaceLaw());
    rate_state->initStateEvolution();
    interfacer.createUniformInterface();
    model->setLoadingCase(0.36e6, 90, 90);
    model->updateLoads();
    rate_state->setVelocityPredictor({0., 0., 3e-4});
  }
  else {
    std::cerr << "unknown case " << name << std::endl;
    return usage();
  }

  DataDumper dumper(*model);
  initDumpers(dumper, nx, nz, cohesive, rate_state != nullptr);

  UInt t_start = 0;
  // The 2D-into-3D import reads a file of a 2D model: check that the paused model is one
  if (two_to_three && pausing && model->getNbElements()[1] != 1) {
    std::cerr << "restart_driver: " << name << " must pause a 2D model" << std::endl;
    return 1;
  }
  if (!pausing) {
    DataRegister::restart_dir = restart_files;
    model->restartModel(from_2d);
    t_start = model->getCurrentTimeStep();
  }

  for (UInt t = t_start; t < t_start + steps; ++t) {
    if (rate_state) {
      // the stepping of tests/friction/test_rate_and_state_PMMA
      model->updateDisplacements();
      model->fftOnDisplacements();
      model->computeStress();
      if (t == 0)
        model->initInterfaceFields();
      else
        model->computeInterfaceFields();
      model->increaseTimeStep();
      if (t == 5)
        rate_state->perturbState(1e-7, 1.0);
    }
    else {
      driver->solveStep();
    }
    if (t % 5 == 0)
      dumper.dumpAll();
  }

  writeFields(out + "fields");
  std::cout << name << " " << phase << ": time step " << model->getCurrentTimeStep()
            << ", time " << model->getTime() << std::endl;

  if (pausing) {
    DataRegister::restart_dir = "restart_files/";
    model->pauseModel();
  }
  return 0;
}
