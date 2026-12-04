// The point loops of CohesiveLawViscoelastic and RateAndStateLaw give the same
// bits on one thread and on several threads (CohesiveLaw is checked in
// test_spectral_model_threads), and the rate and state law prints the same
// warnings.
//
// Each check runs the same small simulation with one thread and with several,
// one after the other in one child process, and compares every registered
// field byte for byte. The interfaces are larger than the thresholds of the
// laws (512 points, 256 elements), so that the laws run their loops on
// several threads.
#include "cohesive_law_viscoelastic.hh"
#include "interfacer.hh"
#include "rate_and_state_law.hh"
#include "regularized_coulomb_law.hh"
#include "spectral_model.hh"
#include "model_test_children.hh"

#include <gtest/gtest.h>

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {

using namespace model_tests;

struct RunResult {
  Snapshot fields;
  int team_size = 0;
  std::vector<UInt> id_crack_count = std::vector<UInt>(4, 0);
  std::string warnings; // what the run wrote to std::cerr
};

void solveStep(SpectralModel & model) {
  model.updateDisplacements();
  model.fftOnDisplacements();
  model.computeStress();
  model.computeInterfaceFields();
  model.increaseTimeStep();
}

void countIdCrack(RunResult & result) {
  const std::vector<UInt> * id_crack = DataRegister::readData(_id_crack);
  for (UInt id : *id_crack)
    if (id < 4)
      ++result.id_crack_count[id];
}

void expectSameFields(Failures & failures, const RunResult & serial, const RunResult & threaded,
                      int nb_threads) {
  expect(failures, threaded.team_size == nb_threads,
         "asked for " + std::to_string(nb_threads) + " threads, got " +
             std::to_string(threaded.team_size));
  const std::string difference = firstDifference(serial.fields, threaded.fields);
  expect(failures, difference.empty(), std::to_string(nb_threads) + " threads: " + difference);
}

/* -------------------------------------------------------------------------- */
// 2D viscoelastic cohesive interface under a growing mixed-mode load, as in
// tests/cohesive_law_viscoelastic, with a regularized Coulomb contact law
RunResult runViscoelastic(int nb_threads, UInt nb_elements, UInt nb_steps) {
  std::filesystem::create_directories("threads_out");
  const Real dom_size = 0.00025 / 8 * nb_elements;
  RunResult result;
  SpectralModel model(nb_elements, 0, dom_size, 0.33, 5.3e9, 1263, 100, "threads viscoelastic",
                      "threads_out/");
  model.initModel(0.1);
  model.setLoadingCase(0, 45, 45);
  DataRegister::registerParameter("critical_normal_opening", 0.02e-3);
  DataRegister::registerParameter("critical_shear_opening", 0.02e-3);
  DataRegister::registerParameter("max_normal_strength", 9e6);
  DataRegister::registerParameter("max_shear_strength", 9e6);
  DataRegister::registerParameter("lim_velocity", 5e-2);
  Interfacer<_viscoelastic_coupled_cohesive> interfacer(model);
  interfacer.createUniformInterface();
  CohesiveLawViscoelastic & law = dynamic_cast<CohesiveLawViscoelastic &>(model.getInterfaceLaw());
  law.preventSurfaceOverlapping(std::make_shared<RegularizedCoulombLaw>(0.25, 0.1, nb_elements));
  law.initLinearFormulation();
  interfacer.createThroughCrack(0, dom_size / 8);

  result.team_size = setThreads(nb_threads);
  model.updateLoads();
  model.initInterfaceFields();
  for (UInt t = 0; t < nb_steps; ++t) {
    model.setLoadingCase(std::min(84 * t, 250000U) * 0.75e3, 45, 45, false);
    model.updateLoads();
    solveStep(model);
  }
  result.fields = FieldReader::take();
  countIdCrack(result);
  return result;
}

Failures checkViscoelastic() {
  Failures failures;
  const UInt nb_elements = 8192, nb_steps = 180;
  const RunResult serial = runViscoelastic(1, nb_elements, nb_steps);
  // The run must reach the Newton solvers of the cohesive zone
  expect(failures, serial.id_crack_count[1] > 0, "no point in the cohesive zone");
  for (int nb_threads : {3, 4})
    expectSameFields(failures, serial, runViscoelastic(nb_threads, nb_elements, nb_steps),
                     nb_threads);
  return failures;
}

/* -------------------------------------------------------------------------- */
// Rate and state friction with the load step of
// tests/friction/test_rate_and_state_refinement: both the imposed-velocity
// predictor and the interface update have to refine their internal time step
RunResult runRateAndState(int nb_threads, UInt nb_elements, UInt nb_steps) {
  std::filesystem::create_directories("threads_out");
  RunResult result;
  std::stringstream warnings;
  SpectralModel model(nb_elements, 0, 0.5 / 512 * nb_elements, 0.33, 7.98e8, 500, 100,
                      "threads rate and state", "threads_out/");
  model.initModel();
  for (auto parameter : {std::make_pair("D_hom", 5e-7), std::make_pair("f_0_hom", 0.285),
                         std::make_pair("a_hom", 0.005), std::make_pair("b_hom", 0.075),
                         std::make_pair("v_star_hom", 1e-7), std::make_pair("phi_star_hom", 3.3e-4),
                         std::make_pair("sigma_0", 1e6), std::make_pair("v0", 3e-4)})
    DataRegister::registerParameter<Real>(parameter.first, parameter.second);
  Interfacer<_weakening_rate_and_state> interfacer(model);
  RateAndStateLaw & law = dynamic_cast<RateAndStateLaw &>(model.getInterfaceLaw());
  law.initStateEvolution();
  interfacer.createUniformInterface();
  law.setVelocityPredictor({0., 0., 3e-4});

  result.team_size = setThreads(nb_threads);
  std::streambuf * old_cerr = std::cerr.rdbuf(warnings.rdbuf());
  model.setLoadingCase(0.36e6, 90, 90);
  model.updateLoads();
  model.computeStress();
  model.initInterfaceFields();
  // A small heterogeneity, so that the elements differ
  law.insertGaussianPerturbation(nb_elements / 20., 1e-4);
  // Load step: the slip rate jumps while phi keeps its old value
  model.setLoadingCase(4e6, 90, 90);
  model.updateLoads();
  model.computeStress();
  law.computeNextAverageVelocity();
  model.computeInterfaceFields();
  model.increaseTimeStep();
  for (UInt t = 0; t < nb_steps; ++t)
    solveStep(model);
  std::cerr.rdbuf(old_cerr);
  result.fields = FieldReader::take();
  result.warnings = warnings.str();
  return result;
}

Failures checkRateAndState() {
  Failures failures;
  const UInt nb_elements = 8192, nb_steps = 20;
  const RunResult serial = runRateAndState(1, nb_elements, nb_steps);
  // Both kinds of internal time-step refinement must have happened
  expect(failures, serial.warnings.find("locally refined") != std::string::npos,
         "the predictor did not refine its time step");
  expect(failures,
         serial.warnings.find("Internal time-step refinement triggered") != std::string::npos,
         "the interface update did not refine its time step");
  for (int nb_threads : {3, 4}) {
    const RunResult threaded = runRateAndState(nb_threads, nb_elements, nb_steps);
    expectSameFields(failures, serial, threaded, nb_threads);
    expect(failures, serial.warnings == threaded.warnings,
           std::to_string(nb_threads) + " threads: other warnings");
  }
  return failures;
}

} // namespace

/* -------------------------------------------------------------------------- */
TEST(InterfaceLawThreads, Viscoelastic) {
#if !defined(_OPENMP)
  GTEST_SKIP() << "built without OpenMP: nothing to compare";
#endif
  EXPECT_CHECK_PASSES(checkViscoelastic);
}

TEST(InterfaceLawThreads, RateAndStateWithRefinement) {
#if !defined(_OPENMP)
  GTEST_SKIP() << "built without OpenMP: nothing to compare";
#endif
  EXPECT_CHECK_PASSES(checkRateAndState);
}
