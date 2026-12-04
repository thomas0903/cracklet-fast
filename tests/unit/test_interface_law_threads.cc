// The point loop of CohesiveLawViscoelastic gives the same bits on one thread
// and on several threads (CohesiveLaw is checked in test_spectral_model_threads).
//
// The check runs the same small simulation with one thread and with several,
// one after the other in one child process, and compares every registered
// field byte for byte. The interface is larger than the threshold of the law
// (512 points), so that the law runs its loop on several threads.
#include "cohesive_law_viscoelastic.hh"
#include "interfacer.hh"
#include "regularized_coulomb_law.hh"
#include "spectral_model.hh"
#include "model_test_children.hh"

#include <gtest/gtest.h>

#include <algorithm>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

namespace {

using namespace model_tests;

struct RunResult {
  Snapshot fields;
  int team_size = 0;
  std::vector<UInt> id_crack_count = std::vector<UInt>(4, 0);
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

} // namespace

/* -------------------------------------------------------------------------- */
TEST(InterfaceLawThreads, Viscoelastic) {
#if !defined(_OPENMP)
  GTEST_SKIP() << "built without OpenMP: nothing to compare";
#endif
  EXPECT_CHECK_PASSES(checkViscoelastic);
}
