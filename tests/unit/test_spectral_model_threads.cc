// The loops of the time step that SpectralModel and CohesiveLaw run on several
// threads (displacement update, jump fields, stress assembly, the transforms
// of both sides, loads, strength and velocities) give the same bits on one
// thread and on several threads.
//
// Each check runs the same small simulation with one thread and with several,
// one model after the other in one child process, and compares every
// registered field byte for byte. The plane is above the threshold of
// point_threads.hh and below the size of the blocked FFTs, so the point loops
// and the law run on threads and the transforms of the two sides side by side.
#include "cohesive_law.hh"
#include "interfacer.hh"
#include "regularized_coulomb_law.hh"
#include "spectral_model.hh"
#include "model_test_children.hh"

#include <gtest/gtest.h>

#include <filesystem>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace {

using namespace model_tests;

// A contact law of a user type: the regularized Coulomb law, which records the
// points and steps it is called for and whether it was called on threads
struct RecordingContactLaw : public RegularizedCoulombLaw {
  using RegularizedCoulombLaw::RegularizedCoulombLaw;
  void computeFricStrength(Real & norm_comp_stress, Real & strength, UInt i, UInt it) override {
#if defined(_OPENMP)
    called_on_threads = called_on_threads || omp_in_parallel();
#endif
    calls.emplace_back(it, i);
    RegularizedCoulombLaw::computeFricStrength(norm_comp_stress, strength, i, it);
  }
  std::vector<std::pair<UInt, UInt>> calls;
  bool called_on_threads = false;
};

struct RunResult {
  Snapshot fields;
  int team_size = 0;
  std::vector<UInt> id_crack_count = std::vector<UInt>(4, 0);
  std::vector<std::pair<UInt, UInt>> contact_calls;
  bool contact_law_on_threads = false;
};

// 3D bimaterial interface with an asperity (as in tests/asperity_3d), loaded
// in shear and compression so that the broken part closes and slides with
// regularized Coulomb friction, of a built-in or of a user type
RunResult runInterface(int nb_threads, bool user_contact_law, const std::string & dir) {
  const UInt nex = 240, nez = 160, nb_steps = 24, nb_points = nex * nez;
  const Real dom_sizex = 1.0, dom_sizez = dom_sizex * nez / nex;
  std::filesystem::create_directories(dir);
  RunResult result;
  SpectralModel model({nex, nez}, nb_steps + 1, {dom_sizex, dom_sizez}, 0.33, 0.35, 71e9, 53e9,
                      3100, 1263, 100, 100, "step threads", dir + "/");
  model.initModel(0.37);
  model.setLoadingCase(3e6, 120, 0);
  Interfacer<_linear_coupled_cohesive> interfacer(model);
  interfacer.createRightPropagatingCrackRoundAsp(0.2 * dom_sizex, 0.02e-3, 0.02e-3, 5e6, 5e6,
                                                 dom_sizez / 8, {0.4 * dom_sizex, 0.5 * dom_sizez},
                                                 1.5);
  interfacer.createThroughWall(0.8, 1.0);
  std::shared_ptr<RecordingContactLaw> recording;
  std::shared_ptr<ContactLaw> contact_law;
  if (user_contact_law)
    contact_law = recording = std::make_shared<RecordingContactLaw>(0.25, 0.1, nb_points);
  else
    contact_law = std::make_shared<RegularizedCoulombLaw>(0.25, 0.1, nb_points);
  CohesiveLaw & law = dynamic_cast<CohesiveLaw &>(model.getInterfaceLaw());
  law.preventSurfaceOverlapping(contact_law);
  law.initRegularFormulation();

  result.team_size = setThreads(nb_threads);
  model.sinusoidalLoading(0.9);
  model.updateLoads();
  model.initInterfaceFields();
  for (UInt t = 0; t < nb_steps; ++t) {
    model.incrementLoad(1e4, 0);
    model.updateDisplacements();
    model.fftOnDisplacements();
    model.computeStress();
    model.computeInterfaceFields();
    model.increaseTimeStep();
  }
  result.fields = FieldReader::take();
  const std::vector<UInt> * id_crack = DataRegister::readData(_id_crack);
  for (UInt id : *id_crack)
    if (id < 4)
      ++result.id_crack_count[id];
  if (recording) {
    result.contact_calls = recording->calls;
    result.contact_law_on_threads = recording->called_on_threads;
  }
  return result;
}

// One thread against teams of 3 and 4, with a built-in contact law
Failures checkBuiltInLaws() {
  Failures failures;
  const RunResult serial = runInterface(1, false, "step_threads");
  // The run must reach the cohesive zone and the contact law
  expect(failures, serial.id_crack_count[1] > 0, "no point in the cohesive zone");
  expect(failures, serial.id_crack_count[3] > 0, "no point in contact");
  for (int nb_threads : {3, 4}) {
    const RunResult threaded = runInterface(nb_threads, false, "step_threads");
    expect(failures, threaded.team_size == nb_threads,
           "asked for " + std::to_string(nb_threads) + " threads, got " +
               std::to_string(threaded.team_size));
    const std::string difference = firstDifference(serial.fields, threaded.fields);
    expect(failures, difference.empty(), std::to_string(nb_threads) + " threads: " + difference);
  }
  return failures;
}

// A contact law of a user type is called on one thread, for the same points
// in the same order on every team, and the fields are those of one thread
Failures checkUserContactLaw() {
  Failures failures;
  const RunResult serial = runInterface(1, true, "step_threads_user_law");
  const RunResult threaded = runInterface(4, true, "step_threads_user_law");
  expect(failures, !serial.contact_calls.empty(), "the contact law was never called");
  expect(failures, !threaded.contact_law_on_threads, "the contact law was called on threads");
  expect(failures, threaded.contact_calls == serial.contact_calls,
         "the contact law was called for other points or in another order");
  const std::string difference = firstDifference(serial.fields, threaded.fields);
  expect(failures, difference.empty(), "4 threads: " + difference);
  return failures;
}

} // namespace

/* -------------------------------------------------------------------------- */
TEST(SpectralModelThreads, PlaneWithBuiltInLaws) {
#if !defined(_OPENMP)
  GTEST_SKIP() << "built without OpenMP: nothing to compare";
#endif
  EXPECT_CHECK_PASSES(checkBuiltInLaws);
}

TEST(SpectralModelThreads, ContactLawOfAUserType) {
#if !defined(_OPENMP)
  GTEST_SKIP() << "built without OpenMP: nothing to compare";
#endif
  EXPECT_CHECK_PASSES(checkUserContactLaw);
}
