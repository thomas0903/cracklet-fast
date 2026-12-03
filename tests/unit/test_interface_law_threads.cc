// The point loops of the interface laws give the same bits on one thread and
// on several threads.
//
// Each test runs the same small simulation with one thread and with several
// threads, one after the other in one child process, and compares every
// registered field byte for byte.
// The models are larger than the thresholds of the laws and the teams large
// enough (see point_threads.hh and rate_and_state_law.cc), so that the laws really
// run their loops on several threads. The FFTW plans are made
// with the same number of threads in every run, so that only the thread count
// of the time stepping changes.
#include "cohesive_law.hh"
#include "cohesive_law_viscoelastic.hh"
#include "interfacer.hh"
#include "rate_and_state_law.hh"
#include "regularized_coulomb_law.hh"
#include "spectral_model.hh"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <filesystem>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace {

/* -------------------------------------------------------------------------- */
// The thresholds of the laws: the cohesive laws use threads from
// point_threads.hh's points_for_small_teams on teams of two or three threads
// and from its points on larger teams
struct CohesiveThreshold {
  static constexpr UInt points =
      std::max(cRacklet::point_loop_threshold.points,
               cRacklet::point_loop_threshold.points_for_small_teams);
};

/* -------------------------------------------------------------------------- */
// Bytes of every registered field, by field identifier
using Snapshot = std::map<DataFields, std::vector<unsigned char>>;

struct FieldReader : public DataRegister {
  static Snapshot take() {
    Snapshot snapshot;
    for (auto &entry : datas) {
      const DataTypes &data = entry.second;
      const unsigned char *bytes = nullptr;
      size_t size = 0;
      if (data.vec_double) {
        bytes = reinterpret_cast<const unsigned char *>(data.vec_double->data());
        size = data.vec_double->size() * sizeof(Real);
      } else if (data.vec_uint) {
        bytes = reinterpret_cast<const unsigned char *>(data.vec_uint->data());
        size = data.vec_uint->size() * sizeof(UInt);
      } else if (data.crack_prof && data.crack_prof->size() > 0) {
        bytes = reinterpret_cast<const unsigned char *>(&(*data.crack_prof)[0]);
        size = data.crack_prof->size() * sizeof(Real);
      }
      snapshot[entry.first].assign(bytes, bytes + size);
    }
    return snapshot;
  }
};

/* -------------------------------------------------------------------------- */
struct RunResult {
  Snapshot fields;
  std::string warnings; // what the run wrote to std::cerr
  std::vector<Real> predictor; // output of computeNextAverageVelocity
  int team_size = 0;           // threads of the parallel regions of the run
  std::vector<UInt> id_crack_count = std::vector<UInt>(4, 0);
  // Points whose two sides moved apart in the normal and in the shear
  // direction during the step counted (runViscoelasticFormulation)
  UInt opening_points = 0;
  UInt slipping_points = 0;
};

/* -------------------------------------------------------------------------- */
const int fftw_threads = 4;

// Sets the number of threads of the next parallel regions and returns the
// number of threads a parallel region really gets, which OMP_THREAD_LIMIT or a
// dynamic adjustment could make smaller
int setThreads(int nb_threads) {
#if defined(_OPENMP)
  omp_set_dynamic(0);
  omp_set_num_threads(nb_threads);
  int team_size = 0;
#pragma omp parallel
  {
#pragma omp single
    team_size = omp_get_num_threads();
  }
  return team_size;
#else
  (void)nb_threads;
  return 1;
#endif
}

/* -------------------------------------------------------------------------- */
void countIdCrack(RunResult &result) {
  const std::vector<UInt> *id_crack = DataRegister::readData(_id_crack);
  for (UInt id : *id_crack)
    if (id < 4)
      ++result.id_crack_count[id];
}

/* -------------------------------------------------------------------------- */
void solveStep(SpectralModel &model) {
  model.updateDisplacements();
  model.fftOnDisplacements();
  model.computeStress();
  model.computeInterfaceFields();
  model.increaseTimeStep();
}

/* -------------------------------------------------------------------------- */
// 3D bimaterial interface with an asperity, loaded in shear and compression so
// that the broken part closes and slides with regularized Coulomb friction.
RunResult runCohesiveWithContact(int nb_threads, UInt nex, UInt nez,
                                 UInt nb_steps) {
  setThreads(fftw_threads);
  std::filesystem::create_directories("threads_out");
  Real dom_sizex = 1.0, dom_sizez = dom_sizex * nez / nex;
  RunResult result;
  {
    SpectralModel model({nex, nez}, 0, {dom_sizex, dom_sizez}, 0.33, 0.35,
                        71e9, 53e9, 3100, 1263, 100, 100, "threads cohesive",
                        "threads_out/");
    model.initModel(0.37);
    model.setLoadingCase(3e6, 120, 0);
    Interfacer<_linear_coupled_cohesive> interfacer(model);
    interfacer.createRightPropagatingCrackRoundAsp(
        0.2 * dom_sizex, 0.02e-3, 0.02e-3, 5e6, 5e6, dom_sizez / 8,
        {0.4 * dom_sizex, 0.5 * dom_sizez}, 1.5);
    interfacer.createThroughWall(0.8, 1.0);
    auto contact_law =
        std::make_shared<RegularizedCoulombLaw>(0.25, 0.1, nex * nez);
    CohesiveLaw &law = dynamic_cast<CohesiveLaw &>(model.getInterfaceLaw());
    law.preventSurfaceOverlapping(contact_law);
    law.initRegularFormulation();

    result.team_size = setThreads(nb_threads);
    model.updateLoads();
    model.initInterfaceFields();
    for (UInt t = 0; t < nb_steps; ++t)
      solveStep(model);

    result.fields = FieldReader::take();
    countIdCrack(result);
  }
  return result;
}

/* -------------------------------------------------------------------------- */
// 2D viscoelastic cohesive interface under a growing mixed-mode load, as in
// tests/cohesive_law_viscoelastic, with a regularized Coulomb contact law.
RunResult runViscoelastic(int nb_threads, UInt nb_elements, UInt nb_steps) {
  setThreads(fftw_threads);
  std::filesystem::create_directories("threads_out");
  const Real dx = 0.00025 / 8;
  const Real dom_size = dx * nb_elements;
  RunResult result;
  {
    SpectralModel model(nb_elements, 0, dom_size, 0.33, 5.3e9, 1263, 100,
                        "threads viscoelastic", "threads_out/");
    model.initModel(0.1);
    model.setLoadingCase(0, 45, 45);

    DataRegister::registerParameter("critical_normal_opening", 0.02e-3);
    DataRegister::registerParameter("critical_shear_opening", 0.02e-3);
    DataRegister::registerParameter("max_normal_strength", 9e6);
    DataRegister::registerParameter("max_shear_strength", 9e6);
    DataRegister::registerParameter("lim_velocity", 5e-2);

    Interfacer<_viscoelastic_coupled_cohesive> interfacer(model);
    interfacer.createUniformInterface();
    auto contact_law =
        std::make_shared<RegularizedCoulombLaw>(0.25, 0.1, nb_elements);
    CohesiveLawViscoelastic &law =
        dynamic_cast<CohesiveLawViscoelastic &>(model.getInterfaceLaw());
    law.preventSurfaceOverlapping(contact_law);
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
  }
  return result;
}

/* -------------------------------------------------------------------------- */
// The strengthening of CohesiveLawViscoelastic, set by its init*Formulation
enum class Strengthening { linear, quadratic, power_law };

std::string name(Strengthening strengthening) {
  switch (strengthening) {
  case Strengthening::linear:
    return "linear";
  case Strengthening::quadratic:
    return "quadratic";
  default:
    return "power law";
  }
}

/* -------------------------------------------------------------------------- */
// 2D viscoelastic cohesive interface with the given formulation and a
// regularized Coulomb contact law. A growing mixed-mode load opens the crack
// and makes it slip, which runs the normal and the shear Newton solves, with
// trial steps halved several times. From step nb_steps_tension on the load
// turns compressive, and the broken part closes onto the contact law. The
// power law gets a limiting velocity at which its trial steps are halved too
// but its solves converge (with the 5e-2 of the other two they stop).
RunResult runViscoelasticFormulation(int nb_threads,
                                     Strengthening strengthening,
                                     UInt nb_elements, UInt nb_steps_tension,
                                     UInt nb_steps) {
  setThreads(fftw_threads);
  std::filesystem::create_directories("threads_out");
  const Real dom_size = 0.00025;
  const Real dx = dom_size / nb_elements;
  RunResult result;
  {
    SpectralModel model(nb_elements, 0, dom_size, 0.35, 5.3e9, 1263, 100,
                        "threads viscoelastic formulations", "threads_out/");
    model.initModel(0.1);
    model.setLoadingCase(0, 45, 45);

    const Real lim_velocity =
        strengthening == Strengthening::power_law ? 10. : 5e-2;
    DataRegister::registerParameter("critical_normal_opening", 0.02e-3);
    DataRegister::registerParameter("critical_shear_opening", 0.02e-3);
    DataRegister::registerParameter("max_normal_strength", 9e6);
    DataRegister::registerParameter("max_shear_strength", 9e6);
    DataRegister::registerParameter("lim_velocity", lim_velocity);

    Interfacer<_viscoelastic_coupled_cohesive> interfacer(model);
    interfacer.createUniformInterface();
    auto contact_law =
        std::make_shared<RegularizedCoulombLaw>(0.25, 0.1, nb_elements);
    CohesiveLawViscoelastic &law =
        dynamic_cast<CohesiveLawViscoelastic &>(model.getInterfaceLaw());
    law.preventSurfaceOverlapping(contact_law);
    if (strengthening == Strengthening::linear)
      law.initLinearFormulation();
    else if (strengthening == Strengthening::quadratic)
      law.initQuadraticFormulation();
    else
      law.initPowerLawFormulation();
    interfacer.createThroughCrack(0, 2 * dx);
    interfacer.createThroughWall(0.75 * dom_size, dom_size);

    result.team_size = setThreads(nb_threads);
    model.updateLoads();
    model.initInterfaceFields();
    const Real max_load = 1.875e8, load_rate = 3.36e-3; // per step
    for (UInt t = 0; t < nb_steps; ++t) {
      const Real psi = t < nb_steps_tension ? 45 : 150;
      model.setLoadingCase(std::min(load_rate * t, 1.) * max_load, psi, 45,
                           false);
      model.updateLoads();
      solveStep(model);
      if (t + 1 == nb_steps_tension) {
        const CrackProfile *normal_jumps =
            DataRegister::readData(_normal_velocity_jumps);
        const CrackProfile *shear_jumps =
            DataRegister::readData(_shear_velocity_jumps);
        for (UInt i = 0; i < nb_elements; ++i) {
          result.opening_points += (*normal_jumps)[i] != 0;
          result.slipping_points += (*shear_jumps)[i] != 0;
        }
      }
    }

    result.fields = FieldReader::take();
    countIdCrack(result);
  }
  return result;
}

/* -------------------------------------------------------------------------- */
// Rate and state friction with the load step of
// tests/friction/test_rate_and_state_refinement: both the imposed-velocity
// predictor and the interface update have to refine their internal time step.
// Without the load step no element refines, and the predictor runs before the
// interface update of every step; result.predictor then holds the velocities
// it predicted, step after step.
RunResult runRateAndState(int nb_threads, UInt nb_elements, UInt nb_steps,
                          bool load_step = true) {
  setThreads(fftw_threads);
  std::filesystem::create_directories("threads_out");
  const Real dom_size = 0.5 / 512 * nb_elements;
  RunResult result;
  std::stringstream warnings;
  {
    SpectralModel model(nb_elements, 0, dom_size, 0.33, 7.98e8, 500, 100,
                        "threads rate and state", "threads_out/");
    model.initModel();

    DataRegister::registerParameter<Real>("D_hom", 5e-7);
    DataRegister::registerParameter<Real>("f_0_hom", 0.285);
    DataRegister::registerParameter<Real>("a_hom", 0.005);
    DataRegister::registerParameter<Real>("b_hom", 0.075);
    DataRegister::registerParameter<Real>("v_star_hom", 1e-7);
    DataRegister::registerParameter<Real>("phi_star_hom", 3.3e-4);
    DataRegister::registerParameter<Real>("sigma_0", 1e6);
    DataRegister::registerParameter<Real>("v0", 3e-4);

    Interfacer<_weakening_rate_and_state> interfacer(model);
    RateAndStateLaw &law =
        dynamic_cast<RateAndStateLaw &>(model.getInterfaceLaw());
    law.initStateEvolution();
    interfacer.createUniformInterface();
    law.setVelocityPredictor({0., 0., 3e-4});

    result.team_size = setThreads(nb_threads);
    std::streambuf *old_cerr = std::cerr.rdbuf(warnings.rdbuf());

    model.setLoadingCase(0.36e6, 90, 90);
    model.updateLoads();
    model.computeStress();
    model.initInterfaceFields();
    // A small heterogeneity, so that the elements differ
    law.insertGaussianPerturbation(nb_elements / 20., 1e-4);

    if (load_step) {
      // Load step: the slip rate jumps while phi keeps its old value
      model.setLoadingCase(4e6, 90, 90);
      model.updateLoads();
      model.computeStress();
      result.predictor = law.computeNextAverageVelocity();
      model.computeInterfaceFields();
      model.increaseTimeStep();

      for (UInt t = 0; t < nb_steps; ++t)
        solveStep(model);
    } else {
      for (UInt t = 0; t < nb_steps; ++t) {
        model.updateDisplacements();
        model.fftOnDisplacements();
        model.computeStress();
        std::vector<Real> predicted = law.computeNextAverageVelocity();
        result.predictor.insert(result.predictor.end(), predicted.begin(),
                                predicted.end());
        model.computeInterfaceFields();
        model.increaseTimeStep();
      }
    }

    std::cerr.rdbuf(old_cerr);
    result.fields = FieldReader::take();
  }
  result.warnings = warnings.str();
  return result;
}

/* -------------------------------------------------------------------------- */
// Names the first field that differs, if any
std::string firstDifference(const Snapshot &a, const Snapshot &b) {
  if (a.size() != b.size())
    return "different sets of registered fields";
  for (auto &entry : a) {
    auto other = b.find(entry.first);
    if (other == b.end())
      return "field " + std::to_string(entry.first) + " missing";
    const auto &x = entry.second, &y = other->second;
    if (x.size() != y.size())
      return "field " + std::to_string(entry.first) + " has another size";
    for (size_t i = 0; i < x.size(); ++i)
      if (x[i] != y[i])
        return "field " + std::to_string(entry.first) + " differs at byte " +
               std::to_string(i);
  }
  return "";
}

/* -------------------------------------------------------------------------- */
// Teams compared with one thread: they must be large enough for the law to
// use its threads (from 2 for the cohesive laws at their size, from 3 for rate
// and state); a small and a large team, and an odd team size
std::vector<int> cohesiveThreadCounts() { return {3, 4, 5}; }
std::vector<int> rateAndStateThreadCounts() { return {3, 4}; }

/* -------------------------------------------------------------------------- */
// Problems found by a check, written to std::cerr by runInChild
using Failures = std::vector<std::string>;

void expect(Failures &failures, bool condition, const std::string &what) {
  if (!condition)
    failures.push_back(what);
}

void expectSameFields(Failures &failures, const RunResult &serial,
                      const RunResult &threaded, int nb_threads) {
  expect(failures, threaded.team_size == nb_threads,
         "asked for " + std::to_string(nb_threads) + " threads, got " +
             std::to_string(threaded.team_size));
  std::string difference = firstDifference(serial.fields, threaded.fields);
  expect(failures, difference.empty(),
         "with " + std::to_string(nb_threads) + " threads: " + difference);
}

/* -------------------------------------------------------------------------- */
// Runs a check in a child process started afresh (death test style
// threadsafe: fork and exec). DataRegister is static, so a process can hold
// one model at a time, and the OpenMP runtime of GCC does not survive a plain
// fork once the parent has run a parallel region. Exits with 0 if the check
// found no problem.
void runInChild(Failures (*check)()) {
  Failures failures = check();
  for (const std::string &failure : failures)
    std::cerr << "FAILED: " << failure << std::endl;
  std::exit(failures.empty() ? 0 : 1);
}

/* -------------------------------------------------------------------------- */
Failures checkCohesiveWithContact() {
  Failures failures;
  const UInt nex = 128, nez = 64, nb_steps = 60;
  expect(failures, nex * nez >= CohesiveThreshold::points, "model below the threshold");
  RunResult serial = runCohesiveWithContact(1, nex, nez, nb_steps);
  // The run must reach the contact law and the cohesive zone
  expect(failures, serial.id_crack_count[3] > 0, "no point in contact");
  expect(failures, serial.id_crack_count[1] > 0, "no point in the cohesive zone");
  for (int nb_threads : cohesiveThreadCounts())
    expectSameFields(failures, serial,
                     runCohesiveWithContact(nb_threads, nex, nez, nb_steps),
                     nb_threads);
  return failures;
}

/* -------------------------------------------------------------------------- */
Failures checkViscoelastic() {
  Failures failures;
  const UInt nb_elements = 8192, nb_steps = 180;
  expect(failures, nb_elements >= CohesiveThreshold::points, "model below the threshold");
  RunResult serial = runViscoelastic(1, nb_elements, nb_steps);
  // The run must reach the Newton solvers of the cohesive zone
  expect(failures, serial.id_crack_count[1] > 0, "no point in the cohesive zone");
  for (int nb_threads : cohesiveThreadCounts())
    expectSameFields(failures, serial,
                     runViscoelastic(nb_threads, nb_elements, nb_steps),
                     nb_threads);
  return failures;
}

/* -------------------------------------------------------------------------- */
// The upstream tests and the benchmarks run only the linear formulation
Failures checkViscoelasticFormulations() {
  Failures failures;
  // The viscoelastic law uses threads from 512 points on every team
  // (viscoelastic_point_threshold in cohesive_law_viscoelastic.cc)
  const UInt nb_elements = 1024, nb_steps_tension = 250, nb_steps = 400;
  for (Strengthening strengthening :
       {Strengthening::linear, Strengthening::quadratic,
        Strengthening::power_law}) {
    const std::string with = name(strengthening) + ": ";
    RunResult serial = runViscoelasticFormulation(
        1, strengthening, nb_elements, nb_steps_tension, nb_steps);
    // The run must reach the normal and shear solves and the contact law
    expect(failures, serial.opening_points > 0, with + "no point opened");
    expect(failures, serial.slipping_points > 0, with + "no point slipped");
    expect(failures, serial.id_crack_count[3] > 0, with + "no point in contact");
    for (int nb_threads : cohesiveThreadCounts()) {
      RunResult threaded = runViscoelasticFormulation(
          nb_threads, strengthening, nb_elements, nb_steps_tension, nb_steps);
      Failures found;
      expectSameFields(found, serial, threaded, nb_threads);
      for (const std::string &failure : found)
        failures.push_back(with + failure);
    }
  }
  return failures;
}

/* -------------------------------------------------------------------------- */
Failures checkRateAndState() {
  Failures failures;
  // The threshold of the rate-and-state law is private to
  // rate_and_state_law.cc: at most 1024 elements on teams of three and four
  // threads, under both wait policies. 8192 elements stay above it if it is
  // retuned within reason; raise this size with it otherwise.
  const UInt nb_elements = 8192, nb_steps = 20;
  RunResult serial = runRateAndState(1, nb_elements, nb_steps);
  // Both kinds of internal time-step refinement must have happened
  expect(failures, serial.warnings.find("locally refined") != std::string::npos,
         "the predictor did not refine its time step");
  expect(failures,
         serial.warnings.find("Internal time-step refinement triggered") !=
             std::string::npos,
         "the interface update did not refine its time step");
  for (int nb_threads : rateAndStateThreadCounts()) {
    RunResult threaded = runRateAndState(nb_threads, nb_elements, nb_steps);
    expectSameFields(failures, serial, threaded, nb_threads);
    std::string with = "with " + std::to_string(nb_threads) + " threads: ";
    expect(failures,
           serial.predictor.size() == threaded.predictor.size() &&
               std::memcmp(serial.predictor.data(), threaded.predictor.data(),
                           serial.predictor.size() * sizeof(Real)) == 0,
           with + "other predicted velocity");
    // Same warnings, in the same order
    expect(failures, serial.warnings == threaded.warnings, with + "other warnings");
  }
  return failures;
}

/* -------------------------------------------------------------------------- */
// computeNextAverageVelocity solves the elements on threads and solves again
// in a serial loop only those that have to refine their time step or fail. In
// checkRateAndState every element refines, so the threaded results are never
// used; here no element refines, so every slip rate of the threaded runs comes
// from the threaded loop.
Failures checkRateAndStatePredictor() {
  Failures failures;
  // Above the threshold of the law, as in checkRateAndState
  const UInt nb_elements = 8192, nb_steps = 20;
  RunResult serial = runRateAndState(1, nb_elements, nb_steps, false);
  // No warning means that no element was solved again
  expect(failures, serial.warnings.empty(), "an element refined its time step");
  for (int nb_threads : rateAndStateThreadCounts()) {
    RunResult threaded =
        runRateAndState(nb_threads, nb_elements, nb_steps, false);
    expectSameFields(failures, serial, threaded, nb_threads);
    std::string with = "with " + std::to_string(nb_threads) + " threads: ";
    expect(failures,
           serial.predictor.size() == 2 * nb_steps &&
               threaded.predictor.size() == serial.predictor.size() &&
               std::memcmp(serial.predictor.data(), threaded.predictor.data(),
                           serial.predictor.size() * sizeof(Real)) == 0,
           with + "other predicted velocities");
    expect(failures, threaded.warnings.empty(),
           with + "an element refined its time step");
  }
  return failures;
}

} // namespace

/* -------------------------------------------------------------------------- */
TEST(InterfaceLawThreads, CohesiveWithRegularizedCoulombContact) {
#if !defined(_OPENMP)
  GTEST_SKIP() << "built without OpenMP: nothing to compare";
#endif
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkCohesiveWithContact), ::testing::ExitedWithCode(0), "");
}

/* -------------------------------------------------------------------------- */
TEST(InterfaceLawThreads, Viscoelastic) {
#if !defined(_OPENMP)
  GTEST_SKIP() << "built without OpenMP: nothing to compare";
#endif
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkViscoelastic), ::testing::ExitedWithCode(0), "");
}

/* -------------------------------------------------------------------------- */
TEST(InterfaceLawThreads, ViscoelasticFormulations) {
#if !defined(_OPENMP)
  GTEST_SKIP() << "built without OpenMP: nothing to compare";
#endif
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkViscoelasticFormulations), ::testing::ExitedWithCode(0), "");
}

/* -------------------------------------------------------------------------- */
TEST(InterfaceLawThreads, RateAndStateWithRefinement) {
#if !defined(_OPENMP)
  GTEST_SKIP() << "built without OpenMP: nothing to compare";
#endif
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkRateAndState), ::testing::ExitedWithCode(0), "");
}

/* -------------------------------------------------------------------------- */
TEST(InterfaceLawThreads, RateAndStatePredictor) {
#if !defined(_OPENMP)
  GTEST_SKIP() << "built without OpenMP: nothing to compare";
#endif
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkRateAndStatePredictor), ::testing::ExitedWithCode(0), "");
}
