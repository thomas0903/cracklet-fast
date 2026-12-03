// SpectralModel used in ways the simulations of the repository do not use it.
//
// Stress in a team: SpectralModel::computeStress called by one thread of a
// parallel region of the caller gives the same bits as a call from serial
// code. On a small grid, and on any grid when the region leaves one thread to
// each nested region, computeStress loops over the modes on the calling
// thread, which must then take all of them. Otherwise it opens a nested
// region for the modes: of one thread by default, of two threads that share
// the modes when the caller allows two active levels.
//
// Destruction: a model can be destroyed in every state, also before
// initModel.
//
// Each test builds its model in a child process started afresh (death test
// style threadsafe: fork and exec). DataRegister is static, so a process can
// hold one model at a time, and the OpenMP runtime of GCC does not survive a
// plain fork once the parent has run a parallel region.
#include "spectral_model.hh"

#include <gtest/gtest.h>

#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <new>
#include <string>
#include <vector>

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace {

/* -------------------------------------------------------------------------- */
// Problems found by a check, written to std::cerr by runInChild
using Failures = std::vector<std::string>;

void expect(Failures &failures, bool condition, const std::string &what) {
  if (!condition)
    failures.push_back(what);
}

// Runs a check in the child process of a death test and exits with 0 if the
// check found no problem
void runInChild(Failures (*check)()) {
  Failures failures = check();
  for (const std::string &failure : failures)
    std::cerr << "FAILED: " << failure << std::endl;
  std::exit(failures.empty() ? 0 : 1);
}

/* -------------------------------------------------------------------------- */
// Dynamic stresses of the top then the bottom side
std::vector<Real> dynamicStresses() {
  std::vector<Real> values;
  for (DataFields field : {_top_dynamic_stress, _bottom_dynamic_stress}) {
    const CrackProfile *stress = DataRegister::readData(field);
    values.insert(values.end(), stress->getValues().begin(),
                  stress->getValues().end());
  }
  return values;
}

// How the calling thread sets up the parallel regions it opens
enum class Nested {
  unchanged,   // as the program started
  one_thread,  // asks for one thread
  two_threads, // asks for two threads, allows one active level: gets one
  two_levels   // asks for two threads, allows two active levels: gets two
};

// Threads of the team that calls computeStress, and of a region that the
// calling thread opens
struct Teams {
  int caller = 1;
  int nested = 1;
};

// Calls computeStress from one thread of a new team of team_size threads
Teams computeStressInTeam(SpectralModel &model, int team_size, Nested nested) {
  Teams teams;
#if defined(_OPENMP)
  omp_set_dynamic(0);
#pragma omp parallel num_threads(team_size)
  {
#pragma omp single
    {
      teams.caller = omp_get_num_threads();
      if (nested == Nested::one_thread)
        omp_set_num_threads(1);
      if (nested == Nested::two_threads || nested == Nested::two_levels)
        omp_set_num_threads(2);
      if (nested == Nested::two_threads)
        omp_set_max_active_levels(1);
      if (nested == Nested::two_levels)
        omp_set_max_active_levels(2);
#pragma omp parallel
      {
#pragma omp single
        teams.nested = omp_get_num_threads();
      }
      model.computeStress();
    }
  }
#else
  (void)team_size;
  (void)nested;
  model.computeStress();
#endif
  return teams;
}

// Computes the stress of a 3D model of nex x nez points from serial code, then
// again from one thread of a team (computeStressInTeam), and compares the two
// bit for bit. dir: output directory of the model, distinct per test (ctest
// runs tests in parallel).
Failures compareStressInTeam(UInt nex, UInt nez, int team_size, Nested nested,
                             const std::string &dir) {
  Failures failures;
  std::filesystem::create_directories(dir);
  SpectralModel model({nex, nez}, 10, {1.0, 1.0 * nez / nex}, 0.33, 71e9, 3100,
                      5, "stress in team", dir + "/");
  model.initModel(0.2);

  // Displacements that differ from point to point and between the sides
  const UInt nb_values = 3 * nex * nez;
  for (UInt side = 0; side < 2; ++side) {
    std::vector<Real> displacements(nb_values);
    for (UInt k = 0; k < nb_values; ++k)
      displacements[k] = 1e-6 * (((k * 7919 + side * 104729) % 101) / 101. - 0.5);
    model.setDisplacements(displacements, side);
  }
  model.fftOnDisplacements();

  model.computeStress();
  const std::vector<Real> from_serial_code = dynamicStresses();
  const Teams teams = computeStressInTeam(model, team_size, nested);
  const std::vector<Real> from_team = dynamicStresses();

  expect(failures, teams.caller == team_size,
         "asked for a team of " + std::to_string(team_size) + " threads, got " +
             std::to_string(teams.caller));
  const int nested_threads = (nested == Nested::two_levels) ? 2 : 1;
  expect(failures, nested == Nested::unchanged || teams.nested == nested_threads,
         "a region opened by the calling thread got " + std::to_string(teams.nested) +
             " threads instead of " + std::to_string(nested_threads));
  UInt nb_different = 0;
  for (UInt i = 0; i < from_serial_code.size(); ++i)
    if (std::memcmp(&from_serial_code[i], &from_team[i], sizeof(Real)) != 0)
      ++nb_different;
  expect(failures, nb_different == 0,
         std::to_string(nb_different) + " of " +
             std::to_string(from_serial_code.size()) +
             " stress values differ from those computed in serial code");
  return failures;
}

// 17x32 modes, too few for the spectrum loop to open a parallel region
Failures checkSmallGrid() {
  return compareStressInTeam(32, 32, 2, Nested::unchanged, "stress_in_team_small");
}

// 65x128 modes, enough for a parallel spectrum loop, but one thread for it
Failures checkOneNestedThread() {
  return compareStressInTeam(128, 128, 2, Nested::one_thread, "stress_in_team_one_thread");
}

// 65x128 modes: the spectrum loop opens a nested region, which gets one
// thread because the calling thread allows one active level, whatever
// OMP_NUM_THREADS and OMP_MAX_ACTIVE_LEVELS say
Failures checkNestedRegion() {
  return compareStressInTeam(128, 128, 2, Nested::two_threads, "stress_in_team_nested");
}

// 65x128 modes: the spectrum loop opens a nested region of two threads, which
// share the modes
Failures checkTwoActiveLevels() {
  return compareStressInTeam(128, 128, 2, Nested::two_levels, "stress_in_team_two_levels");
}

/* -------------------------------------------------------------------------- */
// States of a model at its destruction
enum class State { default_constructed, constructed, blank_initialised, initialised };

// Builds a model in the given state and destroys it. The model is built in
// memory filled with a nonzero pattern, so that a member the constructors
// leave uninitialised holds garbage, as it may on the heap.
Failures destroyModel(State state, const std::string &dir) {
  alignas(SpectralModel) unsigned char storage[sizeof(SpectralModel)];
  std::memset(storage, 0xa5, sizeof(storage));
  SpectralModel *model;
  if (state == State::default_constructed)
    model = new (storage) SpectralModel();
  else {
    std::filesystem::create_directories(dir);
    model = new (storage) SpectralModel({32, 32}, 10, {1.0, 1.0}, 0.33, 71e9,
                                        3100, 5, "destruction", dir + "/");
  }
  if (state == State::blank_initialised)
    model->initModel(0.2, true);
  if (state == State::initialised) {
    model->initModel(0.2);
    model->fftOnDisplacements();
    model->computeStress();
    model->increaseTimeStep();
  }
  model->~SpectralModel();
  return {};
}

Failures checkDestroyDefaultConstructed() {
  return destroyModel(State::default_constructed, "");
}
Failures checkDestroyConstructed() {
  return destroyModel(State::constructed, "destroy_constructed");
}
Failures checkDestroyBlankInitialised() {
  return destroyModel(State::blank_initialised, "destroy_blank_initialised");
}
Failures checkDestroyInitialised() {
  return destroyModel(State::initialised, "destroy_initialised");
}

} // namespace

/* -------------------------------------------------------------------------- */
TEST(SpectralModelInTeam, StressOnSmallGrid) {
#if !defined(_OPENMP)
  GTEST_SKIP() << "built without OpenMP: no parallel region to call from";
#endif
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkSmallGrid), ::testing::ExitedWithCode(0), "");
}

/* -------------------------------------------------------------------------- */
TEST(SpectralModelInTeam, StressWithOneNestedThread) {
#if !defined(_OPENMP)
  GTEST_SKIP() << "built without OpenMP: no parallel region to call from";
#endif
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkOneNestedThread), ::testing::ExitedWithCode(0), "");
}

/* -------------------------------------------------------------------------- */
TEST(SpectralModelInTeam, StressInNestedRegion) {
#if !defined(_OPENMP)
  GTEST_SKIP() << "built without OpenMP: no parallel region to call from";
#endif
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkNestedRegion), ::testing::ExitedWithCode(0), "");
}

/* -------------------------------------------------------------------------- */
TEST(SpectralModelInTeam, StressInNestedRegionOfTwoThreads) {
#if !defined(_OPENMP)
  GTEST_SKIP() << "built without OpenMP: no parallel region to call from";
#endif
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkTwoActiveLevels), ::testing::ExitedWithCode(0), "");
}

/* -------------------------------------------------------------------------- */
TEST(SpectralModelDestruction, DefaultConstructed) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkDestroyDefaultConstructed),
              ::testing::ExitedWithCode(0), "");
}

/* -------------------------------------------------------------------------- */
TEST(SpectralModelDestruction, ConstructedWithoutInitModel) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkDestroyConstructed), ::testing::ExitedWithCode(0), "");
}

/* -------------------------------------------------------------------------- */
TEST(SpectralModelDestruction, AfterBlankInitModel) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkDestroyBlankInitialised),
              ::testing::ExitedWithCode(0), "");
}

/* -------------------------------------------------------------------------- */
TEST(SpectralModelDestruction, AfterInitModelAndOneStep) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkDestroyInitialised), ::testing::ExitedWithCode(0), "");
}
