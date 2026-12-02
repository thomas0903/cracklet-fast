// SpectralModel used in ways the simulations of the repository do not use it.
//
// Stress in a team: SpectralModel::computeStress called by one thread of a
// parallel region of the caller gives the same bits as a call from serial
// code. On a small grid, and on any grid when the region leaves one thread to
// each nested region, computeStress loops over the modes on the calling
// thread, which must then take all of them.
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

// Calls computeStress from one thread of a new team of team_size threads and
// returns the number of threads the team got. With one_nested_thread, the
// calling thread allows one thread to the parallel regions it opens.
int computeStressInTeam(SpectralModel &model, int team_size, bool one_nested_thread) {
#if defined(_OPENMP)
  omp_set_dynamic(0);
  int threads_in_team = 0;
#pragma omp parallel num_threads(team_size)
  {
#pragma omp single
    {
      threads_in_team = omp_get_num_threads();
      if (one_nested_thread)
        omp_set_num_threads(1);
      model.computeStress();
    }
  }
  return threads_in_team;
#else
  (void)team_size;
  (void)one_nested_thread;
  model.computeStress();
  return 1;
#endif
}

// Computes the stress of a 3D model of nex x nez points from serial code, then
// again from one thread of a team (computeStressInTeam), and compares the two
// bit for bit. dir: output directory of the model, distinct per test (ctest
// runs tests in parallel).
Failures compareStressInTeam(UInt nex, UInt nez, int team_size,
                             bool one_nested_thread, const std::string &dir) {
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
  const int threads_in_team = computeStressInTeam(model, team_size, one_nested_thread);
  const std::vector<Real> from_team = dynamicStresses();

  expect(failures, threads_in_team == team_size,
         "asked for a team of " + std::to_string(team_size) + " threads, got " +
             std::to_string(threads_in_team));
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
  return compareStressInTeam(32, 32, 2, false, "stress_in_team_small");
}

// 65x128 modes, enough for a parallel spectrum loop, but one thread for it
Failures checkOneNestedThread() {
  return compareStressInTeam(128, 128, 2, true, "stress_in_team_one_thread");
}

// 65x128 modes: the spectrum loop opens a nested region (of one thread unless
// nested parallelism is enabled)
Failures checkNestedRegion() {
  return compareStressInTeam(128, 128, 2, false, "stress_in_team_nested");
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
