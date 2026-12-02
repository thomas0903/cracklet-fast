// The loops of the time step that SpectralModel runs on several threads
// (displacement update, jump fields, stress assembly and the transforms of
// both sides, loads) give the same bits on one thread and on several
// threads.
//
// Each test runs the same small simulation with one thread and with several
// threads, one model after the other in one child process, and compares every
// registered field byte for byte. The sizes follow the thresholds at the top
// of spectral_model.cc: on four threads every stage of every model runs on
// threads; on two and three threads the transforms of the two sides run on two
// threads in the models with serial FFTs, and the point loops use the threads
// in the model of 2^18 points. The FFTs are set up with the same number of
// threads in every run, so that only the thread count of the time stepping
// changes.
#include "cohesive_law.hh"
#include "interfacer.hh"
#include "regularized_coulomb_law.hh"
#include "spectral_model.hh"

#include <gtest/gtest.h>

#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace {

/* -------------------------------------------------------------------------- */
// Bytes and address of every registered field, by field identifier
struct Field {
  std::vector<unsigned char> bytes;
  const void *address = nullptr;
};
using Snapshot = std::map<DataFields, Field>;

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
      snapshot[entry.first].bytes.assign(bytes, bytes + size);
      snapshot[entry.first].address = bytes;
    }
    return snapshot;
  }
};

/* -------------------------------------------------------------------------- */
// Problems found by a check, written to std::cerr by runInChild
using Failures = std::vector<std::string>;

void expect(Failures &failures, bool condition, const std::string &what) {
  if (!condition)
    failures.push_back(what);
}

/* -------------------------------------------------------------------------- */
struct RunResult {
  Snapshot fields;
  int team_size = 0; // threads of the parallel regions of the run
  std::vector<UInt> id_crack_count = std::vector<UInt>(4, 0);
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
// 3D bimaterial interface with an asperity (as in tests/asperity_3d), loaded
// in shear and compression so that the broken part closes and slides with
// regularized Coulomb friction. The stages are called one by one, and the
// load changes at every step through each of the load setters.
// dir: output directory of the model, distinct per test (ctest runs tests in
// parallel)
RunResult runInterface(int nb_threads, UInt nex, UInt nez, UInt nb_steps,
                       const std::string &dir, Failures &failures) {
  setThreads(fftw_threads);
  std::filesystem::create_directories(dir);
  const Real dom_sizex = 1.0, dom_sizez = dom_sizex * nez / nex;
  const UInt nb_points = nex * nez;
  RunResult result;
  {
    SpectralModel model({nex, nez}, nb_steps + 1, {dom_sizex, dom_sizez}, 0.33,
                        0.35, 71e9, 53e9, 3100, 1263, 100, 100,
                        "step threads", dir + "/");
    model.initModel(0.37);
    model.setLoadingCase(3e6, 120, 0);
    Interfacer<_linear_coupled_cohesive> interfacer(model);
    if (nez > 1)
      interfacer.createRightPropagatingCrackRoundAsp(
          0.2 * dom_sizex, 0.02e-3, 0.02e-3, 5e6, 5e6, dom_sizez / 8,
          {0.4 * dom_sizex, 0.5 * dom_sizez}, 1.5);
    else
      interfacer.createThroughLeftSidedCrack(0.2 * dom_sizex, 0.02e-3, 0.02e-3,
                                             5e6, 5e6);
    interfacer.createThroughWall(0.8, 1.0);
    auto contact_law =
        std::make_shared<RegularizedCoulombLaw>(0.25, 0.1, nb_points);
    CohesiveLaw &law = dynamic_cast<CohesiveLaw &>(model.getInterfaceLaw());
    law.preventSurfaceOverlapping(contact_law);
    law.initRegularFormulation();

    result.team_size = setThreads(nb_threads);
    model.sinusoidalLoading(0.9);
    model.updateLoads();
    model.initInterfaceFields();
    Snapshot after_first_step;

    // A perturbation that differs from point to point
    std::vector<Real> perturbation(3 * nb_points);
    for (UInt k = 0; k < perturbation.size(); ++k)
      perturbation[k] = 1e3 * ((k * 7919) % 101) / 101.;

    for (UInt t = 0; t < nb_steps; ++t) {
      switch (t % 4) {
      case 0:
        model.incrementLoad(1e4, 0);
        break;
      case 1: {
        std::vector<Real> loading_per_dim = {3e6 + 1e3 * t, 2e6, 1e5};
        model.updateLoads(loading_per_dim.data());
        break;
      }
      case 2:
        model.perturbLoadingFromVector(perturbation);
        break;
      case 3: {
        std::vector<Real> loading(3 * nb_points);
        for (UInt k = 0; k < loading.size(); ++k)
          loading[k] = (k % 3 == 1 ? -3e6 : 2.5e6) + perturbation[k];
        model.setLoadingFromVector(loading);
        break;
      }
      }
      model.updateDisplacements();
      model.fftOnDisplacements();
      model.computeStress();
      model.computeInterfaceFields();
      model.increaseTimeStep();
      // (the displacement jumps get their storage in the first step)
      if (t == 0)
        after_first_step = FieldReader::take();
    }

    result.fields = FieldReader::take();
    // No stage may move a registered field (Python keeps views on them)
    for (auto &entry : after_first_step)
      expect(failures, result.fields[entry.first].address == entry.second.address,
             "field " + std::to_string(entry.first) + " was reallocated");
    const std::vector<UInt> *id_crack = DataRegister::readData(_id_crack);
    for (UInt id : *id_crack)
      if (id < 4)
        ++result.id_crack_count[id];
  }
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
    const auto &x = entry.second.bytes, &y = other->second.bytes;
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
// Runs the model on one thread and on the given teams and compares the fields
Failures compareThreadCounts(UInt nex, UInt nez, UInt nb_steps,
                             const std::vector<int> &thread_counts,
                             const std::string &dir) {
  Failures failures;
  RunResult serial = runInterface(1, nex, nez, nb_steps, dir, failures);
  // The run must reach the cohesive zone and the contact law
  expect(failures, serial.id_crack_count[1] > 0, "no point in the cohesive zone");
  expect(failures, serial.id_crack_count[3] > 0, "no point in contact");
  for (int nb_threads : thread_counts) {
    RunResult threaded =
        runInterface(nb_threads, nex, nez, nb_steps, dir, failures);
    expect(failures, threaded.team_size == nb_threads,
           "asked for " + std::to_string(nb_threads) + " threads, got " +
               std::to_string(threaded.team_size));
    std::string difference = firstDifference(serial.fields, threaded.fields);
    expect(failures, difference.empty(),
           "with " + std::to_string(nb_threads) + " threads: " + difference);
  }
  return failures;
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
// A plane below 2^16 points: serial FFT plans (see CrackProfile::initFFT), so
// that the transforms of the two sides can run on two threads
Failures checkSerialPlans() {
  return compareThreadCounts(240, 160, 24, {2, 3, 4}, "step_threads_serial_plans");
}

// A plane of 2^18 points: multi-threaded FFTs
Failures checkThreadedPlans() {
  return compareThreadCounts(1024, 256, 16, {3, 4}, "step_threads_threaded_plans");
}

// A 2D interface (a line of points)
Failures checkLine() {
  return compareThreadCounts(1 << 17, 1, 24, {2, 4}, "step_threads_line");
}

} // namespace

/* -------------------------------------------------------------------------- */
TEST(SpectralModelThreads, PlaneWithSerialFFTPlans) {
#if !defined(_OPENMP)
  GTEST_SKIP() << "built without OpenMP: nothing to compare";
#endif
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkSerialPlans), ::testing::ExitedWithCode(0), "");
}

/* -------------------------------------------------------------------------- */
TEST(SpectralModelThreads, PlaneWithThreadedFFTPlans) {
#if !defined(_OPENMP)
  GTEST_SKIP() << "built without OpenMP: nothing to compare";
#endif
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkThreadedPlans), ::testing::ExitedWithCode(0), "");
}

/* -------------------------------------------------------------------------- */
TEST(SpectralModelThreads, Line) {
#if !defined(_OPENMP)
  GTEST_SKIP() << "built without OpenMP: nothing to compare";
#endif
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkLine), ::testing::ExitedWithCode(0), "");
}
