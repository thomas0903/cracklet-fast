// A model whose two half-spaces have the same kernels gives its bottom side
// no convolution engine while the bottom spectrum is the mirror image of the
// top one, and gives it one, holding the mirror image of the top history, at
// the first push where it is not (SpectralModel::fftOnDisplacements). These
// tests check that the results are those of the same model with an engine on
// each side from the start, bit for bit, after every step: every registered
// field, and the restart files.
//
// Each test runs its models one after the other in a child process
// (DataRegister is static, so a process holds one model at a time).
#include "interfacer.hh"
#include "modal_convolution_engine.hh"
#include "rate_and_state_law.hh"
#include "spectral_model.hh"
#include "model_test_children.hh"

#include <gtest/gtest.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

/* -------------------------------------------------------------------------- */
// Declared a friend of SpectralModel: whether the bottom side has an engine,
// and an engine for it before the first push (a model with an engine on each
// side from the start, as with two materials)
class SpectralModelTestAccess {
public:
  static bool hasBottomEngine(const SpectralModel & model) { return model.convolutions_bot != NULL; }
  static void giveBottomEngine(SpectralModel & model) {
    if (!model.convolutions_bot)
      model.createBottomEngine();
  }
};

namespace {

using Access = SpectralModelTestAccess;
using namespace model_tests;
const UInt B = ModalConvolutionEngine::block_length;

std::vector<Real> & realField(DataFields field) {
  DataTypes data = DataRegister::readData(field);
  return data.crack_prof ? const_cast<std::vector<Real> &>(data.crack_prof->getValues())
                         : *data.vec_double;
}

std::vector<char> fileBytes(const std::string & name) {
  std::ifstream file(name, std::ios::binary);
  return std::vector<char>(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>());
}

/* -------------------------------------------------------------------------- */
// The fields after every step, whether the bottom side had an engine then,
// and what restartModel printed
struct Run {
  std::vector<Snapshot> fields;
  std::vector<bool> bottom_engine;
  std::string restart_output;
};

// What a run does
struct Scenario {
  UInt nx = 16, nz = 16;
  std::string evolution = "aging";
  UInt nb_steps = 60;
  bool two_engines = false; // an engine on each side from the start
  // Called after step `step` (counted from 0) has been completed
  std::function<void(SpectralModel &, UInt step)> after_step;
  // Restart from this directory (holding restart_files/) instead of starting
  std::string restart_from;
  // Pause after this step (counted from 0) and stop
  long pause_after = -1;
  std::string dir;
};

// A homogeneous rate and state model (the PMMA parameters of the friction
// tests) loaded along x, whose state is lowered by up to 1% in a pattern that
// varies along x and z after the first step, so that every mode moves
Run runRateState(const Scenario & s) {
  std::filesystem::create_directories(s.dir);
  Run run;
  const Real mu = 3e9, rho = 1200, nu = 0.33, E = 2 * mu * (1 + nu), cs = std::sqrt(mu / rho);
  const Real X = 0.5, Z = X * s.nz / s.nx;
  std::unique_ptr<SpectralModel> model;
  if (s.nz > 1)
    model = std::make_unique<SpectralModel>(std::vector<UInt>{s.nx, s.nz}, 0,
                                            std::vector<Real>{X, Z}, nu, E, cs, 100, "mirror",
                                            s.dir + "/");
  else
    model = std::make_unique<SpectralModel>(s.nx, 0, X, nu, E, cs, 100, "mirror", s.dir + "/");
  model->initModel();
  if (s.two_engines)
    Access::giveBottomEngine(*model);
  for (auto parameter : {std::make_pair("D_hom", 5e-7), std::make_pair("f_0_hom", 0.28),
                         std::make_pair("a_hom", 0.005), std::make_pair("b_hom", 0.075),
                         std::make_pair("v_star_hom", 1e-7), std::make_pair("phi_star_hom", 0.00033),
                         std::make_pair("sigma_0", 1e6), std::make_pair("v0", 1e-7)})
    DataRegister::registerParameter<Real>(parameter.first, parameter.second);
  Interfacer<_rate_and_state> interfacer(*model);
  RateAndStateLaw & rs = dynamic_cast<RateAndStateLaw &>(model->getInterfaceLaw());
  if (s.evolution == "aging")
    rs.initStateEvolution();
  else
    rs.initSlipStateEvolution();
  interfacer.createUniformInterface();
  model->setLoadingCase(0.35e6, 90, 0);
  model->updateLoads();
  rs.setVelocityPredictor({1e-7, 0., 0.});

  UInt first_step = 0;
  if (!s.restart_from.empty()) {
    std::filesystem::copy(s.restart_from + "/restart_files", s.dir + "/restart_files",
                          std::filesystem::copy_options::overwrite_existing |
                              std::filesystem::copy_options::recursive);
    std::ostringstream output;
    std::streambuf * const cout_buffer = std::cout.rdbuf(output.rdbuf());
    model->restartModel();
    std::cout.rdbuf(cout_buffer);
    run.restart_output = output.str();
    first_step = model->getCurrentTimeStep() - 1;
  }
  for (UInt t = first_step; t < s.nb_steps; ++t) {
    model->updateDisplacements();
    model->fftOnDisplacements();
    model->computeStress();
    if (t == 0)
      model->initInterfaceFields();
    else
      model->computeInterfaceFields();
    model->increaseTimeStep();
    if (t == 1) {
      std::vector<Real> & phi = realField(_state_variable);
      std::vector<Real> perturbation(phi.size());
      for (UInt i = 0; i < phi.size(); ++i) {
        const Real x = Real(i % s.nx) / s.nx, z = Real(i / s.nx) / s.nz;
        perturbation[i] = -0.01 * phi[i] * (0.5 + 0.3 * std::sin(2 * M_PI * x) + 0.2 * std::cos(2 * M_PI * z));
      }
      rs.perturbState(perturbation);
    }
    if (s.after_step)
      s.after_step(*model, t);
    run.fields.push_back(FieldReader::take());
    run.bottom_engine.push_back(Access::hasBottomEngine(*model));
    if ((long)t == s.pause_after) {
      model->pauseModel();
      break;
    }
  }
  return run;
}

// The first step after which the fields of two runs differ, or "" if none
std::string firstDifferentStep(const Run & a, const Run & b) {
  if (a.fields.size() != b.fields.size())
    return "different numbers of steps";
  for (UInt t = 0; t < a.fields.size(); ++t) {
    const std::string difference = firstDifference(a.fields[t], b.fields[t]);
    if (!difference.empty())
      return "after step " + std::to_string(t) + ": " + difference;
  }
  return "";
}

// Compares a run with the same run with two engines from the start
Run expectSameAsTwoEngines(Failures & failures, Scenario s, const std::string & what) {
  s.two_engines = false;
  const Run one = runRateState(s);
  s.two_engines = true;
  s.dir += "_reference";
  const std::string difference = firstDifferentStep(one, runRateState(s));
  expect(failures, difference.empty(), what + ": fields differ from two engines " + difference);
  return one;
}

// A step after which the bottom velocity of one point is changed: the bottom
// side stops being the mirror image of the top side
std::function<void(SpectralModel &, UInt)> bottomVelocityChangedAfter(UInt step) {
  return [step](SpectralModel & model, UInt t) {
    if (t != step)
      return;
    std::vector<Real> velocities = realField(_bottom_velocities);
    velocities[3 * (velocities.size() / 9)] += 1e-9;
    model.setVelocities(velocities, 1);
  };
}

// The bottom side has an engine after step `step` and not before
const long never = std::numeric_limits<long>::max();
void expectEngineAfter(Failures & failures, const Run & run, long step, const std::string & what) {
  for (UInt t = 0; t < run.bottom_engine.size(); ++t)
    if (run.bottom_engine[t] != ((long)t > step)) {
      expect(failures, false, what + ": bottom engine " + (run.bottom_engine[t] ? "present" : "absent") +
                                  " at step " + std::to_string(t));
      return;
    }
}

/* -------------------------------------------------------------------------- */
// 3D over three blocks with two evolution laws, and 2D: one engine for the
// whole run, with the results of two
Failures checkOneEngineForTheWholeRun() {
  Failures failures;
  for (const char * evolution : {"aging", "slip"}) {
    Scenario s;
    s.evolution = evolution;
    s.nb_steps = 3 * B + 2;
    s.dir = "mirror_whole_run";
    expectEngineAfter(failures, expectSameAsTwoEngines(failures, s, evolution), never, evolution);
  }
  Scenario s;
  s.nx = 32;
  s.nz = 1;
  s.nb_steps = 3 * B + 2;
  s.dir = "mirror_whole_run_2d";
  expectEngineAfter(failures, expectSameAsTwoEngines(failures, s, "2D"), never, "2D");
  return failures;
}

// The bottom side leaves the mirror at several phases of a block, and on
// three threads with the modes split between them
Failures checkBottomEngineInsideABlock() {
  Failures failures;
  for (UInt step : {2 * B, 2 * B + 1, 2 * B + 7, 3 * B - 1}) {
    Scenario s;
    s.nb_steps = 3 * B + 8;
    s.after_step = bottomVelocityChangedAfter(step);
    s.dir = "mirror_block_phase";
    const std::string what = "change after step " + std::to_string(step);
    expectEngineAfter(failures, expectSameAsTwoEngines(failures, s, what), step, what);
  }
#if defined(_OPENMP)
  // All phases on threads, also for these few modes
  ModalConvolutionEngine::parallel_work_threshold = 0;
  omp_set_num_threads(3);
  Scenario s;
  s.nb_steps = 3 * B + 8;
  s.after_step = bottomVelocityChangedAfter(2 * B + 3);
  s.dir = "mirror_block_phase_threads";
  expectSameAsTwoEngines(failures, s, "3 threads");
#endif
  return failures;
}

// The restart files of a model with one engine are those of a model with two
// (here no zero has the other sign: byte for byte); a model restarted from
// either set prints the same lines and continues as the other would, keeps
// one engine for mirror files and gets two otherwise
Failures checkRestartInEveryDirection() {
  Failures failures;
  const UInt pause = 2 * B + 5;
  for (bool broken_before_pause : {false, true}) {
    Scenario s;
    s.nb_steps = 4 * B + 3;
    if (broken_before_pause)
      s.after_step = bottomVelocityChangedAfter(2 * B);
    const std::string what = broken_before_pause ? "two engines at the pause" : "one engine at the pause";
    Scenario paused = s;
    paused.pause_after = pause;
    paused.dir = "mirror_restart_one";
    runRateState(paused);
    paused.two_engines = true;
    paused.dir = "mirror_restart_two";
    runRateState(paused);
    for (const char * file : {"restart_U_0.cra", "restart_U_1.cra", "restart_state.cra"})
      expect(failures,
             fileBytes(std::string("mirror_restart_one/restart_files/") + file) ==
                 fileBytes(std::string("mirror_restart_two/restart_files/") + file),
             what + ": " + file + " differs from the model with two engines");
    // The step counter after a restart is one ahead (see restartModel), so a
    // continued run is compared with a continued run with two engines
    Scenario reference = s;
    reference.restart_from = "mirror_restart_two";
    reference.two_engines = true;
    reference.dir = "mirror_restart_reference";
    const Run reference_run = runRateState(reference);
    for (const char * from : {"mirror_restart_one", "mirror_restart_two"}) {
      Scenario continued = s;
      continued.restart_from = from;
      continued.dir = "mirror_restart_continued";
      const Run run = runRateState(continued);
      const std::string how = what + ", files of " + from;
      expect(failures, firstDifferentStep(run, reference_run).empty(), how + ": continuation differs");
      expect(failures, run.restart_output == reference_run.restart_output,
             how + ": restartModel printed\n" + run.restart_output + "instead of\n" +
                 reference_run.restart_output);
      expect(failures, run.bottom_engine.front() == broken_before_pause,
             how + ": bottom engine " + (run.bottom_engine.front() ? "present" : "absent") +
                 " after the restart");
    }
  }
  return failures;
}

} // namespace

/* -------------------------------------------------------------------------- */
TEST(SpectralModelMirror, OneEngineForTheWholeRateAndStateRun) {
  EXPECT_CHECK_PASSES(checkOneEngineForTheWholeRun);
}

TEST(SpectralModelMirror, BottomEngineCreatedInsideABlockGivesTheSameResults) {
  EXPECT_CHECK_PASSES(checkBottomEngineInsideABlock);
}

TEST(SpectralModelMirror, RestartFilesAndContinuationInEveryDirection) {
  EXPECT_CHECK_PASSES(checkRestartInEveryDirection);
}
