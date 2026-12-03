// A model whose two half-spaces have the same kernels gives its bottom side
// no convolution engine while the bottom spectrum is the mirror image of the
// top one, and gives it one, holding the mirror image of the top history, at
// the first push where it is not (SpectralModel::fftOnDisplacements). These
// tests check that the results are those of the same model with an engine on
// each side from the start, bit for bit, after every step: every registered
// field, and the restart files. That reference runs the code of a model with
// two different materials, which this option does not change.
//
// Each test runs its models one after the other in a child process
// (DataRegister is static, so a process holds one model at a time).
#include "cohesive_law.hh"
#include "interfacer.hh"
#include "modal_convolution_engine.hh"
#include "rate_and_state_law.hh"
#include "simulation_driver.hh"
#include "spectral_model.hh"

#include <gtest/gtest.h>

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#if defined(_OPENMP)
#include <omp.h>
#endif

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
using Failures = std::vector<std::string>;

void expect(Failures & failures, bool condition, const std::string & what) {
  if (!condition)
    failures.push_back(what);
}

// Runs a check in a child process started afresh (see
// test_spectral_model_threads.cc); exits with 0 if it found no problem
void runInChild(Failures (*check)()) {
  Failures failures = check();
  for (const std::string & failure : failures)
    std::cerr << "FAILED: " << failure << std::endl;
  std::exit(failures.empty() ? 0 : 1);
}

#define EXPECT_CHECK_PASSES(check)                                                                 \
  do {                                                                                             \
    GTEST_FLAG_SET(death_test_style, "threadsafe");                                                \
    EXPECT_EXIT(runInChild(check), ::testing::ExitedWithCode(0), "");                              \
  } while (0)

/* -------------------------------------------------------------------------- */
// FNV-1a hash of the bytes of every registered field
struct FieldHash : public DataRegister {
  static std::uint64_t compute() {
    std::uint64_t hash = 1469598103934665603ULL;
    auto add = [&](const void * data, size_t bytes) {
      const unsigned char * p = static_cast<const unsigned char *>(data);
      for (size_t i = 0; i < bytes; ++i) {
        hash ^= p[i];
        hash *= 1099511628211ULL;
      }
    };
    for (auto & entry : datas) {
      const DataTypes & data = entry.second;
      if (data.vec_double)
        add(data.vec_double->data(), data.vec_double->size() * sizeof(Real));
      else if (data.vec_uint)
        add(data.vec_uint->data(), data.vec_uint->size() * sizeof(UInt));
      else if (data.crack_prof && data.crack_prof->size() > 0)
        add(&(*data.crack_prof)[0], data.crack_prof->size() * sizeof(Real));
    }
    return hash;
  }
};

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
// The hash of the fields after every step, and whether the bottom side had
// an engine then
struct Run {
  std::vector<std::uint64_t> hashes;
  std::vector<bool> bottom_engine;
  bool operator==(const Run & other) const { return hashes == other.hashes; }
};

// What a run does
struct Scenario {
  UInt nx = 64, nz = 1;
  FractureLawType law = _rate_and_state;
  std::string evolution = "aging";
  UInt mode = 2;        // II (load along x) or III (along z)
  UInt nb_steps = 60;
  bool two_engines = false; // an engine on each side from the start
  // Called after step `step` (counted from 0) has been completed
  std::function<void(SpectralModel &, UInt step)> after_step;
  // Called before the first step, after the loads are set
  std::function<void(SpectralModel &)> before_first_step;
  // Restart from this directory (holding restart_files/) instead of starting
  std::string restart_from;
  bool restart_from_2d = false;
  // Pause after this step (counted from 0) and stop
  long pause_after = -1;
  std::string dir;
};

template <FractureLawType law>
void createRateStateInterface(SpectralModel & model, const Scenario & s) {
  Interfacer<law> interfacer(model);
  RateAndStateLaw & rs = dynamic_cast<RateAndStateLaw &>(model.getInterfaceLaw());
  const Real v0 = 1e-7;
  if (s.evolution == "aging")
    rs.initStateEvolution();
  else if (s.evolution == "slip")
    rs.initSlipStateEvolution();
  else if (s.evolution == "regularized")
    rs.initRegularizedStateEvolution(v0);
  else if (s.evolution == "exponential")
    rs.initExpStateEvolution(v0);
  else
    rs.initHybridStateEvolution();
  interfacer.createUniformInterface();
}

// A homogeneous rate and state model (PMMA as in the benchmark
// mode2_rate_state) whose state is lowered by up to 1% in a pattern that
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
  DataRegister::registerParameter<Real>("D_hom", 5e-7);
  DataRegister::registerParameter<Real>("f_0_hom", 0.28);
  DataRegister::registerParameter<Real>("a_hom", 0.005);
  DataRegister::registerParameter<Real>("b_hom", 0.075);
  DataRegister::registerParameter<Real>("v_star_hom", 1e-7);
  DataRegister::registerParameter<Real>("phi_star_hom", 0.00033);
  DataRegister::registerParameter<Real>("sigma_0", 1e6);
  DataRegister::registerParameter<Real>("v0", 1e-7);
  DataRegister::registerParameter<Real>("theta", 5. / 18.);
  switch (s.law) {
  case _weakening_rate_and_state:
    createRateStateInterface<_weakening_rate_and_state>(*model, s);
    break;
  case _regularized_rate_and_state:
    createRateStateInterface<_regularized_rate_and_state>(*model, s);
    break;
  case _regularized_weakening_rate_and_state:
    createRateStateInterface<_regularized_weakening_rate_and_state>(*model, s);
    break;
  default:
    createRateStateInterface<_rate_and_state>(*model, s);
  }
  RateAndStateLaw & rs = dynamic_cast<RateAndStateLaw &>(model->getInterfaceLaw());
  model->setLoadingCase(0.35e6, 90, s.mode == 3 ? 90 : 0);
  model->updateLoads();
  if (s.mode == 3)
    rs.setVelocityPredictor({0., 0., 1e-7});
  else
    rs.setVelocityPredictor({1e-7, 0., 0.});
  if (s.before_first_step)
    s.before_first_step(*model);

  UInt first_step = 0;
  if (!s.restart_from.empty()) {
    std::filesystem::copy(s.restart_from + "/restart_files", s.dir + "/restart_files",
                          std::filesystem::copy_options::overwrite_existing |
                              std::filesystem::copy_options::recursive);
    model->restartModel(s.restart_from_2d);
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
    run.hashes.push_back(FieldHash::compute());
    run.bottom_engine.push_back(Access::hasBottomEngine(*model));
    if ((long)t == s.pause_after) {
      model->pauseModel();
      break;
    }
  }
  return run;
}

// Compares a run with the same run with two engines from the start
void expectSameAsTwoEngines(Failures & failures, Scenario s, const std::string & what,
                            Run * one_engine_run = nullptr) {
  s.two_engines = false;
  const Run one = runRateState(s);
  s.two_engines = true;
  s.dir += "_reference";
  const Run two = runRateState(s);
  expect(failures, one.hashes.size() == s.nb_steps || s.pause_after >= 0 || !s.restart_from.empty(),
         what + ": the run stopped early");
  expect(failures, one == two, what + ": fields differ from the model with two engines");
  if (one_engine_run)
    *one_engine_run = one;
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

/* -------------------------------------------------------------------------- */
Failures checkRateStateKeepsOneEngine() {
  Failures failures;
  for (UInt nz : {1u, 16u}) {
    Scenario s;
    s.nz = nz;
    s.nx = (nz == 1) ? 64 : 16;
    s.nb_steps = 80;
    s.dir = "mirror_keeps_one_engine_" + std::to_string(nz);
    Run run;
    expectSameAsTwoEngines(failures, s, s.dir, &run);
    for (UInt t = 0; t < run.bottom_engine.size(); ++t)
      expect(failures, !run.bottom_engine[t],
             s.dir + ": the bottom side got an engine at step " + std::to_string(t));
  }
  return failures;
}

// Every formulation with every evolution law, 2D and 3D, mode II and III
Failures checkEveryFormulationAndEvolutionLaw() {
  Failures failures;
  const FractureLawType laws[] = {_rate_and_state, _weakening_rate_and_state,
                                  _regularized_rate_and_state,
                                  _regularized_weakening_rate_and_state};
  for (FractureLawType law : laws)
    for (const char * evolution : {"aging", "slip", "regularized", "exponential", "hybrid"})
      for (UInt nz : {1u, 8u})
        for (UInt mode : {2u, 3u}) {
          Scenario s;
          s.law = law;
          s.evolution = evolution;
          s.nz = nz;
          s.nx = (nz == 1) ? 32 : 16;
          s.mode = mode;
          s.nb_steps = 40;
          s.dir = "mirror_matrix";
          const std::string what = "law " + std::to_string(law) + " " + evolution + " nz " +
                                   std::to_string(nz) + " mode " + std::to_string(mode);
          Run run;
          expectSameAsTwoEngines(failures, s, what, &run);
#if defined(CRACKLET_SINGLE_PRECISION_HISTORY)
          // In mode III, u1 is a field of about 1e-26 m from the cos(M_PI/2)
          // part of the load, whose spectrum is at the edge of float's range:
          // stored as float, many of its values are zeros, as many of the
          // other sign as the list of the engine refuses, and the bottom side
          // gets an engine (results unchanged)
          if (mode == 3)
            continue;
#endif
          expect(failures, !run.bottom_engine.empty() && !run.bottom_engine.back(),
                 what + ": the bottom side got an engine");
        }
  return failures;
}

// The bottom side leaves the mirror at every phase of a block, with and
// without the block buffer, and on several threads with the modes split
// between the threads
Failures checkBottomEngineAtEveryBlockPhase() {
  Failures failures;
  const UInt B = ModalConvolutionEngine::block_length;
  const UInt saved_buffer = ModalConvolutionEngine::min_modes_for_block_buffer;
  const Idx saved_threshold = ModalConvolutionEngine::parallel_work_threshold;
  for (bool block_buffer : {true, false}) {
    ModalConvolutionEngine::min_modes_for_block_buffer =
        block_buffer ? 0 : std::numeric_limits<UInt>::max();
    for (UInt step = 2 * B; step < 3 * B; ++step) {
      Scenario s;
      s.nx = 16;
      s.nz = 16;
      s.nb_steps = 3 * B + 8;
      s.after_step = bottomVelocityChangedAfter(step);
      s.dir = "mirror_block_phase";
      const std::string what = std::string(block_buffer ? "with" : "without") +
                               " block buffer, change after step " + std::to_string(step);
      Run run;
      expectSameAsTwoEngines(failures, s, what, &run);
      for (UInt t = 0; t < run.bottom_engine.size(); ++t)
        expect(failures, run.bottom_engine[t] == (t > step),
               what + ": bottom engine " + (run.bottom_engine[t] ? "present" : "absent") +
                   " at step " + std::to_string(t));
    }
  }
#if defined(_OPENMP)
  // All phases on threads, also for these few modes
  ModalConvolutionEngine::parallel_work_threshold = 0;
  omp_set_num_threads(3);
  for (UInt step : {2 * B + 3, 3 * B - 1}) {
    Scenario s;
    s.nx = 16;
    s.nz = 16;
    s.nb_steps = 3 * B + 8;
    s.after_step = bottomVelocityChangedAfter(step);
    s.dir = "mirror_block_phase_threads";
    expectSameAsTwoEngines(failures, s, "3 threads, change after step " + std::to_string(step));
  }
#endif
  ModalConvolutionEngine::min_modes_for_block_buffer = saved_buffer;
  ModalConvolutionEngine::parallel_work_threshold = saved_threshold;
  return failures;
}

// Setters of one side and of the loads, before and during a run
Failures checkSettersOfOneSide() {
  Failures failures;
  const UInt nx = 16, nz = 16, n = nx * nz;
  {
    // Displacements set on both sides as mirror images: one engine
    Scenario s;
    s.nx = nx;
    s.nz = nz;
    s.before_first_step = [n](SpectralModel & model) {
      std::vector<Real> top(3 * n), bottom(3 * n);
      for (UInt i = 0; i < n; ++i) {
        top[3 * i] = 1e-9 * std::sin(0.1 * i);
        bottom[3 * i] = -top[3 * i];
      }
      model.setDisplacements(top, 0);
      model.setDisplacements(bottom, 1);
    };
    s.dir = "mirror_setters_mirrored";
    Run run;
    expectSameAsTwoEngines(failures, s, "mirrored displacements set before the run", &run);
    expect(failures, !run.bottom_engine.back(), "mirrored displacements: the bottom side got an engine");
  }
  {
    // Displacements set on one side only: an engine at the first push
    Scenario s;
    s.nx = nx;
    s.nz = nz;
    s.before_first_step = [n](SpectralModel & model) {
      std::vector<Real> bottom(3 * n, 0.);
      bottom[3 * 7] = 1e-9;
      model.setDisplacements(bottom, 1);
    };
    s.dir = "mirror_setters_one_side";
    Run run;
    expectSameAsTwoEngines(failures, s, "displacement of one side set before the run", &run);
    expect(failures, run.bottom_engine.front(), "displacement of one side: no engine at the first push");
  }
  {
    // Bottom displacements changed in the middle of a run
    Scenario s;
    s.nx = nx;
    s.nz = nz;
    s.after_step = [](SpectralModel & model, UInt t) {
      if (t != 37)
        return;
      std::vector<Real> displacements = realField(_bottom_displacements);
      displacements[3 * 11 + 2] *= 1.0001;
      model.setDisplacements(displacements, 1);
    };
    s.dir = "mirror_setters_mid_run";
    Run run;
    expectSameAsTwoEngines(failures, s, "bottom displacement changed after step 37", &run);
    expect(failures, !run.bottom_engine[37] && run.bottom_engine[38],
           "bottom displacement changed after step 37: the engine came at another step");
  }
  {
    // The loads, set for both sides by the load setters, and the bottom load
    // written directly: the rate and state law reads neither the bottom load
    // nor the bottom stress, so the bottom side stays the mirror image
    Scenario s;
    s.nx = nx;
    s.nz = nz;
    s.after_step = [n](SpectralModel & model, UInt t) {
      if (t == 20) {
        std::vector<Real> loads(3 * n);
        for (UInt i = 0; i < n; ++i)
          loads[3 * i] = 0.35e6 * (1 + 1e-3 * std::cos(0.3 * i));
        model.setLoadingFromVector(loads);
      }
      if (t == 30)
        model.setLoadingCase(0.351e6, 90, 0);
      if (t == 31)
        model.updateLoads();
      if (t == 40)
        realField(_bottom_loading)[3 * 5] += 10.;
    };
    s.dir = "mirror_setters_loads";
    Run run;
    expectSameAsTwoEngines(failures, s, "load setters during the run", &run);
    expect(failures, !run.bottom_engine.back(), "load setters: the bottom side got an engine");
  }
  {
    // A sample below ModalConvolutionEngine::smallest_mirrored_sample: an
    // engine at the first push, although the displacements are mirror images
    // (in u3, which stays as it is in mode II). With single-precision
    // storage they are zeros of the other sign, more than the list takes.
    Scenario s;
    s.nx = nx;
    s.nz = nz;
    s.before_first_step = [n](SpectralModel & model) {
      std::vector<Real> top(3 * n, 0.), bottom(3 * n, 0.);
      top[3 * 3 + 2] = 1e-200;
      bottom[3 * 3 + 2] = -1e-200;
      model.setDisplacements(top, 0);
      model.setDisplacements(bottom, 1);
    };
    s.dir = "mirror_setters_tiny";
    Run run;
    expectSameAsTwoEngines(failures, s, "a displacement of 1e-200", &run);
    expect(failures, run.bottom_engine.front(), "a displacement of 1e-200: no engine at the first push");
  }
  return failures;
}

// Restart files of a model with one engine are those of a model with two, a
// model restarted from them continues as the other would, and mirror files
// keep one engine; files that are not mirror images give an engine
Failures checkRestartInEveryDirection() {
  Failures failures;
  const UInt B = ModalConvolutionEngine::block_length;
  for (bool broken_before_pause : {false, true}) {
    for (UInt pause : {2 * B + 5, 3 * B - 1}) {
      Scenario s;
      s.nx = 16;
      s.nz = 16;
      s.nb_steps = 4 * B + 3;
      if (broken_before_pause)
        s.after_step = bottomVelocityChangedAfter(2 * B);
      const std::string what = std::string(broken_before_pause ? "after" : "before") +
                               " the bottom engine, pause after step " + std::to_string(pause);
      // Paused with one and with two engines
      Scenario paused = s;
      paused.pause_after = pause;
      paused.dir = "mirror_restart_one";
      runRateState(paused);
      paused.two_engines = true;
      paused.dir = "mirror_restart_two";
      runRateState(paused);
      for (const char * file : {"restart_U_0.cra", "restart_U_1.cra", "restart_state.cra",
                                "restart_bottom_displacements.cra"})
        expect(failures,
               fileBytes(std::string("mirror_restart_one/restart_files/") + file) ==
                   fileBytes(std::string("mirror_restart_two/restart_files/") + file),
               what + ": " + file + " differs from the model with two engines");
      // Continued with one and with two engines, from either set of files
      for (const char * from : {"mirror_restart_one", "mirror_restart_two"})
        for (bool two_engines : {false, true}) {
          Scenario continued = s;
          continued.restart_from = from;
          continued.two_engines = two_engines;
          continued.dir = "mirror_restart_continued";
          const Run run = runRateState(continued);
          const std::string how = what + ", files of " + from + (two_engines ? ", two" : ", one") +
                                  " engine(s)";
          // The step counter after a restart is one ahead (see restartModel),
          // so the continued run is compared with a continued run
          Scenario reference = continued;
          reference.restart_from = "mirror_restart_two";
          reference.two_engines = true;
          reference.dir = "mirror_restart_reference";
          expect(failures, run == runRateState(reference), how + ": continuation differs");
          if (!two_engines)
            expect(failures, run.bottom_engine.front() == broken_before_pause,
                   how + ": bottom engine " + (run.bottom_engine.front() ? "present" : "absent") +
                       " after the restart");
          expect(failures, run.hashes.size() + pause + 1 == s.nb_steps,
                 how + ": unexpected number of steps");
        }
    }
  }
  // 2D file into a 3D model
  Scenario in_2d;
  in_2d.nx = 16;
  in_2d.nz = 1;
  in_2d.nb_steps = 40;
  in_2d.pause_after = 30;
  in_2d.dir = "mirror_restart_2d";
  runRateState(in_2d);
  Run in_3d_runs[2];
  for (bool two_engines : {false, true}) {
    Scenario in_3d;
    in_3d.nx = 16;
    in_3d.nz = 4;
    in_3d.nb_steps = 50;
    in_3d.restart_from = "mirror_restart_2d";
    in_3d.restart_from_2d = true;
    in_3d.two_engines = two_engines;
    in_3d.dir = "mirror_restart_3d";
    in_3d_runs[two_engines] = runRateState(in_3d);
  }
  expect(failures, in_3d_runs[0] == in_3d_runs[1], "2D into 3D: fields differ");
  expect(failures, !in_3d_runs[0].bottom_engine.empty() && !in_3d_runs[0].bottom_engine.back(),
         "2D into 3D: the bottom side got an engine");
  return failures;
}

// The steps called by one thread inside a parallel region of the caller
Failures checkInsideParallelRegion() {
  Failures failures;
#if defined(_OPENMP)
  omp_set_num_threads(3);
  Scenario s;
  s.nx = 16;
  s.nz = 16;
  s.nb_steps = 50;
  s.after_step = bottomVelocityChangedAfter(36);
  s.dir = "mirror_parallel_region";
  s.two_engines = true;
  const Run reference = runRateState(s);
  s.two_engines = false;
  Run inside;
#pragma omp parallel
  {
#pragma omp single
    inside = runRateState(s);
  }
  expect(failures, inside == reference, "inside a parallel region: fields differ");
  expect(failures, !inside.bottom_engine[36] && inside.bottom_engine[37],
         "inside a parallel region: the engine came at another step");
#endif
  return failures;
}

/* -------------------------------------------------------------------------- */
// Slip weakening (linear coupled cohesive law, as the benchmark
// mode2_slip_weakening): the normal load of setLoadingCase at psi = 90
// degrees is load*cos(pi/2), not 0, which opens the broken points in mode I
// and gives the bottom side an engine at the first push. A load given as a
// vector with an exactly zero normal component keeps one engine.
Run runSlipWeakening(UInt nx, UInt nz, bool zero_normal_load, bool two_engines, UInt nb_steps,
                     const std::string & dir) {
  std::filesystem::create_directories(dir);
  Run run;
  const Real mu = 3e9, rho = 1200, nu = 0.35, E = 2 * mu * (1 + nu), cs = std::sqrt(mu / rho);
  const Real load = 1e6, crit_open = 0.02e-3, max_str = 5e6;
  const Real griffith = crit_open * max_str / (load * load * M_PI) * E / (1 - nu * nu);
  const Real X = 15 * griffith, Z = X * nz / nx;
  std::unique_ptr<SpectralModel> model;
  if (nz > 1)
    model = std::make_unique<SpectralModel>(std::vector<UInt>{nx, nz}, 0,
                                            std::vector<Real>{X, Z}, nu, E, cs, 100, "mirror",
                                            dir + "/");
  else
    model = std::make_unique<SpectralModel>(nx, 0, X, nu, E, cs, 100, "mirror", dir + "/");
  SimulationDriver driver(*model); // (calls initModel)
  if (two_engines)
    Access::giveBottomEngine(*model);
  Interfacer<_linear_coupled_cohesive> interfacer(*model);
  DataRegister::registerParameter("critical_normal_opening", crit_open);
  DataRegister::registerParameter("critical_shear_opening", crit_open);
  DataRegister::registerParameter("max_normal_strength", max_str);
  DataRegister::registerParameter("max_shear_strength", max_str);
  interfacer.createUniformInterface();
  const std::vector<Real> dx = model->getElementSize();
  interfacer.createThroughCrack((X - 2 * dx[0]) / 2., (X + 2 * dx[0]) / 2.);
  CohesiveLaw & law = dynamic_cast<CohesiveLaw &>(model->getInterfaceLaw());
  law.preventSurfaceOverlapping(nullptr);
  law.initRegularFormulation();
  model->setLoadingCase(load, 90, 0);
  model->updateLoads();
  if (zero_normal_load) {
    std::vector<Real> loads(3 * nx * nz, 0.);
    for (UInt i = 0; i < nx * nz; ++i)
      loads[3 * i] = load;
    model->setLoadingFromVector(loads);
  }
  model->initInterfaceFields();
  auto record = [&]() {
    run.hashes.push_back(FieldHash::compute());
    run.bottom_engine.push_back(Access::hasBottomEngine(*model));
  };
  if (nz == 1)
    driver.launchCrack(X / 2., 1.75 * griffith, 0.075, false);
  record();
  // The steps of SimulationDriver::solveTimeStep, as in launchCrack
  // (solveStep would control the crack speed: initConstantLoading, not
  // called here, turns that off)
  while (model->getCurrentTimeStep() < nb_steps) {
    model->updateDisplacements();
    model->fftOnDisplacements();
    model->computeStress();
    model->computeInterfaceFields();
    model->increaseTimeStep();
    record();
  }
  return run;
}

Failures checkCohesiveLaws() {
  Failures failures;
  for (UInt nz : {1u, 16u}) {
    const UInt nx = (nz == 1) ? 128 : 32;
    const UInt nb_steps = (nz == 1) ? 600 : 120;
    const std::string where = (nz == 1) ? "2D, launchCrack" : "3D";
    for (bool zero_normal_load : {false, true}) {
      const Run one = runSlipWeakening(nx, nz, zero_normal_load, false, nb_steps, "mirror_cohesive");
      const Run two = runSlipWeakening(nx, nz, zero_normal_load, true, nb_steps, "mirror_cohesive_ref");
      const std::string what = "slip weakening, " + where +
                               (zero_normal_load ? ", zero normal load" : ", setLoadingCase");
      expect(failures, one == two, what + ": fields differ from the model with two engines");
      if (zero_normal_load)
        expect(failures, !one.bottom_engine.back(), what + ": the bottom side got an engine");
      else // in 3D the first record is that of the set-up, before any step
        expect(failures, one.bottom_engine[nz == 1 ? 0 : 1],
               what + ": no engine at the first push");
    }
  }
  return failures;
}

} // namespace

/* -------------------------------------------------------------------------- */
TEST(SpectralModelMirror, RateAndStateKeepsOneEngineWithTheResultsOfTwo) {
  EXPECT_CHECK_PASSES(checkRateStateKeepsOneEngine);
}

TEST(SpectralModelMirror, EveryRateAndStateFormulationAndEvolutionLaw) {
  EXPECT_CHECK_PASSES(checkEveryFormulationAndEvolutionLaw);
}

TEST(SpectralModelMirror, BottomEngineCreatedAtEveryPhaseOfABlockGivesTheSameResults) {
  EXPECT_CHECK_PASSES(checkBottomEngineAtEveryBlockPhase);
}

TEST(SpectralModelMirror, SettersOfOneSideAndLoadSetters) {
  EXPECT_CHECK_PASSES(checkSettersOfOneSide);
}

TEST(SpectralModelMirror, RestartFilesAndContinuationInEveryDirection) {
  EXPECT_CHECK_PASSES(checkRestartInEveryDirection);
}

TEST(SpectralModelMirror, StepsInsideAParallelRegionOfTheCaller) {
#if !defined(_OPENMP)
  GTEST_SKIP() << "built without OpenMP";
#endif
  EXPECT_CHECK_PASSES(checkInsideParallelRegion);
}

TEST(SpectralModelMirror, SlipWeakeningLeavesAtTheFirstPushUnlessTheNormalLoadIsZero) {
  EXPECT_CHECK_PASSES(checkCohesiveLaws);
}
