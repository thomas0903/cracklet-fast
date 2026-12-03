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
#include "model_test_children.hh"

#include <gtest/gtest.h>

#include <cmath>
#include <cstdint>
#include <cstring>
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
using model_tests::Failures;
using model_tests::expect;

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

// The values and the push count of a restart file of the convolution history
struct RestartValues {
  std::vector<Real> values;
  UInt step = 0;
};
RestartValues readRestartValues(const std::string & name) {
  const std::vector<char> bytes = fileBytes(name);
  RestartValues file;
  if (bytes.size() < sizeof(UInt))
    return file;
  file.values.resize((bytes.size() - sizeof(UInt)) / sizeof(Real));
  std::memcpy(file.values.data(), bytes.data(), file.values.size() * sizeof(Real));
  std::memcpy(&file.step, bytes.data() + file.values.size() * sizeof(Real), sizeof(UInt));
  return file;
}

/* -------------------------------------------------------------------------- */
// The hash of the fields after every step, whether the bottom side had an
// engine then, and what restartModel printed
struct Run {
  std::vector<std::uint64_t> hashes;
  std::vector<bool> bottom_engine;
  std::string restart_output;
  bool operator==(const Run & other) const { return hashes == other.hashes; }
};

// What a run does
struct Scenario {
  UInt nx = 16, nz = 16;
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
  // The perturbation: a pattern along x and z after step 1, or, with patch,
  // the circular patch of the benchmark mode2_rate_state after step 5, a
  // field symmetric about the centre
  bool patch = false;
  // History length cap (nb_time_steps of the model), 0 for none
  UInt history_steps = 0;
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
    model = std::make_unique<SpectralModel>(std::vector<UInt>{s.nx, s.nz}, s.history_steps,
                                            std::vector<Real>{X, Z}, nu, E, cs, 100, "mirror",
                                            s.dir + "/");
  else
    model = std::make_unique<SpectralModel>(s.nx, s.history_steps, X, nu, E, cs, 100, "mirror",
                                            s.dir + "/");
  model->initModel();
  if (s.two_engines)
    Access::giveBottomEngine(*model);
  const std::pair<const char *, Real> parameters[] = {
      {"D_hom", 5e-7},       {"f_0_hom", 0.28},          {"a_hom", 0.005},
      {"b_hom", 0.075},      {"v_star_hom", 1e-7},       {"phi_star_hom", 0.00033},
      {"sigma_0", 1e6},      {"v0", 1e-7},               {"theta", 5. / 18.}};
  for (const auto & parameter : parameters)
    DataRegister::registerParameter<Real>(parameter.first, parameter.second);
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
    std::ostringstream output;
    std::streambuf * const cout_buffer = std::cout.rdbuf(output.rdbuf());
    model->restartModel(s.restart_from_2d);
    std::cout.rdbuf(cout_buffer);
    run.restart_output = output.str();
    std::cout << run.restart_output;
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
    if (s.patch && t == 5) {
      const std::vector<Real> dx = model->getElementSize();
      rs.insertCircularGaussianPerturbationState({0.1 / dx[0], 0.1 / dx[1]}, 0.99, {0.5, 0.5});
    }
    if (!s.patch && t == 1) {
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

// The bottom side has an engine after step `step` and not before (-1: from
// the first step, never: not at all)
const long never = std::numeric_limits<long>::max();
void expectEngineAfter(Failures & failures, const Run & run, long step, const std::string & what) {
  for (UInt t = 0; t < run.bottom_engine.size(); ++t)
    if (run.bottom_engine[t] != ((long)t > step)) {
      expect(failures, false, what + ": bottom engine " + (run.bottom_engine[t] ? "present" : "absent") +
                                  " at step " + std::to_string(t));
      return;
    }
}

// The restart files of a model with one engine against those of a model
// with two: byte for byte, but for the bottom history if nb_zeros is given,
// which may then differ in the signs of exact zeros (counted there)
void expectSameRestartFiles(Failures & failures, const std::string & one, const std::string & two,
                            const std::string & what, std::size_t * nb_zeros = nullptr) {
  for (const char * file : {"restart_U_0.cra", "restart_U_1.cra", "restart_state.cra",
                            "restart_bottom_displacements.cra"})
    if (!nb_zeros || std::strcmp(file, "restart_U_1.cra") != 0)
      expect(failures, fileBytes(one + "/restart_files/" + file) == fileBytes(two + "/restart_files/" + file),
             what + ": " + file + " differs from the model with two engines");
  if (!nb_zeros)
    return;
  const RestartValues a = readRestartValues(one + "/restart_files/restart_U_1.cra");
  const RestartValues b = readRestartValues(two + "/restart_files/restart_U_1.cra");
  expect(failures, a.step == b.step && a.values.size() == b.values.size(),
         what + ": the bottom files differ in size or step");
  for (std::size_t i = 0; i < std::min(a.values.size(), b.values.size()); ++i)
    if (std::memcmp(&a.values[i], &b.values[i], sizeof(Real)) != 0) {
      const bool zeros = (a.values[i] == 0) && (b.values[i] == 0);
      expect(failures, zeros, what + ": value " + std::to_string(i) + " of the bottom file differs");
      *nb_zeros += zeros;
    }
}

/* -------------------------------------------------------------------------- */
// Every formulation with every evolution law, 2D and 3D, mode II and III,
// over three blocks: one engine for the whole run, with the results of two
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
          s.nb_steps = 3 * ModalConvolutionEngine::block_length + 2;
          s.dir = "mirror_matrix";
          const std::string what = "law " + std::to_string(law) + " " + evolution + " nz " +
                                   std::to_string(nz) + " mode " + std::to_string(mode);
          Run run;
          expectSameAsTwoEngines(failures, s, what, &run);
          expectEngineAfter(failures, run, never, what);
        }
  return failures;
}

// The bottom side leaves the mirror at every phase of a block, and on
// several threads with the modes split between the threads
Failures checkBottomEngineAtEveryBlockPhase() {
  Failures failures;
  const UInt B = ModalConvolutionEngine::block_length;
  const Idx saved_threshold = ModalConvolutionEngine::parallel_work_threshold;
  for (UInt step = 2 * B; step < 3 * B; ++step) {
    Scenario s;
    s.nb_steps = 3 * B + 8;
    s.after_step = bottomVelocityChangedAfter(step);
    s.dir = "mirror_block_phase";
    const std::string what = "change after step " + std::to_string(step);
    Run run;
    expectSameAsTwoEngines(failures, s, what, &run);
    expectEngineAfter(failures, run, step, what);
  }
#if defined(_OPENMP)
  // All phases on threads, also for these few modes
  ModalConvolutionEngine::parallel_work_threshold = 0;
  omp_set_num_threads(3);
  for (UInt step : {2 * B + 3, 3 * B - 1}) {
    Scenario s;
    s.nb_steps = 3 * B + 8;
    s.after_step = bottomVelocityChangedAfter(step);
    s.dir = "mirror_block_phase_threads";
    expectSameAsTwoEngines(failures, s, "3 threads, change after step " + std::to_string(step));
  }
#endif
  ModalConvolutionEngine::parallel_work_threshold = saved_threshold;
  return failures;
}

// Setters of one side and of the loads, before and during a run
Failures checkSettersOfOneSide() {
  Failures failures;
  const UInt n = 16 * 16;
  // Displacements set before the run, component c of point i to top(i) on
  // the top side and bottom(i) on the bottom side, and the step after which
  // the bottom side has an engine
  struct Before {
    const char * what;
    UInt c;
    std::function<Real(UInt)> top, bottom;
    long engine_after;
  };
  const Before cases[] = {
      {"mirrored displacements", 0, [](UInt i) { return 1e-9 * std::sin(0.1 * i); },
       [](UInt i) { return -1e-9 * std::sin(0.1 * i); }, never},
      {"displacement of one side", 0, [](UInt) { return 0.; },
       [](UInt i) { return (i == 7) ? 1e-9 : 0.; }, -1},
      // Mirrored, but below ModalConvolutionEngine::mirrored_sample_bounds (in
      // u3, which stays as it is in mode II); stored in single precision such
      // samples are zeros, which are mirrored
      {"a displacement of 1e-200", 2, [](UInt i) { return (i == 3) ? 1e-200 : 0.; },
       [](UInt i) { return (i == 3) ? -1e-200 : 0.; },
#if defined(CRACKLET_SINGLE_PRECISION_HISTORY)
       never},
#else
       -1},
#endif
  };
  for (const Before & before : cases) {
    Scenario s;
    s.before_first_step = [&before, n](SpectralModel & model) {
      std::vector<Real> top(3 * n, 0.), bottom(3 * n, 0.);
      for (UInt i = 0; i < n; ++i) {
        top[3 * i + before.c] = before.top(i);
        bottom[3 * i + before.c] = before.bottom(i);
      }
      model.setDisplacements(top, 0);
      model.setDisplacements(bottom, 1);
    };
    s.dir = "mirror_setters_before";
    Run run;
    expectSameAsTwoEngines(failures, s, std::string(before.what) + " set before the run", &run);
    expectEngineAfter(failures, run, before.engine_after, before.what);
  }
  {
    // Bottom displacements changed in the middle of a run
    Scenario s;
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
    expectEngineAfter(failures, run, 37, "bottom displacement changed after step 37");
  }
  {
    // The loads, set for both sides by the load setters, and the bottom load
    // written directly: the rate and state law reads neither the bottom load
    // nor the bottom stress, so the bottom side stays the mirror image
    Scenario s;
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
    expectEngineAfter(failures, run, never, "load setters");
  }
  return failures;
}

// Restart files of a model with one engine are those of a model with two
// (here no zero has the other sign: byte for byte), a model restarted from
// them prints the same lines and continues as the other would, and mirror
// files keep one engine;
// files that are not mirror images give an engine
Failures checkRestartInEveryDirection() {
  Failures failures;
  const UInt B = ModalConvolutionEngine::block_length;
  for (bool broken_before_pause : {false, true}) {
    for (UInt pause : {2 * B + 5, 3 * B - 1}) {
      Scenario s;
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
      expectSameRestartFiles(failures, "mirror_restart_one", "mirror_restart_two", what);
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
          const Run reference_run = runRateState(reference);
          expect(failures, run == reference_run, how + ": continuation differs");
          // Each side prints its step, also without a bottom engine
          expect(failures, run.restart_output == reference_run.restart_output,
                 how + ": restartModel printed\n" + run.restart_output + "instead of\n" +
                     reference_run.restart_output);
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
  in_2d.nz = 1;
  in_2d.nb_steps = 40;
  in_2d.pause_after = 30;
  in_2d.dir = "mirror_restart_2d";
  runRateState(in_2d);
  Scenario in_3d;
  in_3d.nz = 4;
  in_3d.nb_steps = 50;
  in_3d.restart_from = "mirror_restart_2d";
  in_3d.restart_from_2d = true;
  in_3d.dir = "mirror_restart_3d";
  Run run;
  expectSameAsTwoEngines(failures, in_3d, "2D into 3D", &run);
  expectEngineAfter(failures, run, never, "2D into 3D");
  return failures;
}

// Zeros of the other sign: a field symmetric about the centre of a 256x256
// plane, where FFTW 3.3.10 on x86-64 gives the bottom spectrum a few exact
// zeros with the other sign (the third push after the patch; other FFTW
// builds may give none, and the test then checks the rest). Paused right after the patch and
// later, the model writes a bottom file that differs from that of a model
// with two engines only in the signs of exact zeros, keeps one engine when
// it reads the pair back, and continues as the uninterrupted model with two
// engines; a model with two engines restarted from the same files does too.
Failures checkPauseWithZerosOfOtherSign() {
  Failures failures;
  Scenario s;
  s.nx = 256;
  s.nz = 256;
  s.patch = true;
  s.history_steps = 40; // short histories: a light model
  s.nb_steps = 16;
  Scenario whole = s;
  whole.two_engines = true;
  whole.dir = "mirror_zeros_whole";
  const Run uninterrupted = runRateState(whole);
  std::size_t nb_zeros_of_other_sign = 0;
  for (long pause : {6, 9}) {
    const std::string at = "pause after step " + std::to_string(pause);
    Scenario paused = s;
    paused.pause_after = pause;
    paused.dir = "mirror_zeros_one";
    runRateState(paused);
    paused.two_engines = true;
    paused.dir = "mirror_zeros_two";
    runRateState(paused);
    expectSameRestartFiles(failures, "mirror_zeros_one", "mirror_zeros_two", at, &nb_zeros_of_other_sign);
    for (bool two_engines : {false, true}) {
      Scenario continued = s;
      continued.restart_from = "mirror_zeros_one";
      continued.two_engines = two_engines;
      continued.dir = "mirror_zeros_continued";
      const Run run = runRateState(continued);
      const std::string how = at + (two_engines ? ", continued with two engines" : ", continued");
      const std::vector<std::uint64_t> rest(uninterrupted.hashes.begin() + pause + 1,
                                            uninterrupted.hashes.end());
      expect(failures, run.hashes == rest, how + ": fields differ from the uninterrupted run");
      if (!two_engines)
        expectEngineAfter(failures, run, never, how);
    }
  }
  std::cout << "zeros of the other sign in the bottom files: " << nb_zeros_of_other_sign << std::endl;
  return failures;
}

// The steps called by one thread inside a parallel region of the caller
Failures checkInsideParallelRegion() {
  Failures failures;
#if defined(_OPENMP)
  omp_set_num_threads(3);
  Scenario s;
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
  expectEngineAfter(failures, inside, 36, "inside a parallel region");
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

TEST(SpectralModelMirror, PauseWithZerosOfOtherSignKeepsOneEngineAndTheResults) {
  EXPECT_CHECK_PASSES(checkPauseWithZerosOfOtherSign);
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
