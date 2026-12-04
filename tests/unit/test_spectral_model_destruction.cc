// A SpectralModel can be destroyed in every state, also before initModel.
//
// Each model is built and destroyed in a child process started afresh (death
// test style threadsafe: fork and exec): DataRegister is static, so a process
// can hold one model at a time, and a crash must not end the test program.
#include "spectral_model.hh"

#include <gtest/gtest.h>

#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <new>
#include <string>

namespace {

enum class State { default_constructed, constructed, blank_initialised, initialised };

// Builds a model in the given state and destroys it. The model is built in
// memory filled with a nonzero pattern, so that a member the constructors
// leave uninitialised holds garbage, as it may on the heap.
void buildAndDestroy(State state, const std::string &dir) {
  alignas(SpectralModel) unsigned char storage[sizeof(SpectralModel)];
  std::memset(storage, 0xa5, sizeof(storage));
  SpectralModel *model;
  if (state == State::default_constructed)
    model = new (storage) SpectralModel();
  else {
    std::filesystem::create_directories(dir);
    model = new (storage) SpectralModel({32, 32}, 10, {1.0, 1.0}, 0.33, 71e9, 3100, 5,
                                        "destruction", dir + "/");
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
  std::exit(0);
}

} // namespace

TEST(SpectralModelDestruction, InEveryState) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(buildAndDestroy(State::default_constructed, ""), ::testing::ExitedWithCode(0), "")
      << "default constructed";
  EXPECT_EXIT(buildAndDestroy(State::constructed, "destroy_constructed"),
              ::testing::ExitedWithCode(0), "")
      << "constructed, without initModel";
  EXPECT_EXIT(buildAndDestroy(State::blank_initialised, "destroy_blank_initialised"),
              ::testing::ExitedWithCode(0), "")
      << "after initModel(beta, true)";
  EXPECT_EXIT(buildAndDestroy(State::initialised, "destroy_initialised"),
              ::testing::ExitedWithCode(0), "")
      << "after initModel and one step";
}
