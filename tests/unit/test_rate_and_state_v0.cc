// The steady-state velocity V_0 of the rate-and-state law: RateAndStateLaw::setV0
// on 2D and 3D grids.
//
// V_0 holds the two shear components (x, z) of each element. The tests read it
// back from the restart file written by pauseModel(), which holds V_0 byte for
// byte. DataRegister is static, so each model is built in a child process of
// its own (death test style threadsafe: fork and exec); the parent then checks
// the files the child wrote.
#include "interfacer.hh"
#include "rate_and_state_law.hh"
#include "spectral_model.hh"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

namespace {

/* -------------------------------------------------------------------------- */
// A rate-and-state model with the PMMA parameters of the friction tests; nez = 0
// gives a 2D model. Its files go to output_dir.
struct RateAndStateModel {
  RateAndStateModel(UInt nex, UInt nez, const std::string &output_dir) {
    std::filesystem::create_directories(output_dir);
    const Real dom_x = 0.5;
    if (nez == 0)
      model = std::make_unique<SpectralModel>(nex, 0, dom_x, 0.33, 7.98e8, 500,
                                              100, "rate and state V0",
                                              output_dir);
    else
      model = std::make_unique<SpectralModel>(
          std::vector<UInt>{nex, nez}, 0,
          std::vector<Real>{dom_x, dom_x * nez / nex}, 0.33, 7.98e8, 500, 100,
          "rate and state V0", output_dir);
    model->initModel();

    DataRegister::registerParameter<Real>("D_hom", 5e-7);
    DataRegister::registerParameter<Real>("f_0_hom", 0.285);
    DataRegister::registerParameter<Real>("a_hom", 0.005);
    DataRegister::registerParameter<Real>("b_hom", 0.075);
    DataRegister::registerParameter<Real>("v_star_hom", 1e-7);
    DataRegister::registerParameter<Real>("phi_star_hom", 3.3e-4);
    DataRegister::registerParameter<Real>("sigma_0", 1e6);

    Interfacer<_rate_and_state> interfacer(*model);
    law = &dynamic_cast<RateAndStateLaw &>(model->getInterfaceLaw());
    law->initStateEvolution();
    interfacer.createUniformInterface();
  }

  std::unique_ptr<SpectralModel> model;
  RateAndStateLaw *law;
};

/* -------------------------------------------------------------------------- */
// Values of a binary restart file, or none if it does not hold nb_values
std::vector<Real> readRestartFile(const std::string &path, size_t nb_values) {
  std::ifstream file(path, std::ios::binary | std::ios::ate);
  if (!file.is_open() ||
      static_cast<size_t>(file.tellg()) != nb_values * sizeof(Real)) {
    ADD_FAILURE() << path << " is missing or does not hold " << nb_values
                  << " values";
    return {};
  }
  std::vector<Real> values(nb_values);
  file.seekg(0);
  file.read(reinterpret_cast<char *>(values.data()), nb_values * sizeof(Real));
  return values;
}

/* -------------------------------------------------------------------------- */
// Sets V_0 to (1.5, 2.5) on a grid of nex x nez elements in a child process,
// and checks that every element has these two values. With nez = 0 the model
// is 2D.
void checkSetV0(UInt nex, UInt nez, const std::string &output_dir) {
  std::filesystem::remove_all(output_dir);
  ASSERT_EXIT(
      {
        RateAndStateModel rs(nex, nez, output_dir);
        rs.law->setV0({1.5, 2.5});
        rs.model->pauseModel();
        std::exit(0);
      },
      ::testing::ExitedWithCode(0), "");

  const UInt nb_elements = nex * std::max(nez, 1u);
  std::vector<Real> V_0 =
      readRestartFile(output_dir + "restart_files/restart_V0.cra", 2 * nb_elements);
  if (V_0.empty())
    return;
  for (UInt i = 0; i < nb_elements; ++i) {
    EXPECT_EQ(V_0[2 * i], 1.5) << "x component of element " << i;
    EXPECT_EQ(V_0[2 * i + 1], 2.5) << "z component of element " << i;
  }
}

} // namespace

/* -------------------------------------------------------------------------- */
TEST(RateAndStateV0, SetV0On2DGrid) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  checkSetV0(8, 0, "rate_and_state_v0/set_2d/");
}

/* -------------------------------------------------------------------------- */
// Upstream also overwrote the x component of the first element of every row
// but the first one
TEST(RateAndStateV0, SetV0On3DGrid) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  checkSetV0(8, 3, "rate_and_state_v0/set_3d/");
}

/* -------------------------------------------------------------------------- */
TEST(RateAndStateV0, SetV0RejectsOtherThanTwoValues) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  for (UInt nb_values : {0u, 1u, 3u}) {
    EXPECT_DEATH(
        {
          RateAndStateModel rs(8, 0, "rate_and_state_v0/reject/");
          rs.law->setV0(std::vector<Real>(nb_values, 1.5));
        },
        "setV0 takes the two shear components \\(x, z\\) of the steady-state "
        "velocity, but got a vector of size " +
            std::to_string(nb_values))
        << nb_values << " values";
  }
}
