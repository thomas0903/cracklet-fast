// The steady-state velocity V_0 of the rate-and-state law: RateAndStateLaw::setV0
// on 2D and 3D grids, and the restart of a 2D model into a 3D one.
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
#include <cmath>
#include <cstdlib>
#include <cstring>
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
// Sets V_0 to (1.5, 2.5), followed by the values of extra, on a grid of
// nex x nez elements in a child process, and checks that every element has
// the two values 1.5 and 2.5. With nez = 0 the model is 2D.
void checkSetV0(UInt nex, UInt nez, const std::string &output_dir,
                const std::vector<Real> &extra = {}) {
  std::filesystem::remove_all(output_dir);
  std::vector<Real> v_0 = extra;
  v_0.insert(v_0.begin(), 2.5);
  v_0.insert(v_0.begin(), 1.5);
  ASSERT_EXIT(
      {
        RateAndStateModel rs(nex, nez, output_dir);
        rs.law->setV0(v_0);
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

/* -------------------------------------------------------------------------- */
// Number of the nez rows of a 3D field that differ, byte for byte, from the
// field of the 2D model
UInt rowsDifferentFrom2D(const std::vector<Real> &field_3d,
                         const std::vector<Real> &row_2d, UInt nez) {
  const size_t row_size = row_2d.size();
  UInt nb_different = 0;
  for (UInt z = 0; z < nez; ++z)
    if (std::memcmp(&field_3d[z * row_size], row_2d.data(),
                    row_size * sizeof(Real)) != 0)
      ++nb_different;
  return nb_different;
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
// A program written for upstream passed three values, since upstream read
// three; the third is ignored
TEST(RateAndStateV0, SetV0IgnoresValuesAfterTheSecond) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  checkSetV0(8, 3, "rate_and_state_v0/set_three_values/", {3.5});
}

/* -------------------------------------------------------------------------- */
TEST(RateAndStateV0, SetV0RejectsFewerThanTwoValues) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  for (UInt nb_values : {0u, 1u}) {
    EXPECT_DEATH(
        {
          RateAndStateModel rs(8, 0, "rate_and_state_v0/reject/");
          rs.law->setV0(std::vector<Real>(nb_values, 1.5));
        },
        "RateAndStateLaw::setV0 needs a vector of at least 2 values \\(the "
        "shear components x and z\\), but got a vector of size " +
            std::to_string(nb_values))
        << nb_values << " values";
  }
}

/* -------------------------------------------------------------------------- */
// A 2D run with a V_0 that varies along x and has both shear components, paused
// and restarted into 3D: every row of the 3D model gets the V_0 and the state
// variable of the 2D model. Upstream gave every 3D row the first half of the 2D
// row twice.
TEST(RateAndStateV0, RestartFrom2DTo3D) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  const UInt nex = 32, nez = 4;
  const std::string dir = "rate_and_state_v0/restart_2d_to_3d/";

  // A child of the threadsafe style runs the test body again up to its own
  // statement, so each child removes only the files it writes
  ASSERT_EXIT(
      {
        std::filesystem::remove_all(dir);
        RateAndStateModel rs(nex, 0, dir + "2d/");
        rs.law->setVelocityPredictor({2e-4, 0., 3e-4});
        // In-plane shear with x and z components, varying along x
        rs.model->setLoadingCase(0.36e6, 90, 30);
        std::vector<Real> shape(nex);
        for (UInt x = 0; x < nex; ++x)
          shape[x] = 1.0 + 0.02 * std::sin(2 * M_PI * x / nex) + 0.01 * x / nex;
        rs.model->setLoadingShape(shape);
        rs.model->updateLoads();
        for (UInt t = 0; t < 4; ++t) {
          rs.model->updateDisplacements();
          rs.model->fftOnDisplacements();
          rs.model->computeStress();
          if (t == 0)
            rs.model->initInterfaceFields();
          else
            rs.model->computeInterfaceFields();
          rs.model->increaseTimeStep();
        }
        rs.model->pauseModel();
        std::exit(0);
      },
      ::testing::ExitedWithCode(0), "");

  // The 3D model restarts from the files of the 2D one, then writes its own
  // restart files, which hold its V_0 and state variable
  ASSERT_EXIT(
      {
        std::filesystem::remove_all(dir + "3d/");
        RateAndStateModel rs(nex, nez, dir + "3d/");
        DataRegister::restart_dir = "../2d/restart_files/";
        rs.model->restartModel(true);
        DataRegister::restart_dir = "restart_files/";
        rs.model->pauseModel();
        std::exit(0);
      },
      ::testing::ExitedWithCode(0), "");

  const std::string files_2d = dir + "2d/restart_files/";
  const std::string files_3d = dir + "3d/restart_files/";
  std::vector<Real> V_0_2d = readRestartFile(files_2d + "restart_V0.cra", 2 * nex);
  std::vector<Real> phi_2d = readRestartFile(files_2d + "restart_state.cra", nex);
  std::vector<Real> V_0_3d =
      readRestartFile(files_3d + "restart_V0.cra", 2 * nex * nez);
  std::vector<Real> phi_3d =
      readRestartFile(files_3d + "restart_state.cra", nex * nez);
  if (V_0_2d.empty() || phi_2d.empty() || V_0_3d.empty() || phi_3d.empty())
    return;

  // The test means something only if the two halves of the 2D row differ
  ASSERT_NE(std::memcmp(&V_0_2d[0], &V_0_2d[nex], nex * sizeof(Real)), 0)
      << "V_0 of the 2D model does not vary along x";
  ASSERT_NE(V_0_2d[0], 0.);
  ASSERT_NE(V_0_2d[1], 0.);

  EXPECT_EQ(rowsDifferentFrom2D(V_0_3d, V_0_2d, nez), 0u) << "V_0";
  EXPECT_EQ(rowsDifferentFrom2D(phi_3d, phi_2d, nez), 0u) << "state variable";
}
