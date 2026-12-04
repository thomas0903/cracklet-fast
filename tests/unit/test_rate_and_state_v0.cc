// The steady-state velocity V_0 of the rate-and-state law, which holds the two
// shear components (x, z) of each element: RateAndStateLaw::setV0, and the
// restart of a 2D model into a 3D one.
//
// The tests read V_0 back from the restart file restart_V0.cra, which holds
// it byte for byte. DataRegister is static, so each model is built in a child
// process of its own (death test style threadsafe: fork and exec).
#include "interfacer.hh"
#include "rate_and_state_law.hh"
#include "spectral_model.hh"

#include <gtest/gtest.h>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

namespace {

// A rate-and-state model with the PMMA parameters of the friction tests;
// nez = 0 gives a 2D model. Its files go to dir.
struct RateAndStateModel {
  RateAndStateModel(UInt nex, UInt nez, const std::string & dir) {
    std::filesystem::create_directories(dir);
    if (nez == 0)
      model = std::make_unique<SpectralModel>(nex, 0, 0.5, 0.33, 7.98e8, 500, 100, "V0", dir);
    else
      model = std::make_unique<SpectralModel>(std::vector<UInt>{nex, nez}, 0,
                                              std::vector<Real>{0.5, 0.5 * nez / nex}, 0.33,
                                              7.98e8, 500, 100, "V0", dir);
    model->initModel();
    for (auto parameter : {std::make_pair("D_hom", 5e-7), std::make_pair("f_0_hom", 0.285),
                           std::make_pair("a_hom", 0.005), std::make_pair("b_hom", 0.075),
                           std::make_pair("v_star_hom", 1e-7), std::make_pair("phi_star_hom", 3.3e-4),
                           std::make_pair("sigma_0", 1e6)})
      DataRegister::registerParameter<Real>(parameter.first, parameter.second);
    Interfacer<_rate_and_state> interfacer(*model);
    law = &dynamic_cast<RateAndStateLaw &>(model->getInterfaceLaw());
    law->initStateEvolution();
    interfacer.createUniformInterface();
  }
  std::unique_ptr<SpectralModel> model;
  RateAndStateLaw * law;
};

std::vector<Real> readFile(const std::string & path) {
  std::ifstream file(path, std::ios::binary | std::ios::ate);
  std::vector<Real> values(file.tellg() / std::streamoff(sizeof(Real)));
  file.seekg(0);
  file.read(reinterpret_cast<char *>(values.data()), values.size() * sizeof(Real));
  return values;
}

} // namespace

/* -------------------------------------------------------------------------- */
// Every element gets the two shear components given, the third value is
// ignored, and nothing is written past V_0
TEST(RateAndStateV0, SetV0WritesTwoComponentsPerElement) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  const UInt nex = 8, nez = 3;
  const std::string dir = "rate_and_state_v0/set/";
  ASSERT_EXIT(
      {
        RateAndStateModel rs(nex, nez, dir);
        rs.law->setV0({1.5, 2.5, 3.5});
        rs.model->pauseModel();
        std::exit(0);
      },
      ::testing::ExitedWithCode(0), "");
  const std::vector<Real> V_0 = readFile(dir + "restart_files/restart_V0.cra");
  ASSERT_EQ(V_0.size(), 2 * nex * nez);
  for (UInt i = 0; i < nex * nez; ++i) {
    EXPECT_EQ(V_0[2 * i], 1.5) << "x component of element " << i;
    EXPECT_EQ(V_0[2 * i + 1], 2.5) << "z component of element " << i;
  }

  EXPECT_DEATH(
      {
        RateAndStateModel rs(nex, nez, dir);
        rs.law->setV0({1.5});
      },
      "RateAndStateLaw::setV0 needs a vector of at least 2 values");
}

/* -------------------------------------------------------------------------- */
// The restart files of a 2D model, whose V_0 differs from element to element,
// read into a 3D model: every row of the 3D model gets the whole 2D row, both
// components of every element.
TEST(RateAndStateV0, RestartFrom2DTo3D) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  const UInt nex = 16, nez = 4;
  const std::string dir = "rate_and_state_v0/restart_2d_to_3d/";
  std::vector<Real> V_0_2d(2 * nex);
  for (UInt k = 0; k < V_0_2d.size(); ++k)
    V_0_2d[k] = 1e-7 * (k + 1);

  ASSERT_EXIT(
      {
        std::filesystem::remove_all(dir);
        RateAndStateModel rs(nex, 0, dir + "2d/");
        rs.model->pauseModel();
        std::ofstream(dir + "2d/restart_files/restart_V0.cra", std::ios::binary)
            .write(reinterpret_cast<const char *>(V_0_2d.data()), V_0_2d.size() * sizeof(Real));
        std::exit(0);
      },
      ::testing::ExitedWithCode(0), "");
  ASSERT_EXIT(
      {
        RateAndStateModel rs(nex, nez, dir + "3d/");
        DataRegister::restart_dir = "../2d/restart_files/";
        rs.model->restartModel(true);
        DataRegister::restart_dir = "restart_files/";
        rs.model->pauseModel();
        std::exit(0);
      },
      ::testing::ExitedWithCode(0), "");

  const std::vector<Real> V_0_3d = readFile(dir + "3d/restart_files/restart_V0.cra");
  ASSERT_EQ(V_0_3d.size(), 2 * nex * nez);
  for (UInt z = 0; z < nez; ++z)
    EXPECT_EQ(std::vector<Real>(V_0_3d.begin() + z * 2 * nex, V_0_3d.begin() + (z + 1) * 2 * nex),
              V_0_2d)
        << "row " << z;
}
