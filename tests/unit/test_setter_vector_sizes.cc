// Setters that take a vector stop with a message on a vector shorter than
// what they read, which names the setter, the size needed and the size given.
// A longer vector is accepted and only its first values are read.
//
// DataRegister is static, so each model is built in a child process of its own
// (death test style threadsafe: fork and exec).
#include "interfacer.hh"
#include "rate_and_state_law.hh"
#include "spectral_model.hh"

#include <gtest/gtest.h>

#include <cstdlib>
#include <filesystem>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace {

const UInt nx = 8, nz = 3, nb_elements = nx * nz;
const std::string output_dir = "setter_vector_sizes/";

// A 3D rate-and-state model with the PMMA parameters of the friction tests
struct RateAndStateModel {
  RateAndStateModel() {
    std::filesystem::create_directories(output_dir);
    model = std::make_unique<SpectralModel>(std::vector<UInt>{nx, nz}, 0,
                                            std::vector<Real>{0.5, 0.5 * nz / nx}, 0.33, 7.98e8,
                                            500, 100, "setter sizes", output_dir);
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

// A setter and the number of values it reads
struct Setter {
  std::string name;
  UInt nb_needed;
  std::function<void(RateAndStateModel &, std::vector<Real>)> set;
};

const std::vector<Setter> setters = {
    {"SpectralModel::setLoadingShape", nb_elements,
     [](RateAndStateModel & rs, std::vector<Real> v) { rs.model->setLoadingShape(v); }},
    {"SpectralModel::setLoadingFromVector", 3 * nb_elements,
     [](RateAndStateModel & rs, std::vector<Real> v) { rs.model->setLoadingFromVector(v); }},
    {"SpectralModel::perturbLoadingFromVector", 3 * nb_elements,
     [](RateAndStateModel & rs, std::vector<Real> v) { rs.model->perturbLoadingFromVector(v); }},
    {"SpectralModel::setDisplacements", 3 * nb_elements,
     [](RateAndStateModel & rs, std::vector<Real> v) { rs.model->setDisplacements(v, 1); }},
    {"SpectralModel::setVelocities", 3 * nb_elements,
     [](RateAndStateModel & rs, std::vector<Real> v) { rs.model->setVelocities(v, 0); }},
    {"RateAndStateLaw::setVelocityPredictor", 3,
     [](RateAndStateModel & rs, std::vector<Real> v) { rs.law->setVelocityPredictor(v); }},
    {"RateAndStateLaw::perturbState", nb_elements,
     [](RateAndStateModel & rs, std::vector<Real> v) { rs.law->perturbState(v); }},
};

} // namespace

/* -------------------------------------------------------------------------- */
// Each setter, with one value less than it needs, and with one value more
TEST(SetterVectorSizesDeathTest, ShortVectorsStopLongerOnesAreAccepted) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  for (const Setter & setter : setters) {
    EXPECT_DEATH(
        {
          RateAndStateModel rs;
          setter.set(rs, std::vector<Real>(setter.nb_needed - 1, 1.0));
        },
        setter.name + " needs a vector of at least " + std::to_string(setter.nb_needed));
    EXPECT_EXIT(
        {
          RateAndStateModel rs;
          setter.set(rs, std::vector<Real>(setter.nb_needed + 1, 1.0));
          std::exit(0);
        },
        ::testing::ExitedWithCode(0), "")
        << setter.name;
  }
}

/* -------------------------------------------------------------------------- */
// Before initModel, setLoadingShape takes a vector of any size: initModel pads
// the loading ratio with ones up to the number of elements
TEST(SetterVectorSizes, SetLoadingShapeBeforeInitModel) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(
      {
        std::filesystem::create_directories(output_dir);
        SpectralModel model(nx, 0, 0.5, 0.33, 7.98e8, 500, 100, "setter sizes", output_dir);
        model.setLoadingShape({2.0, 3.0});
        model.initModel();
        std::vector<Real> expected(nx, 1.0);
        expected[0] = 2.0;
        expected[1] = 3.0;
        std::exit(model.getLoadingRatio() == expected ? 0 : 1);
      },
      ::testing::ExitedWithCode(0), "");
}
