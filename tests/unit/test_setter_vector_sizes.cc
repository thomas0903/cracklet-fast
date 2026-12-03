// Setters that take a vector: SpectralModel::setLoadingShape,
// setLoadingFromVector, perturbLoadingFromVector, setDisplacements,
// setVelocities, RateAndStateLaw::setVelocityPredictor and
// perturbState(std::vector<Real>).
//
// A vector shorter than what the setter reads stops with a message that names
// the setter, the size needed and the size given. Upstream read past the end
// of the vector. A vector of the right size, or a longer one (upstream read its
// first values), sets the same values as upstream did.
//
// DataRegister is static, so each model is built in a child process of its own
// (death test style threadsafe: fork and exec).
#include "interfacer.hh"
#include "rate_and_state_law.hh"
#include "spectral_model.hh"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

namespace {

/* -------------------------------------------------------------------------- */
// Grid of nex x nez elements; nez = 0 gives a 2D model
struct Grid {
  UInt nex;
  UInt nez;
  UInt nbElements() const { return nex * std::max(nez, 1u); }
  std::string name() const {
    return nez == 0 ? std::to_string(nex) + " (2D)"
                    : std::to_string(nex) + "x" + std::to_string(nez);
  }
};
const std::vector<Grid> grids = {{8, 0}, {8, 3}};

// Output directory of a model, distinct per test and grid (ctest runs the
// tests in parallel)
std::string outputDir(const Grid &grid) {
  const ::testing::TestInfo *info =
      ::testing::UnitTest::GetInstance()->current_test_info();
  return std::string("setter_vector_sizes/") + info->test_suite_name() + "_" +
         info->name() + "_" + std::to_string(grid.nex) + "_" +
         std::to_string(grid.nez) + "/";
}

// A rate-and-state model with the PMMA parameters of the friction tests
struct RateAndStateModel {
  explicit RateAndStateModel(const Grid &grid) {
    const std::string output_dir = outputDir(grid);
    std::filesystem::create_directories(output_dir);
    const Real dom_x = 0.5;
    if (grid.nez == 0)
      model = std::make_unique<SpectralModel>(grid.nex, 0, dom_x, 0.33, 7.98e8,
                                              500, 100, "setter sizes",
                                              output_dir);
    else
      model = std::make_unique<SpectralModel>(
          std::vector<UInt>{grid.nex, grid.nez}, 0,
          std::vector<Real>{dom_x, dom_x * grid.nez / grid.nex}, 0.33, 7.98e8,
          500, 100, "setter sizes", output_dir);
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
// Number of values each setter reads
UInt onePerElement(const Grid &grid) { return grid.nbElements(); }
UInt threePerElement(const Grid &grid) { return 3 * grid.nbElements(); }
UInt onePerComponent(const Grid &) { return 3; }

using Setter = std::function<void(RateAndStateModel &, std::vector<Real>)>;

// text with the special characters of a regular expression escaped
std::string literal(const std::string &text) {
  std::string escaped;
  for (char c : text) {
    if (std::string("()[]{}.*+?^$|\\").find(c) != std::string::npos)
      escaped += '\\';
    escaped += c;
  }
  return escaped;
}

// On every grid, set called with one value less than it needs, and with none,
// stops with the message of a short vector
void expectShortVectorsStop(const std::string &setter_name,
                            UInt (*nb_needed)(const Grid &),
                            const std::string &content, const Setter &set) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  for (const Grid &grid : grids) {
    const UInt needed = nb_needed(grid);
    for (UInt given : {needed - 1, 0u}) {
      EXPECT_DEATH(
          {
            RateAndStateModel rs(grid);
            set(rs, std::vector<Real>(given, 1.0));
          },
          literal(setter_name + " needs a vector of at least " +
                  std::to_string(needed) + " values (" + content +
                  "), but got a vector of size " + std::to_string(given)))
          << grid.name() << ", " << given << " values";
    }
  }
}

} // namespace

/* -------------------------------------------------------------------------- */
// Short vectors
/* -------------------------------------------------------------------------- */
TEST(SetterVectorSizesDeathTest, SetLoadingShape) {
  expectShortVectorsStop(
      "SpectralModel::setLoadingShape", onePerElement, "one per element",
      [](RateAndStateModel &rs, std::vector<Real> v) {
        rs.model->setLoadingShape(v);
      });
}

TEST(SetterVectorSizesDeathTest, SetLoadingFromVector) {
  expectShortVectorsStop(
      "SpectralModel::setLoadingFromVector", threePerElement,
      "three components per element",
      [](RateAndStateModel &rs, std::vector<Real> v) {
        rs.model->setLoadingFromVector(v);
      });
}

TEST(SetterVectorSizesDeathTest, PerturbLoadingFromVector) {
  expectShortVectorsStop(
      "SpectralModel::perturbLoadingFromVector", threePerElement,
      "three components per element",
      [](RateAndStateModel &rs, std::vector<Real> v) {
        rs.model->perturbLoadingFromVector(v);
      });
}

TEST(SetterVectorSizesDeathTest, SetDisplacements) {
  expectShortVectorsStop(
      "SpectralModel::setDisplacements", threePerElement,
      "three components per element",
      [](RateAndStateModel &rs, std::vector<Real> v) {
        rs.model->setDisplacements(v, 1);
      });
}

TEST(SetterVectorSizesDeathTest, SetVelocities) {
  expectShortVectorsStop(
      "SpectralModel::setVelocities", threePerElement,
      "three components per element",
      [](RateAndStateModel &rs, std::vector<Real> v) {
        rs.model->setVelocities(v, 0);
      });
}

TEST(SetterVectorSizesDeathTest, SetVelocityPredictor) {
  expectShortVectorsStop(
      "RateAndStateLaw::setVelocityPredictor", onePerComponent,
      "one per component", [](RateAndStateModel &rs, std::vector<Real> v) {
        rs.law->setVelocityPredictor(v);
      });
}

TEST(SetterVectorSizesDeathTest, PerturbState) {
  expectShortVectorsStop(
      "RateAndStateLaw::perturbState", onePerElement, "one per element",
      [](RateAndStateModel &rs, std::vector<Real> v) {
        rs.law->perturbState(v);
      });
}

/* -------------------------------------------------------------------------- */
// Vectors of the right size and longer ones
/* -------------------------------------------------------------------------- */
namespace {

// Problems found by a check in a child process
using Failures = std::vector<std::string>;

void expectValues(Failures &failures, const std::string &what,
                  const std::vector<Real> &actual,
                  const std::vector<Real> &expected) {
  if (actual != expected)
    failures.push_back(what + " differs from what upstream set");
}

// Values of a registered field
std::vector<Real> profileValues(DataFields field) {
  const CrackProfile *profile = DataRegister::readData(field);
  return profile->getValues();
}

std::vector<Real> stateValues() {
  const std::vector<Real> *state = DataRegister::readData(_state_variable);
  return *state;
}

// nb_values different values, followed by extra values that the setters ignore
std::vector<Real> valuesFor(UInt nb_values, UInt extra, Real scale) {
  std::vector<Real> values(nb_values + extra);
  for (UInt i = 0; i < values.size(); ++i)
    values[i] = scale * (1.0 + 0.01 * ((i * 37) % 101));
  return values;
}

// Calls every setter on a model of grid with vectors of exactly the size they
// need (extra = 0) or longer (extra > 0), and checks the values they set
// against what upstream's loops set from the same vectors
Failures checkSetters(const Grid &grid, UInt extra) {
  Failures failures;
  RateAndStateModel rs(grid);
  SpectralModel &model = *rs.model;
  const UInt n = grid.nbElements();
  const UInt n3 = 3 * n;

  // setLoadingShape, then updateLoads(load per component)
  const std::vector<Real> shape = valuesFor(n, extra, 1.0);
  model.setLoadingShape(shape);
  expectValues(failures, "loading ratio", model.getLoadingRatio(), shape);
  Real load[3] = {1.5e6, -2e5, 3e5};
  model.updateLoads(load);
  std::vector<Real> loads(n3);
  for (UInt p = 0; p < n; ++p)
    for (UInt j = 0; j < 3; ++j)
      loads[p * 3 + j] = load[j] * shape[p];
  expectValues(failures, "top loads after setLoadingShape",
               profileValues(_top_loading), loads);
  expectValues(failures, "bottom loads after setLoadingShape",
               profileValues(_bottom_loading), loads);

  // setLoadingFromVector, then perturbLoadingFromVector
  const std::vector<Real> loading = valuesFor(n3, extra, 1e6);
  model.setLoadingFromVector(loading);
  loads.assign(loading.begin(), loading.begin() + n3);
  expectValues(failures, "top loads after setLoadingFromVector",
               profileValues(_top_loading), loads);
  const std::vector<Real> perturbation = valuesFor(n3, extra, -1e3);
  model.perturbLoadingFromVector(perturbation);
  for (UInt k = 0; k < n3; ++k)
    loads[k] += perturbation[k];
  expectValues(failures, "top loads after perturbLoadingFromVector",
               profileValues(_top_loading), loads);
  expectValues(failures, "bottom loads after perturbLoadingFromVector",
               profileValues(_bottom_loading), loads);

  // setDisplacements and setVelocities of each side
  const std::vector<DataFields> displacements = {_top_displacements,
                                                 _bottom_displacements};
  const std::vector<DataFields> velocities = {_top_velocities,
                                              _bottom_velocities};
  for (UInt side = 0; side < 2; ++side) {
    const std::vector<Real> displ = valuesFor(n3, extra, 1e-6 * (side + 1));
    model.setDisplacements(displ, side);
    expectValues(failures, "displacements of side " + std::to_string(side),
                 profileValues(displacements[side]),
                 std::vector<Real>(displ.begin(), displ.begin() + n3));
    const std::vector<Real> vel = valuesFor(n3, extra, 1e-3 * (side + 1));
    model.setVelocities(vel, side);
    expectValues(failures, "velocities of side " + std::to_string(side),
                 profileValues(velocities[side]),
                 std::vector<Real>(vel.begin(), vel.begin() + n3));
  }

  // setVelocityPredictor: half of each component on top, minus half below
  const std::vector<Real> predictor = valuesFor(3, extra, 1e-4);
  rs.law->setVelocityPredictor(predictor);
  std::vector<Real> top(n3), bottom(n3);
  for (UInt p = 0; p < n; ++p)
    for (UInt j = 0; j < 3; ++j) {
      top[p * 3 + j] = 0.5 * predictor[j];
      bottom[p * 3 + j] = -0.5 * predictor[j];
    }
  expectValues(failures, "top velocities after setVelocityPredictor",
               profileValues(_top_velocities), top);
  expectValues(failures, "bottom velocities after setVelocityPredictor",
               profileValues(_bottom_velocities), bottom);

  // perturbState
  std::vector<Real> state = stateValues();
  const std::vector<Real> state_perturbation = valuesFor(n, extra, 1e-5);
  rs.law->perturbState(state_perturbation);
  for (UInt i = 0; i < n; ++i)
    state[i] += state_perturbation[i];
  expectValues(failures, "state variable after perturbState", stateValues(),
               state);
  return failures;
}

void expectSettersAsUpstream(UInt extra) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  for (const Grid &grid : grids) {
    EXPECT_EXIT(
        {
          Failures failures = checkSetters(grid, extra);
          for (const std::string &failure : failures)
            std::cerr << "FAILED: " << failure << std::endl;
          std::exit(failures.empty() ? 0 : 1);
        },
        ::testing::ExitedWithCode(0), "")
        << grid.name();
  }
}

} // namespace

TEST(SetterVectorSizes, VectorsOfTheSizeNeeded) { expectSettersAsUpstream(0); }

TEST(SetterVectorSizes, LongerVectorsAreAccepted) {
  expectSettersAsUpstream(5);
}

/* -------------------------------------------------------------------------- */
// Before initModel, setLoadingShape takes a vector of any size: initModel pads
// the loading ratio with ones up to the number of elements, as upstream did
TEST(SetterVectorSizes, SetLoadingShapeBeforeInitModel) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  const Grid grid = {8, 0};
  EXPECT_EXIT(
      {
        const std::string output_dir = outputDir(grid);
        std::filesystem::create_directories(output_dir);
        SpectralModel model(grid.nex, 0, 0.5, 0.33, 7.98e8, 500, 100,
                            "setter sizes", output_dir);
        model.setLoadingShape({2.0, 3.0});
        model.initModel();
        std::vector<Real> expected(grid.nex, 1.0);
        expected[0] = 2.0;
        expected[1] = 3.0;
        std::exit(model.getLoadingRatio() == expected ? 0 : 1);
      },
      ::testing::ExitedWithCode(0), "");
}
