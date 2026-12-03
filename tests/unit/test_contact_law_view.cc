// What a contact law written by a user sees of the other points when the
// cohesive law calls it.
//
// Upstream's CohesiveLaw::computeVelocities first set the velocities of a
// fully stuck interface at every point, on both sides, and then visited the
// points, x index in the outer loop and z index in the inner loop. A contact
// law that reads the registered velocities of another point therefore found
// either that point's final velocities of this step (point already visited) or
// its stuck velocities of this step (point not visited yet), and never a value
// left from the previous step. These tests check both guarantees for the two
// cohesive laws that call a contact law.
#include "cohesive_law.hh"
#include "cohesive_law_viscoelastic.hh"
#include "contact_law.hh"
#include "interfacer.hh"
#include "spectral_model.hh"

#include <gtest/gtest.h>

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {

/* -------------------------------------------------------------------------- */
// Writable access to the registered fields
struct Fields : public DataRegister {
  static std::vector<Real> &reals(DataFields field) {
    return *datas[field].vec_double;
  }
  static std::vector<UInt> &uints(DataFields field) {
    return *datas[field].vec_uint;
  }
  static CrackProfile &profile(DataFields field) {
    return *datas[field].crack_prof;
  }
  // Ratio of the dilatational to the shear wave speed (same on both sides)
  static Real dilatationalOverShearSpeed() { return eta[0]; }
};

/* -------------------------------------------------------------------------- */
// Velocities of both sides at one call of the contact law
struct View {
  UInt point;
  std::vector<Real> top_velocities;
  std::vector<Real> bot_velocities;
};

// A contact law that records, at each call, the registered velocities of the
// whole interface. Its friction strength is the shear velocity of the next
// point along x, so that a value from the previous step would also change the
// velocities the cohesive law computes.
class RecordingContactLaw : public ContactLaw {
public:
  void computeFricStrength(Real &, Real &strength, UInt i, UInt) override {
    if (!recording)
      return;
    const CrackProfile &top = Fields::profile(_top_velocities);
    const CrackProfile &bot = Fields::profile(_bottom_velocities);
    View view{i, std::vector<Real>(top.size()), std::vector<Real>(bot.size())};
    for (UInt k = 0; k < top.size(); ++k) {
      view.top_velocities[k] = top[k];
      view.bot_velocities[k] = bot[k];
    }
    views.push_back(view);
    UInt next = (i + 1) % (top.size() / 3);
    strength = std::abs(top[next * 3]);
  }
  void restart(bool, UInt) override {}

  bool recording = false;
  std::vector<View> views;
};

/* -------------------------------------------------------------------------- */
const UInt nx = 8, nz = 4, n_points = nx * nz;
const Real shear_modulus = 1e9, shear_wave_speed = 1000, poisson = 0.33;
const Real sentinel = 123.0; // velocity "left from the previous step"

// Puts every point of the interface in contact with a stress jump that differs
// from point to point, the velocities to a value they could have had at the
// previous step, and updates the interface once while the contact law records.
std::vector<View> recordOneUpdate(SpectralModel &model,
                                  RecordingContactLaw &contact) {
  // The first displacement update gives the jump fields their size
  model.updateDisplacements();
  for (UInt i = 0; i < n_points; ++i) {
    // Broken, closed and compressed
    Fields::reals(_normal_strength)[i] = 0;
    Fields::reals(_shear_strength)[i] = 0;
    Fields::uints(_id_crack)[i] = 2;
    Fields::profile(_normal_displacement_jumps)[i] = -1e-3;
    Fields::profile(_shear_displacement_jumps)[i] = 0;
    Fields::profile(_top_displacements)[i * 3 + 1] = -1e-3;
    Fields::profile(_bottom_displacements)[i * 3 + 1] = 0;
    Fields::profile(_top_dynamic_stress)[i * 3 + 0] = 1e6 * (1 + i);
    Fields::profile(_top_dynamic_stress)[i * 3 + 1] = -5e6;
    Fields::profile(_top_dynamic_stress)[i * 3 + 2] = 2e5 * (1 + i % 4);
    Fields::profile(_bottom_dynamic_stress)[i * 3 + 0] = -3e5 * (1 + i % 3);
    Fields::profile(_bottom_dynamic_stress)[i * 3 + 1] = 1e6;
    Fields::profile(_bottom_dynamic_stress)[i * 3 + 2] = 1e5;
    for (UInt d = 0; d < 3; ++d) {
      Fields::profile(_top_velocities)[i * 3 + d] = sentinel;
      Fields::profile(_bottom_velocities)[i * 3 + d] = sentinel;
    }
  }
  contact.recording = true;
  model.getInterfaceLaw().updateInterfaceConditions();
  contact.recording = false;
  return contact.views;
}

/* -------------------------------------------------------------------------- */
// Velocity of point q in direction d when the interface is stuck
Real stuckVelocity(UInt q, UInt d, Real eta) {
  const Real impedance = shear_modulus / shear_wave_speed;
  const Real jump = Fields::profile(_top_dynamic_stress)[q * 3 + d] -
                    Fields::profile(_bottom_dynamic_stress)[q * 3 + d];
  Real velocity = jump / (2 * impedance);
  if (d == 1)
    velocity /= eta;
  return velocity;
}

/* -------------------------------------------------------------------------- */
// Problems found by a check, written to std::cerr by runInChild
using Failures = std::vector<std::string>;

void expect(Failures &failures, bool condition, const std::string &what) {
  if (!condition)
    failures.push_back(what);
}

bool nearlyEqual(Real a, Real b) {
  return std::abs(a - b) <= 1e-12 * std::max(std::abs(a), std::abs(b));
}

// Checks the order of the calls and what each call saw of the other points
Failures checkViews(const std::vector<View> &views, Real eta) {
  Failures failures;
  expect(failures, views.size() == n_points,
         std::to_string(views.size()) + " calls of the contact law for " +
             std::to_string(n_points) + " points in contact");
  if (!failures.empty())
    return failures;

  // Velocities at the end of the update
  const CrackProfile &top = Fields::profile(_top_velocities);
  const CrackProfile &bot = Fields::profile(_bottom_velocities);

  std::vector<bool> visited(n_points, false);
  UInt call = 0;
  for (UInt ix = 0; ix < nx; ++ix) {
    for (UInt iz = 0; iz < nz; ++iz, ++call) {
      const UInt expected_point = ix + iz * nx;
      const View &view = views[call];
      expect(failures, view.point == expected_point,
             "call " + std::to_string(call) + " is for point " +
                 std::to_string(view.point) + ", expected point " +
                 std::to_string(expected_point));
      for (UInt q = 0; q < n_points; ++q) {
        if (q == view.point)
          continue;
        for (UInt d = 0; d < 3; ++d) {
          const UInt k = q * 3 + d;
          const Real expected_top = visited[q] ? top[k] : stuckVelocity(q, d, eta);
          const Real expected_bot = visited[q] ? bot[k] : stuckVelocity(q, d, eta);
          if (!nearlyEqual(view.top_velocities[k], expected_top) ||
              !nearlyEqual(view.bot_velocities[k], expected_bot)) {
            std::stringstream what;
            what << "at the call for point " << view.point << ", point " << q
                 << (visited[q] ? " (visited)" : " (not visited)")
                 << " direction " << d << " has velocities "
                 << view.top_velocities[k] << " / " << view.bot_velocities[k]
                 << ", expected " << expected_top << " / " << expected_bot;
            failures.push_back(what.str());
          }
        }
      }
      visited[view.point] = true;
    }
  }
  return failures;
}

/* -------------------------------------------------------------------------- */
std::unique_ptr<SpectralModel> makeModel() {
  std::filesystem::create_directories("contact_view_out");
  const Real young = 2 * shear_modulus * (1 + poisson);
  auto model = std::make_unique<SpectralModel>(
      std::vector<UInt>{nx, nz}, 0, std::vector<Real>{1.0, 1.0 * nz / nx},
      poisson, young, shear_wave_speed, 100, "contact law view",
      "contact_view_out/");
  model->initModel(0.4);
  model->setLoadingCase(0, 0, 0);
  DataRegister::registerParameter("critical_normal_opening", 1e-6);
  DataRegister::registerParameter("critical_shear_opening", 1e-6);
  DataRegister::registerParameter("max_normal_strength", 1e7);
  DataRegister::registerParameter("max_shear_strength", 1e7);
  DataRegister::registerParameter("lim_velocity", 5e-2);
  return model;
}

Failures checkCohesiveLaw() {
  auto model = makeModel();
  Interfacer<_linear_coupled_cohesive> interfacer(*model);
  interfacer.createUniformInterface();
  auto contact = std::make_shared<RecordingContactLaw>();
  CohesiveLaw &law = dynamic_cast<CohesiveLaw &>(model->getInterfaceLaw());
  law.preventSurfaceOverlapping(contact);
  law.initRegularFormulation();
  model->updateLoads();
  model->initInterfaceFields();
  return checkViews(recordOneUpdate(*model, *contact), Fields::dilatationalOverShearSpeed());
}

Failures checkViscoelasticLaw() {
  auto model = makeModel();
  Interfacer<_viscoelastic_coupled_cohesive> interfacer(*model);
  interfacer.createUniformInterface();
  auto contact = std::make_shared<RecordingContactLaw>();
  CohesiveLawViscoelastic &law =
      dynamic_cast<CohesiveLawViscoelastic &>(model->getInterfaceLaw());
  law.preventSurfaceOverlapping(contact);
  law.initLinearFormulation();
  model->updateLoads();
  model->initInterfaceFields();
  return checkViews(recordOneUpdate(*model, *contact), Fields::dilatationalOverShearSpeed());
}

/* -------------------------------------------------------------------------- */
// Runs a check in a child process started afresh: DataRegister is static, so a
// process can hold one model at a time. Exits with 0 if the check found no
// problem.
void runInChild(Failures (*check)()) {
  Failures failures = check();
  for (const std::string &failure : failures)
    std::cerr << "FAILED: " << failure << std::endl;
  std::exit(failures.empty() ? 0 : 1);
}

} // namespace

/* -------------------------------------------------------------------------- */
TEST(ContactLawView, CohesiveLawShowsThisStepsVelocitiesOfOtherPoints) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkCohesiveLaw), ::testing::ExitedWithCode(0), "");
}

/* -------------------------------------------------------------------------- */
TEST(ContactLawView, ViscoelasticLawShowsThisStepsVelocitiesOfOtherPoints) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runInChild(checkViscoelasticLaw), ::testing::ExitedWithCode(0), "");
}
