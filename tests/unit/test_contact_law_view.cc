// A contact law of a user type gets upstream's CohesiveLaw::computeVelocities:
// the points are visited with the x index in the outer loop and the z index in
// the inner loop, and at each call every other point holds this step's
// velocities, final if it was visited and those of a stuck interface if not.
// Checked for the two cohesive laws that call a contact law.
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
#include <string>
#include <vector>

namespace {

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
  static Real eta() { return DataRegister::eta[0]; }
};

// Point of a call and the velocities of both sides at that call
struct View {
  UInt point;
  std::vector<Real> top, bot;
};

// Records the velocities of the whole interface at each call
class RecordingContactLaw : public ContactLaw {
public:
  void computeFricStrength(Real &, Real &strength, UInt i, UInt) override {
    strength = 0;
    if (!recording)
      return;
    const CrackProfile &top = Fields::profile(_top_velocities);
    const CrackProfile &bot = Fields::profile(_bottom_velocities);
    View view{i, {}, {}};
    for (UInt k = 0; k < top.size(); ++k) {
      view.top.push_back(top[k]);
      view.bot.push_back(bot[k]);
    }
    views.push_back(view);
  }
  void restart(bool, UInt) override {}

  bool recording = false;
  std::vector<View> views;
};

const UInt nx = 8, nz = 4, n_points = nx * nz;
const Real shear_modulus = 1e9, shear_wave_speed = 1000, poisson = 0.33;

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

// Puts every point in contact with stresses that differ from point to point
// and velocities left from an earlier step, then updates the interface once
void recordOneUpdate(SpectralModel &model, RecordingContactLaw &contact) {
  model.updateDisplacements(); // gives the jump fields their size
  for (UInt i = 0; i < n_points; ++i) {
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
      Fields::profile(_top_velocities)[i * 3 + d] = 123.;
      Fields::profile(_bottom_velocities)[i * 3 + d] = 123.;
    }
  }
  contact.recording = true;
  model.getInterfaceLaw().updateInterfaceConditions();
  contact.recording = false;
}

// Velocity of point q in direction d when the interface is stuck
Real stuckVelocity(UInt q, UInt d) {
  const Real jump = Fields::profile(_top_dynamic_stress)[q * 3 + d] -
                    Fields::profile(_bottom_dynamic_stress)[q * 3 + d];
  Real velocity = jump / (2 * shear_modulus / shear_wave_speed);
  return d == 1 ? velocity / Fields::eta() : velocity;
}

bool nearlyEqual(Real a, Real b) {
  return std::abs(a - b) <= 1e-12 * std::max(std::abs(a), std::abs(b));
}

// Number of wrong calls or wrong values, each written to std::cerr
UInt checkViews(const std::vector<View> &views) {
  if (views.size() != n_points) {
    std::cerr << views.size() << " calls for " << n_points << " points\n";
    return 1;
  }
  const CrackProfile &top = Fields::profile(_top_velocities);
  const CrackProfile &bot = Fields::profile(_bottom_velocities);
  std::vector<bool> visited(n_points, false);
  UInt errors = 0, call = 0;
  for (UInt ix = 0; ix < nx; ++ix) {
    for (UInt iz = 0; iz < nz; ++iz, ++call) {
      const View &view = views[call];
      if (view.point != ix + iz * nx) {
        std::cerr << "call " << call << " is for point " << view.point << "\n";
        ++errors;
      }
      for (UInt q = 0; q < n_points; ++q) {
        for (UInt d = 0; d < 3 && q != view.point; ++d) {
          const UInt k = q * 3 + d;
          const Real top_k = visited[q] ? top[k] : stuckVelocity(q, d);
          const Real bot_k = visited[q] ? bot[k] : stuckVelocity(q, d);
          if (!nearlyEqual(view.top[k], top_k) ||
              !nearlyEqual(view.bot[k], bot_k)) {
            std::cerr << "call for point " << view.point << ": point " << q
                      << " direction " << d << " has " << view.top[k] << " / "
                      << view.bot[k] << ", expected " << top_k << " / "
                      << bot_k << "\n";
            ++errors;
          }
        }
      }
      visited[view.point] = true;
    }
  }
  return errors;
}

// Runs in a child process started afresh: DataRegister is static, so a process
// holds one model at a time
template <class Law, FractureLawType law_type> void runInChild() {
  auto model = makeModel();
  Interfacer<law_type> interfacer(*model);
  interfacer.createUniformInterface();
  auto contact = std::make_shared<RecordingContactLaw>();
  Law &law = dynamic_cast<Law &>(model->getInterfaceLaw());
  law.preventSurfaceOverlapping(contact);
  if constexpr (law_type == _viscoelastic_coupled_cohesive)
    law.initLinearFormulation();
  else
    law.initRegularFormulation();
  model->updateLoads();
  model->initInterfaceFields();
  recordOneUpdate(*model, *contact);
  std::exit(checkViews(contact->views) == 0 ? 0 : 1);
}

} // namespace

TEST(ContactLawView, CohesiveLawShowsThisStepsVelocitiesOfOtherPoints) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT((runInChild<CohesiveLaw, _linear_coupled_cohesive>()),
              ::testing::ExitedWithCode(0), "");
}

TEST(ContactLawView, ViscoelasticLawShowsThisStepsVelocitiesOfOtherPoints) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT((runInChild<CohesiveLawViscoelastic, _viscoelastic_coupled_cohesive>()),
              ::testing::ExitedWithCode(0), "");
}
