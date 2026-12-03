// Positivity of the rate-and-state state evolution laws for large steps.
//
// rate_and_state_formulations.hh is normally included inside RateAndStateLaw;
// include it directly here to exercise the formulas without building a model.
#include "cRacklet_common.hh"
#include "rate_and_state_formulations.hh"

#include <gtest/gtest.h>
#include <math.h>

/* -------------------------------------------------------------------------- */
TEST(RateAndStateEvolutions, AgingLawCanMakePhiNegative) {
  StateEvolution aging;
  const Real phi = 0.5, D = 1.0, v = 10.0, dt = 1.0;
  EXPECT_LT(phi + aging(v, phi, D, dt), 0.0);
}

/* -------------------------------------------------------------------------- */
TEST(RateAndStateEvolutions, HybridLawStaysPositive) {
  HybridStateEvolution hybrid;
  const Real D = 1.0;
  for (Real dt : {0.1, 1.0, 5.0}) {
    for (Real v : {1.0, 5.0, 50.0}) {
      for (Real phi : {1.e-3, 0.5, 5.0}) {
        const Real phi_new = phi + hybrid(v, phi, D, dt);
        EXPECT_GE(phi_new, 0.0) << "v=" << v << " phi=" << phi << " dt=" << dt;
        EXPECT_TRUE(std::isfinite(phi_new))
            << "v=" << v << " phi=" << phi << " dt=" << dt;
      }
    }
  }
}

/* -------------------------------------------------------------------------- */
TEST(RateAndStateEvolutions, ExponentialLawStaysPositive) {
  const Real v0 = 1.0, D = 1.0;
  ExpStateEvolution exponential(v0);
  for (Real dt : {0.1, 1.0}) {
    for (Real v : {1.0, 5.0, 50.0}) {
      for (Real phi : {0.1, 0.5, 5.0}) {
        const Real phi_new = phi + exponential(v, phi, D, dt);
        EXPECT_GE(phi_new, 0.0) << "v=" << v << " phi=" << phi << " dt=" << dt;
        EXPECT_TRUE(std::isfinite(phi_new))
            << "v=" << v << " phi=" << phi << " dt=" << dt;
      }
    }
  }
}
