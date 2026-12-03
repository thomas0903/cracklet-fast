// Positivity of the rate-and-state state evolution laws for large steps.
//
// rate_and_state_formulations.hh is normally included inside RateAndStateLaw;
// include it directly here to exercise the formulas without building a model.
#include "cRacklet_common.hh"
#include "rate_and_state_formulations.hh"

#include <gtest/gtest.h>
#include <cstring>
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

/* -------------------------------------------------------------------------- */
// operator() and getTangent of each friction formulation are built from
// stateLog, frictionAtStateLog and tangentAtStateLog. They must give the same
// bits as upstream's expressions, written out below.
namespace {
struct UpstreamFriction {
  Real (*friction)(Real rate, Real state, Real a, Real b, Real f0,
                   Real rate_st, Real state_st, Real v0);
  Real (*tangent)(Real rate, Real state, Real a, Real b, Real f0,
                  Real rate_st, Real state_st, Real v0);
};

void expectUpstreamBits(RandSFormulation & formulation,
                        const UpstreamFriction & upstream, Real v0) {
  const Real a = 0.005, b = 0.075, D = 5e-7, f0 = 0.285, rate_st = 1e-7,
             state_st = 3.3e-4;
  for (Real rate : {1e-9, 3e-4, 0.7}) {
    for (Real state : {1e-6, 2.5e-3, 40.0}) {
      const Real f = formulation(rate, state, a, b, D, f0, rate_st, state_st);
      const Real t =
          formulation.getTangent(rate, state, a, b, D, f0, rate_st, state_st);
      const Real f_ref =
          upstream.friction(rate, state, a, b, f0, rate_st, state_st, v0);
      const Real t_ref =
          upstream.tangent(rate, state, a, b, f0, rate_st, state_st, v0);
      EXPECT_EQ(std::memcmp(&f, &f_ref, sizeof(Real)), 0)
          << "friction, rate=" << rate << " state=" << state;
      EXPECT_EQ(std::memcmp(&t, &t_ref, sizeof(Real)), 0)
          << "tangent, rate=" << rate << " state=" << state;
    }
  }
}
} // namespace

TEST(RateAndStateFormulations, FrictionAndTangentAreBitwiseUpstreams) {
  const Real v0 = 3e-4;
  RandSFormulation standard;
  expectUpstreamBits(
      standard,
      {[](Real rate, Real state, Real a, Real b, Real f0, Real rate_st,
          Real state_st, Real) {
         return f0 + a * log(1 + rate / rate_st) + b * f0 * log(1 + state / state_st);
       },
       [](Real rate, Real, Real a, Real, Real, Real rate_st, Real, Real) {
         return a / (rate_st + rate);
       }},
      v0);
  WeakeningRandSFormulation weakening;
  expectUpstreamBits(
      weakening,
      {[](Real rate, Real state, Real a, Real b, Real f0, Real rate_st,
          Real state_st, Real) {
         return f0 + a * log(rate / rate_st) + b * f0 * log(state / state_st);
       },
       [](Real rate, Real, Real a, Real, Real, Real, Real, Real) {
         return a / rate;
       }},
      v0);
  RegularizedRandSFormulation regularized(v0);
  expectUpstreamBits(
      regularized,
      {[](Real rate, Real state, Real a, Real b, Real f0, Real rate_st,
          Real state_st, Real v0) {
         return (1 + b * log(1 + state / state_st)) *
                (f0 / sqrt(1 + v0 * v0 / (rate * rate)) + a * log(1 + rate / rate_st));
       },
       [](Real rate, Real state, Real a, Real b, Real f0, Real rate_st,
          Real state_st, Real v0) {
         return (1 + b * log(1 + state / state_st)) *
                (f0 * v0 * v0 / (pow(rate * rate + v0 * v0, 1.5)) + a / (rate + rate_st));
       }},
      v0);
  RegularizedWeakeningRandSFormulation regularized_weakening(v0);
  expectUpstreamBits(
      regularized_weakening,
      {[](Real rate, Real state, Real a, Real b, Real f0, Real rate_st,
          Real state_st, Real v0) {
         return (1 + b * log(state / state_st)) *
                (f0 / sqrt(1 + v0 * v0 / (rate * rate)) + a * log(1 + rate / rate_st));
       },
       [](Real rate, Real state, Real a, Real b, Real f0, Real rate_st,
          Real state_st, Real v0) {
         return (1 + b * log(state / state_st)) *
                (f0 * v0 * v0 / (pow(rate * rate + v0 * v0, 1.5)) + a / (rate + rate_st));
       }},
      v0);
}
