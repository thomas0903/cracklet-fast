/**
 * @file   test_rate_and_state_refinement.cc
 *
 * @brief  Internal time-step refinement of the rate-and-state law.
 *
 * A load step makes the explicit aging-law update drive phi negative.
 * updateInterfaceConditions() must refine its internal time step, keep every
 * phi > 0, and complete without error.
 */
/* -------------------------------------------------------------------------- */
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <vector>

#include "data_dumper.hh"
#include "interfacer.hh"
#include "rate_and_state_law.hh"
#include "spectral_model.hh"
/* -------------------------------------------------------------------------- */
int main() {
  UInt failures = 0;
  auto check = [&failures](bool condition, const std::string &what) {
    if (!condition) {
      std::cerr << "FAILED: " << what << std::endl;
      ++failures;
    }
  };

  // PMMA parameters, as in test_rate_and_state_PMMA
  const Real D = 5e-7, f_0 = 0.285, a = 0.005, b = 0.075;
  const Real v_star = 1e-7, phi_star = 3.3e-4;
  const Real v0 = 3e-4, sigma_0 = 1e6;
  const Real nu = 0.33, E = 7.98e8, cs = 500;
  const UInt tcut = 100, nb_elements = 512;
  const Real dom_size = 0.5;

  std::filesystem::create_directories("refinement_out");

  SpectralModel model(nb_elements, 0, dom_size, nu, E, cs, tcut,
                      "Rate and state refinement test", "refinement_out/");
  model.initModel();

  DataRegister::registerParameter<Real>("D_hom", D);
  DataRegister::registerParameter("f_0_hom", f_0);
  DataRegister::registerParameter("a_hom", a);
  DataRegister::registerParameter("b_hom", b);
  DataRegister::registerParameter("v_star_hom", v_star);
  DataRegister::registerParameter("phi_star_hom", phi_star);
  DataRegister::registerParameter("sigma_0", sigma_0);
  DataRegister::registerParameter("v0", v0);

  Interfacer<_weakening_rate_and_state> interfacer(model);
  RateAndStateLaw &law =
      dynamic_cast<RateAndStateLaw &>(model.getInterfaceLaw());
  law.initStateEvolution(); // classic aging law
  interfacer.createUniformInterface();
  law.setVelocityPredictor({0., 0., v0});

  // Initial steady state at the reference load.
  model.setLoadingCase(0.36e6, 90, 90);
  model.updateLoads();
  model.computeStress();
  model.initInterfaceFields();

  // Load step: the slip rate jumps while phi keeps its old value, so one
  // explicit aging-law update would make phi negative.
  model.setLoadingCase(4e6, 90, 90);
  model.updateLoads();
  model.computeStress();

  // Imposed-velocity predictor: the same step must be refined per element.
  std::stringstream predictor_warnings;
  std::streambuf *old_cerr = std::cerr.rdbuf(predictor_warnings.rdbuf());
  const std::vector<Real> v_next = law.computeNextAverageVelocity();
  std::cerr.rdbuf(old_cerr);

  check(predictor_warnings.str().find("locally refined") != std::string::npos,
        "the imposed-velocity predictor did not refine its local step");
  check(v_next.size() == 2, "unexpected predictor output size");
  check(std::isfinite(v_next[0]) && std::isfinite(v_next[1]),
        "non-finite predictor output");

  // Committed interface update: the internal step is refined interface-wide.
  std::stringstream warnings;
  old_cerr = std::cerr.rdbuf(warnings.rdbuf());
  model.computeInterfaceFields();
  std::cerr.rdbuf(old_cerr);

  check(warnings.str().find("Internal time-step refinement") !=
            std::string::npos,
        "the internal time step was not refined");

  {
    DataDumper dumper(model);
    dumper.initDumper("phi_refinement.cra", _state_variable);
    dumper.dump("phi_refinement.cra");
  }

  std::ifstream phi_file("refinement_out/phi_refinement.cra");
  if (!phi_file.is_open()) {
    std::cerr << "FAILED: cannot open the state variable dump" << std::endl;
    return 1;
  }

  Real phi = 0.;
  UInt count = 0;
  while (phi_file >> phi) {
    check(phi > 0., "a state variable is not positive");
    ++count;
  }
  check(count == nb_elements, "unexpected number of state variable values");

  if (failures > 0)
    return 1;

  std::cout << "Internal time-step refinement test passed" << std::endl;
  return 0;
}
