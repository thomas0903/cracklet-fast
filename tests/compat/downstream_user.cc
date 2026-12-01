/**
 * @file   downstream_user.cc
 *
 * @brief  A user program written against the API of upstream cRacklet 64520a3
 *
 * This file uses the extension points that upstream offered to user code, in
 * the way upstream allowed:
 *
 *   - a ContactLaw subclass (computeFricStrength, restart),
 *   - cohesive formulations that override the per-point method
 *     updateStrengthAndIdCrack: one derived from a built-in formulation, one
 *     derived directly from CohesiveFormulation,
 *   - a ConvolutionManager::KernelFunctor subclass,
 *   - a Computer subclass registered with DataRegister::registerComputer,
 *   - a Dumper subclass and an InterfaceLaw subclass (declared only).
 *
 * The test compat_downstream_user_compiles builds it, which checks source
 * compatibility. compat_downstream_user_runs then runs it: a small 2D model
 * with the user formulations and the user contact law and computer, and a
 * convolution with the user kernel. It checks that cRacklet calls the
 * overridden methods. The per-point method of a user formulation must still
 * be called for every point that is not intact, also by code that loops over
 * points without a virtual call for the built-in formulations.
 *
 * Do not modernise this file: it must keep compiling against upstream.
 */
/* -------------------------------------------------------------------------- */
#include "spectral_model.hh"
#include "simulation_driver.hh"
#include "interfacer.hh"
#include "cohesive_law.hh"
#include "contact_law.hh"
#include "convolution_manager.hh"
#include "data_dumper.hh"
#include "interface_law.hh"
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
/* -------------------------------------------------------------------------- */

static unsigned long nb_contact_calls = 0;
static unsigned long nb_derived_formulation_calls = 0;
static unsigned long nb_base_formulation_calls = 0;
static unsigned long nb_kernel_calls = 0;
static unsigned long nb_computer_calls = 0;

/* -------------------------------------------------------------------------- */
// Coulomb friction with a constant coefficient, written by the user
class UserContactLaw : public ContactLaw {
public:
  UserContactLaw(Real coefficient) : coefficient(coefficient) {}
  virtual ~UserContactLaw() {}

  void computeFricStrength(Real & norm_comp_stress, Real & strength, UInt i, UInt it) override {
    ++nb_contact_calls;
    strength = -coefficient * norm_comp_stress;
  }
  void restart(bool pausing = false, UInt nele_2d = 0) override {}

private:
  Real coefficient;
};

/* -------------------------------------------------------------------------- */
// A built-in formulation with its per-point method overridden
class UserRegularFormulation : public RegularCohesiveFormulation {
public:
  void updateStrengthAndIdCrack(Real & nor_strength, Real & shr_strength, Real nor_op, Real shr_op,
                                UInt & id_crack, Real crit_nor_op, Real crit_shr_op,
                                Real max_nor_str, Real max_shr_str, Real res_nor_str,
                                Real res_shr_str) override {
    ++nb_derived_formulation_calls;
    RegularCohesiveFormulation::updateStrengthAndIdCrack(nor_strength, shr_strength, nor_op, shr_op,
                                                         id_crack, crit_nor_op, crit_shr_op,
                                                         max_nor_str, max_shr_str, res_nor_str,
                                                         res_shr_str);
  }
};

/* -------------------------------------------------------------------------- */
// A formulation written from scratch: linear slip weakening on the shear opening
class UserFormulation : public CohesiveFormulation {
public:
  void updateStrengthAndIdCrack(Real & nor_strength, Real & shr_strength, Real nor_op, Real shr_op,
                                UInt & id_crack, Real crit_nor_op, Real crit_shr_op,
                                Real max_nor_str, Real max_shr_str, Real res_nor_str,
                                Real res_shr_str) override {
    ++nb_base_formulation_calls;
    Real aux = std::sqrt(nor_op * nor_op / (crit_nor_op * crit_nor_op) +
                         shr_op * shr_op / (crit_shr_op * crit_shr_op));
    if (checkIfBroken(nor_strength, shr_strength, id_crack, aux, res_nor_str, res_shr_str,
                      max_nor_str, max_shr_str))
      return;
    nor_strength = max_nor_str * (1 - aux) + res_nor_str * aux;
    shr_strength = max_shr_str * (1 - aux) + res_shr_str * aux;
    id_crack = 1;
  }
};

/* -------------------------------------------------------------------------- */
// The protected member CohesiveLaw::formulation set from outside, through a
// pointer to member formed in a derived class (standard C++, no cast)
struct FormulationAccess : public CohesiveLaw {
  static void set(CohesiveLaw & law, std::shared_ptr<CohesiveFormulation> formulation) {
    std::shared_ptr<CohesiveFormulation> CohesiveLaw::*member = &FormulationAccess::formulation;
    law.*member = formulation;
  }
};

/* -------------------------------------------------------------------------- */
// Kernel H33 = J1(x)/x evaluated by the user
struct UserKernel : public ConvolutionManager::KernelFunctor {
  Real operator()(Real tau) override {
    ++nb_kernel_calls;
    return (tau != 0) ? gsl_sf_bessel_J1(tau) / tau : 0.5;
  }
};

/* -------------------------------------------------------------------------- */
// Counts the calls of compute and stores the time it was given
class UserComputer : public Computer {
public:
  void compute(Real time) override {
    ++nb_computer_calls;
    last_time = time;
  }
  void restart(std::fstream & file, bool pausing) override {
    if (pausing)
      file << last_time << std::endl;
    else
      file >> last_time;
  }
  Real last_time = 0;
};

/* -------------------------------------------------------------------------- */
// Subclasses that are only declared: they check the virtual signatures and
// the protected members that user dumpers and laws build on.
class UserDumper : public Dumper {
public:
  UserDumper(DataFields field) : Dumper(field, 1.0, 1, 0) {}
  void dump() override {
    std::ofstream & out = getFile();
    out << "field " << field_name << " ratio " << ratio << " stride " << stride << " start "
        << start << " format " << output_format;
    endl();
  }
};

class UserInterfaceLaw : public InterfaceLaw {
public:
  void initInterfaceConditions() override {}
  void updateInterfaceConditions() override {}
  void restart(bool pausing = true, UInt nele_2d = 0) override {}
};

/* -------------------------------------------------------------------------- */
// The kernel functors of a spectral convolution manager can be replaced
inline void replaceKernel(SpectralConvolutionManager & manager, UInt kernel) {
  ConvolutionManager::KernelFunctor ** functor = manager.getKernelFunctor(kernel);
  *functor = new UserKernel;
}

/* -------------------------------------------------------------------------- */
static bool check(bool ok, const char * what) {
  std::cout << (ok ? "ok   " : "FAIL ") << what << std::endl;
  return ok;
}

/* -------------------------------------------------------------------------- */
int main() {

  // A convolution with the user kernel, as tests/cRacklet_engine
  UserKernel * kernel = new UserKernel;
  ConvolutionManager convolution(0.1);
  convolution.init(50);
  convolution.loadKernel(kernel);
  Real convolution_result = 0;
  for (UInt i = 0; i < 50; ++i) {
    convolution.storeFields(std::exp(-0.1 * i));
    convolution_result = convolution.computeConvolution();
  }

  // A 2D crack under shear and compression with the user formulations,
  // contact law and computer
  const UInt nx = 64;
  const UInt nb_steps = 40;
  SpectralModel model(nx, 0, 0.1, 0.35, 5.3e9, 1263, 100, "downstream user", "./");
  SimulationDriver driver(model);
  Interfacer<_linear_coupled_cohesive> interfacer(model);
  DataRegister::registerParameter("critical_normal_opening", 0.02e-3);
  DataRegister::registerParameter("critical_shear_opening", 0.02e-3);
  DataRegister::registerParameter("max_normal_strength", 5e6);
  DataRegister::registerParameter("max_shear_strength", 5e6);
  interfacer.createUniformInterface();
  interfacer.createThroughCrack(0., 0.03);

  CohesiveLaw & law = dynamic_cast<CohesiveLaw &>(model.getInterfaceLaw());
  law.preventSurfaceOverlapping(std::make_shared<UserContactLaw>(0.25));
  law.initRegularFormulation();
  FormulationAccess::set(law, std::make_shared<UserRegularFormulation>());

  UserComputer computer;
  DataRegister::registerComputer("user_computer", &computer);

  // shear with normal compression, so that the crack faces are in contact
  driver.initConstantLoading(3e6, 120, 0);
  for (UInt t = 0; t < nb_steps / 2; ++t)
    driver.solveStep();
  // switch to the formulation derived from the abstract base for the rest
  FormulationAccess::set(law, std::make_shared<UserFormulation>());
  for (UInt t = nb_steps / 2; t < nb_steps; ++t)
    driver.solveStep();

  bool ok = true;
  ok &= check(nb_kernel_calls > 0 && std::isfinite(convolution_result), "user KernelFunctor is evaluated");
  ok &= check(nb_derived_formulation_calls > 0,
              "per-point method of a formulation derived from a built-in one is called");
  ok &= check(nb_base_formulation_calls > 0,
              "per-point method of a formulation derived from CohesiveFormulation is called");
  ok &= check(nb_computer_calls >= nb_steps && computer.last_time > 0, "user Computer is called every step");
  ok &= check(nb_contact_calls > 0, "user ContactLaw is called for points in contact");
  return ok ? 0 : 1;
}
