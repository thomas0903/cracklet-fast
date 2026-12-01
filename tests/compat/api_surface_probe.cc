/**
 * @file   api_surface_probe.cc
 *
 * @brief  Compile-time check of the public C++ API of upstream cRacklet
 *
 * GENERATED FILE, do not edit. It is written by
 *
 *   python3 tools/compat/cpp_api.py probe tests/compat/upstream_cpp_api.txt \
 *       -o tests/compat/api_surface_probe.cc
 *
 * from the snapshot of the API of upstream cRacklet 64520a3 (see
 * tests/compat/README.md). Every public or protected member, free function,
 * enumerator, typedef and macro of the snapshot is checked:
 *
 *   - functions by converting their address to the exact pointer type of the
 *     upstream signature (overloads added later do not matter), and default
 *     arguments by calling them with the defaulted arguments left out;
 *   - virtual functions by overriding them in a derived class with the
 *     `override` keyword; that class overrides every virtual function of the
 *     class and its bases and must not be abstract, so a pure virtual function
 *     added to a class users subclass is caught;
 *   - constructors by calling them from a derived class;
 *   - data members, typedefs and enumerators by their types and values.
 *
 * Protected members are reached from classes derived from the class that
 * declares them, as a user subclass would. This file compiles if and only if
 * the current headers still offer everything upstream offered with the same
 * signatures. Additions are not checked.
 */
#include <type_traits>
#include <utility>

#include "spectral_model.hh"
#include "simulation_driver.hh"
#include "data_dumper.hh"
#include "interfacer.hh"
#include "coulomb_law.hh"
#include "regularized_coulomb_law.hh"
#include "cohesive_law_viscoelastic.hh"
#include "rate_and_state_law.hh"
#include "convolution_manager.hh"
#include "ring_buffer.hh"

// Macros
#ifndef __COHESIVE_LAW_VISCOELASTIC__
#error "macro __COHESIVE_LAW_VISCOELASTIC__ of upstream cRacklet is no longer defined"
#endif
#ifndef __COHESIVE_LAW__
#error "macro __COHESIVE_LAW__ of upstream cRacklet is no longer defined"
#endif
#ifndef __CONTACT_LAW__
#error "macro __CONTACT_LAW__ of upstream cRacklet is no longer defined"
#endif
#ifndef __CONVOLUTION_MANAGER__
#error "macro __CONVOLUTION_MANAGER__ of upstream cRacklet is no longer defined"
#endif
#ifndef __COULOMB_LAW__
#error "macro __COULOMB_LAW__ of upstream cRacklet is no longer defined"
#endif
#ifndef __CRACKLET_COMMON__
#error "macro __CRACKLET_COMMON__ of upstream cRacklet is no longer defined"
#endif
#ifndef __CRACK_PROFILE_H__
#error "macro __CRACK_PROFILE_H__ of upstream cRacklet is no longer defined"
#endif
#ifndef __DATA_DUMPER__
#error "macro __DATA_DUMPER__ of upstream cRacklet is no longer defined"
#endif
#ifndef __DATA_REGISTER_H__
#error "macro __DATA_REGISTER_H__ of upstream cRacklet is no longer defined"
#endif
#ifndef __INTERFACER__
#error "macro __INTERFACER__ of upstream cRacklet is no longer defined"
#endif
#ifndef __INTERFACE_LAW__
#error "macro __INTERFACE_LAW__ of upstream cRacklet is no longer defined"
#endif
#ifndef __RATE_AND_STATE_LAW__
#error "macro __RATE_AND_STATE_LAW__ of upstream cRacklet is no longer defined"
#endif
#ifndef __REGULARIZED_COULOMB_LAW__
#error "macro __REGULARIZED_COULOMB_LAW__ of upstream cRacklet is no longer defined"
#endif
#ifndef __RING_BUFFER__
#error "macro __RING_BUFFER__ of upstream cRacklet is no longer defined"
#endif
#ifndef __SIMULATION_DRIVER__
#error "macro __SIMULATION_DRIVER__ of upstream cRacklet is no longer defined"
#endif
#ifndef __SPECTRAL_MODEL_H__
#error "macro __SPECTRAL_MODEL_H__ of upstream cRacklet is no longer defined"
#endif

// class CohesiveFormulation
struct Probe_CohesiveFormulation : CohesiveFormulation {
  static void check() {
    static_assert(std::has_virtual_destructor<CohesiveFormulation>::value, "public virtual CohesiveFormulation::~CohesiveFormulation()");
    (void)static_cast<bool (CohesiveFormulation::*)(Real &, Real &, UInt &, Real, Real, Real, Real, Real)>(&Probe_CohesiveFormulation::checkIfBroken); // upstream: public virtual bool CohesiveFormulation::checkIfBroken(Real &, Real &, UInt &, Real, Real, Real, Real, Real)
    (void)static_cast<void (CohesiveFormulation::*)(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real)>(&Probe_CohesiveFormulation::updateStrengthAndIdCrack); // upstream: public virtual void CohesiveFormulation::updateStrengthAndIdCrack(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real) = 0
  }
};
// every virtual function of CohesiveFormulation (and its bases) that a subclass can override
struct Probe_CohesiveFormulation_overrides : CohesiveFormulation {
  bool checkIfBroken(Real &, Real &, UInt &, Real, Real, Real, Real, Real) override { throw 0; } // upstream: public virtual bool CohesiveFormulation::checkIfBroken(Real &, Real &, UInt &, Real, Real, Real, Real, Real)
  void updateStrengthAndIdCrack(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real) override { throw 0; } // upstream: public virtual void CohesiveFormulation::updateStrengthAndIdCrack(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real) = 0
};
static_assert(!std::is_abstract<Probe_CohesiveFormulation_overrides>::value, "a subclass of CohesiveFormulation that overrides every upstream virtual function is abstract: a pure virtual function was added");

// class CohesiveLaw : public InterfaceLaw
struct Probe_CohesiveLaw : CohesiveLaw {
  static void check() {
    (void)static_cast<bool CohesiveLaw::*>(&Probe_CohesiveLaw::allow_overlapping); // upstream: protected bool CohesiveLaw::allow_overlapping
    (void)static_cast<std::shared_ptr<ContactLaw> CohesiveLaw::*>(&Probe_CohesiveLaw::contact_law); // upstream: protected std::shared_ptr<ContactLaw> CohesiveLaw::contact_law
    (void)static_cast<std::vector<Real> CohesiveLaw::*>(&Probe_CohesiveLaw::crit_nor_opening); // upstream: protected std::vector<Real> CohesiveLaw::crit_nor_opening
    (void)static_cast<std::vector<Real> CohesiveLaw::*>(&Probe_CohesiveLaw::crit_shr_opening); // upstream: protected std::vector<Real> CohesiveLaw::crit_shr_opening
    (void)static_cast<std::vector<Real> CohesiveLaw::*>(&Probe_CohesiveLaw::cs); // upstream: protected std::vector<Real> CohesiveLaw::cs
    (void)static_cast<std::vector<CrackProfile *> CohesiveLaw::*>(&Probe_CohesiveLaw::displacements); // upstream: protected std::vector<CrackProfile *> CohesiveLaw::displacements
    (void)static_cast<std::shared_ptr<CohesiveFormulation> CohesiveLaw::*>(&Probe_CohesiveLaw::formulation); // upstream: protected std::shared_ptr<CohesiveFormulation> CohesiveLaw::formulation
    (void)static_cast<std::vector<Real> CohesiveLaw::*>(&Probe_CohesiveLaw::fric_strength); // upstream: protected std::vector<Real> CohesiveLaw::fric_strength
    (void)static_cast<std::vector<UInt> CohesiveLaw::*>(&Probe_CohesiveLaw::ind_crack); // upstream: protected std::vector<UInt> CohesiveLaw::ind_crack
    (void)static_cast<CrackProfile * CohesiveLaw::*>(&Probe_CohesiveLaw::intfc_trac); // upstream: protected CrackProfile * CohesiveLaw::intfc_trac
    (void)static_cast<std::vector<Real> CohesiveLaw::*>(&Probe_CohesiveLaw::max_nor_strength); // upstream: protected std::vector<Real> CohesiveLaw::max_nor_strength
    (void)static_cast<std::vector<Real> CohesiveLaw::*>(&Probe_CohesiveLaw::max_shr_strength); // upstream: protected std::vector<Real> CohesiveLaw::max_shr_strength
    (void)static_cast<std::vector<Real> CohesiveLaw::*>(&Probe_CohesiveLaw::mu); // upstream: protected std::vector<Real> CohesiveLaw::mu
    (void)static_cast<std::vector<Real> CohesiveLaw::*>(&Probe_CohesiveLaw::nor_strength); // upstream: protected std::vector<Real> CohesiveLaw::nor_strength
    (void)static_cast<std::vector<Real> CohesiveLaw::*>(&Probe_CohesiveLaw::res_nor_strength); // upstream: protected std::vector<Real> CohesiveLaw::res_nor_strength
    (void)static_cast<std::vector<Real> CohesiveLaw::*>(&Probe_CohesiveLaw::res_shr_strength); // upstream: protected std::vector<Real> CohesiveLaw::res_shr_strength
    (void)static_cast<std::vector<Real> CohesiveLaw::*>(&Probe_CohesiveLaw::shr_strength); // upstream: protected std::vector<Real> CohesiveLaw::shr_strength
    (void)static_cast<std::vector<CrackProfile *> CohesiveLaw::*>(&Probe_CohesiveLaw::stresses); // upstream: protected std::vector<CrackProfile *> CohesiveLaw::stresses
    (void)static_cast<std::vector<CrackProfile *> CohesiveLaw::*>(&Probe_CohesiveLaw::velocities); // upstream: protected std::vector<CrackProfile *> CohesiveLaw::velocities
    static_assert(std::has_virtual_destructor<CohesiveLaw>::value, "public virtual CohesiveLaw::~CohesiveLaw()"); // upstream: protected std::vector<CrackProfile *> CohesiveLaw::velocities
    (void)static_cast<void (CohesiveLaw::*)(UInt, UInt)>(&Probe_CohesiveLaw::computeContactVelocities); // upstream: protected void CohesiveLaw::computeContactVelocities(UInt, UInt)
    (void)static_cast<void (CohesiveLaw::*)(UInt, UInt)>(&Probe_CohesiveLaw::computeIndepNormalVelocities); // upstream: protected void CohesiveLaw::computeIndepNormalVelocities(UInt, UInt)
    (void)static_cast<void (CohesiveLaw::*)(Real, UInt)>(&Probe_CohesiveLaw::computeIndepShearVelocities); // upstream: protected void CohesiveLaw::computeIndepShearVelocities(Real, UInt)
    (void)static_cast<void (CohesiveLaw::*)()>(&Probe_CohesiveLaw::computeInitialVelocities); // upstream: protected void CohesiveLaw::computeInitialVelocities()
    (void)static_cast<void (CohesiveLaw::*)(Real, UInt)>(&Probe_CohesiveLaw::computeShearVelocities); // upstream: protected void CohesiveLaw::computeShearVelocities(Real, UInt)
    (void)static_cast<void (CohesiveLaw::*)()>(&Probe_CohesiveLaw::computeVelocities); // upstream: protected virtual void CohesiveLaw::computeVelocities()
    (void)static_cast<void (CohesiveLaw::*)(std::vector<Real>)>(&Probe_CohesiveLaw::correctVelocities); // upstream: public void CohesiveLaw::correctVelocities(std::vector<Real>)
    (void)static_cast<UInt (CohesiveLaw::*)()>(&Probe_CohesiveLaw::getNbBrokenNodes); // upstream: public UInt CohesiveLaw::getNbBrokenNodes()
    (void)static_cast<UInt (CohesiveLaw::*)()>(&Probe_CohesiveLaw::getNbCohesiveNodes); // upstream: public UInt CohesiveLaw::getNbCohesiveNodes()
    (void)static_cast<void (CohesiveLaw::*)(Real, Real, Real, Real)>(&Probe_CohesiveLaw::initDualFormulation); // upstream: public void CohesiveLaw::initDualFormulation(Real, Real, Real, Real)
    (void)static_cast<void (CohesiveLaw::*)()>(&Probe_CohesiveLaw::initExponentialFormulation); // upstream: public void CohesiveLaw::initExponentialFormulation()
    (void)static_cast<void (CohesiveLaw::*)()>(&Probe_CohesiveLaw::initInterfaceConditions); // upstream: public virtual void CohesiveLaw::initInterfaceConditions()
    (void)static_cast<void (CohesiveLaw::*)(std::vector<Real>, std::vector<Real>)>(&Probe_CohesiveLaw::initMultiFormulation); // upstream: public void CohesiveLaw::initMultiFormulation(std::vector<Real>, std::vector<Real>)
    (void)static_cast<void (CohesiveLaw::*)()>(&Probe_CohesiveLaw::initRegularFormulation); // upstream: public void CohesiveLaw::initRegularFormulation()
    (void)static_cast<void (CohesiveLaw::*)(Real, Real)>(&Probe_CohesiveLaw::initRestrengtheningFormulation); // upstream: public void CohesiveLaw::initRestrengtheningFormulation(Real, Real)
    (void)static_cast<void (CohesiveLaw::*)(std::shared_ptr<ContactLaw>)>(&Probe_CohesiveLaw::preventSurfaceOverlapping); // upstream: public void CohesiveLaw::preventSurfaceOverlapping(std::shared_ptr<ContactLaw>)
    (void)static_cast<void (CohesiveLaw::*)(bool, UInt)>(&Probe_CohesiveLaw::restart); // upstream: public virtual void CohesiveLaw::restart(bool = false, UInt = 0)
    (void)sizeof((std::declval<Probe_CohesiveLaw &>().restart(), 0)); // defaults after argument 0 // upstream: public virtual void CohesiveLaw::restart(bool = false, UInt = 0)
    (void)sizeof((std::declval<Probe_CohesiveLaw &>().restart(std::declval<bool>()), 0)); // defaults after argument 1 // upstream: public virtual void CohesiveLaw::restart(bool = false, UInt = 0)
    (void)static_cast<void (CohesiveLaw::*)()>(&Probe_CohesiveLaw::updateCohesiveLaw); // upstream: protected virtual void CohesiveLaw::updateCohesiveLaw()
    (void)static_cast<void (CohesiveLaw::*)()>(&Probe_CohesiveLaw::updateInterfaceConditions); // upstream: public virtual void CohesiveLaw::updateInterfaceConditions()
  }
};
// every virtual function of CohesiveLaw (and its bases) that a subclass can override
struct Probe_CohesiveLaw_overrides : CohesiveLaw {
  void computeVelocities() override { throw 0; } // upstream: protected virtual void CohesiveLaw::computeVelocities()
  void initInterfaceConditions() override { throw 0; } // upstream: public virtual void CohesiveLaw::initInterfaceConditions()
  void restart(bool, UInt) override { throw 0; } // upstream: public virtual void CohesiveLaw::restart(bool = false, UInt = 0)
  void updateCohesiveLaw() override { throw 0; } // upstream: protected virtual void CohesiveLaw::updateCohesiveLaw()
  void updateInterfaceConditions() override { throw 0; } // upstream: public virtual void CohesiveLaw::updateInterfaceConditions()
};
static_assert(!std::is_abstract<Probe_CohesiveLaw_overrides>::value, "a subclass of CohesiveLaw that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public CohesiveLaw::CohesiveLaw() with 0 argument(s)
struct Probe_CohesiveLaw_ctor1 : CohesiveLaw { Probe_CohesiveLaw_ctor1() : CohesiveLaw() {} };

// class CohesiveLawViscoelastic : public CohesiveLaw
struct Probe_CohesiveLawViscoelastic : CohesiveLawViscoelastic {
  static void check() {
    static_assert(std::has_virtual_destructor<CohesiveLawViscoelastic>::value, "public virtual CohesiveLawViscoelastic::~CohesiveLawViscoelastic()");
    (void)static_cast<void (CohesiveLawViscoelastic::*)(UInt, UInt)>(&Probe_CohesiveLawViscoelastic::computeContactVelocities); // upstream: protected void CohesiveLawViscoelastic::computeContactVelocities(UInt, UInt)
    (void)static_cast<void (CohesiveLawViscoelastic::*)(UInt, UInt)>(&Probe_CohesiveLawViscoelastic::computeIndepNormalVelocities); // upstream: protected void CohesiveLawViscoelastic::computeIndepNormalVelocities(UInt, UInt)
    (void)static_cast<void (CohesiveLawViscoelastic::*)(Real, UInt)>(&Probe_CohesiveLawViscoelastic::computeIndepShearVelocities); // upstream: protected void CohesiveLawViscoelastic::computeIndepShearVelocities(Real, UInt)
    (void)static_cast<void (CohesiveLawViscoelastic::*)(Real, UInt)>(&Probe_CohesiveLawViscoelastic::computeShearVelocities); // upstream: protected void CohesiveLawViscoelastic::computeShearVelocities(Real, UInt)
    (void)static_cast<void (CohesiveLawViscoelastic::*)()>(&Probe_CohesiveLawViscoelastic::computeVelocities); // upstream: protected virtual void CohesiveLawViscoelastic::computeVelocities()
    (void)static_cast<void (CohesiveLawViscoelastic::*)()>(&Probe_CohesiveLawViscoelastic::initInterfaceConditions); // upstream: public virtual void CohesiveLawViscoelastic::initInterfaceConditions()
    (void)static_cast<void (CohesiveLawViscoelastic::*)()>(&Probe_CohesiveLawViscoelastic::initLinearFormulation); // upstream: public void CohesiveLawViscoelastic::initLinearFormulation()
    (void)static_cast<void (CohesiveLawViscoelastic::*)()>(&Probe_CohesiveLawViscoelastic::initPowerLawFormulation); // upstream: public void CohesiveLawViscoelastic::initPowerLawFormulation()
    (void)static_cast<void (CohesiveLawViscoelastic::*)()>(&Probe_CohesiveLawViscoelastic::initQuadraticFormulation); // upstream: public void CohesiveLawViscoelastic::initQuadraticFormulation()
    (void)static_cast<void (CohesiveLawViscoelastic::*)()>(&Probe_CohesiveLawViscoelastic::updateCohesiveLaw); // upstream: protected virtual void CohesiveLawViscoelastic::updateCohesiveLaw()
  }
};
// every virtual function of CohesiveLawViscoelastic (and its bases) that a subclass can override
struct Probe_CohesiveLawViscoelastic_overrides : CohesiveLawViscoelastic {
  void computeVelocities() override { throw 0; } // upstream: protected virtual void CohesiveLawViscoelastic::computeVelocities()
  void initInterfaceConditions() override { throw 0; } // upstream: public virtual void CohesiveLawViscoelastic::initInterfaceConditions()
  void updateCohesiveLaw() override { throw 0; } // upstream: protected virtual void CohesiveLawViscoelastic::updateCohesiveLaw()
  void restart(bool, UInt) override { throw 0; } // upstream: public virtual void CohesiveLaw::restart(bool = false, UInt = 0)
  void updateInterfaceConditions() override { throw 0; } // upstream: public virtual void CohesiveLaw::updateInterfaceConditions()
};
static_assert(!std::is_abstract<Probe_CohesiveLawViscoelastic_overrides>::value, "a subclass of CohesiveLawViscoelastic that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public CohesiveLawViscoelastic::CohesiveLawViscoelastic() with 0 argument(s)
struct Probe_CohesiveLawViscoelastic_ctor2 : CohesiveLawViscoelastic { Probe_CohesiveLawViscoelastic_ctor2() : CohesiveLawViscoelastic() {} };

// class Computer
struct Probe_Computer : Computer {
  static void check() {
    (void)static_cast<std::vector<UInt> Computer::*>(&Probe_Computer::index); // upstream: protected std::vector<UInt> Computer::index
    static_assert(std::has_virtual_destructor<Computer>::value, "public virtual Computer::~Computer()"); // upstream: protected std::vector<UInt> Computer::index
    (void)static_cast<void (Computer::*)(Real)>(&Probe_Computer::compute); // upstream: public virtual void Computer::compute(Real) = 0
    (void)static_cast<void (Computer::*)(std::fstream &, bool)>(&Probe_Computer::restart); // upstream: public virtual void Computer::restart(std::fstream &, bool) = 0
  }
};
// every virtual function of Computer (and its bases) that a subclass can override
struct Probe_Computer_overrides : Computer {
  void compute(Real) override { throw 0; } // upstream: public virtual void Computer::compute(Real) = 0
  void restart(std::fstream &, bool) override { throw 0; } // upstream: public virtual void Computer::restart(std::fstream &, bool) = 0
};
static_assert(!std::is_abstract<Probe_Computer_overrides>::value, "a subclass of Computer that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public Computer::Computer() with 0 argument(s)
struct Probe_Computer_ctor3 : Computer { Probe_Computer_ctor3() : Computer() {} };

// class ContactLaw : public DataRegister
struct Probe_ContactLaw : ContactLaw {
  static void check() {
    static_assert(std::has_virtual_destructor<ContactLaw>::value, "public virtual ContactLaw::~ContactLaw()");
    (void)static_cast<void (ContactLaw::*)(Real &, Real &, UInt, UInt)>(&Probe_ContactLaw::computeFricStrength); // upstream: public virtual void ContactLaw::computeFricStrength(Real &, Real &, UInt, UInt) = 0
    (void)static_cast<void (ContactLaw::*)(bool, UInt)>(&Probe_ContactLaw::restart); // upstream: public virtual void ContactLaw::restart(bool = false, UInt = 0) = 0
    (void)sizeof((std::declval<Probe_ContactLaw &>().restart(), 0)); // defaults after argument 0 // upstream: public virtual void ContactLaw::restart(bool = false, UInt = 0) = 0
    (void)sizeof((std::declval<Probe_ContactLaw &>().restart(std::declval<bool>()), 0)); // defaults after argument 1 // upstream: public virtual void ContactLaw::restart(bool = false, UInt = 0) = 0
  }
};
// every virtual function of ContactLaw (and its bases) that a subclass can override
struct Probe_ContactLaw_overrides : ContactLaw {
  void computeFricStrength(Real &, Real &, UInt, UInt) override { throw 0; } // upstream: public virtual void ContactLaw::computeFricStrength(Real &, Real &, UInt, UInt) = 0
  void restart(bool, UInt) override { throw 0; } // upstream: public virtual void ContactLaw::restart(bool = false, UInt = 0) = 0
};
static_assert(!std::is_abstract<Probe_ContactLaw_overrides>::value, "a subclass of ContactLaw that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public ContactLaw::ContactLaw() with 0 argument(s)
struct Probe_ContactLaw_ctor4 : ContactLaw { Probe_ContactLaw_ctor4() : ContactLaw() {} };

// class ConvolutionManager
struct Probe_ConvolutionManager : ConvolutionManager {
  static void check() {
    (void)static_cast<Real * ConvolutionManager::*>(&Probe_ConvolutionManager::K); // upstream: protected Real * ConvolutionManager::K
    (void)static_cast<Real ConvolutionManager::*>(&Probe_ConvolutionManager::dx); // upstream: protected Real ConvolutionManager::dx
    (void)static_cast<RingBuffer<Real> * ConvolutionManager::*>(&Probe_ConvolutionManager::field); // upstream: protected RingBuffer<Real> * ConvolutionManager::field
    (void)static_cast<Real * ConvolutionManager::*>(&Probe_ConvolutionManager::field_values); // upstream: protected Real * ConvolutionManager::field_values
    (void)static_cast<KernelFunctor * ConvolutionManager::*>(&Probe_ConvolutionManager::func); // upstream: protected KernelFunctor * ConvolutionManager::func
    (void)static_cast<Idx ConvolutionManager::*>(&Probe_ConvolutionManager::size); // upstream: protected Idx ConvolutionManager::size
    static_assert(std::has_virtual_destructor<ConvolutionManager>::value, "public virtual ConvolutionManager::~ConvolutionManager()"); // upstream: protected Idx ConvolutionManager::size
    (void)static_cast<void (ConvolutionManager::*)(Idx)>(&Probe_ConvolutionManager::allocateMemory); // upstream: protected void ConvolutionManager::allocateMemory(Idx)
    (void)static_cast<Real (ConvolutionManager::*)()>(&Probe_ConvolutionManager::computeConvolution); // upstream: public Real ConvolutionManager::computeConvolution()
    (void)static_cast<Real (ConvolutionManager::*)(RingBuffer<Real> &, UInt, UInt)>(&Probe_ConvolutionManager::convolute); // upstream: protected Real ConvolutionManager::convolute(RingBuffer<Real> &, UInt, UInt = 0)
    (void)sizeof((std::declval<Probe_ConvolutionManager &>().convolute(std::declval<RingBuffer<Real> &>(), std::declval<UInt>()), 0)); // defaults after argument 2 // upstream: protected Real ConvolutionManager::convolute(RingBuffer<Real> &, UInt, UInt = 0)
    (void)static_cast<void (ConvolutionManager::*)(std::string, Real, Real, UInt)>(&Probe_ConvolutionManager::dumpKernel); // upstream: public void ConvolutionManager::dumpKernel(std::string, Real, Real, UInt)
    (void)static_cast<void (ConvolutionManager::*)(UInt)>(&Probe_ConvolutionManager::init); // upstream: public void ConvolutionManager::init(UInt)
    (void)static_cast<void (ConvolutionManager::*)()>(&Probe_ConvolutionManager::initK); // upstream: protected virtual void ConvolutionManager::initK()
    (void)static_cast<void (ConvolutionManager::*)(RingBuffer<Real> &, Real *, UInt)>(&Probe_ConvolutionManager::initRingBuffer); // upstream: protected void ConvolutionManager::initRingBuffer(RingBuffer<Real> &, Real *, UInt)
    (void)static_cast<void (ConvolutionManager::*)(KernelFunctor *)>(&Probe_ConvolutionManager::loadKernel); // upstream: public void ConvolutionManager::loadKernel(KernelFunctor *)
    (void)static_cast<Real (ConvolutionManager::*)(std::string)>(&Probe_ConvolutionManager::loadKernel); // upstream: public Real ConvolutionManager::loadKernel(std::string)
    (void)static_cast<void (ConvolutionManager::*)(UInt, KernelFunctor *, UInt, Real)>(&Probe_ConvolutionManager::preintegrateKernel); // upstream: protected void ConvolutionManager::preintegrateKernel(UInt, KernelFunctor *, UInt = 0, Real = 1.)
    (void)sizeof((std::declval<Probe_ConvolutionManager &>().preintegrateKernel(std::declval<UInt>(), std::declval<KernelFunctor *>()), 0)); // defaults after argument 2 // upstream: protected void ConvolutionManager::preintegrateKernel(UInt, KernelFunctor *, UInt = 0, Real = 1.)
    (void)sizeof((std::declval<Probe_ConvolutionManager &>().preintegrateKernel(std::declval<UInt>(), std::declval<KernelFunctor *>(), std::declval<UInt>()), 0)); // defaults after argument 3 // upstream: protected void ConvolutionManager::preintegrateKernel(UInt, KernelFunctor *, UInt = 0, Real = 1.)
    (void)static_cast<void (ConvolutionManager::*)(RingBuffer<Real> &, Real)>(&Probe_ConvolutionManager::storeFields); // upstream: protected void ConvolutionManager::storeFields(RingBuffer<Real> &, Real)
    (void)static_cast<void (ConvolutionManager::*)(Real)>(&Probe_ConvolutionManager::storeFields); // upstream: public void ConvolutionManager::storeFields(Real)
  }
};
// every virtual function of ConvolutionManager (and its bases) that a subclass can override
struct Probe_ConvolutionManager_overrides : ConvolutionManager {
  void initK() override { throw 0; } // upstream: protected virtual void ConvolutionManager::initK()
};
static_assert(!std::is_abstract<Probe_ConvolutionManager_overrides>::value, "a subclass of ConvolutionManager that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public ConvolutionManager::ConvolutionManager() with 0 argument(s)
struct Probe_ConvolutionManager_ctor5 : ConvolutionManager { Probe_ConvolutionManager_ctor5() : ConvolutionManager() {} };
// public ConvolutionManager::ConvolutionManager(Real) with 1 argument(s)
struct Probe_ConvolutionManager_ctor6 : ConvolutionManager { Probe_ConvolutionManager_ctor6(Real a0) : ConvolutionManager(std::forward<Real>(a0)) {} };

// class ConvolutionManager::H_33 : public KernelFunctor
struct Probe_ConvolutionManager__H_33 : ConvolutionManager::H_33 {
  static void check() {
    static_assert(std::has_virtual_destructor<ConvolutionManager::H_33>::value, "public virtual ConvolutionManager::H_33::~H_33()");
    (void)static_cast<Real (ConvolutionManager::H_33::*)(Real)>(&Probe_ConvolutionManager__H_33::operator()); // upstream: public virtual Real ConvolutionManager::H_33::operator()(Real)
  }
};
// every virtual function of ConvolutionManager::H_33 (and its bases) that a subclass can override
struct Probe_ConvolutionManager__H_33_overrides : ConvolutionManager::H_33 {
  Real operator()(Real) override { throw 0; } // upstream: public virtual Real ConvolutionManager::H_33::operator()(Real)
};
static_assert(!std::is_abstract<Probe_ConvolutionManager__H_33_overrides>::value, "a subclass of ConvolutionManager::H_33 that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public ConvolutionManager::H_33::H_33() with 0 argument(s)
struct Probe_ConvolutionManager__H_33_ctor7 : ConvolutionManager::H_33 { Probe_ConvolutionManager__H_33_ctor7() : ConvolutionManager::H_33() {} };

// class ConvolutionManager::KernelFunctor
struct Probe_ConvolutionManager__KernelFunctor : ConvolutionManager::KernelFunctor {
  static void check() {
    static_assert(std::has_virtual_destructor<ConvolutionManager::KernelFunctor>::value, "public virtual ConvolutionManager::KernelFunctor::~KernelFunctor()");
    (void)static_cast<Real (ConvolutionManager::KernelFunctor::*)(std::string)>(&Probe_ConvolutionManager__KernelFunctor::loadKernelFromFile); // upstream: public Real ConvolutionManager::KernelFunctor::loadKernelFromFile(std::string)
    (void)static_cast<Real (ConvolutionManager::KernelFunctor::*)(Real)>(&Probe_ConvolutionManager__KernelFunctor::operator()); // upstream: public virtual Real ConvolutionManager::KernelFunctor::operator()(Real)
  }
};
// every virtual function of ConvolutionManager::KernelFunctor (and its bases) that a subclass can override
struct Probe_ConvolutionManager__KernelFunctor_overrides : ConvolutionManager::KernelFunctor {
  Real operator()(Real) override { throw 0; } // upstream: public virtual Real ConvolutionManager::KernelFunctor::operator()(Real)
};
static_assert(!std::is_abstract<Probe_ConvolutionManager__KernelFunctor_overrides>::value, "a subclass of ConvolutionManager::KernelFunctor that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public ConvolutionManager::KernelFunctor::KernelFunctor() with 0 argument(s)
struct Probe_ConvolutionManager__KernelFunctor_ctor8 : ConvolutionManager::KernelFunctor { Probe_ConvolutionManager__KernelFunctor_ctor8() : ConvolutionManager::KernelFunctor() {} };

// class CoulombLaw : public ContactLaw
struct Probe_CoulombLaw : CoulombLaw {
  static void check() {
    static_assert(std::has_virtual_destructor<CoulombLaw>::value, "public virtual CoulombLaw::~CoulombLaw()");
    (void)static_cast<void (CoulombLaw::*)(Real &, Real &, UInt, UInt)>(&Probe_CoulombLaw::computeFricStrength); // upstream: public virtual void CoulombLaw::computeFricStrength(Real &, Real &, UInt, UInt)
    (void)static_cast<void (CoulombLaw::*)(bool, UInt)>(&Probe_CoulombLaw::restart); // upstream: public virtual void CoulombLaw::restart(bool = false, UInt = 0)
    (void)sizeof((std::declval<Probe_CoulombLaw &>().restart(), 0)); // defaults after argument 0 // upstream: public virtual void CoulombLaw::restart(bool = false, UInt = 0)
    (void)sizeof((std::declval<Probe_CoulombLaw &>().restart(std::declval<bool>()), 0)); // defaults after argument 1 // upstream: public virtual void CoulombLaw::restart(bool = false, UInt = 0)
  }
};
// every virtual function of CoulombLaw (and its bases) that a subclass can override
struct Probe_CoulombLaw_overrides : CoulombLaw {
  void computeFricStrength(Real &, Real &, UInt, UInt) override { throw 0; } // upstream: public virtual void CoulombLaw::computeFricStrength(Real &, Real &, UInt, UInt)
  void restart(bool, UInt) override { throw 0; } // upstream: public virtual void CoulombLaw::restart(bool = false, UInt = 0)
};
static_assert(!std::is_abstract<Probe_CoulombLaw_overrides>::value, "a subclass of CoulombLaw that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public CoulombLaw::CoulombLaw(Real) with 1 argument(s)
struct Probe_CoulombLaw_ctor9 : CoulombLaw { Probe_CoulombLaw_ctor9(Real a0) : CoulombLaw(std::forward<Real>(a0)) {} };

// class CrackProfile
struct Probe_CrackProfile : CrackProfile {
  static void check() {
    static_assert(std::has_virtual_destructor<CrackProfile>::value, "public virtual CrackProfile::~CrackProfile()");
    (void)static_cast<void (CrackProfile::*)(std::vector<UInt>, UInt)>(&Probe_CrackProfile::SetGridSize); // upstream: public void CrackProfile::SetGridSize(std::vector<UInt>, UInt)
    (void)static_cast<void (CrackProfile::*)(Real *, UInt)>(&Probe_CrackProfile::backwardFFT); // upstream: public void CrackProfile::backwardFFT(Real *, UInt)
    (void)static_cast<void (CrackProfile::*)()>(&Probe_CrackProfile::finalizeFFT); // upstream: public void CrackProfile::finalizeFFT()
    (void)static_cast<Real (CrackProfile::*)() const>(&Probe_CrackProfile::getMaxValue); // upstream: public Real CrackProfile::getMaxValue() const
    (void)static_cast<CrackProfile (CrackProfile::*)(UInt, UInt) const>(&Probe_CrackProfile::getStridedPart); // upstream: public CrackProfile CrackProfile::getStridedPart(UInt, UInt) const
    (void)static_cast<std::vector<Real> & (CrackProfile::*)()>(&Probe_CrackProfile::getValues); // upstream: public std::vector<Real> & CrackProfile::getValues()
    (void)static_cast<const std::vector<Real> & (CrackProfile::*)() const>(&Probe_CrackProfile::getValues); // upstream: public const std::vector<Real> & CrackProfile::getValues() const
    (void)static_cast<void (CrackProfile::*)(bool, UInt)>(&Probe_CrackProfile::initFFT); // upstream: public void CrackProfile::initFFT(bool, UInt)
    (void)static_cast<CrackProfile (CrackProfile::*)(const CrackProfile &) const>(&Probe_CrackProfile::operator*); // upstream: public CrackProfile CrackProfile::operator*(const CrackProfile &) const
    (void)static_cast<CrackProfile (CrackProfile::*)(const Real) const>(&Probe_CrackProfile::operator*); // upstream: public CrackProfile CrackProfile::operator*(const Real) const
    (void)static_cast<void (CrackProfile::*)(const Real)>(&Probe_CrackProfile::operator*=); // upstream: public void CrackProfile::operator*=(const Real)
    (void)static_cast<CrackProfile (CrackProfile::*)(const CrackProfile &) const>(&Probe_CrackProfile::operator+); // upstream: public CrackProfile CrackProfile::operator+(const CrackProfile &) const
    (void)static_cast<void (CrackProfile::*)(const CrackProfile &)>(&Probe_CrackProfile::operator+=); // upstream: public void CrackProfile::operator+=(const CrackProfile &)
    (void)static_cast<CrackProfile (CrackProfile::*)(const CrackProfile &) const>(&Probe_CrackProfile::operator-); // upstream: public CrackProfile CrackProfile::operator-(const CrackProfile &) const
    (void)static_cast<void (CrackProfile::*)(const CrackProfile &)>(&Probe_CrackProfile::operator-=); // upstream: public void CrackProfile::operator-=(const CrackProfile &)
    (void)static_cast<Real & (CrackProfile::*)(UInt)>(&Probe_CrackProfile::operator[]); // upstream: public Real & CrackProfile::operator[](UInt)
    (void)static_cast<const Real & (CrackProfile::*)(UInt) const>(&Probe_CrackProfile::operator[]); // upstream: public const Real & CrackProfile::operator[](UInt) const
    (void)static_cast<std::vector<UInt> (CrackProfile::*)() const>(&Probe_CrackProfile::shape); // upstream: public std::vector<UInt> CrackProfile::shape() const
    (void)static_cast<UInt (CrackProfile::*)() const>(&Probe_CrackProfile::size); // upstream: public UInt CrackProfile::size() const
    (void)static_cast<void (CrackProfile::*)()>(&Probe_CrackProfile::squareRoot); // upstream: public void CrackProfile::squareRoot()
    (void)static_cast<void (CrackProfile::*)(Real *, UInt)>(&Probe_CrackProfile::stridedFFT); // upstream: public void CrackProfile::stridedFFT(Real *, UInt)
  }
};
// every virtual function of CrackProfile (and its bases) that a subclass can override
struct Probe_CrackProfile_overrides : CrackProfile {
};
static_assert(!std::is_abstract<Probe_CrackProfile_overrides>::value, "a subclass of CrackProfile that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public CrackProfile::CrackProfile() with 0 argument(s)
struct Probe_CrackProfile_ctor10 : CrackProfile { Probe_CrackProfile_ctor10() : CrackProfile() {} };
// public CrackProfile::CrackProfile(std::vector<UInt>, UInt) with 2 argument(s)
struct Probe_CrackProfile_ctor11 : CrackProfile { Probe_CrackProfile_ctor11(std::vector<UInt> a0, UInt a1) : CrackProfile(std::forward<std::vector<UInt>>(a0), std::forward<UInt>(a1)) {} };

// class DataDumper
struct Probe_DataDumper : DataDumper {
  static void check() {
    static_assert(std::has_virtual_destructor<DataDumper>::value, "public virtual DataDumper::~DataDumper()");
    (void)static_cast<void (DataDumper::*)(std::string)>(&Probe_DataDumper::dump); // upstream: public void DataDumper::dump(std::string)
    (void)static_cast<void (DataDumper::*)()>(&Probe_DataDumper::dumpAll); // upstream: public void DataDumper::dumpAll()
    (void)static_cast<void (DataDumper::*)(const std::string, DataFields, Real, UInt, UInt, OutputFormat)>(&Probe_DataDumper::initDumper); // upstream: public void DataDumper::initDumper(const std::string, DataFields, Real = 1.0, UInt = 1, UInt = 0, OutputFormat = _text)
    (void)sizeof((std::declval<Probe_DataDumper &>().initDumper(std::declval<const std::string>(), std::declval<DataFields>()), 0)); // defaults after argument 2 // upstream: public void DataDumper::initDumper(const std::string, DataFields, Real = 1.0, UInt = 1, UInt = 0, OutputFormat = _text)
    (void)sizeof((std::declval<Probe_DataDumper &>().initDumper(std::declval<const std::string>(), std::declval<DataFields>(), std::declval<Real>()), 0)); // defaults after argument 3 // upstream: public void DataDumper::initDumper(const std::string, DataFields, Real = 1.0, UInt = 1, UInt = 0, OutputFormat = _text)
    (void)sizeof((std::declval<Probe_DataDumper &>().initDumper(std::declval<const std::string>(), std::declval<DataFields>(), std::declval<Real>(), std::declval<UInt>()), 0)); // defaults after argument 4 // upstream: public void DataDumper::initDumper(const std::string, DataFields, Real = 1.0, UInt = 1, UInt = 0, OutputFormat = _text)
    (void)sizeof((std::declval<Probe_DataDumper &>().initDumper(std::declval<const std::string>(), std::declval<DataFields>(), std::declval<Real>(), std::declval<UInt>(), std::declval<UInt>()), 0)); // defaults after argument 5 // upstream: public void DataDumper::initDumper(const std::string, DataFields, Real = 1.0, UInt = 1, UInt = 0, OutputFormat = _text)
    (void)static_cast<void (DataDumper::*)(const std::string, OutputFormat)>(&Probe_DataDumper::initIntegratorsDumper); // upstream: public void DataDumper::initIntegratorsDumper(const std::string, OutputFormat = _text)
    (void)sizeof((std::declval<Probe_DataDumper &>().initIntegratorsDumper(std::declval<const std::string>()), 0)); // defaults after argument 1 // upstream: public void DataDumper::initIntegratorsDumper(const std::string, OutputFormat = _text)
    (void)static_cast<void (DataDumper::*)(const std::string, std::vector<Real>, std::vector<Real>, OutputFormat)>(&Probe_DataDumper::initIntegratorsDumper); // upstream: public void DataDumper::initIntegratorsDumper(const std::string, std::vector<Real>, std::vector<Real>, OutputFormat = _text)
    (void)sizeof((std::declval<Probe_DataDumper &>().initIntegratorsDumper(std::declval<const std::string>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 3 // upstream: public void DataDumper::initIntegratorsDumper(const std::string, std::vector<Real>, std::vector<Real>, OutputFormat = _text)
    (void)static_cast<void (DataDumper::*)(const std::string, std::vector<UInt>, std::vector<IntegratorTypes>, std::vector<std::string>, OutputFormat)>(&Probe_DataDumper::initIntegratorsDumper); // upstream: public void DataDumper::initIntegratorsDumper(const std::string, std::vector<UInt>, std::vector<IntegratorTypes> = standard_energy_integrators, std::vector<std::string> = standard_energy_names, OutputFormat = _text)
    (void)sizeof((std::declval<Probe_DataDumper &>().initIntegratorsDumper(std::declval<const std::string>(), std::declval<std::vector<UInt>>()), 0)); // defaults after argument 2 // upstream: public void DataDumper::initIntegratorsDumper(const std::string, std::vector<UInt>, std::vector<IntegratorTypes> = standard_energy_integrators, std::vector<std::string> = standard_energy_names, OutputFormat = _text)
    (void)sizeof((std::declval<Probe_DataDumper &>().initIntegratorsDumper(std::declval<const std::string>(), std::declval<std::vector<UInt>>(), std::declval<std::vector<IntegratorTypes>>()), 0)); // defaults after argument 3 // upstream: public void DataDumper::initIntegratorsDumper(const std::string, std::vector<UInt>, std::vector<IntegratorTypes> = standard_energy_integrators, std::vector<std::string> = standard_energy_names, OutputFormat = _text)
    (void)sizeof((std::declval<Probe_DataDumper &>().initIntegratorsDumper(std::declval<const std::string>(), std::declval<std::vector<UInt>>(), std::declval<std::vector<IntegratorTypes>>(), std::declval<std::vector<std::string>>()), 0)); // defaults after argument 4 // upstream: public void DataDumper::initIntegratorsDumper(const std::string, std::vector<UInt>, std::vector<IntegratorTypes> = standard_energy_integrators, std::vector<std::string> = standard_energy_names, OutputFormat = _text)
    (void)static_cast<void (DataDumper::*)(const std::string, std::vector<DataFields>, std::vector<UInt>, OutputFormat)>(&Probe_DataDumper::initPointsDumper); // upstream: public void DataDumper::initPointsDumper(const std::string, std::vector<DataFields>, std::vector<UInt>, OutputFormat = _text)
    (void)sizeof((std::declval<Probe_DataDumper &>().initPointsDumper(std::declval<const std::string>(), std::declval<std::vector<DataFields>>(), std::declval<std::vector<UInt>>()), 0)); // defaults after argument 3 // upstream: public void DataDumper::initPointsDumper(const std::string, std::vector<DataFields>, std::vector<UInt>, OutputFormat = _text)
    (void)static_cast<void (DataDumper::*)(const std::string, std::vector<UInt>, OutputFormat)>(&Probe_DataDumper::initPointsDumper); // upstream: public void DataDumper::initPointsDumper(const std::string, std::vector<UInt>, OutputFormat = _text)
    (void)sizeof((std::declval<Probe_DataDumper &>().initPointsDumper(std::declval<const std::string>(), std::declval<std::vector<UInt>>()), 0)); // defaults after argument 2 // upstream: public void DataDumper::initPointsDumper(const std::string, std::vector<UInt>, OutputFormat = _text)
    (void)static_cast<void (DataDumper::*)(const std::string, UInt, UInt, UInt, OutputFormat)>(&Probe_DataDumper::initPointsDumper); // upstream: public void DataDumper::initPointsDumper(const std::string, UInt, UInt, UInt, OutputFormat = _text)
    (void)sizeof((std::declval<Probe_DataDumper &>().initPointsDumper(std::declval<const std::string>(), std::declval<UInt>(), std::declval<UInt>(), std::declval<UInt>()), 0)); // defaults after argument 4 // upstream: public void DataDumper::initPointsDumper(const std::string, UInt, UInt, UInt, OutputFormat = _text)
    (void)static_cast<void (DataDumper::*)(const std::string, UInt, UInt, UInt, std::vector<IntegratorTypes>, std::vector<std::string>, OutputFormat)>(&Probe_DataDumper::initSurfingIntegratorsDumper); // upstream: public void DataDumper::initSurfingIntegratorsDumper(const std::string, UInt, UInt, UInt, std::vector<IntegratorTypes>, std::vector<std::string>, OutputFormat = _text)
    (void)sizeof((std::declval<Probe_DataDumper &>().initSurfingIntegratorsDumper(std::declval<const std::string>(), std::declval<UInt>(), std::declval<UInt>(), std::declval<UInt>(), std::declval<std::vector<IntegratorTypes>>(), std::declval<std::vector<std::string>>()), 0)); // defaults after argument 6 // upstream: public void DataDumper::initSurfingIntegratorsDumper(const std::string, UInt, UInt, UInt, std::vector<IntegratorTypes>, std::vector<std::string>, OutputFormat = _text)
    (void)static_cast<void (DataDumper::*)(const std::string, DataFields, UInt, Real, UInt, UInt, OutputFormat)>(&Probe_DataDumper::initVectorDumper); // upstream: public void DataDumper::initVectorDumper(const std::string, DataFields, UInt, Real = 1.0, UInt = 1, UInt = 0, OutputFormat = _text)
    (void)sizeof((std::declval<Probe_DataDumper &>().initVectorDumper(std::declval<const std::string>(), std::declval<DataFields>(), std::declval<UInt>()), 0)); // defaults after argument 3 // upstream: public void DataDumper::initVectorDumper(const std::string, DataFields, UInt, Real = 1.0, UInt = 1, UInt = 0, OutputFormat = _text)
    (void)sizeof((std::declval<Probe_DataDumper &>().initVectorDumper(std::declval<const std::string>(), std::declval<DataFields>(), std::declval<UInt>(), std::declval<Real>()), 0)); // defaults after argument 4 // upstream: public void DataDumper::initVectorDumper(const std::string, DataFields, UInt, Real = 1.0, UInt = 1, UInt = 0, OutputFormat = _text)
    (void)sizeof((std::declval<Probe_DataDumper &>().initVectorDumper(std::declval<const std::string>(), std::declval<DataFields>(), std::declval<UInt>(), std::declval<Real>(), std::declval<UInt>()), 0)); // defaults after argument 5 // upstream: public void DataDumper::initVectorDumper(const std::string, DataFields, UInt, Real = 1.0, UInt = 1, UInt = 0, OutputFormat = _text)
    (void)sizeof((std::declval<Probe_DataDumper &>().initVectorDumper(std::declval<const std::string>(), std::declval<DataFields>(), std::declval<UInt>(), std::declval<Real>(), std::declval<UInt>(), std::declval<UInt>()), 0)); // defaults after argument 6 // upstream: public void DataDumper::initVectorDumper(const std::string, DataFields, UInt, Real = 1.0, UInt = 1, UInt = 0, OutputFormat = _text)
  }
};
// every virtual function of DataDumper (and its bases) that a subclass can override
struct Probe_DataDumper_overrides : DataDumper {
};
static_assert(!std::is_abstract<Probe_DataDumper_overrides>::value, "a subclass of DataDumper that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public DataDumper::DataDumper(SpectralModel &) with 1 argument(s)
struct Probe_DataDumper_ctor12 : DataDumper { Probe_DataDumper_ctor12(SpectralModel & a0) : DataDumper(std::forward<SpectralModel &>(a0)) {} };

// class DataRegister
struct Probe_DataRegister : DataRegister {
  static void check() {
    static_assert(std::has_virtual_destructor<DataRegister>::value, "public virtual DataRegister::~DataRegister()");
    (void)static_cast<void (DataRegister::*)(Real)>(&Probe_DataRegister::computeAll); // upstream: protected void DataRegister::computeAll(Real)
    (void)static_cast<void (DataRegister::*)()>(&Probe_DataRegister::data_finalize); // upstream: protected void DataRegister::data_finalize()
    (void)static_cast<void (DataRegister::*)(const std::string, const std::string)>(&Probe_DataRegister::data_initialize); // upstream: protected void DataRegister::data_initialize(const std::string, const std::string)
    (void)static_cast<const CrackProfile * (DataRegister::*)()>(&Probe_DataRegister::getBotDisplacements); // upstream: public const CrackProfile * DataRegister::getBotDisplacements()
    (void)static_cast<const CrackProfile * (DataRegister::*)()>(&Probe_DataRegister::getBotDynamicStresses); // upstream: public const CrackProfile * DataRegister::getBotDynamicStresses()
    (void)static_cast<const CrackProfile * (DataRegister::*)()>(&Probe_DataRegister::getBotLoading); // upstream: public const CrackProfile * DataRegister::getBotLoading()
    (void)static_cast<const CrackProfile * (DataRegister::*)()>(&Probe_DataRegister::getBotVelocities); // upstream: public const CrackProfile * DataRegister::getBotVelocities()
    (void)static_cast<UInt (*)(UInt, UInt, UInt)>(&Probe_DataRegister::getCohesiveTipPosition); // upstream: public static UInt DataRegister::getCohesiveTipPosition(UInt, UInt, UInt = 0)
    (void)sizeof((Probe_DataRegister::getCohesiveTipPosition(std::declval<UInt>(), std::declval<UInt>()), 0)); // defaults after argument 2 // upstream: public static UInt DataRegister::getCohesiveTipPosition(UInt, UInt, UInt = 0)
    (void)static_cast<Computer * (*)(std::string)>(&Probe_DataRegister::getComputer); // upstream: public static Computer * DataRegister::getComputer(std::string)
    (void)static_cast<UInt (*)(UInt, UInt, UInt)>(&Probe_DataRegister::getCrackTipPosition); // upstream: public static UInt DataRegister::getCrackTipPosition(UInt, UInt, UInt = 0)
    (void)sizeof((Probe_DataRegister::getCrackTipPosition(std::declval<UInt>(), std::declval<UInt>()), 0)); // defaults after argument 2 // upstream: public static UInt DataRegister::getCrackTipPosition(UInt, UInt, UInt = 0)
    (void)static_cast<const CrackProfile * (DataRegister::*)()>(&Probe_DataRegister::getInterfaceTractions); // upstream: public const CrackProfile * DataRegister::getInterfaceTractions()
    (void)static_cast<const CrackProfile * (DataRegister::*)()>(&Probe_DataRegister::getNormalDisplacementJumps); // upstream: public const CrackProfile * DataRegister::getNormalDisplacementJumps()
    (void)static_cast<const CrackProfile * (DataRegister::*)()>(&Probe_DataRegister::getNormalVelocityJumps); // upstream: public const CrackProfile * DataRegister::getNormalVelocityJumps()
    (void)static_cast<const CrackProfile * (DataRegister::*)()>(&Probe_DataRegister::getShearDisplacementJumps); // upstream: public const CrackProfile * DataRegister::getShearDisplacementJumps()
    (void)static_cast<const CrackProfile * (DataRegister::*)()>(&Probe_DataRegister::getShearVelocityJumps); // upstream: public const CrackProfile * DataRegister::getShearVelocityJumps()
    (void)static_cast<const CrackProfile * (DataRegister::*)()>(&Probe_DataRegister::getTopDisplacements); // upstream: public const CrackProfile * DataRegister::getTopDisplacements()
    (void)static_cast<const CrackProfile * (DataRegister::*)()>(&Probe_DataRegister::getTopDynamicStresses); // upstream: public const CrackProfile * DataRegister::getTopDynamicStresses()
    (void)static_cast<const CrackProfile * (DataRegister::*)()>(&Probe_DataRegister::getTopLoading); // upstream: public const CrackProfile * DataRegister::getTopLoading()
    (void)static_cast<const CrackProfile * (DataRegister::*)()>(&Probe_DataRegister::getTopVelocities); // upstream: public const CrackProfile * DataRegister::getTopVelocities()
    (void)static_cast<bool (*)(std::string)>(&Probe_DataRegister::hasParameter); // upstream: public static bool DataRegister::hasParameter(std::string)
    (void)static_cast<const DataTypes (*)(DataFields)>(&Probe_DataRegister::readData); // upstream: public static const DataTypes DataRegister::readData(DataFields)
    (void)static_cast<void (*)(std::string)>(&Probe_DataRegister::readInputFile); // upstream: public static void DataRegister::readInputFile(std::string)
    (void)static_cast<void (*)(std::string, Computer *)>(&Probe_DataRegister::registerComputer); // upstream: public static void DataRegister::registerComputer(std::string, Computer *)
    (void)static_cast<void (*)(bool, UInt)>(&Probe_DataRegister::restart); // upstream: protected static void DataRegister::restart(bool = false, UInt = 0)
    (void)sizeof((Probe_DataRegister::restart(), 0)); // defaults after argument 0 // upstream: protected static void DataRegister::restart(bool = false, UInt = 0)
    (void)sizeof((Probe_DataRegister::restart(std::declval<bool>()), 0)); // defaults after argument 1 // upstream: protected static void DataRegister::restart(bool = false, UInt = 0)
    static_assert(std::is_same<decltype(Probe_DataRegister::beta), Real>::value, "protected static Real DataRegister::beta"); // upstream: protected static Real DataRegister::beta
    static_assert(std::is_same<decltype(Probe_DataRegister::computers), std::map<std::string, Computer *>>::value, "protected static std::map<std::string, Computer *> DataRegister::computers"); // upstream: protected static std::map<std::string, Computer *> DataRegister::computers
    static_assert(std::is_same<decltype(Probe_DataRegister::datas), std::map<DataFields, DataTypes>>::value, "protected static std::map<DataFields, DataTypes> DataRegister::datas"); // upstream: protected static std::map<DataFields, DataTypes> DataRegister::datas
    static_assert(std::is_same<decltype(Probe_DataRegister::dim), UInt>::value, "protected static UInt DataRegister::dim"); // upstream: protected static UInt DataRegister::dim
    static_assert(std::is_same<decltype(Probe_DataRegister::dxmin), Real>::value, "protected static Real DataRegister::dxmin"); // upstream: protected static Real DataRegister::dxmin
    static_assert(std::is_same<decltype(Probe_DataRegister::eta), std::vector<Real>>::value, "protected static std::vector<Real> DataRegister::eta"); // upstream: protected static std::vector<Real> DataRegister::eta
    static_assert(std::is_same<decltype(Probe_DataRegister::it), UInt>::value, "protected static UInt DataRegister::it"); // upstream: protected static UInt DataRegister::it
    static_assert(std::is_same<decltype(Probe_DataRegister::ksi), Real>::value, "protected static Real DataRegister::ksi"); // upstream: protected static Real DataRegister::ksi
    static_assert(std::is_same<decltype(Probe_DataRegister::n_ele), std::vector<UInt>>::value, "protected static std::vector<UInt> DataRegister::n_ele"); // upstream: protected static std::vector<UInt> DataRegister::n_ele
    static_assert(std::is_same<decltype(Probe_DataRegister::out_parameters), std::ofstream>::value, "public static std::ofstream DataRegister::out_parameters"); // upstream: public static std::ofstream DataRegister::out_parameters
    static_assert(std::is_same<decltype(Probe_DataRegister::out_summary), std::ofstream>::value, "public static std::ofstream DataRegister::out_summary"); // upstream: public static std::ofstream DataRegister::out_summary
    static_assert(std::is_same<decltype(Probe_DataRegister::output_dir), std::string>::value, "public static std::string DataRegister::output_dir"); // upstream: public static std::string DataRegister::output_dir
    static_assert(std::is_same<decltype(Probe_DataRegister::restart_dir), std::string>::value, "public static std::string DataRegister::restart_dir"); // upstream: public static std::string DataRegister::restart_dir
    static_assert(std::is_same<decltype(Probe_DataRegister::variables), std::map<std::string, std::string>>::value, "protected static std::map<std::string, std::string> DataRegister::variables"); // upstream: protected static std::map<std::string, std::string> DataRegister::variables
  }
};
// every virtual function of DataRegister (and its bases) that a subclass can override
struct Probe_DataRegister_overrides : DataRegister {
};
static_assert(!std::is_abstract<Probe_DataRegister_overrides>::value, "a subclass of DataRegister that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public DataRegister::DataRegister() with 0 argument(s)
struct Probe_DataRegister_ctor13 : DataRegister { Probe_DataRegister_ctor13() : DataRegister() {} };

// class DataTypes
struct Probe_DataTypes : DataTypes {
  static void check() {
    (void)static_cast<CrackProfile * DataTypes::*>(&Probe_DataTypes::crack_prof); // upstream: public CrackProfile * DataTypes::crack_prof
    (void)static_cast<std::vector<Real> * DataTypes::*>(&Probe_DataTypes::vec_double); // upstream: public std::vector<Real> * DataTypes::vec_double
    (void)static_cast<std::vector<UInt> * DataTypes::*>(&Probe_DataTypes::vec_uint); // upstream: public std::vector<UInt> * DataTypes::vec_uint
    (void)static_cast<void (DataTypes::*)(CrackProfile *)>(&Probe_DataTypes::template writeData<>); // upstream: public void DataTypes::writeData(CrackProfile *)
    (void)static_cast<void (DataTypes::*)(std::vector<Real> *)>(&Probe_DataTypes::template writeData<>); // upstream: public void DataTypes::writeData(std::vector<Real> *)
    (void)static_cast<void (DataTypes::*)(std::vector<UInt> *)>(&Probe_DataTypes::template writeData<>); // upstream: public void DataTypes::writeData(std::vector<UInt> *)
    static_assert(std::is_convertible<DataTypes &, CrackProfile *>::value, "public DataTypes::operator CrackProfile *()"); // upstream: public void DataTypes::writeData(std::vector<UInt> *)
    static_assert(std::is_convertible<const DataTypes &, const CrackProfile *>::value, "public DataTypes::operator const CrackProfile *() const"); // upstream: public void DataTypes::writeData(std::vector<UInt> *)
    static_assert(std::is_convertible<const DataTypes &, const std::vector<Real> *>::value, "public DataTypes::operator const std::vector<Real> *() const"); // upstream: public void DataTypes::writeData(std::vector<UInt> *)
    static_assert(std::is_convertible<const DataTypes &, const std::vector<UInt> *>::value, "public DataTypes::operator const std::vector<UInt> *() const"); // upstream: public void DataTypes::writeData(std::vector<UInt> *)
    static_assert(std::is_convertible<DataTypes &, std::vector<Real> *>::value, "public DataTypes::operator std::vector<Real> *()"); // upstream: public void DataTypes::writeData(std::vector<UInt> *)
    static_assert(std::is_convertible<DataTypes &, std::vector<UInt> *>::value, "public DataTypes::operator std::vector<UInt> *()"); // upstream: public void DataTypes::writeData(std::vector<UInt> *)
  }
};
// every virtual function of DataTypes (and its bases) that a subclass can override
struct Probe_DataTypes_overrides : DataTypes {
};
static_assert(!std::is_abstract<Probe_DataTypes_overrides>::value, "a subclass of DataTypes that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public DataTypes::DataTypes() with 0 argument(s)
struct Probe_DataTypes_ctor14 : DataTypes { Probe_DataTypes_ctor14() : DataTypes() {} };

// class DualCohesiveFormulation : public CohesiveFormulation
struct Probe_DualCohesiveFormulation : DualCohesiveFormulation {
  static void check() {
    (void)static_cast<void (DualCohesiveFormulation::*)(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real)>(&Probe_DualCohesiveFormulation::updateStrengthAndIdCrack); // upstream: public virtual void DualCohesiveFormulation::updateStrengthAndIdCrack(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real)
  }
};
// every virtual function of DualCohesiveFormulation (and its bases) that a subclass can override
struct Probe_DualCohesiveFormulation_overrides : DualCohesiveFormulation {
  void updateStrengthAndIdCrack(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real) override { throw 0; } // upstream: public virtual void DualCohesiveFormulation::updateStrengthAndIdCrack(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real)
  bool checkIfBroken(Real &, Real &, UInt &, Real, Real, Real, Real, Real) override { throw 0; } // upstream: public virtual bool CohesiveFormulation::checkIfBroken(Real &, Real &, UInt &, Real, Real, Real, Real, Real)
};
static_assert(!std::is_abstract<Probe_DualCohesiveFormulation_overrides>::value, "a subclass of DualCohesiveFormulation that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public DualCohesiveFormulation::DualCohesiveFormulation(Real, Real, Real, Real) with 4 argument(s)
struct Probe_DualCohesiveFormulation_ctor15 : DualCohesiveFormulation { Probe_DualCohesiveFormulation_ctor15(Real a0, Real a1, Real a2, Real a3) : DualCohesiveFormulation(std::forward<Real>(a0), std::forward<Real>(a1), std::forward<Real>(a2), std::forward<Real>(a3)) {} };

// class Dumper
struct Probe_Dumper : Dumper {
  static void check() {
    (void)static_cast<DataFields Dumper::*>(&Probe_Dumper::field_name); // upstream: protected DataFields Dumper::field_name
    (void)static_cast<std::ofstream Dumper::*>(&Probe_Dumper::file); // upstream: protected std::ofstream Dumper::file
    (void)static_cast<OutputFormat Dumper::*>(&Probe_Dumper::output_format); // upstream: protected OutputFormat Dumper::output_format
    (void)static_cast<Real Dumper::*>(&Probe_Dumper::ratio); // upstream: protected Real Dumper::ratio
    (void)static_cast<UInt Dumper::*>(&Probe_Dumper::start); // upstream: protected UInt Dumper::start
    (void)static_cast<UInt Dumper::*>(&Probe_Dumper::stride); // upstream: protected UInt Dumper::stride
    static_assert(std::has_virtual_destructor<Dumper>::value, "public virtual Dumper::~Dumper()"); // upstream: protected UInt Dumper::stride
    (void)static_cast<void (Dumper::*)()>(&Probe_Dumper::dump); // upstream: public virtual void Dumper::dump()
    (void)static_cast<void (Dumper::*)()>(&Probe_Dumper::endl); // upstream: public void Dumper::endl()
    (void)static_cast<std::ofstream & (Dumper::*)()>(&Probe_Dumper::getFile); // upstream: public std::ofstream & Dumper::getFile()
    (void)static_cast<void (Dumper::*)(const std::string &, OutputFormat)>(&Probe_Dumper::init); // upstream: public void Dumper::init(const std::string &, OutputFormat = _text)
    (void)sizeof((std::declval<Probe_Dumper &>().init(std::declval<const std::string &>()), 0)); // defaults after argument 1 // upstream: public void Dumper::init(const std::string &, OutputFormat = _text)
    (void)static_cast<void (Dumper::*)()>(&Probe_Dumper::template dump<CrackProfile>); // upstream: protected template<class Bed> void Dumper::dump() with CrackProfile
    (void)static_cast<void (Dumper::*)()>(&Probe_Dumper::template dump<std::vector<Real>>); // upstream: protected template<class Bed> void Dumper::dump() with std::vector<Real>
    (void)static_cast<void (Dumper::*)()>(&Probe_Dumper::template dump<std::vector<UInt>>); // upstream: protected template<class Bed> void Dumper::dump() with std::vector<UInt>
  }
};
// every virtual function of Dumper (and its bases) that a subclass can override
struct Probe_Dumper_overrides : Dumper {
  void dump() override { throw 0; } // upstream: public virtual void Dumper::dump()
};
static_assert(!std::is_abstract<Probe_Dumper_overrides>::value, "a subclass of Dumper that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public Dumper::Dumper() with 0 argument(s)
struct Probe_Dumper_ctor16 : Dumper { Probe_Dumper_ctor16() : Dumper() {} };
// public Dumper::Dumper(DataFields, Real, UInt, UInt) with 4 argument(s)
struct Probe_Dumper_ctor17 : Dumper { Probe_Dumper_ctor17(DataFields a0, Real a1, UInt a2, UInt a3) : Dumper(std::forward<DataFields>(a0), std::forward<Real>(a1), std::forward<UInt>(a2), std::forward<UInt>(a3)) {} };

// class ExponentialCohesiveFormulation : public CohesiveFormulation
struct Probe_ExponentialCohesiveFormulation : ExponentialCohesiveFormulation {
  static void check() {
    (void)static_cast<void (ExponentialCohesiveFormulation::*)(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real)>(&Probe_ExponentialCohesiveFormulation::updateStrengthAndIdCrack); // upstream: public virtual void ExponentialCohesiveFormulation::updateStrengthAndIdCrack(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real)
  }
};
// every virtual function of ExponentialCohesiveFormulation (and its bases) that a subclass can override
struct Probe_ExponentialCohesiveFormulation_overrides : ExponentialCohesiveFormulation {
  void updateStrengthAndIdCrack(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real) override { throw 0; } // upstream: public virtual void ExponentialCohesiveFormulation::updateStrengthAndIdCrack(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real)
  bool checkIfBroken(Real &, Real &, UInt &, Real, Real, Real, Real, Real) override { throw 0; } // upstream: public virtual bool CohesiveFormulation::checkIfBroken(Real &, Real &, UInt &, Real, Real, Real, Real, Real)
};
static_assert(!std::is_abstract<Probe_ExponentialCohesiveFormulation_overrides>::value, "a subclass of ExponentialCohesiveFormulation that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public ExponentialCohesiveFormulation::ExponentialCohesiveFormulation() with 0 argument(s)
struct Probe_ExponentialCohesiveFormulation_ctor18 : ExponentialCohesiveFormulation { Probe_ExponentialCohesiveFormulation_ctor18() : ExponentialCohesiveFormulation() {} };

// class Integrator : public Computer
struct Probe_Integrator : Integrator {
  static void check() {
    (void)static_cast<Real Integrator::*>(&Probe_Integrator::I); // upstream: protected Real Integrator::I
    (void)static_cast<Real Integrator::*>(&Probe_Integrator::I_dot); // upstream: protected Real Integrator::I_dot
    (void)static_cast<Real Integrator::*>(&Probe_Integrator::I_dot_old); // upstream: protected Real Integrator::I_dot_old
    (void)static_cast<Real Integrator::*>(&Probe_Integrator::dA); // upstream: protected Real Integrator::dA
    (void)static_cast<IntegratorTypes Integrator::*>(&Probe_Integrator::integ_type); // upstream: protected IntegratorTypes Integrator::integ_type
    (void)static_cast<Real Integrator::*>(&Probe_Integrator::t_old); // upstream: protected Real Integrator::t_old
    static_assert(std::has_virtual_destructor<Integrator>::value, "public virtual Integrator::~Integrator()"); // upstream: protected Real Integrator::t_old
    (void)static_cast<void (Integrator::*)(Real)>(&Probe_Integrator::compute); // upstream: public virtual void Integrator::compute(Real)
    (void)static_cast<Real (Integrator::*)()>(&Probe_Integrator::getIntegration); // upstream: public Real Integrator::getIntegration()
    (void)static_cast<Real (Integrator::*)()>(&Probe_Integrator::getRate); // upstream: public Real Integrator::getRate()
    (void)static_cast<void (Integrator::*)(IntegratorTypes, Real, Real)>(&Probe_Integrator::init); // upstream: protected void Integrator::init(IntegratorTypes, Real, Real)
    (void)static_cast<void (Integrator::*)(Real)>(&Probe_Integrator::integrate); // upstream: protected void Integrator::integrate(Real)
    (void)static_cast<void (Integrator::*)(std::fstream &, bool)>(&Probe_Integrator::restart); // upstream: public virtual void Integrator::restart(std::fstream &, bool)
    (void)static_cast<void (Integrator::*)()>(&Probe_Integrator::template compute<_frictional_energy>); // upstream: protected void Integrator::compute<_frictional_energy>()
    (void)static_cast<void (Integrator::*)()>(&Probe_Integrator::template compute<_normal_fracture_energy>); // upstream: protected void Integrator::compute<_normal_fracture_energy>()
    (void)static_cast<void (Integrator::*)()>(&Probe_Integrator::template compute<_radiated_energy>); // upstream: protected void Integrator::compute<_radiated_energy>()
    (void)static_cast<void (Integrator::*)()>(&Probe_Integrator::template compute<_shear_fracture_energy>); // upstream: protected void Integrator::compute<_shear_fracture_energy>()
  }
};
// every virtual function of Integrator (and its bases) that a subclass can override
struct Probe_Integrator_overrides : Integrator {
  void compute(Real) override { throw 0; } // upstream: public virtual void Integrator::compute(Real)
  void restart(std::fstream &, bool) override { throw 0; } // upstream: public virtual void Integrator::restart(std::fstream &, bool)
};
static_assert(!std::is_abstract<Probe_Integrator_overrides>::value, "a subclass of Integrator that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public Integrator::Integrator() with 0 argument(s)
struct Probe_Integrator_ctor19 : Integrator { Probe_Integrator_ctor19() : Integrator() {} };
// public Integrator::Integrator(std::vector<UInt>, IntegratorTypes, Real, Real) with 4 argument(s)
struct Probe_Integrator_ctor20 : Integrator { Probe_Integrator_ctor20(std::vector<UInt> a0, IntegratorTypes a1, Real a2, Real a3) : Integrator(std::forward<std::vector<UInt>>(a0), std::forward<IntegratorTypes>(a1), std::forward<Real>(a2), std::forward<Real>(a3)) {} };

// class IntegratorsDumper : public Dumper
struct Probe_IntegratorsDumper : IntegratorsDumper {
  static void check() {
    static_assert(std::has_virtual_destructor<IntegratorsDumper>::value, "public virtual IntegratorsDumper::~IntegratorsDumper()");
    (void)static_cast<void (IntegratorsDumper::*)()>(&Probe_IntegratorsDumper::dump); // upstream: public virtual void IntegratorsDumper::dump()
  }
};
// every virtual function of IntegratorsDumper (and its bases) that a subclass can override
struct Probe_IntegratorsDumper_overrides : IntegratorsDumper {
  void dump() override { throw 0; } // upstream: public virtual void IntegratorsDumper::dump()
};
static_assert(!std::is_abstract<Probe_IntegratorsDumper_overrides>::value, "a subclass of IntegratorsDumper that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public IntegratorsDumper::IntegratorsDumper(std::vector<IntegratorTypes>, std::vector<std::string>, std::vector<UInt>, Real, Real) with 5 argument(s)
struct Probe_IntegratorsDumper_ctor21 : IntegratorsDumper { Probe_IntegratorsDumper_ctor21(std::vector<IntegratorTypes> a0, std::vector<std::string> a1, std::vector<UInt> a2, Real a3, Real a4) : IntegratorsDumper(std::forward<std::vector<IntegratorTypes>>(a0), std::forward<std::vector<std::string>>(a1), std::forward<std::vector<UInt>>(a2), std::forward<Real>(a3), std::forward<Real>(a4)) {} };
// public IntegratorsDumper::IntegratorsDumper(std::vector<IntegratorTypes>, std::vector<std::string>, UInt, Real, Real, UInt, UInt) with 7 argument(s)
struct Probe_IntegratorsDumper_ctor22 : IntegratorsDumper { Probe_IntegratorsDumper_ctor22(std::vector<IntegratorTypes> a0, std::vector<std::string> a1, UInt a2, Real a3, Real a4, UInt a5, UInt a6) : IntegratorsDumper(std::forward<std::vector<IntegratorTypes>>(a0), std::forward<std::vector<std::string>>(a1), std::forward<UInt>(a2), std::forward<Real>(a3), std::forward<Real>(a4), std::forward<UInt>(a5), std::forward<UInt>(a6)) {} };

// class InterfaceFields
struct Probe_InterfaceFields : InterfaceFields {
  static void check() {
    (void)static_cast<std::vector<CrackProfile> InterfaceFields::*>(&Probe_InterfaceFields::delta_fields); // upstream: public std::vector<CrackProfile> InterfaceFields::delta_fields
    (void)static_cast<UInt InterfaceFields::*>(&Probe_InterfaceFields::dim); // upstream: public UInt InterfaceFields::dim
    (void)static_cast<std::vector<const CrackProfile *> InterfaceFields::*>(&Probe_InterfaceFields::fields); // upstream: public std::vector<const CrackProfile *> InterfaceFields::fields
    (void)static_cast<CrackProfile InterfaceFields::*>(&Probe_InterfaceFields::fields_jump); // upstream: public CrackProfile InterfaceFields::fields_jump
    (void)static_cast<void (InterfaceFields::*)()>(&Probe_InterfaceFields::computeJumpFields); // upstream: public void InterfaceFields::computeJumpFields()
    (void)static_cast<void (InterfaceFields::*)(const CrackProfile *, const CrackProfile *, UInt)>(&Probe_InterfaceFields::init); // upstream: public void InterfaceFields::init(const CrackProfile *, const CrackProfile *, UInt)
  }
};
// every virtual function of InterfaceFields (and its bases) that a subclass can override
struct Probe_InterfaceFields_overrides : InterfaceFields {
};
static_assert(!std::is_abstract<Probe_InterfaceFields_overrides>::value, "a subclass of InterfaceFields that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public InterfaceFields::InterfaceFields(const CrackProfile *, const CrackProfile *, UInt) with 3 argument(s)
struct Probe_InterfaceFields_ctor23 : InterfaceFields { Probe_InterfaceFields_ctor23(const CrackProfile * a0, const CrackProfile * a1, UInt a2) : InterfaceFields(std::forward<const CrackProfile *>(a0), std::forward<const CrackProfile *>(a1), std::forward<UInt>(a2)) {} };
// public InterfaceFields::InterfaceFields(const std::vector<CrackProfile> *, UInt) with 2 argument(s)
struct Probe_InterfaceFields_ctor24 : InterfaceFields { Probe_InterfaceFields_ctor24(const std::vector<CrackProfile> * a0, UInt a1) : InterfaceFields(std::forward<const std::vector<CrackProfile> *>(a0), std::forward<UInt>(a1)) {} };

// class InterfaceLaw : public DataRegister
struct Probe_InterfaceLaw : InterfaceLaw {
  static void check() {
    static_assert(std::has_virtual_destructor<InterfaceLaw>::value, "public virtual InterfaceLaw::~InterfaceLaw()");
    (void)static_cast<void (InterfaceLaw::*)()>(&Probe_InterfaceLaw::initInterfaceConditions); // upstream: public virtual void InterfaceLaw::initInterfaceConditions() = 0
    (void)static_cast<void (InterfaceLaw::*)(bool, UInt)>(&Probe_InterfaceLaw::restart); // upstream: public virtual void InterfaceLaw::restart(bool = true, UInt = 0) = 0
    (void)sizeof((std::declval<Probe_InterfaceLaw &>().restart(), 0)); // defaults after argument 0 // upstream: public virtual void InterfaceLaw::restart(bool = true, UInt = 0) = 0
    (void)sizeof((std::declval<Probe_InterfaceLaw &>().restart(std::declval<bool>()), 0)); // defaults after argument 1 // upstream: public virtual void InterfaceLaw::restart(bool = true, UInt = 0) = 0
    (void)static_cast<void (InterfaceLaw::*)()>(&Probe_InterfaceLaw::updateInterfaceConditions); // upstream: public virtual void InterfaceLaw::updateInterfaceConditions() = 0
  }
};
// every virtual function of InterfaceLaw (and its bases) that a subclass can override
struct Probe_InterfaceLaw_overrides : InterfaceLaw {
  void initInterfaceConditions() override { throw 0; } // upstream: public virtual void InterfaceLaw::initInterfaceConditions() = 0
  void restart(bool, UInt) override { throw 0; } // upstream: public virtual void InterfaceLaw::restart(bool = true, UInt = 0) = 0
  void updateInterfaceConditions() override { throw 0; } // upstream: public virtual void InterfaceLaw::updateInterfaceConditions() = 0
};
static_assert(!std::is_abstract<Probe_InterfaceLaw_overrides>::value, "a subclass of InterfaceLaw that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public InterfaceLaw::InterfaceLaw() with 0 argument(s)
struct Probe_InterfaceLaw_ctor25 : InterfaceLaw { Probe_InterfaceLaw_ctor25() : InterfaceLaw() {} };

// class MultiCohesiveFormulation : public CohesiveFormulation
struct Probe_MultiCohesiveFormulation : MultiCohesiveFormulation {
  static void check() {
    (void)static_cast<void (MultiCohesiveFormulation::*)(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real)>(&Probe_MultiCohesiveFormulation::updateStrengthAndIdCrack); // upstream: public virtual void MultiCohesiveFormulation::updateStrengthAndIdCrack(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real)
  }
};
// every virtual function of MultiCohesiveFormulation (and its bases) that a subclass can override
struct Probe_MultiCohesiveFormulation_overrides : MultiCohesiveFormulation {
  void updateStrengthAndIdCrack(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real) override { throw 0; } // upstream: public virtual void MultiCohesiveFormulation::updateStrengthAndIdCrack(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real)
  bool checkIfBroken(Real &, Real &, UInt &, Real, Real, Real, Real, Real) override { throw 0; } // upstream: public virtual bool CohesiveFormulation::checkIfBroken(Real &, Real &, UInt &, Real, Real, Real, Real, Real)
};
static_assert(!std::is_abstract<Probe_MultiCohesiveFormulation_overrides>::value, "a subclass of MultiCohesiveFormulation that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public MultiCohesiveFormulation::MultiCohesiveFormulation(std::vector<Real>, std::vector<Real>, Real, Real) with 4 argument(s)
struct Probe_MultiCohesiveFormulation_ctor26 : MultiCohesiveFormulation { Probe_MultiCohesiveFormulation_ctor26(std::vector<Real> a0, std::vector<Real> a1, Real a2, Real a3) : MultiCohesiveFormulation(std::forward<std::vector<Real>>(a0), std::forward<std::vector<Real>>(a1), std::forward<Real>(a2), std::forward<Real>(a3)) {} };

// class PointsDumper : public Dumper
struct Probe_PointsDumper : PointsDumper {
  static void check() {
    static_assert(std::has_virtual_destructor<PointsDumper>::value, "public virtual PointsDumper::~PointsDumper()");
    (void)static_cast<void (PointsDumper::*)()>(&Probe_PointsDumper::dump); // upstream: public virtual void PointsDumper::dump()
    (void)static_cast<void (PointsDumper::*)(CrackProfile &, UInt)>(&Probe_PointsDumper::template dump_binary<CrackProfile>); // upstream: public template<class Bed> void PointsDumper::dump_binary(Bed &, UInt) with CrackProfile
    (void)static_cast<void (PointsDumper::*)(std::vector<Real> &, UInt)>(&Probe_PointsDumper::template dump_binary<std::vector<Real>>); // upstream: public template<class Bed> void PointsDumper::dump_binary(Bed &, UInt) with std::vector<Real>
    (void)static_cast<void (PointsDumper::*)(std::vector<UInt> &, UInt)>(&Probe_PointsDumper::template dump_binary<std::vector<UInt>>); // upstream: public template<class Bed> void PointsDumper::dump_binary(Bed &, UInt) with std::vector<UInt>
    (void)static_cast<void (PointsDumper::*)(CrackProfile &, UInt)>(&Probe_PointsDumper::template dump_text<CrackProfile>); // upstream: public template<class Bed> void PointsDumper::dump_text(Bed &, UInt) with CrackProfile
    (void)static_cast<void (PointsDumper::*)(std::vector<Real> &, UInt)>(&Probe_PointsDumper::template dump_text<std::vector<Real>>); // upstream: public template<class Bed> void PointsDumper::dump_text(Bed &, UInt) with std::vector<Real>
    (void)static_cast<void (PointsDumper::*)(std::vector<UInt> &, UInt)>(&Probe_PointsDumper::template dump_text<std::vector<UInt>>); // upstream: public template<class Bed> void PointsDumper::dump_text(Bed &, UInt) with std::vector<UInt>
  }
};
// every virtual function of PointsDumper (and its bases) that a subclass can override
struct Probe_PointsDumper_overrides : PointsDumper {
  void dump() override { throw 0; } // upstream: public virtual void PointsDumper::dump()
};
static_assert(!std::is_abstract<Probe_PointsDumper_overrides>::value, "a subclass of PointsDumper that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public PointsDumper::PointsDumper(std::vector<DataFields>, std::vector<UInt>, UInt) with 3 argument(s)
struct Probe_PointsDumper_ctor27 : PointsDumper { Probe_PointsDumper_ctor27(std::vector<DataFields> a0, std::vector<UInt> a1, UInt a2) : PointsDumper(std::forward<std::vector<DataFields>>(a0), std::forward<std::vector<UInt>>(a1), std::forward<UInt>(a2)) {} };

// class RateAndStateLaw : public InterfaceLaw
struct Probe_RateAndStateLaw : RateAndStateLaw {
  static void check() {
    static_assert(std::has_virtual_destructor<RateAndStateLaw>::value, "public virtual RateAndStateLaw::~RateAndStateLaw()");
    (void)static_cast<void (RateAndStateLaw::*)(Real)>(&Probe_RateAndStateLaw::addGaussianNoiseToStateField); // upstream: public void RateAndStateLaw::addGaussianNoiseToStateField(Real)
    (void)static_cast<std::vector<Real> (RateAndStateLaw::*)()>(&Probe_RateAndStateLaw::computeNextAverageVelocity); // upstream: public std::vector<Real> RateAndStateLaw::computeNextAverageVelocity()
    (void)static_cast<void (RateAndStateLaw::*)()>(&Probe_RateAndStateLaw::disableRadiationDamping); // upstream: public void RateAndStateLaw::disableRadiationDamping()
    (void)static_cast<void (RateAndStateLaw::*)(Real)>(&Probe_RateAndStateLaw::initExpStateEvolution); // upstream: public void RateAndStateLaw::initExpStateEvolution(Real)
    (void)static_cast<void (RateAndStateLaw::*)()>(&Probe_RateAndStateLaw::initHybridStateEvolution); // upstream: public void RateAndStateLaw::initHybridStateEvolution()
    (void)static_cast<void (RateAndStateLaw::*)()>(&Probe_RateAndStateLaw::initInterfaceConditions); // upstream: public virtual void RateAndStateLaw::initInterfaceConditions()
    (void)static_cast<void (RateAndStateLaw::*)(Real)>(&Probe_RateAndStateLaw::initRegularizedFormulation); // upstream: public void RateAndStateLaw::initRegularizedFormulation(Real)
    (void)static_cast<void (RateAndStateLaw::*)(Real)>(&Probe_RateAndStateLaw::initRegularizedStateEvolution); // upstream: public void RateAndStateLaw::initRegularizedStateEvolution(Real)
    (void)static_cast<void (RateAndStateLaw::*)(Real)>(&Probe_RateAndStateLaw::initRegularizedWeakeningFormulation); // upstream: public void RateAndStateLaw::initRegularizedWeakeningFormulation(Real)
    (void)static_cast<void (RateAndStateLaw::*)()>(&Probe_RateAndStateLaw::initSlipStateEvolution); // upstream: public void RateAndStateLaw::initSlipStateEvolution()
    (void)static_cast<void (RateAndStateLaw::*)()>(&Probe_RateAndStateLaw::initStandardFormulation); // upstream: public void RateAndStateLaw::initStandardFormulation()
    (void)static_cast<void (RateAndStateLaw::*)()>(&Probe_RateAndStateLaw::initStateEvolution); // upstream: public void RateAndStateLaw::initStateEvolution()
    (void)static_cast<void (RateAndStateLaw::*)()>(&Probe_RateAndStateLaw::initVelocityWeakeningFormulation); // upstream: public void RateAndStateLaw::initVelocityWeakeningFormulation()
    (void)static_cast<void (RateAndStateLaw::*)(std::vector<Real>, Real, std::vector<Real>)>(&Probe_RateAndStateLaw::insertCircularGaussianPerturbation); // upstream: public void RateAndStateLaw::insertCircularGaussianPerturbation(std::vector<Real>, Real, std::vector<Real>)
    (void)static_cast<void (RateAndStateLaw::*)(std::vector<Real>, Real, std::vector<Real>)>(&Probe_RateAndStateLaw::insertCircularGaussianPerturbationState); // upstream: public void RateAndStateLaw::insertCircularGaussianPerturbationState(std::vector<Real>, Real, std::vector<Real>)
    (void)static_cast<void (RateAndStateLaw::*)(Real, Real)>(&Probe_RateAndStateLaw::insertGaussianPerturbation); // upstream: public void RateAndStateLaw::insertGaussianPerturbation(Real, Real)
    (void)static_cast<void (RateAndStateLaw::*)(std::string)>(&Probe_RateAndStateLaw::insertPerturbationFromFile); // upstream: public void RateAndStateLaw::insertPerturbationFromFile(std::string)
    (void)static_cast<void (RateAndStateLaw::*)(std::vector<UInt>, Real)>(&Probe_RateAndStateLaw::insertPerturbationPatch); // upstream: public void RateAndStateLaw::insertPerturbationPatch(std::vector<UInt>, Real)
    (void)static_cast<void (RateAndStateLaw::*)(Real, Real, Real, Real)>(&Probe_RateAndStateLaw::insertSkewedPerturbation); // upstream: public void RateAndStateLaw::insertSkewedPerturbation(Real, Real, Real, Real = 0.5)
    (void)sizeof((std::declval<Probe_RateAndStateLaw &>().insertSkewedPerturbation(std::declval<Real>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 3 // upstream: public void RateAndStateLaw::insertSkewedPerturbation(Real, Real, Real, Real = 0.5)
    (void)static_cast<void (RateAndStateLaw::*)(std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>)>(&Probe_RateAndStateLaw::insertSkewedPerturbation); // upstream: public void RateAndStateLaw::insertSkewedPerturbation(std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>)
    (void)static_cast<void (RateAndStateLaw::*)(Real, Real)>(&Probe_RateAndStateLaw::perturbState); // upstream: public void RateAndStateLaw::perturbState(Real, Real)
    (void)static_cast<void (RateAndStateLaw::*)(std::vector<Real>)>(&Probe_RateAndStateLaw::perturbState); // upstream: public void RateAndStateLaw::perturbState(std::vector<Real>)
    (void)static_cast<void (RateAndStateLaw::*)(std::vector<Real>, UInt)>(&Probe_RateAndStateLaw::perturbVelocity); // upstream: public void RateAndStateLaw::perturbVelocity(std::vector<Real>, UInt)
    (void)static_cast<void (RateAndStateLaw::*)(bool, UInt)>(&Probe_RateAndStateLaw::restart); // upstream: public virtual void RateAndStateLaw::restart(bool = false, UInt = 0)
    (void)sizeof((std::declval<Probe_RateAndStateLaw &>().restart(), 0)); // defaults after argument 0 // upstream: public virtual void RateAndStateLaw::restart(bool = false, UInt = 0)
    (void)sizeof((std::declval<Probe_RateAndStateLaw &>().restart(std::declval<bool>()), 0)); // defaults after argument 1 // upstream: public virtual void RateAndStateLaw::restart(bool = false, UInt = 0)
    (void)static_cast<void (RateAndStateLaw::*)()>(&Probe_RateAndStateLaw::saveV0); // upstream: public void RateAndStateLaw::saveV0()
    (void)static_cast<void (RateAndStateLaw::*)(Real)>(&Probe_RateAndStateLaw::scaleRadiationDamping); // upstream: public void RateAndStateLaw::scaleRadiationDamping(Real)
    (void)static_cast<void (RateAndStateLaw::*)()>(&Probe_RateAndStateLaw::setStableState); // upstream: public void RateAndStateLaw::setStableState()
    (void)static_cast<void (RateAndStateLaw::*)(std::vector<Real>)>(&Probe_RateAndStateLaw::setV0); // upstream: public void RateAndStateLaw::setV0(std::vector<Real>)
    (void)static_cast<void (RateAndStateLaw::*)(std::vector<Real>)>(&Probe_RateAndStateLaw::setVelocityPredictor); // upstream: public void RateAndStateLaw::setVelocityPredictor(std::vector<Real>)
    (void)static_cast<void (RateAndStateLaw::*)()>(&Probe_RateAndStateLaw::updateInterfaceConditions); // upstream: public virtual void RateAndStateLaw::updateInterfaceConditions()
  }
};
// every virtual function of RateAndStateLaw (and its bases) that a subclass can override
struct Probe_RateAndStateLaw_overrides : RateAndStateLaw {
  void initInterfaceConditions() override { throw 0; } // upstream: public virtual void RateAndStateLaw::initInterfaceConditions()
  void restart(bool, UInt) override { throw 0; } // upstream: public virtual void RateAndStateLaw::restart(bool = false, UInt = 0)
  void updateInterfaceConditions() override { throw 0; } // upstream: public virtual void RateAndStateLaw::updateInterfaceConditions()
};
static_assert(!std::is_abstract<Probe_RateAndStateLaw_overrides>::value, "a subclass of RateAndStateLaw that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public RateAndStateLaw::RateAndStateLaw() with 0 argument(s)
struct Probe_RateAndStateLaw_ctor28 : RateAndStateLaw { Probe_RateAndStateLaw_ctor28() : RateAndStateLaw() {} };

// class RegularCohesiveFormulation : public CohesiveFormulation
struct Probe_RegularCohesiveFormulation : RegularCohesiveFormulation {
  static void check() {
    (void)static_cast<void (RegularCohesiveFormulation::*)(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real)>(&Probe_RegularCohesiveFormulation::updateStrengthAndIdCrack); // upstream: public virtual void RegularCohesiveFormulation::updateStrengthAndIdCrack(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real)
  }
};
// every virtual function of RegularCohesiveFormulation (and its bases) that a subclass can override
struct Probe_RegularCohesiveFormulation_overrides : RegularCohesiveFormulation {
  void updateStrengthAndIdCrack(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real) override { throw 0; } // upstream: public virtual void RegularCohesiveFormulation::updateStrengthAndIdCrack(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real)
  bool checkIfBroken(Real &, Real &, UInt &, Real, Real, Real, Real, Real) override { throw 0; } // upstream: public virtual bool CohesiveFormulation::checkIfBroken(Real &, Real &, UInt &, Real, Real, Real, Real, Real)
};
static_assert(!std::is_abstract<Probe_RegularCohesiveFormulation_overrides>::value, "a subclass of RegularCohesiveFormulation that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public RegularCohesiveFormulation::RegularCohesiveFormulation() with 0 argument(s)
struct Probe_RegularCohesiveFormulation_ctor29 : RegularCohesiveFormulation { Probe_RegularCohesiveFormulation_ctor29() : RegularCohesiveFormulation() {} };

// class RegularizedCoulombLaw : public ContactLaw
struct Probe_RegularizedCoulombLaw : RegularizedCoulombLaw {
  static void check() {
    static_assert(std::has_virtual_destructor<RegularizedCoulombLaw>::value, "public virtual RegularizedCoulombLaw::~RegularizedCoulombLaw()");
    (void)static_cast<void (RegularizedCoulombLaw::*)(Real &, Real &, UInt, UInt)>(&Probe_RegularizedCoulombLaw::computeFricStrength); // upstream: public virtual void RegularizedCoulombLaw::computeFricStrength(Real &, Real &, UInt, UInt)
    (void)static_cast<void (RegularizedCoulombLaw::*)(bool, UInt)>(&Probe_RegularizedCoulombLaw::restart); // upstream: public virtual void RegularizedCoulombLaw::restart(bool = false, UInt = 0)
    (void)sizeof((std::declval<Probe_RegularizedCoulombLaw &>().restart(), 0)); // defaults after argument 0 // upstream: public virtual void RegularizedCoulombLaw::restart(bool = false, UInt = 0)
    (void)sizeof((std::declval<Probe_RegularizedCoulombLaw &>().restart(std::declval<bool>()), 0)); // defaults after argument 1 // upstream: public virtual void RegularizedCoulombLaw::restart(bool = false, UInt = 0)
  }
};
// every virtual function of RegularizedCoulombLaw (and its bases) that a subclass can override
struct Probe_RegularizedCoulombLaw_overrides : RegularizedCoulombLaw {
  void computeFricStrength(Real &, Real &, UInt, UInt) override { throw 0; } // upstream: public virtual void RegularizedCoulombLaw::computeFricStrength(Real &, Real &, UInt, UInt)
  void restart(bool, UInt) override { throw 0; } // upstream: public virtual void RegularizedCoulombLaw::restart(bool = false, UInt = 0)
};
static_assert(!std::is_abstract<Probe_RegularizedCoulombLaw_overrides>::value, "a subclass of RegularizedCoulombLaw that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public RegularizedCoulombLaw::RegularizedCoulombLaw(Real, Real, UInt) with 3 argument(s)
struct Probe_RegularizedCoulombLaw_ctor30 : RegularizedCoulombLaw { Probe_RegularizedCoulombLaw_ctor30(Real a0, Real a1, UInt a2) : RegularizedCoulombLaw(std::forward<Real>(a0), std::forward<Real>(a1), std::forward<UInt>(a2)) {} };

// class RestrengtheningCohesiveFormulation : public CohesiveFormulation
struct Probe_RestrengtheningCohesiveFormulation : RestrengtheningCohesiveFormulation {
  static void check() {
    (void)static_cast<void (RestrengtheningCohesiveFormulation::*)(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real)>(&Probe_RestrengtheningCohesiveFormulation::updateStrengthAndIdCrack); // upstream: public virtual void RestrengtheningCohesiveFormulation::updateStrengthAndIdCrack(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real)
  }
};
// every virtual function of RestrengtheningCohesiveFormulation (and its bases) that a subclass can override
struct Probe_RestrengtheningCohesiveFormulation_overrides : RestrengtheningCohesiveFormulation {
  void updateStrengthAndIdCrack(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real) override { throw 0; } // upstream: public virtual void RestrengtheningCohesiveFormulation::updateStrengthAndIdCrack(Real &, Real &, Real, Real, UInt &, Real, Real, Real, Real, Real, Real)
  bool checkIfBroken(Real &, Real &, UInt &, Real, Real, Real, Real, Real) override { throw 0; } // upstream: public virtual bool CohesiveFormulation::checkIfBroken(Real &, Real &, UInt &, Real, Real, Real, Real, Real)
};
static_assert(!std::is_abstract<Probe_RestrengtheningCohesiveFormulation_overrides>::value, "a subclass of RestrengtheningCohesiveFormulation that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public RestrengtheningCohesiveFormulation::RestrengtheningCohesiveFormulation(Real, Real) with 2 argument(s)
struct Probe_RestrengtheningCohesiveFormulation_ctor31 : RestrengtheningCohesiveFormulation { Probe_RestrengtheningCohesiveFormulation_ctor31(Real a0, Real a1) : RestrengtheningCohesiveFormulation(std::forward<Real>(a0), std::forward<Real>(a1)) {} };

// class SimulationDriver : public DataRegister
struct Probe_SimulationDriver : SimulationDriver {
  static void check() {
    static_assert(std::has_virtual_destructor<SimulationDriver>::value, "public virtual SimulationDriver::~SimulationDriver()");
    (void)static_cast<void (SimulationDriver::*)(Real, Real, Real)>(&Probe_SimulationDriver::initConstantLoading); // upstream: public void SimulationDriver::initConstantLoading(Real, Real, Real)
    (void)static_cast<void (SimulationDriver::*)(Real, Real, Real, Real, Real, LoadControlType, Real, Real)>(&Probe_SimulationDriver::initConstantSpeed); // upstream: public void SimulationDriver::initConstantSpeed(Real, Real, Real, Real, Real = 0.0, LoadControlType = _time_control, Real = 0.9, Real = 0.)
    (void)sizeof((std::declval<Probe_SimulationDriver &>().initConstantSpeed(std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 4 // upstream: public void SimulationDriver::initConstantSpeed(Real, Real, Real, Real, Real = 0.0, LoadControlType = _time_control, Real = 0.9, Real = 0.)
    (void)sizeof((std::declval<Probe_SimulationDriver &>().initConstantSpeed(std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 5 // upstream: public void SimulationDriver::initConstantSpeed(Real, Real, Real, Real, Real = 0.0, LoadControlType = _time_control, Real = 0.9, Real = 0.)
    (void)sizeof((std::declval<Probe_SimulationDriver &>().initConstantSpeed(std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<LoadControlType>()), 0)); // defaults after argument 6 // upstream: public void SimulationDriver::initConstantSpeed(Real, Real, Real, Real, Real = 0.0, LoadControlType = _time_control, Real = 0.9, Real = 0.)
    (void)sizeof((std::declval<Probe_SimulationDriver &>().initConstantSpeed(std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<LoadControlType>(), std::declval<Real>()), 0)); // defaults after argument 7 // upstream: public void SimulationDriver::initConstantSpeed(Real, Real, Real, Real, Real = 0.0, LoadControlType = _time_control, Real = 0.9, Real = 0.)
    (void)static_cast<Real (SimulationDriver::*)(std::string, LoadControlType, Real, Real, Real)>(&Probe_SimulationDriver::initLoadingFromFile); // upstream: public Real SimulationDriver::initLoadingFromFile(std::string, LoadControlType = _time_control, Real = 0., Real = 0., Real = 0.)
    (void)sizeof((std::declval<Probe_SimulationDriver &>().initLoadingFromFile(std::declval<std::string>()), 0)); // defaults after argument 1 // upstream: public Real SimulationDriver::initLoadingFromFile(std::string, LoadControlType = _time_control, Real = 0., Real = 0., Real = 0.)
    (void)sizeof((std::declval<Probe_SimulationDriver &>().initLoadingFromFile(std::declval<std::string>(), std::declval<LoadControlType>()), 0)); // defaults after argument 2 // upstream: public Real SimulationDriver::initLoadingFromFile(std::string, LoadControlType = _time_control, Real = 0., Real = 0., Real = 0.)
    (void)sizeof((std::declval<Probe_SimulationDriver &>().initLoadingFromFile(std::declval<std::string>(), std::declval<LoadControlType>(), std::declval<Real>()), 0)); // defaults after argument 3 // upstream: public Real SimulationDriver::initLoadingFromFile(std::string, LoadControlType = _time_control, Real = 0., Real = 0., Real = 0.)
    (void)sizeof((std::declval<Probe_SimulationDriver &>().initLoadingFromFile(std::declval<std::string>(), std::declval<LoadControlType>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 4 // upstream: public Real SimulationDriver::initLoadingFromFile(std::string, LoadControlType = _time_control, Real = 0., Real = 0., Real = 0.)
    (void)static_cast<void (SimulationDriver::*)(Real, Real, Real, bool)>(&Probe_SimulationDriver::launchCrack); // upstream: public void SimulationDriver::launchCrack(Real, Real, Real, bool = true)
    (void)sizeof((std::declval<Probe_SimulationDriver &>().launchCrack(std::declval<Real>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 3 // upstream: public void SimulationDriver::launchCrack(Real, Real, Real, bool = true)
    (void)static_cast<UInt (SimulationDriver::*)()>(&Probe_SimulationDriver::solveStep); // upstream: public UInt SimulationDriver::solveStep()
    (void)static_cast<void (SimulationDriver::*)(std::string)>(&Probe_SimulationDriver::writeLoading); // upstream: public void SimulationDriver::writeLoading(std::string)
  }
};
// every virtual function of SimulationDriver (and its bases) that a subclass can override
struct Probe_SimulationDriver_overrides : SimulationDriver {
};
static_assert(!std::is_abstract<Probe_SimulationDriver_overrides>::value, "a subclass of SimulationDriver that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public SimulationDriver::SimulationDriver(SpectralModel &, Real = 0.0) with 1 argument(s)
struct Probe_SimulationDriver_ctor32 : SimulationDriver { Probe_SimulationDriver_ctor32(SpectralModel & a0) : SimulationDriver(std::forward<SpectralModel &>(a0)) {} };
// public SimulationDriver::SimulationDriver(SpectralModel &, Real = 0.0) with 2 argument(s)
struct Probe_SimulationDriver_ctor33 : SimulationDriver { Probe_SimulationDriver_ctor33(SpectralModel & a0, Real a1) : SimulationDriver(std::forward<SpectralModel &>(a0), std::forward<Real>(a1)) {} };
// public SimulationDriver::SimulationDriver(SpectralModel &, Real, Real) with 3 argument(s)
struct Probe_SimulationDriver_ctor34 : SimulationDriver { Probe_SimulationDriver_ctor34(SpectralModel & a0, Real a1, Real a2) : SimulationDriver(std::forward<SpectralModel &>(a0), std::forward<Real>(a1), std::forward<Real>(a2)) {} };

// class SpectralConvolutionManager : public ConvolutionManager
struct Probe_SpectralConvolutionManager : SpectralConvolutionManager {
  static void check() {
    static_assert(std::has_virtual_destructor<SpectralConvolutionManager>::value, "public virtual SpectralConvolutionManager::~SpectralConvolutionManager()");
    (void)static_cast<void (SpectralConvolutionManager::*)(Real *, UInt, UInt)>(&Probe_SpectralConvolutionManager::computeConvolution); // upstream: public void SpectralConvolutionManager::computeConvolution(Real *, UInt, UInt)
    (void)static_cast<KernelFunctor ** (SpectralConvolutionManager::*)(UInt)>(&Probe_SpectralConvolutionManager::getKernelFunctor); // upstream: public KernelFunctor ** SpectralConvolutionManager::getKernelFunctor(UInt)
    (void)static_cast<Idx (SpectralConvolutionManager::*)(Real, UInt, bool)>(&Probe_SpectralConvolutionManager::init); // upstream: public Idx SpectralConvolutionManager::init(Real, UInt, bool)
    (void)static_cast<Real (SpectralConvolutionManager::*)(std::string, UInt)>(&Probe_SpectralConvolutionManager::loadKernel); // upstream: public Real SpectralConvolutionManager::loadKernel(std::string, UInt)
    (void)static_cast<UInt (SpectralConvolutionManager::*)(UInt, bool, std::vector<UInt>)>(&Probe_SpectralConvolutionManager::restart); // upstream: public UInt SpectralConvolutionManager::restart(UInt, bool = false, std::vector<UInt> = { 0 , 0 })
    (void)sizeof((std::declval<Probe_SpectralConvolutionManager &>().restart(std::declval<UInt>()), 0)); // defaults after argument 1 // upstream: public UInt SpectralConvolutionManager::restart(UInt, bool = false, std::vector<UInt> = { 0 , 0 })
    (void)sizeof((std::declval<Probe_SpectralConvolutionManager &>().restart(std::declval<UInt>(), std::declval<bool>()), 0)); // defaults after argument 2 // upstream: public UInt SpectralConvolutionManager::restart(UInt, bool = false, std::vector<UInt> = { 0 , 0 })
    (void)static_cast<void (SpectralConvolutionManager::*)(Real *)>(&Probe_SpectralConvolutionManager::storeFields); // upstream: public void SpectralConvolutionManager::storeFields(Real *)
  }
};
// every virtual function of SpectralConvolutionManager (and its bases) that a subclass can override
struct Probe_SpectralConvolutionManager_overrides : SpectralConvolutionManager {
  void initK() override { throw 0; } // upstream: protected virtual void ConvolutionManager::initK()
};
static_assert(!std::is_abstract<Probe_SpectralConvolutionManager_overrides>::value, "a subclass of SpectralConvolutionManager that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public SpectralConvolutionManager::SpectralConvolutionManager() with 0 argument(s)
struct Probe_SpectralConvolutionManager_ctor35 : SpectralConvolutionManager { Probe_SpectralConvolutionManager_ctor35() : SpectralConvolutionManager() {} };
// public SpectralConvolutionManager::SpectralConvolutionManager(Real, std::vector<Real> &, UInt, UInt) with 4 argument(s)
struct Probe_SpectralConvolutionManager_ctor36 : SpectralConvolutionManager { Probe_SpectralConvolutionManager_ctor36(Real a0, std::vector<Real> & a1, UInt a2, UInt a3) : SpectralConvolutionManager(std::forward<Real>(a0), std::forward<std::vector<Real> &>(a1), std::forward<UInt>(a2), std::forward<UInt>(a3)) {} };

// class SpectralModel : public DataRegister
struct Probe_SpectralModel : SpectralModel {
  static void check() {
    static_assert(std::has_virtual_destructor<SpectralModel>::value, "public virtual SpectralModel::~SpectralModel()");
    (void)static_cast<void (SpectralModel::*)()>(&Probe_SpectralModel::computeInterfaceFields); // upstream: public void SpectralModel::computeInterfaceFields()
    (void)static_cast<void (SpectralModel::*)()>(&Probe_SpectralModel::computeStress); // upstream: public void SpectralModel::computeStress()
    (void)static_cast<void (SpectralModel::*)()>(&Probe_SpectralModel::fftOnDisplacements); // upstream: public void SpectralModel::fftOnDisplacements()
    (void)static_cast<Real (SpectralModel::*)()>(&Probe_SpectralModel::getBeta); // upstream: public Real SpectralModel::getBeta()
    (void)static_cast<UInt (SpectralModel::*)()>(&Probe_SpectralModel::getCurrentTimeStep); // upstream: public UInt SpectralModel::getCurrentTimeStep()
    (void)static_cast<UInt (SpectralModel::*)()>(&Probe_SpectralModel::getDim); // upstream: public UInt SpectralModel::getDim()
    (void)static_cast<Real (SpectralModel::*)()>(&Probe_SpectralModel::getDxMin); // upstream: public Real SpectralModel::getDxMin()
    (void)static_cast<std::vector<Real> (SpectralModel::*)()>(&Probe_SpectralModel::getElementSize); // upstream: public std::vector<Real> SpectralModel::getElementSize()
    (void)static_cast<InterfaceLaw & (SpectralModel::*)()>(&Probe_SpectralModel::getInterfaceLaw); // upstream: public InterfaceLaw & SpectralModel::getInterfaceLaw()
    (void)static_cast<std::vector<Real> & (SpectralModel::*)()>(&Probe_SpectralModel::getLoadingRatio); // upstream: public std::vector<Real> & SpectralModel::getLoadingRatio()
    (void)static_cast<std::vector<UInt> (SpectralModel::*)()>(&Probe_SpectralModel::getNbElements); // upstream: public std::vector<UInt> SpectralModel::getNbElements()
    (void)static_cast<Real (SpectralModel::*)()>(&Probe_SpectralModel::getNbTimeSteps); // upstream: public Real SpectralModel::getNbTimeSteps()
    (void)static_cast<std::vector<Real> (SpectralModel::*)()>(&Probe_SpectralModel::getShearWaveSpeeds); // upstream: public std::vector<Real> SpectralModel::getShearWaveSpeeds()
    (void)static_cast<Real (SpectralModel::*)()>(&Probe_SpectralModel::getTime); // upstream: public Real SpectralModel::getTime()
    (void)static_cast<std::vector<Real> & (SpectralModel::*)()>(&Probe_SpectralModel::getUniformLoading); // upstream: public std::vector<Real> & SpectralModel::getUniformLoading()
    (void)static_cast<void (SpectralModel::*)()>(&Probe_SpectralModel::increaseTimeStep); // upstream: public void SpectralModel::increaseTimeStep()
    (void)static_cast<void (SpectralModel::*)(Real, UInt)>(&Probe_SpectralModel::incrementLoad); // upstream: public void SpectralModel::incrementLoad(Real, UInt)
    (void)static_cast<void (SpectralModel::*)()>(&Probe_SpectralModel::initInterfaceFields); // upstream: public void SpectralModel::initInterfaceFields()
    (void)static_cast<void (SpectralModel::*)(Real, bool)>(&Probe_SpectralModel::initModel); // upstream: public void SpectralModel::initModel(Real = 0.0, bool = false)
    (void)sizeof((std::declval<Probe_SpectralModel &>().initModel(), 0)); // defaults after argument 0 // upstream: public void SpectralModel::initModel(Real = 0.0, bool = false)
    (void)sizeof((std::declval<Probe_SpectralModel &>().initModel(std::declval<Real>()), 0)); // defaults after argument 1 // upstream: public void SpectralModel::initModel(Real = 0.0, bool = false)
    (void)static_cast<void (SpectralModel::*)()>(&Probe_SpectralModel::pauseModel); // upstream: public void SpectralModel::pauseModel()
    (void)static_cast<void (SpectralModel::*)(std::vector<Real>)>(&Probe_SpectralModel::perturbLoadingFromVector); // upstream: public void SpectralModel::perturbLoadingFromVector(std::vector<Real>)
    (void)static_cast<void (SpectralModel::*)()>(&Probe_SpectralModel::printSelf); // upstream: public void SpectralModel::printSelf()
    (void)static_cast<void (SpectralModel::*)(Real, Real, Real)>(&Probe_SpectralModel::printSelfLoad); // upstream: public void SpectralModel::printSelfLoad(Real, Real, Real)
    (void)static_cast<void (SpectralModel::*)(std::string)>(&Probe_SpectralModel::readSpatialLoadingFromFile); // upstream: public void SpectralModel::readSpatialLoadingFromFile(std::string)
    (void)static_cast<void (SpectralModel::*)(bool)>(&Probe_SpectralModel::restartModel); // upstream: public void SpectralModel::restartModel(bool = false)
    (void)sizeof((std::declval<Probe_SpectralModel &>().restartModel(), 0)); // defaults after argument 0 // upstream: public void SpectralModel::restartModel(bool = false)
    (void)static_cast<void (SpectralModel::*)(std::vector<Real>, UInt)>(&Probe_SpectralModel::setDisplacements); // upstream: public void SpectralModel::setDisplacements(std::vector<Real>, UInt)
    (void)static_cast<void (SpectralModel::*)(std::shared_ptr<InterfaceLaw>)>(&Probe_SpectralModel::setInterfaceLaw); // upstream: public void SpectralModel::setInterfaceLaw(std::shared_ptr<InterfaceLaw>)
    (void)static_cast<void (SpectralModel::*)(Real, Real, Real, bool)>(&Probe_SpectralModel::setLoadingCase); // upstream: public void SpectralModel::setLoadingCase(Real, Real, Real, bool = true)
    (void)sizeof((std::declval<Probe_SpectralModel &>().setLoadingCase(std::declval<Real>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 3 // upstream: public void SpectralModel::setLoadingCase(Real, Real, Real, bool = true)
    (void)static_cast<void (SpectralModel::*)(std::vector<Real>)>(&Probe_SpectralModel::setLoadingFromVector); // upstream: public void SpectralModel::setLoadingFromVector(std::vector<Real>)
    (void)static_cast<void (SpectralModel::*)(std::vector<Real>)>(&Probe_SpectralModel::setLoadingShape); // upstream: public void SpectralModel::setLoadingShape(std::vector<Real>)
    (void)static_cast<void (SpectralModel::*)(std::vector<Real>, UInt)>(&Probe_SpectralModel::setVelocities); // upstream: public void SpectralModel::setVelocities(std::vector<Real>, UInt)
    (void)static_cast<void (SpectralModel::*)(Real)>(&Probe_SpectralModel::sinusoidalLoading); // upstream: public void SpectralModel::sinusoidalLoading(Real)
    (void)static_cast<void (SpectralModel::*)()>(&Probe_SpectralModel::updateDisplacements); // upstream: public void SpectralModel::updateDisplacements()
    (void)static_cast<void (SpectralModel::*)()>(&Probe_SpectralModel::updateLoads); // upstream: public void SpectralModel::updateLoads()
    (void)static_cast<void (SpectralModel::*)(Real *)>(&Probe_SpectralModel::updateLoads); // upstream: public void SpectralModel::updateLoads(Real *)
  }
};
// every virtual function of SpectralModel (and its bases) that a subclass can override
struct Probe_SpectralModel_overrides : SpectralModel {
};
static_assert(!std::is_abstract<Probe_SpectralModel_overrides>::value, "a subclass of SpectralModel that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public SpectralModel::SpectralModel() with 0 argument(s)
struct Probe_SpectralModel_ctor37 : SpectralModel { Probe_SpectralModel_ctor37() : SpectralModel() {} };
// public SpectralModel::SpectralModel(std::vector<UInt>, UInt, std::vector<Real>, Real, Real, Real, Real, Real, Real, UInt, UInt, const std::string &, const std::string = "./") with 12 argument(s)
struct Probe_SpectralModel_ctor38 : SpectralModel { Probe_SpectralModel_ctor38(std::vector<UInt> a0, UInt a1, std::vector<Real> a2, Real a3, Real a4, Real a5, Real a6, Real a7, Real a8, UInt a9, UInt a10, const std::string & a11) : SpectralModel(std::forward<std::vector<UInt>>(a0), std::forward<UInt>(a1), std::forward<std::vector<Real>>(a2), std::forward<Real>(a3), std::forward<Real>(a4), std::forward<Real>(a5), std::forward<Real>(a6), std::forward<Real>(a7), std::forward<Real>(a8), std::forward<UInt>(a9), std::forward<UInt>(a10), std::forward<const std::string &>(a11)) {} };
// public SpectralModel::SpectralModel(std::vector<UInt>, UInt, std::vector<Real>, Real, Real, Real, Real, Real, Real, UInt, UInt, const std::string &, const std::string = "./") with 13 argument(s)
struct Probe_SpectralModel_ctor39 : SpectralModel { Probe_SpectralModel_ctor39(std::vector<UInt> a0, UInt a1, std::vector<Real> a2, Real a3, Real a4, Real a5, Real a6, Real a7, Real a8, UInt a9, UInt a10, const std::string & a11, const std::string a12) : SpectralModel(std::forward<std::vector<UInt>>(a0), std::forward<UInt>(a1), std::forward<std::vector<Real>>(a2), std::forward<Real>(a3), std::forward<Real>(a4), std::forward<Real>(a5), std::forward<Real>(a6), std::forward<Real>(a7), std::forward<Real>(a8), std::forward<UInt>(a9), std::forward<UInt>(a10), std::forward<const std::string &>(a11), std::forward<const std::string>(a12)) {} };
// public SpectralModel::SpectralModel(std::vector<UInt>, UInt, std::vector<Real>, Real, Real, Real, UInt, const std::string &, const std::string = "./") with 8 argument(s)
struct Probe_SpectralModel_ctor40 : SpectralModel { Probe_SpectralModel_ctor40(std::vector<UInt> a0, UInt a1, std::vector<Real> a2, Real a3, Real a4, Real a5, UInt a6, const std::string & a7) : SpectralModel(std::forward<std::vector<UInt>>(a0), std::forward<UInt>(a1), std::forward<std::vector<Real>>(a2), std::forward<Real>(a3), std::forward<Real>(a4), std::forward<Real>(a5), std::forward<UInt>(a6), std::forward<const std::string &>(a7)) {} };
// public SpectralModel::SpectralModel(std::vector<UInt>, UInt, std::vector<Real>, Real, Real, Real, UInt, const std::string &, const std::string = "./") with 9 argument(s)
struct Probe_SpectralModel_ctor41 : SpectralModel { Probe_SpectralModel_ctor41(std::vector<UInt> a0, UInt a1, std::vector<Real> a2, Real a3, Real a4, Real a5, UInt a6, const std::string & a7, const std::string a8) : SpectralModel(std::forward<std::vector<UInt>>(a0), std::forward<UInt>(a1), std::forward<std::vector<Real>>(a2), std::forward<Real>(a3), std::forward<Real>(a4), std::forward<Real>(a5), std::forward<UInt>(a6), std::forward<const std::string &>(a7), std::forward<const std::string>(a8)) {} };
// public SpectralModel::SpectralModel(UInt, UInt, Real, Real, Real, Real, Real, Real, Real, UInt, UInt, const std::string &, const std::string = "./") with 12 argument(s)
struct Probe_SpectralModel_ctor42 : SpectralModel { Probe_SpectralModel_ctor42(UInt a0, UInt a1, Real a2, Real a3, Real a4, Real a5, Real a6, Real a7, Real a8, UInt a9, UInt a10, const std::string & a11) : SpectralModel(std::forward<UInt>(a0), std::forward<UInt>(a1), std::forward<Real>(a2), std::forward<Real>(a3), std::forward<Real>(a4), std::forward<Real>(a5), std::forward<Real>(a6), std::forward<Real>(a7), std::forward<Real>(a8), std::forward<UInt>(a9), std::forward<UInt>(a10), std::forward<const std::string &>(a11)) {} };
// public SpectralModel::SpectralModel(UInt, UInt, Real, Real, Real, Real, Real, Real, Real, UInt, UInt, const std::string &, const std::string = "./") with 13 argument(s)
struct Probe_SpectralModel_ctor43 : SpectralModel { Probe_SpectralModel_ctor43(UInt a0, UInt a1, Real a2, Real a3, Real a4, Real a5, Real a6, Real a7, Real a8, UInt a9, UInt a10, const std::string & a11, const std::string a12) : SpectralModel(std::forward<UInt>(a0), std::forward<UInt>(a1), std::forward<Real>(a2), std::forward<Real>(a3), std::forward<Real>(a4), std::forward<Real>(a5), std::forward<Real>(a6), std::forward<Real>(a7), std::forward<Real>(a8), std::forward<UInt>(a9), std::forward<UInt>(a10), std::forward<const std::string &>(a11), std::forward<const std::string>(a12)) {} };
// public SpectralModel::SpectralModel(UInt, UInt, Real, Real, Real, Real, UInt, const std::string &, const std::string = "./") with 8 argument(s)
struct Probe_SpectralModel_ctor44 : SpectralModel { Probe_SpectralModel_ctor44(UInt a0, UInt a1, Real a2, Real a3, Real a4, Real a5, UInt a6, const std::string & a7) : SpectralModel(std::forward<UInt>(a0), std::forward<UInt>(a1), std::forward<Real>(a2), std::forward<Real>(a3), std::forward<Real>(a4), std::forward<Real>(a5), std::forward<UInt>(a6), std::forward<const std::string &>(a7)) {} };
// public SpectralModel::SpectralModel(UInt, UInt, Real, Real, Real, Real, UInt, const std::string &, const std::string = "./") with 9 argument(s)
struct Probe_SpectralModel_ctor45 : SpectralModel { Probe_SpectralModel_ctor45(UInt a0, UInt a1, Real a2, Real a3, Real a4, Real a5, UInt a6, const std::string & a7, const std::string a8) : SpectralModel(std::forward<UInt>(a0), std::forward<UInt>(a1), std::forward<Real>(a2), std::forward<Real>(a3), std::forward<Real>(a4), std::forward<Real>(a5), std::forward<UInt>(a6), std::forward<const std::string &>(a7), std::forward<const std::string>(a8)) {} };

// class SurfingIntegrator : public Integrator
struct Probe_SurfingIntegrator : SurfingIntegrator {
  static void check() {
    static_assert(std::has_virtual_destructor<SurfingIntegrator>::value, "public virtual SurfingIntegrator::~SurfingIntegrator()");
    (void)static_cast<void (SurfingIntegrator::*)(Real)>(&Probe_SurfingIntegrator::compute); // upstream: public virtual void SurfingIntegrator::compute(Real)
  }
};
// every virtual function of SurfingIntegrator (and its bases) that a subclass can override
struct Probe_SurfingIntegrator_overrides : SurfingIntegrator {
  void compute(Real) override { throw 0; } // upstream: public virtual void SurfingIntegrator::compute(Real)
  void restart(std::fstream &, bool) override { throw 0; } // upstream: public virtual void Integrator::restart(std::fstream &, bool)
};
static_assert(!std::is_abstract<Probe_SurfingIntegrator_overrides>::value, "a subclass of SurfingIntegrator that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public SurfingIntegrator::SurfingIntegrator(UInt, IntegratorTypes, Real, Real, UInt, UInt) with 6 argument(s)
struct Probe_SurfingIntegrator_ctor46 : SurfingIntegrator { Probe_SurfingIntegrator_ctor46(UInt a0, IntegratorTypes a1, Real a2, Real a3, UInt a4, UInt a5) : SurfingIntegrator(std::forward<UInt>(a0), std::forward<IntegratorTypes>(a1), std::forward<Real>(a2), std::forward<Real>(a3), std::forward<UInt>(a4), std::forward<UInt>(a5)) {} };

// class ViscoelasticFormulation
struct Probe_ViscoelasticFormulation : ViscoelasticFormulation {
  static void check() {
    static_assert(std::has_virtual_destructor<ViscoelasticFormulation>::value, "public virtual ViscoelasticFormulation::~ViscoelasticFormulation()");
    (void)static_cast<Real (ViscoelasticFormulation::*)(Real, Real, Real)>(&Probe_ViscoelasticFormulation::getStrength); // upstream: public virtual Real ViscoelasticFormulation::getStrength(Real, Real, Real)
    (void)static_cast<Real (ViscoelasticFormulation::*)(Real, Real, Real)>(&Probe_ViscoelasticFormulation::getTangent); // upstream: public virtual Real ViscoelasticFormulation::getTangent(Real, Real, Real)
    (void)static_cast<const bool (ViscoelasticFormulation::*)()>(&Probe_ViscoelasticFormulation::isLimiting); // upstream: public virtual const bool ViscoelasticFormulation::isLimiting()
  }
};
// every virtual function of ViscoelasticFormulation (and its bases) that a subclass can override
struct Probe_ViscoelasticFormulation_overrides : ViscoelasticFormulation {
  Real getStrength(Real, Real, Real) override { throw 0; } // upstream: public virtual Real ViscoelasticFormulation::getStrength(Real, Real, Real)
  Real getTangent(Real, Real, Real) override { throw 0; } // upstream: public virtual Real ViscoelasticFormulation::getTangent(Real, Real, Real)
  const bool isLimiting() override { throw 0; } // upstream: public virtual const bool ViscoelasticFormulation::isLimiting()
};
static_assert(!std::is_abstract<Probe_ViscoelasticFormulation_overrides>::value, "a subclass of ViscoelasticFormulation that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public ViscoelasticFormulation::ViscoelasticFormulation() with 0 argument(s)
struct Probe_ViscoelasticFormulation_ctor47 : ViscoelasticFormulation { Probe_ViscoelasticFormulation_ctor47() : ViscoelasticFormulation() {} };

// class ViscoelasticPowerLawFormulation : public ViscoelasticFormulation
struct Probe_ViscoelasticPowerLawFormulation : ViscoelasticPowerLawFormulation {
  static void check() {
    static_assert(std::has_virtual_destructor<ViscoelasticPowerLawFormulation>::value, "public virtual ViscoelasticPowerLawFormulation::~ViscoelasticPowerLawFormulation()");
    (void)static_cast<Real (ViscoelasticPowerLawFormulation::*)(Real, Real, Real)>(&Probe_ViscoelasticPowerLawFormulation::getStrength); // upstream: public virtual Real ViscoelasticPowerLawFormulation::getStrength(Real, Real, Real)
    (void)static_cast<Real (ViscoelasticPowerLawFormulation::*)(Real, Real, Real)>(&Probe_ViscoelasticPowerLawFormulation::getTangent); // upstream: public virtual Real ViscoelasticPowerLawFormulation::getTangent(Real, Real, Real)
    (void)static_cast<const bool (ViscoelasticPowerLawFormulation::*)()>(&Probe_ViscoelasticPowerLawFormulation::isLimiting); // upstream: public virtual const bool ViscoelasticPowerLawFormulation::isLimiting()
  }
};
// every virtual function of ViscoelasticPowerLawFormulation (and its bases) that a subclass can override
struct Probe_ViscoelasticPowerLawFormulation_overrides : ViscoelasticPowerLawFormulation {
  Real getStrength(Real, Real, Real) override { throw 0; } // upstream: public virtual Real ViscoelasticPowerLawFormulation::getStrength(Real, Real, Real)
  Real getTangent(Real, Real, Real) override { throw 0; } // upstream: public virtual Real ViscoelasticPowerLawFormulation::getTangent(Real, Real, Real)
  const bool isLimiting() override { throw 0; } // upstream: public virtual const bool ViscoelasticPowerLawFormulation::isLimiting()
};
static_assert(!std::is_abstract<Probe_ViscoelasticPowerLawFormulation_overrides>::value, "a subclass of ViscoelasticPowerLawFormulation that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public ViscoelasticPowerLawFormulation::ViscoelasticPowerLawFormulation() with 0 argument(s)
struct Probe_ViscoelasticPowerLawFormulation_ctor48 : ViscoelasticPowerLawFormulation { Probe_ViscoelasticPowerLawFormulation_ctor48() : ViscoelasticPowerLawFormulation() {} };

// class ViscoelasticQuadraticFormulation : public ViscoelasticFormulation
struct Probe_ViscoelasticQuadraticFormulation : ViscoelasticQuadraticFormulation {
  static void check() {
    static_assert(std::has_virtual_destructor<ViscoelasticQuadraticFormulation>::value, "public virtual ViscoelasticQuadraticFormulation::~ViscoelasticQuadraticFormulation()");
    (void)static_cast<Real (ViscoelasticQuadraticFormulation::*)(Real, Real, Real)>(&Probe_ViscoelasticQuadraticFormulation::getStrength); // upstream: public virtual Real ViscoelasticQuadraticFormulation::getStrength(Real, Real, Real)
    (void)static_cast<Real (ViscoelasticQuadraticFormulation::*)(Real, Real, Real)>(&Probe_ViscoelasticQuadraticFormulation::getTangent); // upstream: public virtual Real ViscoelasticQuadraticFormulation::getTangent(Real, Real, Real)
    (void)static_cast<const bool (ViscoelasticQuadraticFormulation::*)()>(&Probe_ViscoelasticQuadraticFormulation::isLimiting); // upstream: public virtual const bool ViscoelasticQuadraticFormulation::isLimiting()
  }
};
// every virtual function of ViscoelasticQuadraticFormulation (and its bases) that a subclass can override
struct Probe_ViscoelasticQuadraticFormulation_overrides : ViscoelasticQuadraticFormulation {
  Real getStrength(Real, Real, Real) override { throw 0; } // upstream: public virtual Real ViscoelasticQuadraticFormulation::getStrength(Real, Real, Real)
  Real getTangent(Real, Real, Real) override { throw 0; } // upstream: public virtual Real ViscoelasticQuadraticFormulation::getTangent(Real, Real, Real)
  const bool isLimiting() override { throw 0; } // upstream: public virtual const bool ViscoelasticQuadraticFormulation::isLimiting()
};
static_assert(!std::is_abstract<Probe_ViscoelasticQuadraticFormulation_overrides>::value, "a subclass of ViscoelasticQuadraticFormulation that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public ViscoelasticQuadraticFormulation::ViscoelasticQuadraticFormulation() with 0 argument(s)
struct Probe_ViscoelasticQuadraticFormulation_ctor49 : ViscoelasticQuadraticFormulation { Probe_ViscoelasticQuadraticFormulation_ctor49() : ViscoelasticQuadraticFormulation() {} };

// template<FractureLawType > class Interfacer : public DataRegister
struct Probe_Interfacer__linear_coupled_cohesive : Interfacer<_linear_coupled_cohesive> {
  static void check() {
    static_assert(std::has_virtual_destructor<Interfacer<_linear_coupled_cohesive>>::value, "public virtual Interfacer::~Interfacer()");
    (void)static_cast<void (Interfacer<_linear_coupled_cohesive>::*)(std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>)>(&Probe_Interfacer__linear_coupled_cohesive::createHeterogeneousInterface); // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__linear_coupled_cohesive &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 2 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__linear_coupled_cohesive &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 3 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__linear_coupled_cohesive &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 4 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__linear_coupled_cohesive &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 5 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)static_cast<void (Interfacer<_linear_coupled_cohesive>::*)()>(&Probe_Interfacer__linear_coupled_cohesive::createIncohIntfc); // upstream: public void Interfacer::createIncohIntfc()
    (void)static_cast<void (Interfacer<_linear_coupled_cohesive>::*)(Real, Real, Real, Real, Real, Real)>(&Probe_Interfacer__linear_coupled_cohesive::createNormalDistributedInterface); // upstream: public void Interfacer::createNormalDistributedInterface(Real, Real, Real, Real, Real, Real)
    (void)static_cast<UInt (Interfacer<_linear_coupled_cohesive>::*)(Real, Real, Real, Real, Real, Real, Real, Real)>(&Probe_Interfacer__linear_coupled_cohesive::createOneXStripe); // upstream: public UInt Interfacer::createOneXStripe(Real, Real, Real, Real, Real, Real, Real, Real)
    (void)static_cast<void (Interfacer<_linear_coupled_cohesive>::*)(Real, Real, Real, Real, Real, Real, std::vector<Real>, Real, Real)>(&Probe_Interfacer__linear_coupled_cohesive::createRightPropagatingCrackRoundAsp); // upstream: public void Interfacer::createRightPropagatingCrackRoundAsp(Real, Real, Real, Real, Real, Real, std::vector<Real>, Real, Real = 1.)
    (void)sizeof((std::declval<Probe_Interfacer__linear_coupled_cohesive &>().createRightPropagatingCrackRoundAsp(std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<std::vector<Real>>(), std::declval<Real>()), 0)); // defaults after argument 8 // upstream: public void Interfacer::createRightPropagatingCrackRoundAsp(Real, Real, Real, Real, Real, Real, std::vector<Real>, Real, Real = 1.)
    (void)static_cast<void (Interfacer<_linear_coupled_cohesive>::*)(Real, Real, UInt, Real, Real, Real, Real, bool)>(&Probe_Interfacer__linear_coupled_cohesive::createThroughArea); // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__linear_coupled_cohesive &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>()), 0)); // defaults after argument 3 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__linear_coupled_cohesive &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>()), 0)); // defaults after argument 4 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__linear_coupled_cohesive &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 5 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__linear_coupled_cohesive &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 6 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__linear_coupled_cohesive &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 7 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)static_cast<void (Interfacer<_linear_coupled_cohesive>::*)(Real, Real, Real, Real, Real)>(&Probe_Interfacer__linear_coupled_cohesive::createThroughCenteredCrack); // upstream: public void Interfacer::createThroughCenteredCrack(Real, Real, Real, Real, Real)
    (void)static_cast<void (Interfacer<_linear_coupled_cohesive>::*)(Real, Real)>(&Probe_Interfacer__linear_coupled_cohesive::createThroughCrack); // upstream: public void Interfacer::createThroughCrack(Real, Real)
    (void)static_cast<void (Interfacer<_linear_coupled_cohesive>::*)(Real, Real, Real, Real, Real)>(&Probe_Interfacer__linear_coupled_cohesive::createThroughLeftSidedCrack); // upstream: public void Interfacer::createThroughLeftSidedCrack(Real, Real, Real, Real, Real)
    (void)static_cast<UInt (Interfacer<_linear_coupled_cohesive>::*)(Real, Real, Real, Real, Real, Real, Real, bool)>(&Probe_Interfacer__linear_coupled_cohesive::createThroughMultiPolAsperity); // upstream: public UInt Interfacer::createThroughMultiPolAsperity(Real, Real, Real, Real, Real, Real, Real, bool)
    (void)static_cast<void (Interfacer<_linear_coupled_cohesive>::*)(Real, Real, Real, Real, Real, Real, bool)>(&Probe_Interfacer__linear_coupled_cohesive::createThroughPolarAsperity); // upstream: public void Interfacer::createThroughPolarAsperity(Real, Real, Real, Real, Real, Real, bool)
    (void)static_cast<void (Interfacer<_linear_coupled_cohesive>::*)(Real, Real)>(&Probe_Interfacer__linear_coupled_cohesive::createThroughWall); // upstream: public void Interfacer::createThroughWall(Real, Real)
    (void)static_cast<void (Interfacer<_linear_coupled_cohesive>::*)()>(&Probe_Interfacer__linear_coupled_cohesive::createUniformInterface); // upstream: public void Interfacer::createUniformInterface()
    (void)static_cast<void (Interfacer<_linear_coupled_cohesive>::*)(std::string, std::string, std::string)>(&Probe_Interfacer__linear_coupled_cohesive::insertPatternfromFile); // upstream: public void Interfacer::insertPatternfromFile(std::string, std::string, std::string = "None")
    (void)sizeof((std::declval<Probe_Interfacer__linear_coupled_cohesive &>().insertPatternfromFile(std::declval<std::string>(), std::declval<std::string>()), 0)); // defaults after argument 2 // upstream: public void Interfacer::insertPatternfromFile(std::string, std::string, std::string = "None")
    (void)static_cast<void (Interfacer<_linear_coupled_cohesive>::*)(std::string, UInt)>(&Probe_Interfacer__linear_coupled_cohesive::insertPatternfromFile); // upstream: public void Interfacer::insertPatternfromFile(std::string, UInt = 0)
    (void)sizeof((std::declval<Probe_Interfacer__linear_coupled_cohesive &>().insertPatternfromFile(std::declval<std::string>()), 0)); // defaults after argument 1 // upstream: public void Interfacer::insertPatternfromFile(std::string, UInt = 0)
  }
};
// every virtual function of Interfacer<_linear_coupled_cohesive> (and its bases) that a subclass can override
struct Probe_Interfacer__linear_coupled_cohesive_overrides : Interfacer<_linear_coupled_cohesive> {
};
static_assert(!std::is_abstract<Probe_Interfacer__linear_coupled_cohesive_overrides>::value, "a subclass of Interfacer<_linear_coupled_cohesive> that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public Interfacer::Interfacer(SpectralModel &) with 1 argument(s)
struct Probe_Interfacer__linear_coupled_cohesive_ctor50 : Interfacer<_linear_coupled_cohesive> { Probe_Interfacer__linear_coupled_cohesive_ctor50(SpectralModel & a0) : Interfacer<_linear_coupled_cohesive>(std::forward<SpectralModel &>(a0)) {} };

// template<FractureLawType > class Interfacer : public DataRegister
struct Probe_Interfacer__viscoelastic_coupled_cohesive : Interfacer<_viscoelastic_coupled_cohesive> {
  static void check() {
    static_assert(std::has_virtual_destructor<Interfacer<_viscoelastic_coupled_cohesive>>::value, "public virtual Interfacer::~Interfacer()");
    (void)static_cast<void (Interfacer<_viscoelastic_coupled_cohesive>::*)(std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>)>(&Probe_Interfacer__viscoelastic_coupled_cohesive::createHeterogeneousInterface); // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__viscoelastic_coupled_cohesive &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 2 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__viscoelastic_coupled_cohesive &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 3 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__viscoelastic_coupled_cohesive &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 4 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__viscoelastic_coupled_cohesive &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 5 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)static_cast<void (Interfacer<_viscoelastic_coupled_cohesive>::*)()>(&Probe_Interfacer__viscoelastic_coupled_cohesive::createIncohIntfc); // upstream: public void Interfacer::createIncohIntfc()
    (void)static_cast<void (Interfacer<_viscoelastic_coupled_cohesive>::*)(Real, Real, Real, Real, Real, Real)>(&Probe_Interfacer__viscoelastic_coupled_cohesive::createNormalDistributedInterface); // upstream: public void Interfacer::createNormalDistributedInterface(Real, Real, Real, Real, Real, Real)
    (void)static_cast<UInt (Interfacer<_viscoelastic_coupled_cohesive>::*)(Real, Real, Real, Real, Real, Real, Real, Real)>(&Probe_Interfacer__viscoelastic_coupled_cohesive::createOneXStripe); // upstream: public UInt Interfacer::createOneXStripe(Real, Real, Real, Real, Real, Real, Real, Real)
    (void)static_cast<void (Interfacer<_viscoelastic_coupled_cohesive>::*)(Real, Real, Real, Real, Real, Real, std::vector<Real>, Real, Real)>(&Probe_Interfacer__viscoelastic_coupled_cohesive::createRightPropagatingCrackRoundAsp); // upstream: public void Interfacer::createRightPropagatingCrackRoundAsp(Real, Real, Real, Real, Real, Real, std::vector<Real>, Real, Real = 1.)
    (void)sizeof((std::declval<Probe_Interfacer__viscoelastic_coupled_cohesive &>().createRightPropagatingCrackRoundAsp(std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<std::vector<Real>>(), std::declval<Real>()), 0)); // defaults after argument 8 // upstream: public void Interfacer::createRightPropagatingCrackRoundAsp(Real, Real, Real, Real, Real, Real, std::vector<Real>, Real, Real = 1.)
    (void)static_cast<void (Interfacer<_viscoelastic_coupled_cohesive>::*)(Real, Real, UInt, Real, Real, Real, Real, bool)>(&Probe_Interfacer__viscoelastic_coupled_cohesive::createThroughArea); // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__viscoelastic_coupled_cohesive &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>()), 0)); // defaults after argument 3 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__viscoelastic_coupled_cohesive &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>()), 0)); // defaults after argument 4 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__viscoelastic_coupled_cohesive &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 5 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__viscoelastic_coupled_cohesive &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 6 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__viscoelastic_coupled_cohesive &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 7 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)static_cast<void (Interfacer<_viscoelastic_coupled_cohesive>::*)(Real, Real, Real, Real, Real)>(&Probe_Interfacer__viscoelastic_coupled_cohesive::createThroughCenteredCrack); // upstream: public void Interfacer::createThroughCenteredCrack(Real, Real, Real, Real, Real)
    (void)static_cast<void (Interfacer<_viscoelastic_coupled_cohesive>::*)(Real, Real)>(&Probe_Interfacer__viscoelastic_coupled_cohesive::createThroughCrack); // upstream: public void Interfacer::createThroughCrack(Real, Real)
    (void)static_cast<void (Interfacer<_viscoelastic_coupled_cohesive>::*)(Real, Real, Real, Real, Real)>(&Probe_Interfacer__viscoelastic_coupled_cohesive::createThroughLeftSidedCrack); // upstream: public void Interfacer::createThroughLeftSidedCrack(Real, Real, Real, Real, Real)
    (void)static_cast<UInt (Interfacer<_viscoelastic_coupled_cohesive>::*)(Real, Real, Real, Real, Real, Real, Real, bool)>(&Probe_Interfacer__viscoelastic_coupled_cohesive::createThroughMultiPolAsperity); // upstream: public UInt Interfacer::createThroughMultiPolAsperity(Real, Real, Real, Real, Real, Real, Real, bool)
    (void)static_cast<void (Interfacer<_viscoelastic_coupled_cohesive>::*)(Real, Real, Real, Real, Real, Real, bool)>(&Probe_Interfacer__viscoelastic_coupled_cohesive::createThroughPolarAsperity); // upstream: public void Interfacer::createThroughPolarAsperity(Real, Real, Real, Real, Real, Real, bool)
    (void)static_cast<void (Interfacer<_viscoelastic_coupled_cohesive>::*)(Real, Real)>(&Probe_Interfacer__viscoelastic_coupled_cohesive::createThroughWall); // upstream: public void Interfacer::createThroughWall(Real, Real)
    (void)static_cast<void (Interfacer<_viscoelastic_coupled_cohesive>::*)()>(&Probe_Interfacer__viscoelastic_coupled_cohesive::createUniformInterface); // upstream: public void Interfacer::createUniformInterface()
    (void)static_cast<void (Interfacer<_viscoelastic_coupled_cohesive>::*)(std::string, std::string, std::string)>(&Probe_Interfacer__viscoelastic_coupled_cohesive::insertPatternfromFile); // upstream: public void Interfacer::insertPatternfromFile(std::string, std::string, std::string = "None")
    (void)sizeof((std::declval<Probe_Interfacer__viscoelastic_coupled_cohesive &>().insertPatternfromFile(std::declval<std::string>(), std::declval<std::string>()), 0)); // defaults after argument 2 // upstream: public void Interfacer::insertPatternfromFile(std::string, std::string, std::string = "None")
    (void)static_cast<void (Interfacer<_viscoelastic_coupled_cohesive>::*)(std::string, UInt)>(&Probe_Interfacer__viscoelastic_coupled_cohesive::insertPatternfromFile); // upstream: public void Interfacer::insertPatternfromFile(std::string, UInt = 0)
    (void)sizeof((std::declval<Probe_Interfacer__viscoelastic_coupled_cohesive &>().insertPatternfromFile(std::declval<std::string>()), 0)); // defaults after argument 1 // upstream: public void Interfacer::insertPatternfromFile(std::string, UInt = 0)
  }
};
// every virtual function of Interfacer<_viscoelastic_coupled_cohesive> (and its bases) that a subclass can override
struct Probe_Interfacer__viscoelastic_coupled_cohesive_overrides : Interfacer<_viscoelastic_coupled_cohesive> {
};
static_assert(!std::is_abstract<Probe_Interfacer__viscoelastic_coupled_cohesive_overrides>::value, "a subclass of Interfacer<_viscoelastic_coupled_cohesive> that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public Interfacer::Interfacer(SpectralModel &) with 1 argument(s)
struct Probe_Interfacer__viscoelastic_coupled_cohesive_ctor51 : Interfacer<_viscoelastic_coupled_cohesive> { Probe_Interfacer__viscoelastic_coupled_cohesive_ctor51(SpectralModel & a0) : Interfacer<_viscoelastic_coupled_cohesive>(std::forward<SpectralModel &>(a0)) {} };

// template<FractureLawType > class Interfacer : public DataRegister
struct Probe_Interfacer__rate_and_state : Interfacer<_rate_and_state> {
  static void check() {
    static_assert(std::has_virtual_destructor<Interfacer<_rate_and_state>>::value, "public virtual Interfacer::~Interfacer()");
    (void)static_cast<void (Interfacer<_rate_and_state>::*)(std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>)>(&Probe_Interfacer__rate_and_state::createHeterogeneousInterface); // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__rate_and_state &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 2 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__rate_and_state &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 3 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__rate_and_state &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 4 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__rate_and_state &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 5 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)static_cast<void (Interfacer<_rate_and_state>::*)()>(&Probe_Interfacer__rate_and_state::createIncohIntfc); // upstream: public void Interfacer::createIncohIntfc()
    (void)static_cast<void (Interfacer<_rate_and_state>::*)(Real, Real, Real, Real, Real, Real)>(&Probe_Interfacer__rate_and_state::createNormalDistributedInterface); // upstream: public void Interfacer::createNormalDistributedInterface(Real, Real, Real, Real, Real, Real)
    (void)static_cast<UInt (Interfacer<_rate_and_state>::*)(Real, Real, Real, Real, Real, Real, Real, Real)>(&Probe_Interfacer__rate_and_state::createOneXStripe); // upstream: public UInt Interfacer::createOneXStripe(Real, Real, Real, Real, Real, Real, Real, Real)
    (void)static_cast<void (Interfacer<_rate_and_state>::*)(Real, Real, Real, Real, Real, Real, std::vector<Real>, Real, Real)>(&Probe_Interfacer__rate_and_state::createRightPropagatingCrackRoundAsp); // upstream: public void Interfacer::createRightPropagatingCrackRoundAsp(Real, Real, Real, Real, Real, Real, std::vector<Real>, Real, Real = 1.)
    (void)sizeof((std::declval<Probe_Interfacer__rate_and_state &>().createRightPropagatingCrackRoundAsp(std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<std::vector<Real>>(), std::declval<Real>()), 0)); // defaults after argument 8 // upstream: public void Interfacer::createRightPropagatingCrackRoundAsp(Real, Real, Real, Real, Real, Real, std::vector<Real>, Real, Real = 1.)
    (void)static_cast<void (Interfacer<_rate_and_state>::*)(Real, Real, UInt, Real, Real, Real, Real, bool)>(&Probe_Interfacer__rate_and_state::createThroughArea); // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>()), 0)); // defaults after argument 3 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>()), 0)); // defaults after argument 4 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 5 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 6 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 7 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)static_cast<void (Interfacer<_rate_and_state>::*)(Real, Real, Real, Real, Real)>(&Probe_Interfacer__rate_and_state::createThroughCenteredCrack); // upstream: public void Interfacer::createThroughCenteredCrack(Real, Real, Real, Real, Real)
    (void)static_cast<void (Interfacer<_rate_and_state>::*)(Real, Real)>(&Probe_Interfacer__rate_and_state::createThroughCrack); // upstream: public void Interfacer::createThroughCrack(Real, Real)
    (void)static_cast<void (Interfacer<_rate_and_state>::*)(Real, Real, Real, Real, Real)>(&Probe_Interfacer__rate_and_state::createThroughLeftSidedCrack); // upstream: public void Interfacer::createThroughLeftSidedCrack(Real, Real, Real, Real, Real)
    (void)static_cast<UInt (Interfacer<_rate_and_state>::*)(Real, Real, Real, Real, Real, Real, Real, bool)>(&Probe_Interfacer__rate_and_state::createThroughMultiPolAsperity); // upstream: public UInt Interfacer::createThroughMultiPolAsperity(Real, Real, Real, Real, Real, Real, Real, bool)
    (void)static_cast<void (Interfacer<_rate_and_state>::*)(Real, Real, Real, Real, Real, Real, bool)>(&Probe_Interfacer__rate_and_state::createThroughPolarAsperity); // upstream: public void Interfacer::createThroughPolarAsperity(Real, Real, Real, Real, Real, Real, bool)
    (void)static_cast<void (Interfacer<_rate_and_state>::*)(Real, Real)>(&Probe_Interfacer__rate_and_state::createThroughWall); // upstream: public void Interfacer::createThroughWall(Real, Real)
    (void)static_cast<void (Interfacer<_rate_and_state>::*)()>(&Probe_Interfacer__rate_and_state::createUniformInterface); // upstream: public void Interfacer::createUniformInterface()
    (void)static_cast<void (Interfacer<_rate_and_state>::*)(std::string, std::string, std::string)>(&Probe_Interfacer__rate_and_state::insertPatternfromFile); // upstream: public void Interfacer::insertPatternfromFile(std::string, std::string, std::string = "None")
    (void)sizeof((std::declval<Probe_Interfacer__rate_and_state &>().insertPatternfromFile(std::declval<std::string>(), std::declval<std::string>()), 0)); // defaults after argument 2 // upstream: public void Interfacer::insertPatternfromFile(std::string, std::string, std::string = "None")
    (void)static_cast<void (Interfacer<_rate_and_state>::*)(std::string, UInt)>(&Probe_Interfacer__rate_and_state::insertPatternfromFile); // upstream: public void Interfacer::insertPatternfromFile(std::string, UInt = 0)
    (void)sizeof((std::declval<Probe_Interfacer__rate_and_state &>().insertPatternfromFile(std::declval<std::string>()), 0)); // defaults after argument 1 // upstream: public void Interfacer::insertPatternfromFile(std::string, UInt = 0)
  }
};
// every virtual function of Interfacer<_rate_and_state> (and its bases) that a subclass can override
struct Probe_Interfacer__rate_and_state_overrides : Interfacer<_rate_and_state> {
};
static_assert(!std::is_abstract<Probe_Interfacer__rate_and_state_overrides>::value, "a subclass of Interfacer<_rate_and_state> that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public Interfacer::Interfacer(SpectralModel &) with 1 argument(s)
struct Probe_Interfacer__rate_and_state_ctor52 : Interfacer<_rate_and_state> { Probe_Interfacer__rate_and_state_ctor52(SpectralModel & a0) : Interfacer<_rate_and_state>(std::forward<SpectralModel &>(a0)) {} };

// template<FractureLawType > class Interfacer : public DataRegister
struct Probe_Interfacer__weakening_rate_and_state : Interfacer<_weakening_rate_and_state> {
  static void check() {
    static_assert(std::has_virtual_destructor<Interfacer<_weakening_rate_and_state>>::value, "public virtual Interfacer::~Interfacer()");
    (void)static_cast<void (Interfacer<_weakening_rate_and_state>::*)(std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>)>(&Probe_Interfacer__weakening_rate_and_state::createHeterogeneousInterface); // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__weakening_rate_and_state &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 2 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__weakening_rate_and_state &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 3 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__weakening_rate_and_state &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 4 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__weakening_rate_and_state &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 5 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)static_cast<void (Interfacer<_weakening_rate_and_state>::*)()>(&Probe_Interfacer__weakening_rate_and_state::createIncohIntfc); // upstream: public void Interfacer::createIncohIntfc()
    (void)static_cast<void (Interfacer<_weakening_rate_and_state>::*)(Real, Real, Real, Real, Real, Real)>(&Probe_Interfacer__weakening_rate_and_state::createNormalDistributedInterface); // upstream: public void Interfacer::createNormalDistributedInterface(Real, Real, Real, Real, Real, Real)
    (void)static_cast<UInt (Interfacer<_weakening_rate_and_state>::*)(Real, Real, Real, Real, Real, Real, Real, Real)>(&Probe_Interfacer__weakening_rate_and_state::createOneXStripe); // upstream: public UInt Interfacer::createOneXStripe(Real, Real, Real, Real, Real, Real, Real, Real)
    (void)static_cast<void (Interfacer<_weakening_rate_and_state>::*)(Real, Real, Real, Real, Real, Real, std::vector<Real>, Real, Real)>(&Probe_Interfacer__weakening_rate_and_state::createRightPropagatingCrackRoundAsp); // upstream: public void Interfacer::createRightPropagatingCrackRoundAsp(Real, Real, Real, Real, Real, Real, std::vector<Real>, Real, Real = 1.)
    (void)sizeof((std::declval<Probe_Interfacer__weakening_rate_and_state &>().createRightPropagatingCrackRoundAsp(std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<std::vector<Real>>(), std::declval<Real>()), 0)); // defaults after argument 8 // upstream: public void Interfacer::createRightPropagatingCrackRoundAsp(Real, Real, Real, Real, Real, Real, std::vector<Real>, Real, Real = 1.)
    (void)static_cast<void (Interfacer<_weakening_rate_and_state>::*)(Real, Real, UInt, Real, Real, Real, Real, bool)>(&Probe_Interfacer__weakening_rate_and_state::createThroughArea); // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__weakening_rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>()), 0)); // defaults after argument 3 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__weakening_rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>()), 0)); // defaults after argument 4 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__weakening_rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 5 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__weakening_rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 6 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__weakening_rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 7 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)static_cast<void (Interfacer<_weakening_rate_and_state>::*)(Real, Real, Real, Real, Real)>(&Probe_Interfacer__weakening_rate_and_state::createThroughCenteredCrack); // upstream: public void Interfacer::createThroughCenteredCrack(Real, Real, Real, Real, Real)
    (void)static_cast<void (Interfacer<_weakening_rate_and_state>::*)(Real, Real)>(&Probe_Interfacer__weakening_rate_and_state::createThroughCrack); // upstream: public void Interfacer::createThroughCrack(Real, Real)
    (void)static_cast<void (Interfacer<_weakening_rate_and_state>::*)(Real, Real, Real, Real, Real)>(&Probe_Interfacer__weakening_rate_and_state::createThroughLeftSidedCrack); // upstream: public void Interfacer::createThroughLeftSidedCrack(Real, Real, Real, Real, Real)
    (void)static_cast<UInt (Interfacer<_weakening_rate_and_state>::*)(Real, Real, Real, Real, Real, Real, Real, bool)>(&Probe_Interfacer__weakening_rate_and_state::createThroughMultiPolAsperity); // upstream: public UInt Interfacer::createThroughMultiPolAsperity(Real, Real, Real, Real, Real, Real, Real, bool)
    (void)static_cast<void (Interfacer<_weakening_rate_and_state>::*)(Real, Real, Real, Real, Real, Real, bool)>(&Probe_Interfacer__weakening_rate_and_state::createThroughPolarAsperity); // upstream: public void Interfacer::createThroughPolarAsperity(Real, Real, Real, Real, Real, Real, bool)
    (void)static_cast<void (Interfacer<_weakening_rate_and_state>::*)(Real, Real)>(&Probe_Interfacer__weakening_rate_and_state::createThroughWall); // upstream: public void Interfacer::createThroughWall(Real, Real)
    (void)static_cast<void (Interfacer<_weakening_rate_and_state>::*)()>(&Probe_Interfacer__weakening_rate_and_state::createUniformInterface); // upstream: public void Interfacer::createUniformInterface()
    (void)static_cast<void (Interfacer<_weakening_rate_and_state>::*)(std::string, std::string, std::string)>(&Probe_Interfacer__weakening_rate_and_state::insertPatternfromFile); // upstream: public void Interfacer::insertPatternfromFile(std::string, std::string, std::string = "None")
    (void)sizeof((std::declval<Probe_Interfacer__weakening_rate_and_state &>().insertPatternfromFile(std::declval<std::string>(), std::declval<std::string>()), 0)); // defaults after argument 2 // upstream: public void Interfacer::insertPatternfromFile(std::string, std::string, std::string = "None")
    (void)static_cast<void (Interfacer<_weakening_rate_and_state>::*)(std::string, UInt)>(&Probe_Interfacer__weakening_rate_and_state::insertPatternfromFile); // upstream: public void Interfacer::insertPatternfromFile(std::string, UInt = 0)
    (void)sizeof((std::declval<Probe_Interfacer__weakening_rate_and_state &>().insertPatternfromFile(std::declval<std::string>()), 0)); // defaults after argument 1 // upstream: public void Interfacer::insertPatternfromFile(std::string, UInt = 0)
  }
};
// every virtual function of Interfacer<_weakening_rate_and_state> (and its bases) that a subclass can override
struct Probe_Interfacer__weakening_rate_and_state_overrides : Interfacer<_weakening_rate_and_state> {
};
static_assert(!std::is_abstract<Probe_Interfacer__weakening_rate_and_state_overrides>::value, "a subclass of Interfacer<_weakening_rate_and_state> that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public Interfacer::Interfacer(SpectralModel &) with 1 argument(s)
struct Probe_Interfacer__weakening_rate_and_state_ctor53 : Interfacer<_weakening_rate_and_state> { Probe_Interfacer__weakening_rate_and_state_ctor53(SpectralModel & a0) : Interfacer<_weakening_rate_and_state>(std::forward<SpectralModel &>(a0)) {} };

// template<FractureLawType > class Interfacer : public DataRegister
struct Probe_Interfacer__regularized_rate_and_state : Interfacer<_regularized_rate_and_state> {
  static void check() {
    static_assert(std::has_virtual_destructor<Interfacer<_regularized_rate_and_state>>::value, "public virtual Interfacer::~Interfacer()");
    (void)static_cast<void (Interfacer<_regularized_rate_and_state>::*)(std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>)>(&Probe_Interfacer__regularized_rate_and_state::createHeterogeneousInterface); // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__regularized_rate_and_state &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 2 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__regularized_rate_and_state &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 3 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__regularized_rate_and_state &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 4 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__regularized_rate_and_state &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 5 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)static_cast<void (Interfacer<_regularized_rate_and_state>::*)()>(&Probe_Interfacer__regularized_rate_and_state::createIncohIntfc); // upstream: public void Interfacer::createIncohIntfc()
    (void)static_cast<void (Interfacer<_regularized_rate_and_state>::*)(Real, Real, Real, Real, Real, Real)>(&Probe_Interfacer__regularized_rate_and_state::createNormalDistributedInterface); // upstream: public void Interfacer::createNormalDistributedInterface(Real, Real, Real, Real, Real, Real)
    (void)static_cast<UInt (Interfacer<_regularized_rate_and_state>::*)(Real, Real, Real, Real, Real, Real, Real, Real)>(&Probe_Interfacer__regularized_rate_and_state::createOneXStripe); // upstream: public UInt Interfacer::createOneXStripe(Real, Real, Real, Real, Real, Real, Real, Real)
    (void)static_cast<void (Interfacer<_regularized_rate_and_state>::*)(Real, Real, Real, Real, Real, Real, std::vector<Real>, Real, Real)>(&Probe_Interfacer__regularized_rate_and_state::createRightPropagatingCrackRoundAsp); // upstream: public void Interfacer::createRightPropagatingCrackRoundAsp(Real, Real, Real, Real, Real, Real, std::vector<Real>, Real, Real = 1.)
    (void)sizeof((std::declval<Probe_Interfacer__regularized_rate_and_state &>().createRightPropagatingCrackRoundAsp(std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<std::vector<Real>>(), std::declval<Real>()), 0)); // defaults after argument 8 // upstream: public void Interfacer::createRightPropagatingCrackRoundAsp(Real, Real, Real, Real, Real, Real, std::vector<Real>, Real, Real = 1.)
    (void)static_cast<void (Interfacer<_regularized_rate_and_state>::*)(Real, Real, UInt, Real, Real, Real, Real, bool)>(&Probe_Interfacer__regularized_rate_and_state::createThroughArea); // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__regularized_rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>()), 0)); // defaults after argument 3 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__regularized_rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>()), 0)); // defaults after argument 4 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__regularized_rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 5 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__regularized_rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 6 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__regularized_rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 7 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)static_cast<void (Interfacer<_regularized_rate_and_state>::*)(Real, Real, Real, Real, Real)>(&Probe_Interfacer__regularized_rate_and_state::createThroughCenteredCrack); // upstream: public void Interfacer::createThroughCenteredCrack(Real, Real, Real, Real, Real)
    (void)static_cast<void (Interfacer<_regularized_rate_and_state>::*)(Real, Real)>(&Probe_Interfacer__regularized_rate_and_state::createThroughCrack); // upstream: public void Interfacer::createThroughCrack(Real, Real)
    (void)static_cast<void (Interfacer<_regularized_rate_and_state>::*)(Real, Real, Real, Real, Real)>(&Probe_Interfacer__regularized_rate_and_state::createThroughLeftSidedCrack); // upstream: public void Interfacer::createThroughLeftSidedCrack(Real, Real, Real, Real, Real)
    (void)static_cast<UInt (Interfacer<_regularized_rate_and_state>::*)(Real, Real, Real, Real, Real, Real, Real, bool)>(&Probe_Interfacer__regularized_rate_and_state::createThroughMultiPolAsperity); // upstream: public UInt Interfacer::createThroughMultiPolAsperity(Real, Real, Real, Real, Real, Real, Real, bool)
    (void)static_cast<void (Interfacer<_regularized_rate_and_state>::*)(Real, Real, Real, Real, Real, Real, bool)>(&Probe_Interfacer__regularized_rate_and_state::createThroughPolarAsperity); // upstream: public void Interfacer::createThroughPolarAsperity(Real, Real, Real, Real, Real, Real, bool)
    (void)static_cast<void (Interfacer<_regularized_rate_and_state>::*)(Real, Real)>(&Probe_Interfacer__regularized_rate_and_state::createThroughWall); // upstream: public void Interfacer::createThroughWall(Real, Real)
    (void)static_cast<void (Interfacer<_regularized_rate_and_state>::*)()>(&Probe_Interfacer__regularized_rate_and_state::createUniformInterface); // upstream: public void Interfacer::createUniformInterface()
    (void)static_cast<void (Interfacer<_regularized_rate_and_state>::*)(std::string, std::string, std::string)>(&Probe_Interfacer__regularized_rate_and_state::insertPatternfromFile); // upstream: public void Interfacer::insertPatternfromFile(std::string, std::string, std::string = "None")
    (void)sizeof((std::declval<Probe_Interfacer__regularized_rate_and_state &>().insertPatternfromFile(std::declval<std::string>(), std::declval<std::string>()), 0)); // defaults after argument 2 // upstream: public void Interfacer::insertPatternfromFile(std::string, std::string, std::string = "None")
    (void)static_cast<void (Interfacer<_regularized_rate_and_state>::*)(std::string, UInt)>(&Probe_Interfacer__regularized_rate_and_state::insertPatternfromFile); // upstream: public void Interfacer::insertPatternfromFile(std::string, UInt = 0)
    (void)sizeof((std::declval<Probe_Interfacer__regularized_rate_and_state &>().insertPatternfromFile(std::declval<std::string>()), 0)); // defaults after argument 1 // upstream: public void Interfacer::insertPatternfromFile(std::string, UInt = 0)
  }
};
// every virtual function of Interfacer<_regularized_rate_and_state> (and its bases) that a subclass can override
struct Probe_Interfacer__regularized_rate_and_state_overrides : Interfacer<_regularized_rate_and_state> {
};
static_assert(!std::is_abstract<Probe_Interfacer__regularized_rate_and_state_overrides>::value, "a subclass of Interfacer<_regularized_rate_and_state> that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public Interfacer::Interfacer(SpectralModel &) with 1 argument(s)
struct Probe_Interfacer__regularized_rate_and_state_ctor54 : Interfacer<_regularized_rate_and_state> { Probe_Interfacer__regularized_rate_and_state_ctor54(SpectralModel & a0) : Interfacer<_regularized_rate_and_state>(std::forward<SpectralModel &>(a0)) {} };

// template<FractureLawType > class Interfacer : public DataRegister
struct Probe_Interfacer__regularized_weakening_rate_and_state : Interfacer<_regularized_weakening_rate_and_state> {
  static void check() {
    static_assert(std::has_virtual_destructor<Interfacer<_regularized_weakening_rate_and_state>>::value, "public virtual Interfacer::~Interfacer()");
    (void)static_cast<void (Interfacer<_regularized_weakening_rate_and_state>::*)(std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>, std::vector<Real>)>(&Probe_Interfacer__regularized_weakening_rate_and_state::createHeterogeneousInterface); // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__regularized_weakening_rate_and_state &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 2 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__regularized_weakening_rate_and_state &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 3 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__regularized_weakening_rate_and_state &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 4 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)sizeof((std::declval<Probe_Interfacer__regularized_weakening_rate_and_state &>().createHeterogeneousInterface(std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>(), std::declval<std::vector<Real>>()), 0)); // defaults after argument 5 // upstream: public void Interfacer::createHeterogeneousInterface(std::vector<Real>, std::vector<Real>, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { }, std::vector<Real> = { })
    (void)static_cast<void (Interfacer<_regularized_weakening_rate_and_state>::*)()>(&Probe_Interfacer__regularized_weakening_rate_and_state::createIncohIntfc); // upstream: public void Interfacer::createIncohIntfc()
    (void)static_cast<void (Interfacer<_regularized_weakening_rate_and_state>::*)(Real, Real, Real, Real, Real, Real)>(&Probe_Interfacer__regularized_weakening_rate_and_state::createNormalDistributedInterface); // upstream: public void Interfacer::createNormalDistributedInterface(Real, Real, Real, Real, Real, Real)
    (void)static_cast<UInt (Interfacer<_regularized_weakening_rate_and_state>::*)(Real, Real, Real, Real, Real, Real, Real, Real)>(&Probe_Interfacer__regularized_weakening_rate_and_state::createOneXStripe); // upstream: public UInt Interfacer::createOneXStripe(Real, Real, Real, Real, Real, Real, Real, Real)
    (void)static_cast<void (Interfacer<_regularized_weakening_rate_and_state>::*)(Real, Real, Real, Real, Real, Real, std::vector<Real>, Real, Real)>(&Probe_Interfacer__regularized_weakening_rate_and_state::createRightPropagatingCrackRoundAsp); // upstream: public void Interfacer::createRightPropagatingCrackRoundAsp(Real, Real, Real, Real, Real, Real, std::vector<Real>, Real, Real = 1.)
    (void)sizeof((std::declval<Probe_Interfacer__regularized_weakening_rate_and_state &>().createRightPropagatingCrackRoundAsp(std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<std::vector<Real>>(), std::declval<Real>()), 0)); // defaults after argument 8 // upstream: public void Interfacer::createRightPropagatingCrackRoundAsp(Real, Real, Real, Real, Real, Real, std::vector<Real>, Real, Real = 1.)
    (void)static_cast<void (Interfacer<_regularized_weakening_rate_and_state>::*)(Real, Real, UInt, Real, Real, Real, Real, bool)>(&Probe_Interfacer__regularized_weakening_rate_and_state::createThroughArea); // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__regularized_weakening_rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>()), 0)); // defaults after argument 3 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__regularized_weakening_rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>()), 0)); // defaults after argument 4 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__regularized_weakening_rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 5 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__regularized_weakening_rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 6 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)sizeof((std::declval<Probe_Interfacer__regularized_weakening_rate_and_state &>().createThroughArea(std::declval<Real>(), std::declval<Real>(), std::declval<UInt>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>(), std::declval<Real>()), 0)); // defaults after argument 7 // upstream: public void Interfacer::createThroughArea(Real, Real, UInt, Real = 1., Real = 1., Real = 1., Real = 1., bool = 0)
    (void)static_cast<void (Interfacer<_regularized_weakening_rate_and_state>::*)(Real, Real, Real, Real, Real)>(&Probe_Interfacer__regularized_weakening_rate_and_state::createThroughCenteredCrack); // upstream: public void Interfacer::createThroughCenteredCrack(Real, Real, Real, Real, Real)
    (void)static_cast<void (Interfacer<_regularized_weakening_rate_and_state>::*)(Real, Real)>(&Probe_Interfacer__regularized_weakening_rate_and_state::createThroughCrack); // upstream: public void Interfacer::createThroughCrack(Real, Real)
    (void)static_cast<void (Interfacer<_regularized_weakening_rate_and_state>::*)(Real, Real, Real, Real, Real)>(&Probe_Interfacer__regularized_weakening_rate_and_state::createThroughLeftSidedCrack); // upstream: public void Interfacer::createThroughLeftSidedCrack(Real, Real, Real, Real, Real)
    (void)static_cast<UInt (Interfacer<_regularized_weakening_rate_and_state>::*)(Real, Real, Real, Real, Real, Real, Real, bool)>(&Probe_Interfacer__regularized_weakening_rate_and_state::createThroughMultiPolAsperity); // upstream: public UInt Interfacer::createThroughMultiPolAsperity(Real, Real, Real, Real, Real, Real, Real, bool)
    (void)static_cast<void (Interfacer<_regularized_weakening_rate_and_state>::*)(Real, Real, Real, Real, Real, Real, bool)>(&Probe_Interfacer__regularized_weakening_rate_and_state::createThroughPolarAsperity); // upstream: public void Interfacer::createThroughPolarAsperity(Real, Real, Real, Real, Real, Real, bool)
    (void)static_cast<void (Interfacer<_regularized_weakening_rate_and_state>::*)(Real, Real)>(&Probe_Interfacer__regularized_weakening_rate_and_state::createThroughWall); // upstream: public void Interfacer::createThroughWall(Real, Real)
    (void)static_cast<void (Interfacer<_regularized_weakening_rate_and_state>::*)()>(&Probe_Interfacer__regularized_weakening_rate_and_state::createUniformInterface); // upstream: public void Interfacer::createUniformInterface()
    (void)static_cast<void (Interfacer<_regularized_weakening_rate_and_state>::*)(std::string, std::string, std::string)>(&Probe_Interfacer__regularized_weakening_rate_and_state::insertPatternfromFile); // upstream: public void Interfacer::insertPatternfromFile(std::string, std::string, std::string = "None")
    (void)sizeof((std::declval<Probe_Interfacer__regularized_weakening_rate_and_state &>().insertPatternfromFile(std::declval<std::string>(), std::declval<std::string>()), 0)); // defaults after argument 2 // upstream: public void Interfacer::insertPatternfromFile(std::string, std::string, std::string = "None")
    (void)static_cast<void (Interfacer<_regularized_weakening_rate_and_state>::*)(std::string, UInt)>(&Probe_Interfacer__regularized_weakening_rate_and_state::insertPatternfromFile); // upstream: public void Interfacer::insertPatternfromFile(std::string, UInt = 0)
    (void)sizeof((std::declval<Probe_Interfacer__regularized_weakening_rate_and_state &>().insertPatternfromFile(std::declval<std::string>()), 0)); // defaults after argument 1 // upstream: public void Interfacer::insertPatternfromFile(std::string, UInt = 0)
  }
};
// every virtual function of Interfacer<_regularized_weakening_rate_and_state> (and its bases) that a subclass can override
struct Probe_Interfacer__regularized_weakening_rate_and_state_overrides : Interfacer<_regularized_weakening_rate_and_state> {
};
static_assert(!std::is_abstract<Probe_Interfacer__regularized_weakening_rate_and_state_overrides>::value, "a subclass of Interfacer<_regularized_weakening_rate_and_state> that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public Interfacer::Interfacer(SpectralModel &) with 1 argument(s)
struct Probe_Interfacer__regularized_weakening_rate_and_state_ctor55 : Interfacer<_regularized_weakening_rate_and_state> { Probe_Interfacer__regularized_weakening_rate_and_state_ctor55(SpectralModel & a0) : Interfacer<_regularized_weakening_rate_and_state>(std::forward<SpectralModel &>(a0)) {} };

// template<class T> class RingBuffer
struct Probe_RingBuffer_Real : RingBuffer<Real> {
  static void check() {
    static_assert(std::has_virtual_destructor<RingBuffer<Real>>::value, "public virtual RingBuffer::~RingBuffer()");
    (void)static_cast<Real * (RingBuffer<Real>::*)() const>(&Probe_RingBuffer_Real::begin); // upstream: public T * RingBuffer::begin() const
    (void)static_cast<Real * (RingBuffer<Real>::*)() const>(&Probe_RingBuffer_Real::current); // upstream: public T * RingBuffer::current() const
    (void)static_cast<Real * (RingBuffer<Real>::*)() const>(&Probe_RingBuffer_Real::end); // upstream: public T * RingBuffer::end() const
    (void)static_cast<UInt (RingBuffer<Real>::*)()>(&Probe_RingBuffer_Real::getStep); // upstream: public UInt RingBuffer::getStep()
    (void)static_cast<void (RingBuffer<Real>::*)(Real *, UInt, Real)>(&Probe_RingBuffer_Real::init); // upstream: public void RingBuffer::init(T *, UInt, T)
    (void)static_cast<void (RingBuffer<Real>::*)(Real)>(&Probe_RingBuffer_Real::operator<<); // upstream: public void RingBuffer::operator<<(T)
    (void)static_cast<void (RingBuffer<Real>::*)(std::ostream &) const>(&Probe_RingBuffer_Real::printself); // upstream: public void RingBuffer::printself(std::ostream &) const
    (void)static_cast<void (RingBuffer<Real>::*)(UInt)>(&Probe_RingBuffer_Real::resetStep); // upstream: public void RingBuffer::resetStep(UInt)
  }
};
// every virtual function of RingBuffer<Real> (and its bases) that a subclass can override
struct Probe_RingBuffer_Real_overrides : RingBuffer<Real> {
};
static_assert(!std::is_abstract<Probe_RingBuffer_Real_overrides>::value, "a subclass of RingBuffer<Real> that overrides every upstream virtual function is abstract: a pure virtual function was added");
// public RingBuffer::RingBuffer() with 0 argument(s)
struct Probe_RingBuffer_Real_ctor56 : RingBuffer<Real> { Probe_RingBuffer_Real_ctor56() : RingBuffer<Real>() {} };

namespace compat_probe_free {
inline void check() {
  static_assert(static_cast<long long>(DataFields::_bottom_displacements) == 1, "enumerator DataFields::_bottom_displacements = 1");
  static_assert(static_cast<long long>(DataFields::_bottom_dynamic_stress) == 12, "enumerator DataFields::_bottom_dynamic_stress = 12");
  static_assert(static_cast<long long>(DataFields::_bottom_loading) == 10, "enumerator DataFields::_bottom_loading = 10");
  static_assert(static_cast<long long>(DataFields::_bottom_velocities) == 5, "enumerator DataFields::_bottom_velocities = 5");
  static_assert(static_cast<long long>(DataFields::_critical_int_opening) == 23, "enumerator DataFields::_critical_int_opening = 23");
  static_assert(static_cast<long long>(DataFields::_critical_normal_opening) == 19, "enumerator DataFields::_critical_normal_opening = 19");
  static_assert(static_cast<long long>(DataFields::_critical_shear_opening) == 20, "enumerator DataFields::_critical_shear_opening = 20");
  static_assert(static_cast<long long>(DataFields::_dynamic_friction_coefficient) == 21, "enumerator DataFields::_dynamic_friction_coefficient = 21");
  static_assert(static_cast<long long>(DataFields::_friction_coefficient) == 29, "enumerator DataFields::_friction_coefficient = 29");
  static_assert(static_cast<long long>(DataFields::_frictional_strength) == 17, "enumerator DataFields::_frictional_strength = 17");
  static_assert(static_cast<long long>(DataFields::_id_crack) == 18, "enumerator DataFields::_id_crack = 18");
  static_assert(static_cast<long long>(DataFields::_int_friction_coefficient) == 24, "enumerator DataFields::_int_friction_coefficient = 24");
  static_assert(static_cast<long long>(DataFields::_interface_tractions) == 8, "enumerator DataFields::_interface_tractions = 8");
  static_assert(static_cast<long long>(DataFields::_lim_velocity) == 27, "enumerator DataFields::_lim_velocity = 27");
  static_assert(static_cast<long long>(DataFields::_maximum_normal_strength) == 15, "enumerator DataFields::_maximum_normal_strength = 15");
  static_assert(static_cast<long long>(DataFields::_maximum_shear_strength) == 16, "enumerator DataFields::_maximum_shear_strength = 16");
  static_assert(static_cast<long long>(DataFields::_normal_displacement_jumps) == 2, "enumerator DataFields::_normal_displacement_jumps = 2");
  static_assert(static_cast<long long>(DataFields::_normal_strength) == 13, "enumerator DataFields::_normal_strength = 13");
  static_assert(static_cast<long long>(DataFields::_normal_velocity_jumps) == 6, "enumerator DataFields::_normal_velocity_jumps = 6");
  static_assert(static_cast<long long>(DataFields::_rands_D) == 30, "enumerator DataFields::_rands_D = 30");
  static_assert(static_cast<long long>(DataFields::_rands_a) == 32, "enumerator DataFields::_rands_a = 32");
  static_assert(static_cast<long long>(DataFields::_rands_b) == 33, "enumerator DataFields::_rands_b = 33");
  static_assert(static_cast<long long>(DataFields::_rands_f_0) == 31, "enumerator DataFields::_rands_f_0 = 31");
  static_assert(static_cast<long long>(DataFields::_rands_phi_star) == 35, "enumerator DataFields::_rands_phi_star = 35");
  static_assert(static_cast<long long>(DataFields::_rands_v_star) == 34, "enumerator DataFields::_rands_v_star = 34");
  static_assert(static_cast<long long>(DataFields::_residual_normal_strength) == 25, "enumerator DataFields::_residual_normal_strength = 25");
  static_assert(static_cast<long long>(DataFields::_residual_shear_strength) == 26, "enumerator DataFields::_residual_shear_strength = 26");
  static_assert(static_cast<long long>(DataFields::_shear_displacement_jumps) == 3, "enumerator DataFields::_shear_displacement_jumps = 3");
  static_assert(static_cast<long long>(DataFields::_shear_strength) == 14, "enumerator DataFields::_shear_strength = 14");
  static_assert(static_cast<long long>(DataFields::_shear_velocity_jumps) == 7, "enumerator DataFields::_shear_velocity_jumps = 7");
  static_assert(static_cast<long long>(DataFields::_state_variable) == 28, "enumerator DataFields::_state_variable = 28");
  static_assert(static_cast<long long>(DataFields::_static_friction_coefficient) == 22, "enumerator DataFields::_static_friction_coefficient = 22");
  static_assert(static_cast<long long>(DataFields::_top_displacements) == 0, "enumerator DataFields::_top_displacements = 0");
  static_assert(static_cast<long long>(DataFields::_top_dynamic_stress) == 11, "enumerator DataFields::_top_dynamic_stress = 11");
  static_assert(static_cast<long long>(DataFields::_top_loading) == 9, "enumerator DataFields::_top_loading = 9");
  static_assert(static_cast<long long>(DataFields::_top_velocities) == 4, "enumerator DataFields::_top_velocities = 4");
  static_assert(static_cast<long long>(FractureLawType::_linear_coupled_cohesive) == 0, "enumerator FractureLawType::_linear_coupled_cohesive = 0");
  static_assert(static_cast<long long>(FractureLawType::_rate_and_state) == 2, "enumerator FractureLawType::_rate_and_state = 2");
  static_assert(static_cast<long long>(FractureLawType::_regularized_rate_and_state) == 4, "enumerator FractureLawType::_regularized_rate_and_state = 4");
  static_assert(static_cast<long long>(FractureLawType::_regularized_weakening_rate_and_state) == 5, "enumerator FractureLawType::_regularized_weakening_rate_and_state = 5");
  static_assert(static_cast<long long>(FractureLawType::_viscoelastic_coupled_cohesive) == 1, "enumerator FractureLawType::_viscoelastic_coupled_cohesive = 1");
  static_assert(static_cast<long long>(FractureLawType::_weakening_rate_and_state) == 3, "enumerator FractureLawType::_weakening_rate_and_state = 3");
  static_assert(static_cast<long long>(IntegratorTypes::_frictional_energy) == 2, "enumerator IntegratorTypes::_frictional_energy = 2");
  static_assert(static_cast<long long>(IntegratorTypes::_normal_fracture_energy) == 1, "enumerator IntegratorTypes::_normal_fracture_energy = 1");
  static_assert(static_cast<long long>(IntegratorTypes::_radiated_energy) == 3, "enumerator IntegratorTypes::_radiated_energy = 3");
  static_assert(static_cast<long long>(IntegratorTypes::_shear_fracture_energy) == 0, "enumerator IntegratorTypes::_shear_fracture_energy = 0");
  static_assert(static_cast<long long>(LoadControlType::_space_control) == 1, "enumerator LoadControlType::_space_control = 1");
  static_assert(static_cast<long long>(LoadControlType::_time_control) == 0, "enumerator LoadControlType::_time_control = 0");
  static_assert(static_cast<long long>(OutputFormat::_binary) == 1, "enumerator OutputFormat::_binary = 1");
  static_assert(static_cast<long long>(OutputFormat::_text) == 0, "enumerator OutputFormat::_text = 0");
  static_assert(static_cast<long long>(SpatialDirection::_x) == 0, "enumerator SpatialDirection::_x = 0");
  static_assert(static_cast<long long>(SpatialDirection::_y) == 1, "enumerator SpatialDirection::_y = 1");
  static_assert(static_cast<long long>(SpatialDirection::_z) == 2, "enumerator SpatialDirection::_z = 2");
  (void)static_cast<void (*)(const std::string &)>(&cRacklet::error); // upstream: public void cRacklet::error(const std::string &)
  (void)static_cast<void (*)(const std::stringstream &)>(&cRacklet::error); // upstream: public void cRacklet::error(const std::stringstream &)
  (void)static_cast<bool (*)(const Real)>(&cRacklet::has_converged); // upstream: public bool cRacklet::has_converged(const Real)
  (void)static_cast<bool (*)(const Real, const Real)>(&cRacklet::is_equal <Real>); // upstream: public template<class T> bool cRacklet::is_equal(const T, const T) with Real
  (void)static_cast<bool (*)(const Real)>(&cRacklet::is_negative <Real>); // upstream: public template<class T> bool cRacklet::is_negative(const T) with Real
  (void)static_cast<std::ostream & (*)(std::ostream &, const RingBuffer<Real> &)>(&operator<< <Real>); // upstream: public template<class T> std::ostream & operator<<(std::ostream &, const RingBuffer<T> &) with Real
  static_assert(std::is_same<Idx, size_t>::value, "typedef size_t Idx"); // upstream: public template<class T> std::ostream & operator<<(std::ostream &, const RingBuffer<T> &) with Real
  static_assert(std::is_same<Real, double>::value, "typedef double Real"); // upstream: public template<class T> std::ostream & operator<<(std::ostream &, const RingBuffer<T> &) with Real
  static_assert(std::is_same<UInt, unsigned int>::value, "typedef unsigned int UInt"); // upstream: public template<class T> std::ostream & operator<<(std::ostream &, const RingBuffer<T> &) with Real
  static_assert(std::is_same<decltype(CS_DT_OVER_DX), const double>::value, "public const double CS_DT_OVER_DX"); // upstream: public template<class T> std::ostream & operator<<(std::ostream &, const RingBuffer<T> &) with Real
  static_assert(std::is_same<decltype(datafields_name), std::map<DataFields, std::string>>::value, "public std::map<DataFields, std::string> datafields_name"); // upstream: public template<class T> std::ostream & operator<<(std::ostream &, const RingBuffer<T> &) with Real
  static_assert(std::is_same<decltype(standard_energy_integrators), std::vector<IntegratorTypes>>::value, "public std::vector<IntegratorTypes> standard_energy_integrators"); // upstream: public template<class T> std::ostream & operator<<(std::ostream &, const RingBuffer<T> &) with Real
  static_assert(std::is_same<decltype(standard_energy_names), std::vector<std::string>>::value, "public std::vector<std::string> standard_energy_names"); // upstream: public template<class T> std::ostream & operator<<(std::ostream &, const RingBuffer<T> &) with Real
  static_assert(std::is_same<decltype(standard_fields_history), std::vector<DataFields>>::value, "public std::vector<DataFields> standard_fields_history"); // upstream: public template<class T> std::ostream & operator<<(std::ostream &, const RingBuffer<T> &) with Real
}
}

int main() {
  compat_probe_free::check();
  Probe_CohesiveFormulation::check();
  Probe_CohesiveLaw::check();
  Probe_CohesiveLawViscoelastic::check();
  Probe_Computer::check();
  Probe_ContactLaw::check();
  Probe_ConvolutionManager::check();
  Probe_ConvolutionManager__H_33::check();
  Probe_ConvolutionManager__KernelFunctor::check();
  Probe_CoulombLaw::check();
  Probe_CrackProfile::check();
  Probe_DataDumper::check();
  Probe_DataRegister::check();
  Probe_DataTypes::check();
  Probe_DualCohesiveFormulation::check();
  Probe_Dumper::check();
  Probe_ExponentialCohesiveFormulation::check();
  Probe_Integrator::check();
  Probe_IntegratorsDumper::check();
  Probe_InterfaceFields::check();
  Probe_InterfaceLaw::check();
  Probe_MultiCohesiveFormulation::check();
  Probe_PointsDumper::check();
  Probe_RateAndStateLaw::check();
  Probe_RegularCohesiveFormulation::check();
  Probe_RegularizedCoulombLaw::check();
  Probe_RestrengtheningCohesiveFormulation::check();
  Probe_SimulationDriver::check();
  Probe_SpectralConvolutionManager::check();
  Probe_SpectralModel::check();
  Probe_SurfingIntegrator::check();
  Probe_ViscoelasticFormulation::check();
  Probe_ViscoelasticPowerLawFormulation::check();
  Probe_ViscoelasticQuadraticFormulation::check();
  Probe_Interfacer__linear_coupled_cohesive::check();
  Probe_Interfacer__viscoelastic_coupled_cohesive::check();
  Probe_Interfacer__rate_and_state::check();
  Probe_Interfacer__weakening_rate_and_state::check();
  Probe_Interfacer__regularized_rate_and_state::check();
  Probe_Interfacer__regularized_weakening_rate_and_state::check();
  Probe_RingBuffer_Real::check();
  return 0;
}
