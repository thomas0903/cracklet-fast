#include <gtest/gtest.h>
#include "spectral_model.hh"
#include "simulation_driver.hh"
#include "interfacer.hh"
#include "cohesive_law.hh"
#include "data_dumper.hh"
#include <string>
#include <cmath>
#include <filesystem>

struct NucleationParams {
    double factor;
    bool shouldNucleate;
};

// Helper function to run the SBIM simulation for a given factor
bool runSimulation(double factor, UInt nex = 400) {
    // Create directory for the test
    std::filesystem::create_directories("tmp");

    // Geometry description
    UInt nb_time_steps = 100; 
    Real mu = 3e9;
    Real rho = 1200;
    Real nu =  0.33;
    Real E = 2*mu*(1+nu);
    Real cs = sqrt(mu/rho);
    // Cut of the loaded material kernels
    UInt tcut = 100; 
    
    // Loading case
    Real load = 1e6;
    Real psi = 90.0;
    Real phi = 90.0;

    // Cohesive parameters
    Real crit_n_open = 0.02e-3;
    Real crit_s_open = 0.02e-3;
    Real max_n_str = 5e6;
    Real max_s_str = 5e6;

    Real G_length = 2*mu*crit_n_open*max_n_str/(load*load*M_PI);
    
    Real dom_sizex = 15*G_length;
    Real dx = dom_sizex/(Real)(nex);

    Real crack_size = 2*dx;

    UInt t = 0;
    UInt x_tip=0;

    SpectralModel * model;
        
    model = new SpectralModel(nex, 0, dom_sizex,
                    nu, E, cs, tcut,
                    "TestNucleation", "tmp");      
    
    SimulationDriver sim_driver(*model);
    
    Interfacer<_linear_coupled_cohesive> interfacer(*model);  

    DataRegister::registerParameter("critical_normal_opening",crit_n_open);
    DataRegister::registerParameter("critical_shear_opening",crit_s_open);
    DataRegister::registerParameter("max_normal_strength",max_n_str);
    DataRegister::registerParameter("max_shear_strength",max_s_str);

    interfacer.createUniformInterface();
    interfacer.createThroughCrack((dom_sizex-crack_size)/2.,(dom_sizex+crack_size)/2.);
        

    CohesiveLaw& cohesive_law = dynamic_cast<CohesiveLaw&>((model->getInterfaceLaw()));
    cohesive_law.preventSurfaceOverlapping(nullptr);

    cohesive_law.initRegularFormulation();
        
    sim_driver.initConstantLoading(load, psi, phi);
        
    sim_driver.launchCrack(dom_sizex/2.,factor*G_length,0.075,false);

    UInt x_tip_ini = model->getCrackTipPosition(nex/2,nex);

    while (t < nb_time_steps) {

        sim_driver.solveStep();
        ++t;
    }
    
    x_tip = model->getCrackTipPosition(nex/2,nex);
    delete model;

    std::cout << "x_tip_ini = " << x_tip_ini << std::endl;
    std::cout << "x_tip = " << x_tip << std::endl;
    return (x_tip > x_tip_ini);
}

// Parameterized GoogleTest
class LinearSlipWeakeningRupture : public ::testing::TestWithParam<NucleationParams> {};
TEST_P(LinearSlipWeakeningRupture, GriffithNucleationCheck) {
    NucleationParams p = GetParam();

    // runSimulation in a separate process to isolate globals
    ASSERT_EXIT({
        bool nucleated = runSimulation(p.factor);
        if (p.shouldNucleate) {
            if (!nucleated) {
                std::cerr << "Expected nucleation but did not occur\n";
                exit(1);
            }
        } else {
            if (nucleated) {
                std::cerr << "Expected no nucleation but it occurred\n";
                exit(1);
            }
        }
        exit(0);
    }, ::testing::ExitedWithCode(0), "");
}

// Instantiate tests
INSTANTIATE_TEST_SUITE_P(
    NucleationTests,
    LinearSlipWeakeningRupture,
    ::testing::Values(
        NucleationParams{0.9, false},   // subcritical → no nucleation
        NucleationParams{1.1, true}     // supercritical → nucleation

    )
);
