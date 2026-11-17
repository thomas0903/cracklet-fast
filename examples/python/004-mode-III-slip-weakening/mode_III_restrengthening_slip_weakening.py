#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr 29 10:14:30 2025

@author: Roxane Ferry
"""

import cracklet as cra
import argparse
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("output_folder", type=str, help="Output folder name")
parser.add_argument("nex", type=int, help="Number of element")
parser.add_argument("nb_time_steps", type=int, help="Number of time steps")

# Parse the arguments
args = parser.parse_args()

output_folder = args.output_folder
nex = args.nex
nb_time_steps = args.nb_time_steps

## elastic parameters
mu = 3e9  # Shear modulus
nu = 0.33  # Poisson ratio
rho = 1200
E = 2 * mu * (1 + nu)  # Young Modulus
cs = np.sqrt(mu / rho)  # Shear wave speed
tcut = 100  # Cut-off of the material kernel

# Loading
load = 4.5e6
psi = 90
phi = 90

## Cohesive parameters
crit_n_open = 0.02e-3
crit_s_open = 0.02e-3
max_n_str = 5e6
max_s_str = 5e6
res_n_str = 0.25e6
res_s_str = 0.25e6
# Specific to the restrengthening formulation
crit_op_2 = 0.05e-3
crit_op_3 = crit_s_open + crit_op_2

Gc = (max_s_str - res_s_str) / 2 * crit_s_open
G_length = 4 * mu * Gc / (np.pi * (load - res_s_str) ** 2)

dom_sizex = 15 * G_length
dx = dom_sizex / nex

crack_size = 1 * G_length

t = 0
x_tip = 0
x_lap = 0.05 * nex

# Create the model object
model = cra.SpectralModel(
    nex,
    nb_time_steps,
    dom_sizex,
    nu,
    E,
    cs,
    tcut,
    "Mode III restrengthening  slip weakening",
    output_folder,
)

sim_driver = cra.SimulationDriver(model)

cra.DataRegister.registerParameterReal("critical_normal_opening", crit_n_open)
cra.DataRegister.registerParameterReal("critical_shear_opening", crit_s_open)
cra.DataRegister.registerParameterReal("max_normal_strength", max_n_str)
cra.DataRegister.registerParameterReal("max_shear_strength", max_s_str)
cra.DataRegister.registerParameterReal("res_normal_strength", res_n_str)
cra.DataRegister.registerParameterReal("res_shear_strength", res_s_str)

# Create the interfacer
interfacer = cra.InterfacerLinearCoupledCohesive(model)
interfacer.createUniformInterface()
interfacer.createThroughCrack(
    (dom_sizex - crack_size) / 2, (dom_sizex + crack_size) / 2
)
cohesive_law = model.getInterfaceLaw()
cohesive_law.preventSurfaceOverlapping(None)
cohesive_law.initRestrengtheningFormulation(crit_op_2, crit_op_3)

sim_driver.initConstantLoading(load, psi, phi)

### Set-up the dumper

dumper = cra.DataDumper(model)
dumper.initVectorDumper("ST_Diagram_top_z_velo.cra", cra.DataFields._top_velocities, 2)
dumper.initVectorDumper(
    "ST_Diagram_shear_stress.cra", cra.DataFields._interface_tractions, 2
)

model.updateLoads()
model.initInterfaceFields()

### Solve the problem
while (t < nb_time_steps) and (x_tip < 0.9 * nex):
    model.updateDisplacements()
    model.fftOnDisplacements()
    model.computeStress()
    model.computeInterfaceFields()
    model.increaseTimeStep()
    x_tip = cra.DataRegister.getCrackTipPosition(nex // 2, nex)

    if t % 10 == 0:
        dumper.dumpAll()

    if (x_tip > x_lap) or (t % (0.05 * nb_time_steps) == 0):
        print(f"Process at {t / nb_time_steps * 100:.2f} %")
        print("Crack at ", 100 * x_tip / nex, "% \n")

        if x_tip > x_lap:
            x_lap += 0.05 * nex

    t += 1
