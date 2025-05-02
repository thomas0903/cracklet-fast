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
parser.add_argument('output_folder', type=str, help='Output folder name')
parser.add_argument('nex', type=int, help='Number of element')
parser.add_argument('nb_time_steps', type=int, help='Number of time steps')

# Parse the arguments
args = parser.parse_args()

output_folder = args.output_folder
nex = args.nex
nb_time_steps = args.nb_time_steps

## elastic parameters
mu = 3e9 # Shear modulus
nu = 0.33 # Poisson ratio
rho = 1200
E = 2*mu*(1+nu) # Young Modulus
cs = np.sqrt(mu/rho) # Shear wave speed
tcut = 100 # Cut-off of the material kernel

# Loading
load = 1e6
psi = 90
phi = 90

crit_n_open = 0.02e-3
crit_s_open = 0.02e-3
max_n_str = 5e6
max_s_str = 5e6

G_length = 2*mu*crit_n_open*max_n_str/(load*load*np.pi)
  
dom_sizex = 15*G_length
dx = dom_sizex/nex

crack_size = 2*dx

t = 0
x_tip=0
x_lap = 0.05*nex

# Create the model object
model = cra.SpectralModel(nex,nb_time_steps,
                          dom_sizex,nu,E,cs,tcut,
                          "Mode III linear slip weakening", output_folder)

sim_driver = cra.SimulationDriver(model)
# Init the model
#model.initModel()

cra.DataRegister.registerParameterReal("critical_normal_opening",crit_n_open)
cra.DataRegister.registerParameterReal("critical_shear_opening",crit_s_open)
cra.DataRegister.registerParameterReal("max_normal_strength",max_n_str)
cra.DataRegister.registerParameterReal("max_shear_strength",max_s_str)

### Creating the rate and state interface 

# Create the interfacer
interfacer = cra.InterfacerLinearCoupledCohesive(model)
interfacer.createUniformInterface()
interfacer.createThroughCrack((dom_sizex-crack_size)/2,(dom_sizex+crack_size)/2)

cohesive_law = model.getInterfaceLaw()
cohesive_law.preventSurfaceOverlapping(None)

sim_driver.initConstantLoading(load, psi, phi)

### Set-up the dumper

dumper = cra.DataDumper(model)
dumper.initVectorDumper("STD_top_z_vel.cra",cra.DataFields._top_velocities,2)
dumper.initVectorDumper("ST_Diagram_shear_stress.cra",cra.DataFields._interface_tractions,2)

sim_driver.launchCrack(dom_sizex/2,1.75*G_length,0.075,False)

### Solve the problem

while((t < nb_time_steps)and(x_tip<0.9*nex)):
    
    sim_driver.solveStep()
    x_tip = cra.DataRegister.getCrackTipPosition(nex//2, nex)
    
    if (t%10==0):
      dumper.dumpAll()
        
        
    if ((x_tip>x_lap)or(t%(0.05*nb_time_steps)==0)) :
      #print("Process at ", t/nb_time_steps*100, "% ")
      print(f"Process at {t / nb_time_steps * 100:.2f} %")
      print("Crack at ", 100*x_tip/nex,"% ")
      
      if (x_tip>x_lap):
          x_lap += 0.05*nex
    
    t += 1
    
