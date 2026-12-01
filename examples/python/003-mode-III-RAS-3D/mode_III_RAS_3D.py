#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Created on Wed Apr 9 18:10:30 2025

@author: Roxane Ferry
"""
################################3

import cracklet as cra
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.cm as cm
from mpl_toolkits.mplot3d import Axes3D

#grid settings
Nx = 128 
Nz = Nx
Wx = 2 # Length of the domain
Wz = Wx
dx = Wx / Nx
dz = Wz / Nz

def main():

    # time settings
    nb_time_steps = 100 
    freq = nb_time_steps // 10
    
    # elastic parameters
    mu = 9e9 # Shear modulus
    nu = 0.33 # Poisson ratio
    E = 2*mu*(1+nu) # Young Modulus
    cs = 2738.6 # Shear wave speed
    tcut = 100 # Cut-off of the material kernel
    
    # Loading
    load = 0.36e6
    psi = 90
    phi = 90
    
    cra.DataRegister.readInputFile("input_rate_and_state.cra")
    
    D = cra.DataRegister.getParameterReal("D_hom")
    
    # Standard deviation for the perturbation
    std_dev = Nx / 500 / dx
    # Maximum velocity of the perturbation
    vm = 0.01 
    
    ### Creating the model 
    
    # Create the model object
    model = cra.SpectralModel([Nx,Nz],nb_time_steps,
                              [Wx,Wz],nu,E,cs,tcut,
                              "Mode III RAS in 3D circular gaussian perturbation")
    # Init the model
    beta=0.1
    model.initModel(beta)
    
    v0 = cra.DataRegister.getParameterReal("v0")
    
    ### Creating the rate and state interface 
    
    # Create the interfacer
    interfacer = cra.InterfacerRegularizedRateAndState(model)
    r_and_s = model.getInterfaceLaw()
    r_and_s.initRegularizedStateEvolution(v0)
    interfacer.createUniformInterface()
    
    r_and_s.setVelocityPredictor([0.,0.,v0])
    
    ### Set the loading
    model.setLoadingCase(load,psi,phi)
    model.updateLoads()
    
    ### Set-up the dumper
    dumper = cra.DataDumper(model)
    dumper.initDumper("STD_state_variable.cra", cra.DataFields._state_variable)
    dumper.initDumper("STD_friction_coefficient.cra",cra.DataFields._friction_coefficient)
    dumper.initDumper("STD_frictional_strength.cra",cra.DataFields._frictional_strength)
    dumper.initVectorDumper("STD_top_z_vel.cra",cra.DataFields._top_velocities,2)
    dumper.initVectorDumper("STD_top_y_vel.cra",cra.DataFields._top_velocities,1)
    dumper.initVectorDumper("STD_top_x_vel.cra",cra.DataFields._top_velocities,0)
    
    ### Solve the problem
    
    t = 0
    while(t<nb_time_steps):
        
        model.updateDisplacements()
        model.fftOnDisplacements()
        model.computeStress()
        
        if(t==0):
            model.initInterfaceFields()
        else:
            model.computeInterfaceFields()
            
        model.increaseTimeStep()
            
        if(t==5):
            r_and_s.insertCircularGaussianPerturbation(np.array([std_dev, std_dev]),vm)
            # Alternatively, to have a non-centered perturbation :
            # r_and_s.insertCircularGaussianPerturbation(np.array([std_dev, std_dev]),vm, np.array([0.25, 0.25]))
        if ((t-5)%freq==0):
           print("Simulation is at {:.0f}%".format(t/nb_time_steps*100))
           dumper.dumpAll()
        t += 1
        
    print("Simulation has reached the end") 
    
def plotVelocity():
    
    timer = np.loadtxt("Timer_STD_top_z_vel.cra")
    timer = timer - timer[0]
    Nt = len(timer)
    
    vtopz = np.loadtxt("STD_top_z_vel.cra")
    vtopz = np.reshape(vtopz, (Nt,Nx,Nz))
    
    x = np.linspace(0, Wx, Nx)
    z = np.linspace(0, Wz, Nz)
    X, Z = np.meshgrid(z, x)
    
    # Extracting the first time slice
    vtopzm1 = vtopz[0, :, :]
    
    # Plotting
    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')
    ax.plot_surface(Z, X, vtopzm1, cmap='viridis', edgecolor='none')
    
    ax.set_xlabel(r'$z$')
    ax.set_ylabel(r'$x$')
    ax.set_zlabel(r'$v^{top}_z$')
    ax.set_title(r'Initial perturbation')
    
    fig.savefig("initial_vz.png", dpi=300, bbox_inches="tight")

if __name__ == '__main__':

    main()
    plotVelocity()