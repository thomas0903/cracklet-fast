#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Created on Wed Apr 9 18:10:30 2025

@author: Roxane Ferry
"""
# 3

import cracklet as cra
import numpy as np
from utils import gifVelocity, parse_plot_args

import time

# grid settings
Nx = 128
Nz = Nx
Wx = 2  # Length of the domain
Wz = Wx
dx = Wx / Nx
dz = Wz / Nz


def main(beta=0.6, output_folder="output_mode_III_RAS_3D/", method="hybrid"):

    # time settings
    nb_time_steps = int(4000 * 0.6 / beta * 8/40)
    freq = nb_time_steps // 400

    # elastic parameters
    mu = 9e9  # Shear modulus
    nu = 0.33  # Poisson ratio
    E = 2*mu*(1+nu)  # Young Modulus
    cs = 2738.6  # Shear wave speed
    tcut = 100  # Cut-off of the material kernel

    # Loading
    load = 0.36e6
    psi = 90
    phi = 90

    cra.DataRegister.readInputFile("input_rate_and_state.cra")

    # Standard deviation for the perturbation
    std_dev = Nx / 500 / dx
    # Maximum velocity of the perturbation
    vm = 0.0001

    # Creating the model

    # Create the model object
    model = cra.SpectralModel([Nx, Nz], nb_time_steps,
                              [Wx, Wz], nu, E, cs, tcut,
                              "Mode III RAS in 3D circular gaussian perturbation", output_folder)
    # Init the model
    model.initModel(beta)

    v0 = cra.DataRegister.getParameterReal("v0")

    # Creating the rate and state interface

    # Create the interfacer
    interfacer = cra.InterfacerWeakeningRateAndState(model)
    r_and_s = model.getInterfaceLaw()
    if method == "hybrid":
        r_and_s.initHybridStateEvolution()
        print("Using hybrid state evolution method.")
    elif method == "classic":
        r_and_s.initStateEvolution()
        print("Using classic state evolution method.")
    elif method == "exp":
        r_and_s.initExpStateEvolution(v0)
        print("Using exponential state evolution method.")
    else:
        raise ValueError(f"Unknown method: {method}")

    interfacer.createUniformInterface()

    r_and_s.setVelocityPredictor([0., 0., v0])

    # Set the loading
    model.setLoadingCase(load, psi, phi)
    model.updateLoads()

    # Set-up the dumper
    dumper = cra.DataDumper(model)
    dumper.initDumper("STD_state_variable.cra", cra.DataFields._state_variable)
    dumper.initDumper("STD_friction_coefficient.cra",
                      cra.DataFields._friction_coefficient)
    dumper.initDumper("STD_frictional_strength.cra",
                      cra.DataFields._frictional_strength)
    dumper.initVectorDumper("STD_top_z_vel.cra",
                            cra.DataFields._top_velocities, 2)
    dumper.initVectorDumper("STD_top_y_vel.cra",
                            cra.DataFields._top_velocities, 1)
    dumper.initVectorDumper("STD_top_x_vel.cra",
                            cra.DataFields._top_velocities, 0)

    # Solve the problem

    t = 0
    for t in range(nb_time_steps):

        model.updateDisplacements()
        model.fftOnDisplacements()
        model.computeStress()

        if (t == 0):
            model.initInterfaceFields()
        else:
            model.computeInterfaceFields()

        model.increaseTimeStep()

        if (t == 5):
            print("Inserting perturbation...")
            r_and_s.insertCircularGaussianPerturbation(
                np.array([std_dev, std_dev]), vm)
            # Alternatively, to have a non-centered perturbation :
            # r_and_s.insertCircularGaussianPerturbation(np.array([std_dev, std_dev]),vm, np.array([0.25, 0.25]))
            # r_and_s.insertCircularGaussianPerturbationState(
            #    np.array([std_dev, std_dev]), 0.99999)
            print("Perturbation inserted.")
        if ((t-5) % freq == 0):
            dumper.dumpAll()
            print(f"Time step {t}/{nb_time_steps} completed.")
        t += 1

    print("Simulation has reached the end")


if __name__ == '__main__':
    args = parse_plot_args()
    start = time.time()
    main(beta=args.beta, output_folder=args.output_folder, method=args.method)
    duration = time.time() - start
    print(f"Simulation completed in {duration:.4f} seconds.")
    open(f"{args.output_folder}/output_execution_time.txt",
         "w").write(f"{duration:.4f}")
    gifVelocity(
        # field_option=args.field,
        field_option="state",
        make_static=not args.no_static,
        make_animation=not args.no_animation,
        duration=args.duration,
        nx=Nx,
        nz=Nz,
        wx=Wx,
        wz=Wz,
        output_folder=args.output_folder,
    )
    gifVelocity(
        field_option="z",
        make_static=not args.no_static,
        make_animation=not args.no_animation,
        duration=args.duration,
        nx=Nx,
        nz=Nz,
        wx=Wx,
        wz=Wz,
        output_folder=args.output_folder,
    )
