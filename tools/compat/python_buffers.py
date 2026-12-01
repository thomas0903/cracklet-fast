#!/usr/bin/env python3
"""Report how registered fields behave as NumPy arrays.

DataRegister.readData(field) returns a DataTypes object that implements the
buffer protocol, so np.asarray(...) gives a view on the field's memory. This
script runs a small mode I cohesive simulation, takes such a view of every
registered field after the first time step, advances a few time steps
and reports for each field:

  shape, dtype, writable   of the view
  same address             whether a view taken after the steps points to
                           the same memory as the first one
  first view live          whether the first view still shows the current
                           values (it does not when the field was moved to
                           new memory: the old view then reads freed memory)

Run it with the python/ and python/cracklet/ directories of a build on
PYTHONPATH, in an empty directory (the model writes its summary files there):

  PYTHONPATH=<build>/python:<build>/python/cracklet python3 python_buffers.py [2|3]

It prints one line per field. Run it against two builds and compare.
"""

import sys
import numpy as np
import cracklet as cra


def main():
    dim = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    nb_steps = 20
    if dim == 2:
        model = cra.SpectralModel(256, 1000, 0.3, 0.35, 5.3e9, 1263, 100, "buffer check 2D")
    else:
        model = cra.SpectralModel([64, 16], 1000, [0.3, 0.075], 0.35, 5.3e9, 1263, 100,
                                  "buffer check 3D")
    driver = cra.SimulationDriver(model)
    interfacer = cra.InterfacerLinearCoupledCohesive(model)
    for name, value in [("critical_normal_opening", 0.02e-3), ("critical_shear_opening", 0.02e-3),
                        ("max_normal_strength", 5e6), ("max_shear_strength", 5e6),
                        ("res_normal_strength", 5e5), ("res_shear_strength", 5e5)]:
        cra.DataRegister.registerParameterReal(name, value)
    interfacer.createUniformInterface()
    interfacer.createThroughCrack(0, 0.3 * 40 / 256)
    driver.initConstantLoading(3e6, 0, 0)

    # The jump fields have no shape before the first step: a view of them
    # taken earlier crashes, with upstream as with the fork.
    driver.solveStep()

    fields = [f for name, f in sorted(cra.DataFields.__members__.items())]
    first = {}
    for f in fields:
        data = cra.DataRegister.readData(f)
        if data.testMe() == 0:
            continue
        first[f] = np.asarray(data)

    for _ in range(nb_steps):
        driver.solveStep()

    print("%-28s %-14s %-8s %-8s %-12s %s" % ("field", "shape", "dtype", "writable",
                                               "same address", "first view live"))
    for f, view in first.items():
        now = np.asarray(cra.DataRegister.readData(f))
        same_address = view.__array_interface__["data"][0] == now.__array_interface__["data"][0]
        live = same_address or (view.shape == now.shape and np.array_equal(view, now))
        print("%-28s %-14s %-8s %-8s %-12s %s" % (
            f.name, "x".join(str(n) for n in view.shape), view.dtype, view.flags.writeable,
            same_address, live))


if __name__ == "__main__":
    main()
