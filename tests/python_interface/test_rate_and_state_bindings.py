#!/usr/bin/env python3

# @file   test_rate_and_state_bindings.py
#
# @author Gaëtan Cortes <gaetan.cortes@epfl.ch>
#
# @date   Tue Nov  3 2026
#
# @brief  pytest coverage of the rate and state law python bindings
#
# @section LICENSE
#
# cRacklet - A spectral boundary integral method for interface fracture simulation
# Copyright (©) 2012 - 2013 Fabian Barras
#               2014 - ongoing EPFL (Ecole Polytechnique Fédérale de Lausanne)
#               Laboratory (LSMS - Laboratoire de Simulation en Mécanique des Solides)
#
# cRacklet is the result of a collaboration between the Computational Solid Mechanics
# Laboratory (LSMS) of Ecole Polytechnique Fédérale de Lausanne (EPFL), Switzerland
# and the Department of Aerospace Engineering of the University of Illinois at
# Urbana-Champaign, United States of America.
#
# cRacklet is free software: you can redistribute it and/or modify it under the terms
# of the GNU General Public License as published by the Free Software Foundation,
# either version 3 of the License, or (at your option) any later version.
#
# cRacklet is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
# without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
# See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with this program.
# If not, see <http://www.gnu.org/licenses/>.

# ===============================================================================

import signal
import subprocess
import sys

import numpy as np
import pytest

import cracklet as cra

# Small 3D grid: big enough for a meaningful state field, small enough to
# keep the FFTs and kernel setup fast
NB_X = 32
NB_Z = 32
DOM_SIZE = 0.5
LOAD = 0.36e6


@pytest.fixture(scope="module")
def rs_model(tmp_path_factory):
    """Minimal 3D rate-and-state model with a uniform interface.

    Module scoped: DataRegister is process-global, so a second SpectralModel
    in the same process aborts on already-registered parameters.
    """
    output_dir = tmp_path_factory.mktemp("rate_and_state_bindings")

    nu = 0.33
    E = 2 * 9e9 * (1 + nu)
    cs = 2738.6
    tcut = 100

    cra.DataRegister.readInputFile("input_rate_and_state.cra")

    model = cra.SpectralModel(
        [NB_X, NB_Z],
        10,
        [DOM_SIZE, DOM_SIZE],
        nu,
        E,
        cs,
        tcut,
        "R&S bindings test",
        f"{output_dir}/",
    )
    model.initModel(0.2)

    v0 = cra.DataRegister.getParameterReal("v0")
    interfacer = cra.InterfacerWeakeningRateAndState(model)
    law = model.getInterfaceLaw()
    interfacer.createUniformInterface()
    law.setVelocityPredictor([0.0, 0.0, v0])

    model.setLoadingCase(LOAD, 90, 90)
    model.updateLoads()
    return model, law, output_dir


@pytest.fixture(scope="module")
def read_state(rs_model):
    """Return a callable dumping and reading the current state field."""
    model, _, output_dir = rs_model
    filename = "STD_state_variable.cra"
    dumper = cra.DataDumper(model)
    dumper.initDumper(filename, cra.DataFields._state_variable)

    def read():
        dumper.dump(filename)
        return np.loadtxt(output_dir / filename, ndmin=2)[-1]

    return read


def run_time_steps(model, nb_steps):
    """Advance the model through the standard update sequence."""
    for _ in range(nb_steps):
        model.updateDisplacements()
        model.fftOnDisplacements()
        model.computeStress()
        if model.getCurrentTimeStep() == 0:
            model.initInterfaceFields()
        else:
            model.computeInterfaceFields()
        model.increaseTimeStep()


@pytest.mark.parametrize(
    "init_state_evolution",
    [
        lambda law, v0: law.initSlipStateEvolution(),
        lambda law, v0: law.initExpStateEvolution(v0),
        lambda law, v0: law.initHybridStateEvolution(),
    ],
    ids=["slip", "exp", "hybrid"],
)
def test_init_state_evolutions(rs_model, read_state, init_state_evolution):
    """Each state evolution initializes and steps without corrupting phi."""
    model, law, _ = rs_model
    v0 = cra.DataRegister.getParameterReal("v0")
    init_state_evolution(law, v0)

    run_time_steps(model, 3)

    phi = read_state()
    assert phi.shape == (NB_X * NB_Z,)
    assert np.all(np.isfinite(phi))
    assert np.all(phi > 0)


def test_compute_next_average_velocity(rs_model):
    """The imposed-velocity predictor returns two finite components."""
    model, law, _ = rs_model
    run_time_steps(model, 3)

    v_next = law.computeNextAverageVelocity()

    assert len(v_next) == 2
    assert np.all(np.isfinite(v_next))


def test_insert_circular_gaussian_perturbation_state(rs_model, read_state):
    """Amplitude 0.5 halves phi at the perturbation center, edges untouched."""
    _, law, _ = rs_model
    before = read_state()

    law.insertCircularGaussianPerturbationState([4.0, 4.0], 0.5)

    after = read_state()
    assert after.min() == pytest.approx(0.5 * before.min(), rel=1e-12)
    assert after.max() == pytest.approx(before.max(), rel=1e-5)


def test_add_gaussian_noise_to_state_field(rs_model, read_state):
    """Multiplicative noise perturbs the field but preserves its mean."""
    _, law, _ = rs_model
    before = read_state()

    law.addGaussianNoiseToStateField(0.1)

    after = read_state()
    assert np.all(np.isfinite(after))
    assert np.all(after > 0)
    assert not np.allclose(after, before)
    assert after.mean() == pytest.approx(before.mean(), rel=0.05)


def test_insert_perturbation_from_file(rs_model, read_state, tmp_path):
    """phi is scaled by (1 + pert) for each element of the input file."""
    _, law, _ = rs_model
    before = read_state()
    n_ele = NB_X * NB_Z

    zero_file = tmp_path / "perturbation_zero.dat"
    zero_file.write_text("\n".join(["0.0"] * n_ele) + "\n")
    law.insertPerturbationFromFile(str(zero_file))
    assert np.allclose(read_state(), before)

    one_file = tmp_path / "perturbation_one.dat"
    one_file.write_text("\n".join(["1.0"] * n_ele) + "\n")
    law.insertPerturbationFromFile(str(one_file))
    assert np.allclose(read_state(), 2 * before)


# Child script run by test_nonfinite_state_guard_aborts: builds a small model,
# overflows the state variable to inf and takes one more step, which must
# abort on the non-finite solver guard through cRacklet::error
GUARD_CHILD_SCRIPT = """\
import sys

import numpy as np

import cracklet as cra

NB = 32
out_dir = sys.argv[1].rstrip("/") + "/"

nu = 0.33
E = 2 * 9e9 * (1 + nu)
cs = 2738.6
tcut = 100

cra.DataRegister.readInputFile("input_rate_and_state.cra")

model = cra.SpectralModel(
    [NB, NB], 10, [0.5, 0.5], nu, E, cs, tcut, "guard test", out_dir
)
model.initModel(0.2)

v0 = cra.DataRegister.getParameterReal("v0")
interfacer = cra.InterfacerWeakeningRateAndState(model)
law = model.getInterfaceLaw()
law.initHybridStateEvolution()
interfacer.createUniformInterface()
law.setVelocityPredictor([0.0, 0.0, v0])

model.setLoadingCase(0.36e6, 90, 90)
model.updateLoads()


def step(first):
    model.updateDisplacements()
    model.fftOnDisplacements()
    model.computeStress()
    if first:
        model.initInterfaceFields()
    else:
        model.computeInterfaceFields()
    model.increaseTimeStep()


step(True)  # one clean step

# Overflow phi to inf: (1 + 1e308) applied twice
pert_file = out_dir + "perturbation_big.dat"
with open(pert_file, "w") as f:
    f.write("\\n".join(["1e308"] * (NB * NB)) + "\\n")
law.insertPerturbationFromFile(pert_file)
law.insertPerturbationFromFile(pert_file)

dumper = cra.DataDumper(model)
dumper.initDumper("phi_check.cra", cra.DataFields._state_variable)
dumper.dump("phi_check.cra")
print(
    "PHI_MAX_AFTER_INJECTION:",
    np.loadtxt(out_dir + "phi_check.cra", ndmin=2)[-1].max(),
)

step(False)  # must abort on the non-finite solver guard
print("REACHED_END_WITHOUT_ABORT")
"""


def test_nonfinite_state_guard_aborts(tmp_path):
    """A non-finite state variable aborts the simulation via cRacklet::error.

    The solver guards are failure paths never reached by passing
    simulations, so they are exercised in a child process (the abort would
    otherwise kill the pytest process): phi is overflowed to inf through
    insertPerturbationFromFile and the next time step must abort with a
    diagnostic instead of silently corrupting the fields.
    """
    out_dir = tmp_path / "guard"
    out_dir.mkdir()
    script = tmp_path / "guard_child.py"
    script.write_text(GUARD_CHILD_SCRIPT)

    proc = subprocess.run(
        [sys.executable, str(script), str(out_dir)],
        capture_output=True,
        text=True,
        timeout=120,
    )

    assert "REACHED_END_WITHOUT_ABORT" not in proc.stdout
    assert proc.returncode == -signal.SIGABRT, proc.stderr
    assert "!!! cRacklet Error !!!" in proc.stderr
    assert "Non-finite" in proc.stderr


if __name__ == "__main__":
    sys.exit(pytest.main(sys.argv))
