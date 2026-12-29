"""Several coupled-cluster calculations in the same session, without psi4.core.clean() in between."""

import psi4
import pytest
from utils import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick, pytest.mark.cc]


def _energy(method, state, reference, symmetry="c2v", freeze_core="false"):
    psi4.geometry(f"{state}\nN\nH 1 1.02\nH 1 1.02 2 103.0\nsymmetry {symmetry}")
    psi4.set_options({
        "basis": "6-31g",
        "scf_type": "pk",
        "reference": reference,
        "freeze_core": freeze_core,
        "e_convergence": 1.0e-9,
        "d_convergence": 1.0e-9,
        "r_convergence": 1.0e-8,
    })
    return psi4.energy(method)


@pytest.mark.parametrize("first, second", [
    pytest.param(("cc2", "0 2", "rohf"), ("ccsd", "0 2", "rohf"), id="semicanonical orbitals, rohf orbitals"),
    pytest.param(("ccsd", "0 2", "uhf", "c2v", "true"), ("ccsd", "0 2", "uhf"), id="frozen core, all electrons"),
    pytest.param(("ccsd", "0 2", "uhf"), ("ccsd", "1 1", "rhf"), id="neutral, cation"),
    pytest.param(("ccsd", "1 1", "rhf"), ("ccsd", "0 2", "uhf"), id="cation, neutral"),
    pytest.param(("ccsd", "0 2", "uhf"), ("ccsd", "0 2", "uhf", "c1"), id="c2v, c1"),
])  # yapf: disable
def test_other_orbital_spaces(first, second):
    """The files of the first calculation are too small. The second one used to stop with a PSIO error"""
    expected = _energy(*second)
    psi4.core.clean()
    _energy(*first)
    assert compare_values(expected, _energy(*second), 8, "energy after another calculation")


def test_same_orbital_spaces():
    """The second calculation starts from the amplitudes of the first one"""
    energies, iterations = [], []
    for calculation in range(2):
        energies.append(_energy("ccsd", "0 2", "uhf"))
        iterations.append(psi4.variable("CCSD ITERATIONS"))
    assert compare_values(energies[0], energies[1], 8, "energy")
    assert iterations[1] < iterations[0] / 2
