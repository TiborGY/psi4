"""Densities and gradients of the conventional coupled-cluster modules. These calculations used to fail."""

import psi4
import pytest
from utils import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick, pytest.mark.cc]


def test_ccsd_dipole_frozen_core():
    """In NaH, two irreps have frozen core orbitals, but no active occupied ones"""
    dipole = {}
    for symmetry in ["c2v", "c1"]:
        psi4.core.clean()
        psi4.geometry(f"Na\nH 1 1.90\nsymmetry {symmetry}")
        psi4.set_options({"basis": "6-31g", "scf_type": "pk", "freeze_core": "true", "r_convergence": 1.0e-8})
        psi4.properties("ccsd", properties=["dipole"])
        dipole[symmetry] = psi4.variable("CCSD DIPOLE")

    assert abs(dipole["c1"][2]) > 1.0
    assert compare_values(dipole["c1"], dipole["c2v"], 6, "CCSD dipole moment")


def test_uhf_ccsd_gradient_restart():
    """The second gradient restarts from the first one, but needs more iterations and DIIS vectors"""
    psi4.geometry("0 2\nN\nH 1 1.02\nH 1 1.02 2 103.0")
    psi4.set_options({"basis": "6-31g", "scf_type": "pk", "reference": "uhf", "d_convergence": 1.0e-9})
    tight = {"e_convergence": 1.0e-10, "r_convergence": 1.0e-9}
    psi4.set_options(tight)
    expected = psi4.gradient("ccsd")

    psi4.core.clean()
    psi4.set_options({"e_convergence": 1.0e-3, "r_convergence": 1.0e-3})
    psi4.gradient("ccsd")
    psi4.set_options(tight)
    assert compare_values(expected, psi4.gradient("ccsd"), 7, "UHF-CCSD gradient")


def _with_symmetry(driver, method, molecule, symmetries, options):
    """Compare the results of two point groups"""
    results = []
    for symmetry in symmetries:
        psi4.core.clean()
        psi4.geometry(f"{molecule}\nsymmetry {symmetry}")
        psi4.set_options({"basis": "sto-3g", "scf_type": "pk", "d_convergence": 1.0e-9, "r_convergence": 1.0e-8})
        psi4.set_options(options)
        if method.startswith("eom"):
            psi4.set_options({"roots_per_irrep": {"c1": [1], "c2v": [1, 0, 0, 0]}[symmetry]})
        results.append(driver(method))
    assert compare_values(*results, 7, f"{method} in {symmetries}")


@pytest.mark.parametrize("driver, method, reference", [
    pytest.param(psi4.gradient, "ccsd", "uhf", id="ccsd gradient"),
    pytest.param(psi4.gradient, "ccd", "uhf", id="ccd gradient"),
    pytest.param(psi4.energy, "eom-ccsd", "uhf", id="eom-ccsd energy"),
    pytest.param(psi4.energy, "occd", "uhf", id="occd energy uhf"),
    pytest.param(psi4.energy, "occd", "rohf", id="occd energy rohf"),
])  # yapf: disable
def test_irrep_without_virtual_orbitals(driver, method, reference):
    """In NH2 with STO-3G, there is an occupied alpha orbital of B1 symmetry, but no virtual one"""
    _with_symmetry(driver, method, "0 2\nN\nH 1 1.02\nH 1 1.02 2 103.0", ["c1", "c2v"], {"reference": reference})


@pytest.mark.parametrize("molecule, symmetry", [
    pytest.param("0 3\nO\nO 1 1.21", "c2h", id="O2"),
    pytest.param("0 1\nH\nH 1 0.80", "d2h", id="H2"),
])  # yapf: disable
def test_rohf_gradient_few_rotations(molecule, symmetry):
    """With STO-3G, only few orbitals of O2 can rotate into each other in C2h symmetry, and none of H2 in D2h"""
    _with_symmetry(psi4.gradient, "ccsd", molecule, ["c1", symmetry], {"reference": "rohf"})


def test_uhf_gradient_linear_molecule():
    """The rotation of the two pi orbitals of OH does not change the energy. In C2 symmetry, it is one of the variables
    of the orbital response, so the equations have a row of zeros. The gradient used to be NaN"""
    _with_symmetry(psi4.gradient, "ccsd", "0 2\nO\nH 1 0.97", ["c2v", "c2"], {"reference": "uhf"})
