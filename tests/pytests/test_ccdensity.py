"""Densities and gradients of the conventional coupled-cluster modules. Both calculations used to crash."""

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
