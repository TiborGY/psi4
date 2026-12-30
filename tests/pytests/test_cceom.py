"""Excited states with EOM-CCSD if the first guess is already exact, as it happens with very small basis sets. The
solver used to crash or to find no state."""

import psi4
import pytest
from utils import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick, pytest.mark.cc, pytest.mark.eom]


def _state(molecule, reference, roots):
    """Total energy of the only requested state"""
    psi4.core.clean()
    psi4.geometry(molecule)
    psi4.set_options({
        "basis": "sto-3g",
        "scf_type": "pk",
        "reference": reference,
        "roots_per_irrep": roots,
        "e_convergence": 1.0e-9,
        "r_convergence": 1.0e-8,
    })
    psi4.energy("eom-ccsd")
    return psi4.variable("CC ROOT 1 TOTAL ENERGY")


def test_two_electrons():
    """EOM-CCSD is exact for two electrons"""
    molecule = "1 1\nHe\nH 1 0.77\nsymmetry c1"
    energy = _state(molecule, "rhf", [1])
    psi4.set_options({"num_roots": 2, "ci_type": "conv"})
    psi4.energy("fci")
    assert compare_values(psi4.variable("CI ROOT 1 TOTAL ENERGY"), energy, 7, "excited state of HeH+, full CI")


@pytest.mark.parametrize("reference", ["uhf", "rohf"])
def test_degenerate_ground_state(reference):
    """The lowest B1 state of OH is the other component of its ground state"""
    energy = _state("0 2\nO\nH 1 0.97\nsymmetry c2v", reference, [0, 0, 1, 0])
    assert compare_values(psi4.variable("CCSD TOTAL ENERGY"), energy, 7, "other component of the ground state")


def test_atom_without_virtual_alpha_orbitals():
    """In the N atom with STO-3G, UHF and ROHF orbitals are the same"""
    molecule = "0 4\nN\nsymmetry c1"
    energies = [_state(molecule, reference, [1]) for reference in ["rohf", "uhf"]]
    assert compare_values(*energies, 7, "excited state of N, UHF against ROHF")
