import pytest

import psi4

from utils import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick, pytest.mark.cc, pytest.mark.eom]


def rohf_hydroxyl(options):
    psi4.core.clean()
    psi4.geometry("0 2\nO\nH 1 0.98")
    psi4.set_options({
        "reference": "rohf",
        "basis": "6-31g",
        "scf_type": "pk",
        "e_convergence": 9,
        "d_convergence": 9,
        "r_convergence": 8,
        "roots_per_irrep": [1, 1, 1, 1],
        **options,
    })


def test_eom_ccsd_semicanonical():
    """Making orbitals semicanonical mixes only occupied or only virtual ones, so it must not change the energies."""

    def energies(options):
        rohf_hydroxyl(options)
        psi4.energy("eom-ccsd")
        return [psi4.variable(f"CCSD ROOT {i} TOTAL ENERGY") for i in range(5)]

    canonical = energies({})
    semicanonical = energies({"semicanonical": True})

    assert compare_values(canonical, semicanonical, 8, "ROHF-EOM-CCSD energies, semicanonical vs. canonical")


def test_eom_ccsd_semicanonical_gradient():
    rohf_hydroxyl({"semicanonical": True})

    with pytest.raises(psi4.ValidationError) as e:
        psi4.gradient("eom-ccsd")

    assert "not available for semicanonical ROHF orbitals" in str(e.value)
