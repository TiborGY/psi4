import pytest

import psi4

from utils import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick, pytest.mark.cc]

water = "0 1\nO\nH 1 0.97\nH 1 0.97 2 103.0"
hydroxyl = "0 2\nO\nH 1 0.98"


def ccsd_gradient():
    return psi4.gradient("ccsd").np


def eom_ccsd_energies():
    psi4.set_options({"roots_per_irrep": [1, 1, 1, 1]})
    psi4.energy("eom-ccsd")
    return [psi4.variable(f"CCSD ROOT {i} TOTAL ENERGY") for i in range(5)]


@pytest.mark.parametrize("cachelevel", [0, 1, 3, 4])
@pytest.mark.parametrize("calculation, reference, geometry", [
    pytest.param(ccsd_gradient, "rhf", water, id="ccsd_gradient-rhf"),
    pytest.param(ccsd_gradient, "uhf", hydroxyl, id="ccsd_gradient-uhf"),
    pytest.param(eom_ccsd_energies, "rhf", water, id="eom_ccsd_energies-rhf", marks=pytest.mark.eom),
    pytest.param(eom_ccsd_energies, "rohf", hydroxyl, id="eom_ccsd_energies-rohf", marks=pytest.mark.eom),
    pytest.param(eom_ccsd_energies, "uhf", hydroxyl, id="eom_ccsd_energies-uhf", marks=pytest.mark.eom),
])
def test_cc_cachelevel(calculation, reference, geometry, cachelevel):
    """CACHELEVEL controls what DPD holds in memory, so it must not change any result.

    From level 3 on, the ovvv intermediates of HBAR are cached, which both gradients and EOM-CCSD use. For RHF and UHF,
    these are written row by row, and unlike the other quantities written this way, they have different numbers of rows
    and columns.

    """

    def run(level):
        psi4.geometry(geometry)
        psi4.set_options({
            "basis": "6-31g",
            "reference": reference,
            "scf_type": "pk",
            "qc_module": "ccenergy",
            "e_convergence": 9,
            "d_convergence": 9,
            "r_convergence": 8,
            "cachelevel": level,
        })
        return calculation()

    ref = run(2)  # default level
    psi4.core.clean()

    assert compare_values(ref, run(cachelevel), 8, f"{calculation.__name__}, {reference.upper()}, level {cachelevel}")
