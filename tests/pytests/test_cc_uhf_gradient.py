import pytest

import psi4

from utils import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick, pytest.mark.cc]


def test_uhf_ccsd_gradient_irrep_without_virtuals():
    """Symmetry must not change the gradient, even if an irrep has occupied, but no virtual orbitals.

    This is the case for the A2 irrep of NO2 in STO-3G.

    """

    def ccsd_gradient(symmetry):
        psi4.geometry(f"""
            0 2
            N  0.0  0.0  0.3
            O  0.0  1.1 -0.2
            O  0.0 -1.1 -0.2
            symmetry {symmetry}
            no_reorient
            no_com
        """)
        psi4.set_options({
            "reference": "uhf",
            "basis": "sto-3g",
            "scf_type": "pk",
            "qc_module": "ccenergy",
            "e_convergence": 9,
            "d_convergence": 9,
            "r_convergence": 8,
        })
        return psi4.gradient("ccsd")

    ref = ccsd_gradient("c1")
    psi4.core.clean()

    assert compare_values(ref, ccsd_gradient("c2v"), 8, "UHF-CCSD gradient, C2v vs. C1")


@pytest.mark.findif
def test_uhf_ccsd_t_gradient():
    psi4.geometry("0 2\nO\nH 1 0.98")
    psi4.set_options({
        "reference": "uhf",
        "basis": "6-31g",
        "scf_type": "pk",
        "qc_module": "ccenergy",
        "e_convergence": 9,
        "d_convergence": 9,
        "r_convergence": 8,
        "points": 5,
    })

    analytic = psi4.gradient("ccsd(t)", dertype=1)
    findif = psi4.gradient("ccsd(t)", dertype=0)

    assert compare_values(findif, analytic, 8, "UHF-CCSD(T) gradient, analytic vs. finite differences")
