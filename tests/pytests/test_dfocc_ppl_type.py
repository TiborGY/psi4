"""PPL_TYPE chooses the algorithm for the particle-particle ladder term in closed-shell CCD, CCSD, and OCCD. All algorithms
must give the same result. CD used to leave this term out of the CCD, OCCD, and Lambda equations."""

import psi4
import pytest
from utils import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.dfocc, pytest.mark.df]


@pytest.mark.parametrize("driver, method", [
    pytest.param(psi4.energy, "ccd", id="ccd"),
    pytest.param(psi4.energy, "ccsd", id="ccsd"),
    pytest.param(psi4.energy, "a-ccsd(t)", id="a-ccsd_t"),
    pytest.param(psi4.energy, "occd", id="occd"),
    pytest.param(psi4.gradient, "ccd", id="ccd gradient"),
    pytest.param(psi4.gradient, "ccsd", id="ccsd gradient"),
    pytest.param(psi4.gradient, "ccsd(t)", id="ccsd_t gradient"),
    pytest.param(psi4.gradient, "occd", id="occd gradient"),
])
def test_dfocc_ppl_type(driver, method):
    psi4.geometry("O\nH 1 0.958\nH 1 0.958 2 104.4776")
    psi4.set_options({
        "basis": "6-31g*",
        "df_basis_scf": "cc-pvdz-jkfit",
        "df_basis_cc": "cc-pvdz-ri",
        "cc_type": "df",
        "qc_module": "occ",
        "cholesky_tolerance": 1.0e-8,  # makes CD as accurate as the other algorithms
        "e_convergence": 1.0e-10,
        "r_convergence": 1.0e-9,
    })

    result = {}
    for ppl_type in ["low_mem", "high_mem", "auto", "cd"]:
        psi4.set_options({"ppl_type": ppl_type})
        result[ppl_type] = driver(method)

    for ppl_type in ["high_mem", "auto", "cd"]:
        assert compare_values(result["low_mem"], result[ppl_type], 8, f"{method} with PPL_TYPE {ppl_type}")
