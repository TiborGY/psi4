"""With CC_LAMBDA, dfocc also solves the Lambda equations after an energy. This must not change the energy, and the
Lambda equations must have the right solution. For open-shell CCD, it used to end with a segmentation fault."""

import re

import psi4
import pytest
from utils import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.dfocc, pytest.mark.df]


def _set_up(molecule, reference, cc_type="df"):
    psi4.core.clean()
    psi4.geometry({"H2O": "O\nH 1 0.958\nH 1 0.958 2 104.4776", "NH2": "0 2\nN\nH 1 1.02\nH 1 1.02 2 103.0"}[molecule])
    psi4.set_options({
        "basis": "6-31g*",
        "df_basis_scf": "cc-pvdz-jkfit",
        "df_basis_cc": "cc-pvdz-ri",
        "reference": reference,
        "cc_type": cc_type,
        "qc_module": "occ",
        "e_convergence": 1.0e-10,
        "r_convergence": 1.0e-9,
    })


@pytest.mark.parametrize("molecule, reference, method, cc_type", [
    pytest.param("H2O", "rhf", "ccd", "df", id="rhf-ccd"),
    pytest.param("H2O", "rhf", "ccsd", "df", id="rhf-ccsd"),
    pytest.param("H2O", "rhf", "ccsd(t)", "df", id="rhf-ccsd_t"),
    pytest.param("NH2", "uhf", "ccd", "df", id="uhf-ccd"),
    pytest.param("NH2", "uhf", "ccd", "cd", id="uhf-ccd-cd"),
    pytest.param("NH2", "uhf", "ccsd", "df", id="uhf-ccsd"),
    pytest.param("NH2", "uhf", "ccsd(t)", "df", id="uhf-ccsd_t"),
])
def test_dfocc_lambda_energy(molecule, reference, method, cc_type):
    _set_up(molecule, reference, cc_type)
    expected = psi4.energy(method)
    psi4.set_options({"cc_lambda": True})
    assert compare_values(expected, psi4.energy(method), 9, f"{method} energy with CC_LAMBDA")


def test_dfocc_lambda_ccd(tmp_path):
    def lambda_energy(driver):
        """Energy expression with L2 instead of T2, from the last Lambda iteration"""
        output = tmp_path / "ccd.out"
        psi4.core.set_output_file(str(output), False)
        driver("ccd")
        psi4.core.set_output_file(str(tmp_path / "other.out"), False)
        iterations = re.search("DF-CCDL iterations.*DF-CCDL ITERATIONS ARE CONVERGED", output.read_text(), re.DOTALL)
        return float(re.findall(r"^ +\d+ +(-\d+\.\d+) ", iterations[0], re.MULTILINE)[-1])

    psi4.set_options({"cc_lambda": True})

    # A closed-shell molecule has the same solution with both references
    _set_up("H2O", "rhf")
    expected = lambda_energy(psi4.energy)
    _set_up("H2O", "uhf")
    assert compare_values(expected, lambda_energy(psi4.energy), 7, "Lambda energy of H2O, UHF against RHF")

    # Gradients solve the same equations
    _set_up("NH2", "uhf")
    expected = lambda_energy(psi4.gradient)
    assert compare_values(expected, lambda_energy(psi4.energy), 8, "Lambda energy of NH2, energy against gradient")
