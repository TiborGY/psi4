"""A larger basis set or more correlated orbitals in the same session, without psi4.core.clean() in between."""

import os
from pathlib import Path

import numpy as np
import psi4
import pytest
from utils import compare_arrays

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]

_sto3g = {"basis": "sto-3g"}
_631g = {"basis": "6-31g"}
_dz = {"basis": "cc-pvdz"}
_frozen_core = {"basis": "6-31g", "freeze_core": "true"}
_all_electrons = {"basis": "6-31g", "freeze_core": "false"}
_psimrcc = {
    "psimrcc__corr_wfn": "ccsd_t",
    "psimrcc__frozen_docc": [1, 0, 0, 0],
    "psimrcc__restricted_docc": [2, 0, 1, 1],
    "psimrcc__active": [0, 0, 0, 0],
}


def _run(driver, method, options):
    """Energy or gradient of water, and the size of all scratch files"""
    psi4.geometry("O\nH 1 0.96\nH 1 0.96 2 104.5")
    psi4.set_options({
        "scf_type": "pk",
        "e_convergence": 1.0e-9,
        "d_convergence": 1.0e-9,
        "r_convergence": 1.0e-8,
        **options,
    })
    result = np.array(driver(method))
    scratch = Path(psi4.core.IOManager.shared_object().get_default_path())
    return result, sum(file.stat().st_size for file in scratch.glob(f"*.{os.getpid()}.*"))


@pytest.mark.parametrize("first, second, driver, method, options", [
    pytest.param(_sto3g, _631g, psi4.energy, "scf", {"stability_analysis": "check"}, id="scf"),
    pytest.param(_sto3g, _631g, psi4.gradient, "ccsd", {}, id="ccenergy"),
    pytest.param(_sto3g, _631g, psi4.energy, "remp2", {"cc_type": "conv"}, id="occ energy"),
    pytest.param(_sto3g, _631g, psi4.gradient, "omp2", {"mp2_type": "conv"}, id="occ gradient"),
    pytest.param(_sto3g, _631g, psi4.gradient, "omp2", {"mp2_type": "df", "scf_type": "df"}, id="dfocc gradient"),
    pytest.param(_sto3g, _631g, psi4.energy, "ccsd(t)", {"cc_type": "df", "qc_module": "occ", "cc_lambda": True}, id="dfocc binary file"),
    pytest.param(_sto3g, _631g, psi4.gradient, "dct", {"dct_type": "conv"}, id="dct"),
    pytest.param(_sto3g, _631g, psi4.gradient, "dct", {"dct_type": "df", "scf_type": "df"}, id="dct df"),
    pytest.param(_sto3g, _631g, psi4.energy, "cisd", {"ci_type": "conv", "qc_module": "detci"}, id="detci"),
    pytest.param(_sto3g, _631g, psi4.energy, "casscf", {"restricted_docc": [1, 0, 0, 0], "active": [3, 0, 1, 2]}, id="casscf"),
    pytest.param(_631g, _dz, psi4.energy, "mp2", {"mp2_type": "conv", "qc_module": "fnocc"}, id="fnocc"),
    pytest.param(_631g, _dz, psi4.energy, "psimrcc_scf", _psimrcc, id="psimrcc"),
    pytest.param(_frozen_core, _all_electrons, psi4.energy, "mp2", {"mp2_type": "conv", "qc_module": "occ"}, id="occ all electrons"),
    pytest.param(_frozen_core, _all_electrons, psi4.energy, "ccsd", {"cc_type": "df", "qc_module": "occ"}, id="dfocc all electrons"),
])  # yapf: disable
def test_larger_calculation(first, second, driver, method, options):
    """The files of the first calculation are too small. The second one used to stop with a PSIO error"""
    expected, size = _run(driver, method, {**options, **second})
    psi4.core.clean()
    _run(driver, method, {**options, **first})
    result, size_again = _run(driver, method, {**options, **second})
    assert compare_arrays(expected, result, 8, "result after a smaller calculation")
    assert size_again - size < 20000, "unused space of large files"
