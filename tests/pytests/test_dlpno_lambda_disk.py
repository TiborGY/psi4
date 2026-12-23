"""The Lambda equations of DLPNO-CCSD and DLPNO-BCCD read the PNO integrals again after the right-hand equations have been
solved. The results must not depend on whether these integrals are in core or on disk.
"""

import pytest
from utils import *

import psi4

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]


def _run(driver, method, on_disk):
    psi4.core.clean()
    psi4.core.clean_options()
    psi4.core.clean_variables()

    h2o = psi4.geometry("""
    0 1
    O
    H 1 1.0
    H 1 1.0 2 104.5
    symmetry c1
    """)
    psi4.set_options({
        "basis": "6-31g",
        "freeze_core": True,
        "scf_type": "df",
        "write_qia_pno": on_disk,
        "write_qab_pno": on_disk,
    })

    if driver == "energy":
        psi4.energy(method, molecule=h2o)
        return psi4.variable("A-(T) CORRECTION ENERGY")
    else:
        _, wfn = psi4.properties(method, properties=["dipole"], return_wfn=True, molecule=h2o)
        return wfn.array_variable(f"{method.upper()} DIPOLE").np


@pytest.mark.parametrize("driver,method", [
    ("energy", "dlpno-ccsd(t)_l"),
    # solves the Lambda equations for the initial and for the final orbitals
    ("energy", "dlpno-bccd(t)_l"),
    # solves the Lambda equations only for the final orbitals
    ("properties", "dlpno-bccd"),
])  # yapf: disable
def test_dlpno_lambda_disk(driver, method):
    in_core = _run(driver, method, on_disk=False)
    on_disk = _run(driver, method, on_disk=True)

    assert compare_values(in_core, on_disk, 9, f"{driver}('{method}') with PNO integrals on disk")
