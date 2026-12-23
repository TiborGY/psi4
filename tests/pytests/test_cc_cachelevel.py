import pytest

import psi4

from utils import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]


@pytest.mark.parametrize("cachelevel", [0, 1, 3, 4])
@pytest.mark.parametrize("reference, geometry", [
    pytest.param("rhf", "0 1\nO\nH 1 0.97\nH 1 0.97 2 103.0", id="rhf"),
    pytest.param("uhf", "0 2\nO\nH 1 0.98", id="uhf"),
])
def test_cc_gradient_cachelevel(reference, geometry, cachelevel):
    """CACHELEVEL controls what DPD holds in memory, so it must not change any result.

    From level 3 on, the ovvv intermediates of HBAR are cached. For RHF and UHF, these are written row by row, and unlike
    the other quantities written this way, they have different numbers of rows and columns.

    """

    def ccsd_gradient(level):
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
        return psi4.gradient("ccsd").np

    ref = ccsd_gradient(2)  # default level
    psi4.core.clean()

    assert compare_values(ref, ccsd_gradient(cachelevel), 8, f"{reference.upper()}-CCSD gradient, level {cachelevel}")
