import numpy as np
import pytest

import psi4

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]


@pytest.mark.smoke
def test_spacious_option():
    """tu1-h2o-energy"""
    #! Sample HF/cc-pVDZ H2O computation

    h2o = psi4.geometry("""
      O
      H 1 0.96
      H 1 0.96 2 104.5
    """)

    psi4.set_options({' basis ': "cc-pVDZ"})
    psi4.energy('scf')

    assert psi4.compare_values(-76.0266327341067125, psi4.variable('SCF TOTAL ENERGY'), 6, 'SCF energy')


# reference energies from ctests dfomp2-1, dfomp2-3, and dfomp3-1
_dfomp2_fc = -76.22932983844305
_dfomp2_ae = -76.23162682112805
_dfomp3_fc = -76.23621428348345


@pytest.mark.df
@pytest.mark.dfocc
@pytest.mark.parametrize("method,options,ref", [
    pytest.param("omp2", {"freeze_core": "true"}, _dfomp2_fc, id="omp2-fc-str"),
    pytest.param("omp2", {"freeze_core": True}, _dfomp2_fc, id="omp2-fc-bool"),
    pytest.param("omp2", {"freeze_core": -1}, _dfomp2_fc, id="omp2-fc-shell"),
    pytest.param("omp2", {"freeze_core": "policy", "freeze_core_policy": [0, 0, 0, 0, 1, 1, 1, 1]}, _dfomp2_fc, id="omp2-fc-policy"),
    pytest.param("omp2", {"num_frozen_docc": 1}, _dfomp2_fc, id="omp2-fc-num"),
    pytest.param("omp2", {"freeze_core": "false"}, _dfomp2_ae, id="omp2-ae-str"),
    pytest.param("omp2", {"freeze_core": False}, _dfomp2_ae, id="omp2-ae-bool"),
    pytest.param("omp3", {"freeze_core": True}, _dfomp3_fc, id="omp3-fc-bool"),
])  # yapf: disable
def test_dfocc_oo_freeze_core_spellings(method, options, ref):
    """However the core is (or isn't) frozen, RHF orbital optimization in DFOCC needs a usable MO Hessian."""

    psi4.geometry("""
      0 1
      O
      H 1 0.958
      H 1 0.958 2 104.4776
    """)

    psi4.set_options({
        "basis": "cc-pvdz",
        "df_basis_scf": "cc-pvdz-jkfit",
        "df_basis_cc": "cc-pvdz-ri",
        "scf_type": "df",
        "mp2_type": "df",
        "mp_type": "df",
    })
    psi4.set_options(options)
    energy = psi4.energy(method)

    assert psi4.compare_values(ref, energy, 6, f"DF-{method.upper()} total energy")
