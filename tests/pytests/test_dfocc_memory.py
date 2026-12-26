"""
At the start, the orbital-optimized methods in dfocc compare the memory they need with the memory setting. If the setting is
too small, they must stop and name the right amount. With this amount, they must run.
"""

import re

import psi4
import pytest
from utils import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.dfocc, pytest.mark.df]

_molecules = {
    "Ne4": "Ne 0 0 0\nNe 0 0 3\nNe 0 0 6\nNe 0 0 9",
    "H2O": "O\nH 1 0.958\nH 1 0.958 2 104.4776",
    "NH2": "0 2\nN\nH 1 1.02\nH 1 1.02 2 103.0",
}
_ne4 = {"basis": "cc-pvdz", "freeze_core": False}  # the amplitudes need most
_cd = {**_ne4, "scf_type": "cd", "mp2_type": "cd", "mp_type": "cd", "cc_type": "cd"}
_tz = {"basis": "cc-pvtz", "freeze_core": True}  # the integrals need most


def _scf(molecule, reference, options):
    psi4.geometry(_molecules[molecule] + "\nsymmetry c1")
    psi4.set_options({
        "reference": reference,
        "scf_type": "disk_df",
        "df_ints_io": "save",
        "mp2_type": "df",
        "mp_type": "df",
        "cc_type": "df",
        **options
    })
    return psi4.energy("scf", return_wfn=True)[1]


def _needed(method, ref_wfn, driver=psi4.energy):
    """Memory (MiB) that the calculation names when it stops"""
    psi4.core.set_memory_bytes(1_000_000)  # has no lower limit, unlike psi4.set_memory
    with pytest.raises(RuntimeError, match="NOT enough memory") as error:
        driver(method, ref_wfn=ref_wfn)
    return int(re.search(r"Set the memory to at least (\d+) MiB", str(error.value))[1])


# The reference values are the largest amounts of memory in use (MiB), measured by counting all allocations
@pytest.mark.parametrize("molecule, reference, method, options, measured", [
    pytest.param("Ne4", "rhf", "omp2", _ne4, 16.6, id="rhf-omp2"),
    pytest.param("Ne4", "rhf", "omp2.5", _ne4, 22.6, id="rhf-omp2.5"),
    pytest.param("Ne4", "rhf", "omp3", _ne4, 22.6, id="rhf-omp3"),
    pytest.param("Ne4", "rhf", "olccd", _ne4, 20.8, id="rhf-olccd"),
    pytest.param("Ne4", "rhf", "oremp2", _ne4, 24.8, id="rhf-oremp2"),
    pytest.param("Ne4", "rhf", "occd", _ne4, 24.6, id="rhf-occd"),
    pytest.param("Ne4", "uhf", "omp2", _ne4, 18.7, id="uhf-omp2"),
    pytest.param("Ne4", "uhf", "omp2.5", _ne4, 30.3, id="uhf-omp2.5"),
    pytest.param("Ne4", "uhf", "omp3", _ne4, 30.3, id="uhf-omp3"),
    pytest.param("Ne4", "uhf", "olccd", _ne4, 25.6, id="uhf-olccd"),
    pytest.param("Ne4", "uhf", "oremp2", _ne4, 29.5, id="uhf-oremp2"),
    pytest.param("Ne4", "uhf", "occd", _ne4, 30.9, id="uhf-occd"),
    pytest.param("Ne4", "rhf", "omp2", _cd, 16.6, id="cd-rhf-omp2"),
    pytest.param("Ne4", "rhf", "omp2.5", _cd, 22.5, id="cd-rhf-omp2.5"),
    pytest.param("Ne4", "rhf", "omp3", _cd, 22.5, id="cd-rhf-omp3"),
    pytest.param("Ne4", "rhf", "olccd", _cd, 21.7, id="cd-rhf-olccd"),
    pytest.param("Ne4", "rhf", "oremp2", _cd, 25.7, id="cd-rhf-oremp2"),
    pytest.param("H2O", "rhf", "omp2", _tz, 10.8, id="rhf-omp2-integrals"),
    pytest.param("H2O", "rhf", "oremp2", _tz, 11.1, id="rhf-oremp2-ladder"),
    pytest.param("NH2", "uhf", "omp3", _tz, 14.5, id="uhf-omp3-ladder"),
    pytest.param("NH2", "uhf", "occd(t)", _tz, 16.8, id="uhf-occd_t"),
])  # yapf: disable
def test_dfocc_memory(molecule, reference, method, options, measured):
    needed = _needed(method, _scf(molecule, reference, options))
    assert 0.97 * measured < needed < 1.1 * measured + 1


def test_dfocc_memory_gradient():
    # measured as above: 22.2 MiB, in the back-transformation of the density matrices
    assert _needed("omp2", _scf("Ne4", "rhf", _ne4), psi4.gradient) in (22, 23)


@pytest.mark.parametrize("molecule, reference, method, options", [
    pytest.param("H2O", "rhf", "omp2", _tz, id="rhf-omp2"),
    pytest.param("H2O", "rhf", "occd", _tz, id="rhf-occd"),
    pytest.param("NH2", "uhf", "omp3", _tz, id="uhf-omp3"),
    pytest.param("NH2", "uhf", "occd(t)", _tz, id="uhf-occd_t"),
])
def test_dfocc_memory_exact(molecule, reference, method, options):
    ref_wfn = _scf(molecule, reference, {**options, "e_convergence": 8, "r_convergence": 6})
    ample = psi4.energy(method, ref_wfn=ref_wfn)
    needed = _needed(method, ref_wfn)

    psi4.core.set_memory_bytes((needed - 1) * 1024**2)
    with pytest.raises(RuntimeError, match=f"at least {needed} MiB"):
        psi4.energy(method, ref_wfn=ref_wfn)

    psi4.core.set_memory_bytes(needed * 1024**2)
    assert compare_values(ample, psi4.energy(method, ref_wfn=ref_wfn), 8, f"{method} with exactly the named memory")
