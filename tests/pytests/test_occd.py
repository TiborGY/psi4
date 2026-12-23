import pytest

import psi4

from utils import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick, pytest.mark.dfoccd]

# Tight enough to compare energies to 1e-8 Eh
_tight = {
    "basis": "cc-pvdz",
    "df_basis_scf": "cc-pvdz-jkfit",
    "df_basis_cc": "cc-pvdz-ri",
    "scf_type": "df",
    "cc_type": "df",
    "e_convergence": 1.0e-10,
    "d_convergence": 1.0e-9,
    "r_convergence": 1.0e-8,
}


# Reference energies are from a standalone spin-orbital code. It minimizes the DF-CCD energy with respect to the orbital
# rotations, with Lambda and the orbital gradient from automatic differentiation of the CCD Lagrangian.
@pytest.mark.parametrize("geom, options, ref_energy, ref_correction", [
    pytest.param("O\nH 1 0.958\nH 1 0.958 2 104.4776", {},
                 -76.240106460760, 0.000650439727, id="h2o ae"),
    pytest.param("O\nH 1 0.958\nH 1 0.958 2 104.4776", {"freeze_core": "true"},
                 -76.238134767247, 0.000651853442, id="h2o fc"),
    pytest.param("O\nH 1 0.958\nH 1 0.958 2 104.4776", {"ppl_type": "low_mem"},
                 -76.240106460760, 0.000650439727, id="h2o ae low_mem"),
    pytest.param("O\nH 1 1.45\nH 1 1.45 2 104.4776", {},
                 -76.070497316305, 0.004824977842, id="stretched h2o ae"),
    pytest.param("N\nN 1 1.10", {"freeze_core": "true"},
                 -109.263391157664, 0.002511902874, id="n2 fc"),
])  # yapf: disable
def test_dfoccd_energy(geom, options, ref_energy, ref_correction):
    psi4.geometry(geom)
    psi4.set_options({**_tight, **options})

    energy, wfn = psi4.energy("occd", return_wfn=True)

    assert compare_values(ref_energy, energy, 8, "OCCD total energy")
    for obj in [psi4.core, wfn]:
        assert compare_values(ref_energy, obj.variable("OCCD TOTAL ENERGY"), 8, "OCCD TOTAL ENERGY")
        assert compare_values(ref_energy - wfn.variable("SCF TOTAL ENERGY"),
                              obj.variable("OCCD CORRELATION ENERGY"), 8, "OCCD CORRELATION ENERGY")
        assert compare_values(ref_correction, obj.variable("OCCD REFERENCE CORRECTION ENERGY"), 6,
                              "OCCD REFERENCE CORRECTION ENERGY")


@pytest.mark.parametrize("distance", [0.74, 2.5])
def test_dfoccd_two_electrons(distance):
    """For two electrons, OCCD and CCSD are both exact. The Hamiltonian is the same
    for all orbitals only if the reference and correlation fitting bases are equal."""

    psi4.geometry(f"H\nH 1 {distance}")
    psi4.set_options({**_tight, "df_basis_cc": "cc-pvdz-jkfit"})

    assert compare_values(psi4.energy("ccsd"), psi4.energy("occd"), 8, "OCCD = CCSD for H2")


@pytest.mark.parametrize("options", [
    pytest.param({"reference": "uhf"}, id="uhf"),
    pytest.param({"cc_type": "conv"}, id="conv"),
    pytest.param({"cc_type": "cd"}, id="cd"),
])
def test_occd_not_available(options):
    psi4.geometry("H\nH 1 0.74")
    psi4.set_options({**_tight, **options})

    with pytest.raises(psi4.MissingMethodError):
        psi4.energy("occd")
