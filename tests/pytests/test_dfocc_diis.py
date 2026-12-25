"""The orbital-optimized methods of dfocc extrapolate the orbitals and the amplitudes together (DIIS). Without DIIS,
closed-shell OMP2.5 and OMP3 need more than 50 iterations for LiF, and diverge for BeO."""

import pytest

import psi4

from utils import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick, pytest.mark.dfocc]


# Reference energies are from a standalone spin-orbital code. It minimizes the energy with respect to the orbital
# rotations, with Lambda and the orbital gradient from automatic differentiation.
@pytest.mark.parametrize("method, geom, ref_energy", [
    pytest.param("omp2.5", "Li\nF 1 1.564", -107.1523392087, id="lif omp2.5"),
    pytest.param("omp3", "Li\nF 1 1.564", -107.1489872920, id="lif omp3"),
    pytest.param("omp2.5", "Be\nO 1 1.331", -89.6500619711, id="beo omp2.5"),
    pytest.param("omp3", "Be\nO 1 1.331", -89.6372978422, id="beo omp3"),
])
def test_dfocc_diis_energy(method, geom, ref_energy):
    psi4.geometry(geom)
    psi4.set_options({
        "basis": "cc-pvdz",
        "df_basis_scf": "def2-universal-jkfit",
        "df_basis_cc": "cc-pvdz-ri",
        "scf_type": "df",
        "mp_type": "df",
        "freeze_core": True,
        "mo_maxiter": 25,
        "e_convergence": 1.0e-10,
        "d_convergence": 1.0e-9,
        "r_convergence": 1.0e-8,
    })

    assert compare_values(ref_energy, psi4.energy(method), 8, f"{method.upper()} total energy")
