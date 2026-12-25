"""The orbital-optimized methods of dfocc extrapolate the orbitals and the amplitudes together (DIIS). Without DIIS,
closed-shell OMP2.5 and OMP3 need more than 50 iterations for LiF, and diverge for BeO."""

import pytest

import psi4

from utils import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick, pytest.mark.dfocc]

lif, beo, beli = "Li\nF 1 1.564", "Be\nO 1 1.331", "0 2\nBe\nLi 1 2.60"


# Reference energies are from a standalone spin-orbital code. It minimizes the energy with respect to the orbital
# rotations, with Lambda and the orbital gradient from automatic differentiation.
@pytest.mark.parametrize("method, geom, reference, maxiter, ref_energy", [
    pytest.param("omp2.5", lif, "rhf", 25, -107.1523392087, id="lif omp2.5 rhf"),
    pytest.param("omp2.5", lif, "uhf", 25, -107.1523392087, id="lif omp2.5 uhf"),
    pytest.param("omp3", lif, "rhf", 25, -107.1489872920, id="lif omp3 rhf"),
    pytest.param("omp3", lif, "uhf", 25, -107.1489872920, id="lif omp3 uhf"),
    pytest.param("omp2.5", beo, "rhf", 25, -89.6500619711, id="beo omp2.5 rhf"),
    pytest.param("omp2.5", beo, "uhf", 25, -89.6500619711, id="beo omp2.5 uhf"),
    pytest.param("omp3", beo, "rhf", 25, -89.6372978422, id="beo omp3 rhf"),
    pytest.param("omp3", beo, "uhf", 25, -89.6372978422, id="beo omp3 uhf"),
    # OMP2 with UHF used to ignore the extrapolated amplitudes, and needed 18 iterations here
    pytest.param("omp2", beli, "uhf", 16, -22.0376113620, id="beli omp2 uhf"),
])
def test_dfocc_diis_energy(method, geom, reference, maxiter, ref_energy):
    psi4.geometry(geom)
    psi4.set_options({
        "reference": reference,
        "basis": "cc-pvdz",
        "df_basis_scf": "def2-universal-jkfit",
        "df_basis_cc": "cc-pvdz-ri",
        "scf_type": "df",
        "mp_type": "df",
        "freeze_core": True,
        "mo_maxiter": maxiter,
        "e_convergence": 1.0e-10,
        "d_convergence": 1.0e-9,
        "r_convergence": 1.0e-8,
    })

    assert compare_values(ref_energy, psi4.energy(method), 8, f"{method.upper()} total energy")
