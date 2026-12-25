"""With a frozen core, the orbital-optimized methods of dfocc also mix the core orbitals with the active occupied ones.
The systems here have a single, diffuse correlated orbital in at least one spin. For them, the approximate second
derivatives for this mixing used to be negative, so the iterations did not converge, or converged to a maximum."""

import pytest

import psi4

from utils import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick, pytest.mark.dfocc]


# Reference energies are from a standalone spin-orbital code. It minimizes the energy with respect to the orbital
# rotations, with Lambda and the orbital gradient from automatic differentiation. For Cholesky, it uses exact integrals.
@pytest.mark.parametrize("method, geom, options, ref_energy", [
    pytest.param("omp2", "Be", {}, -14.5982728161, id="be omp2"),
    pytest.param("omp2", "Li\nLi 1 2.673", {}, -14.8886929977, id="li2 omp2"),
    pytest.param("omp2", "0 4\nN", {"reference": "uhf", "scf_type": "cd", "mp2_type": "cd"},
                 -54.4621690012, id="n omp2 cholesky"),
    pytest.param("omp2", "Li\nF 1 1.564", {}, -107.1562073464, id="lif omp2"),  # Li 1s and F 2s are close in energy
    pytest.param("omp3", "0 4\nN", {"reference": "uhf"}, -54.4758176009, id="n omp3"),
    pytest.param("olccd", "Mg", {}, -199.6440322684, id="mg olccd"),
    pytest.param("occd", "0 4\nN", {"reference": "uhf"}, -54.4781100323, id="n occd uhf"),
    pytest.param("occd", "0 4\nN", {"reference": "rohf"}, -54.4781100323, id="n occd rohf"),
    pytest.param("occd", "0 2\nAl", {"reference": "uhf"}, -241.9206847865, id="al occd"),
    # With the HF orbital Hessian, open shells used to crash
    pytest.param("omp2", "Be", {"hess_type": "hf"}, -14.5982728161, id="be omp2 hf hessian"),
    pytest.param("omp2", "0 2\nAl", {"reference": "rohf", "hess_type": "hf"}, -241.9044165765, id="al omp2 hf hessian"),
    pytest.param("occd", "0 4\nN", {"reference": "uhf", "hess_type": "hf"}, -54.4781100323, id="n occd hf hessian"),
])
def test_dfocc_frozen_core_energy(method, geom, options, ref_energy):
    psi4.geometry(geom)
    psi4.set_options({
        "basis": "cc-pvdz",
        "df_basis_scf": "def2-universal-jkfit",
        "df_basis_cc": "cc-pvdz-ri",
        "scf_type": "df",
        "mp2_type": "df",
        "mp_type": "df",
        "cc_type": "df",
        "cholesky_tolerance": 1.0e-10,
        "freeze_core": True,
        "e_convergence": 1.0e-10,
        "d_convergence": 1.0e-9,
        "r_convergence": 1.0e-8,
        **options
    })

    assert compare_values(ref_energy, psi4.energy(method), 8, f"{method.upper()} total energy")
