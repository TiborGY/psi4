"""With EKT_IP, dfocc prints ionization potentials from the extended Koopmans' theorem. They need the relaxed densities
of a gradient. Therefore, most energies without orbital optimization used to crash. Open shells used to print nothing."""

import re

import numpy as np
import psi4
import pytest
from utils import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.dfocc, pytest.mark.df]

# Negative potentials (hartree) of H2O (all electrons), and of NH2 (frozen core) with alpha and beta spin. They are from
# a standalone spin-orbital code. It gets the one-particle density and the generalized Fock matrix from derivatives of
# the total energy with respect to the one-electron and overlap integrals, by automatic differentiation.
_reference = {
    "mp2": ([-20.571646, -1.271817, -0.669407, -0.487763, -0.413474],
            [-15.599873, -1.112852, -0.615040, -0.438158, -0.436437],
            [-15.569489, -1.000868, -0.595329, -0.388759]),
    "mp2.5": ([-20.570327, -1.291365, -0.684266, -0.508396, -0.436168],
              [-15.599932, -1.120678, -0.623508, -0.447845, -0.446238],
              [-15.569588, -1.010224, -0.603281, -0.399385]),
    "mp3": ([-20.570186, -1.308557, -0.698294, -0.527685, -0.457065],
            [-15.600004, -1.127150, -0.631436, -0.456914, -0.455570],
            [-15.569695, -1.018779, -0.610675, -0.409279]),
    "lccd": ([-20.571174, -1.305069, -0.699283, -0.525296, -0.453789],
             [-15.599171, -1.116304, -0.634546, -0.457353, -0.456596],
             [-15.569112, -1.020835, -0.615598, -0.411653]),
    "ccd": ([-20.570798, -1.304121, -0.698816, -0.523915, -0.452300],
            [-15.599075, -1.119128, -0.635084, -0.457401, -0.456841],
            [-15.568928, -1.021062, -0.615652, -0.411337]),
    "ccsd": ([-20.570311, -1.303248, -0.697936, -0.522039, -0.451637],
             [-15.598913, -1.114720, -0.635034, -0.456243, -0.456047],
             [-15.568413, -1.019891, -0.614916, -0.409952]),
    "ccsd(t)": ([-20.570839, -1.299936, -0.695002, -0.520486, -0.450921],
                [-15.599502, -1.110264, -0.632324, -0.455318, -0.454864],
                [-15.569035, -1.018059, -0.612613, -0.409034]),
    "omp2": ([-20.569878, -1.269901, -0.666025, -0.482749, -0.411167],
             [-15.599897, -1.111679, -0.613760, -0.435662, -0.433540],
             [-15.569151, -0.999926, -0.594021, -0.386359]),
    "omp2.5": ([-20.569832, -1.290392, -0.682648, -0.505851, -0.435231],
               [-15.599887, -1.119666, -0.622954, -0.446484, -0.444316],
               [-15.569201, -1.009453, -0.602348, -0.397791]),
    "omp3": ([-20.569873, -1.308076, -0.697843, -0.526928, -0.456964],
             [-15.599911, -1.126013, -0.631405, -0.456394, -0.454375],
             [-15.569272, -1.018087, -0.610006, -0.408298]),
    "olccd": ([-20.570796, -1.304394, -0.698757, -0.524137, -0.453422],
              [-15.599011, -1.111248, -0.634627, -0.456412, -0.456113],
              [-15.568596, -1.019568, -0.614886, -0.410576]),
    "oremp2": ([-20.570486, -1.300342, -0.693666, -0.518551, -0.448006],
               [-15.599448, -1.117553, -0.631370, -0.453817, -0.452652],
               [-15.568924, -1.016593, -0.610882, -0.406848]),
    "occd": ([-20.570403, -1.303403, -0.698261, -0.522708, -0.451874],
             [-15.598930, -1.115418, -0.635225, -0.456453, -0.456360],
             [-15.568442, -1.019911, -0.614972, -0.410304]),
}


_h2o = "O\nH 1 0.958\nH 1 0.958 2 104.4776\nsymmetry c1"


def _set_up(geometry, options):
    psi4.core.clean()
    psi4.geometry(geometry)
    psi4.set_options({
        "basis": "6-31g",
        "df_basis_scf": "cc-pvdz-jkfit",
        "df_basis_cc": "cc-pvdz-ri",
        "scf_type": "df",
        "mp2_type": "df",
        "mp_type": "df",
        "cc_type": "df",
        "qc_module": "occ",
        "ekt_ip": True,
        "e_convergence": 1.0e-10,
        "d_convergence": 1.0e-9,
        "r_convergence": 1.0e-8,
        "rms_mograd_convergence": 1.0e-7,
        "max_mograd_convergence": 1.0e-6,
        **options
    })


def _run(driver, method, tmp_path):
    """Printed tables: a list with columns -IP in hartree, IP in eV, and pole strength for each spin"""
    output = tmp_path / "ekt.out"
    psi4.core.set_output_file(str(output), False)
    driver(method)
    psi4.core.set_output_file(str(tmp_path / "other.out"), False)
    table = r"EKT Ionization Potentials.*?Pole Strength\s+-+ \n(.*?)\n\s+---"
    tables = re.findall(table, output.read_text(), re.DOTALL)
    return [np.array([line.split()[1:] for line in rows.splitlines()], dtype=float).T for rows in tables]


@pytest.mark.parametrize("method", _reference)
def test_dfocc_ekt_rhf(method, tmp_path):
    _set_up(_h2o, {"reference": "rhf"})
    for driver in [psi4.energy, psi4.gradient]:
        (alpha, ) = _run(driver, method, tmp_path)
        assert compare_values(_reference[method][0], alpha[0], 5, f"{driver.__name__} {method}")


@pytest.mark.parametrize("method", _reference)
def test_dfocc_ekt_uhf(method, tmp_path):
    _set_up("0 2\nN\nH 1 1.02\nH 1 1.02 2 103.0", {"reference": "uhf", "freeze_core": True})
    for driver in [psi4.energy, psi4.gradient]:
        alpha, beta = _run(driver, method, tmp_path)
        assert compare_values(_reference[method][1], alpha[0], 5, f"{driver.__name__} {method} alpha")
        assert compare_values(_reference[method][2], beta[0], 5, f"{driver.__name__} {method} beta")


def test_dfocc_ekt_exact(tmp_path):
    """CCSD is exact for two electrons. Then the potential is the energy difference between the ion and the molecule. A
    distant H atom makes H2 an open shell and has its own exact potential."""
    options = {"basis": "cc-pvdz", "df_basis_scf": "cc-pvdz-ri", "reference": "uhf"}
    h2 = "H\nH 1 0.74"

    _set_up("0 2\nH", options)
    atom = psi4.energy("scf")
    _set_up("1 2\n" + h2, options)
    ion = psi4.energy("scf")
    _set_up(h2, options)
    molecule = psi4.energy("ccsd")

    _set_up(h2, {**options, "reference": "rhf"})
    (closed, ) = _run(psi4.energy, "ccsd", tmp_path)
    assert compare_values([molecule - ion], closed[0], 6, "H2")

    _set_up(f"0 2\n{h2}\nH 1 1000.0 2 90.0", options)
    alpha, beta = _run(psi4.energy, "ccsd", tmp_path)
    assert compare_values([molecule - ion, atom], alpha[0], 6, "H2 and H, alpha")
    assert compare_values([molecule - ion], beta[0], 6, "H2 and H, beta")
    assert compare_values([closed[2][0], 1.0], alpha[2], 6, "pole strengths, alpha")
    assert compare_values(closed[2], beta[2], 6, "pole strengths, beta")


def test_dfocc_ekt_frozen_virtual(tmp_path):
    """Only CCSD(T) has the orbital response of frozen virtual orbitals. The reference is from the standalone code."""
    _set_up(_h2o, {"num_frozen_uocc": 1})
    (alpha, ) = _run(psi4.energy, "ccsd(t)", tmp_path)
    assert compare_values([-20.566804, -1.298833, -0.694112, -0.537368, -0.447140], alpha[0], 5, "ccsd(t)")


@pytest.mark.parametrize("method, options", [
    pytest.param("a-ccsd(t)", {}, id="a-ccsd_t"),
    pytest.param("ccsd", {"cc_type": "cd"}, id="cholesky"),
    pytest.param("mp2", {"num_frozen_uocc": 1}, id="frozen virtual"),
    pytest.param("mp2", {"reference": "rohf"}, id="rohf"),
])
def test_dfocc_ekt_unavailable(method, options):
    """Without the relaxed densities, dfocc must say so instead of crashing or printing nothing or wrong values"""
    _set_up(_h2o, options)
    with pytest.raises(RuntimeError, match="EKT_IP"):
        psi4.energy(method)
