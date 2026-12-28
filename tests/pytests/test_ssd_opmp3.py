"""SSD-OPMP3, the same-spin damped, orbital Padé resummed MP3 of
K. Bystrom, T. C. Berkelbach, and D. Hait, J. Phys. Chem. Lett. 17, 14373 (2026).

"""

import numpy as np
import pytest

import psi4

from utils import compare_arrays, compare_integers, compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.df, pytest.mark.dfocc]


_h2o = """
    0 1
    O
    H 1 0.958
    H 1 0.958 2 104.4776
"""

_oh = """
    0 2
    O
    H 1 0.970
"""


class SpinOrbitalMP3:
    """The equations of the paper, in spin orbitals like there, for the determinant of a wavefunction.
    Shares no code with DFOCC.
    """

    def __init__(self, wfn, nfrzc):
        basis = wfn.basisset()
        mints = psi4.core.MintsHelper(basis)
        h = mints.ao_kinetic().np + mints.ao_potential().np
        b_ref = self._fitted_integrals(mints, basis, wfn.get_basisset("DF_BASIS_SCF"))
        b_corl = self._fitted_integrals(mints, basis, wfn.get_basisset("DF_BASIS_CC"))

        occupied = [(wfn.Ca().np, wfn.nalpha()), (wfn.Cb().np, wfn.nbeta())]
        densities = [C[:, :n] @ C[:, :n].T for C, n in occupied]
        J = np.einsum("Qpq,Qrs,rs->pq", b_ref, b_ref, sum(densities), optimize=True)
        self.reference = wfn.molecule().nuclear_repulsion_energy()
        self.singles = 0.0
        occ, vir = [], []
        for spin, ((C, n), D) in enumerate(zip(occupied, densities)):
            F = h + J - np.einsum("Qpr,Qqs,rs->pq", b_ref, b_ref, D, optimize=True)
            self.reference += 0.5 * np.sum(D * (h + F))
            eps_occ, U_occ = np.linalg.eigh(C[:, :n].T @ F @ C[:, :n])
            eps_vir, U_vir = np.linalg.eigh(C[:, n:].T @ F @ C[:, n:])
            C_occ, eps_occ = (C[:, :n] @ U_occ)[:, nfrzc:], eps_occ[nfrzc:]
            C_vir = C[:, n:] @ U_vir
            self.singles += np.sum((C_occ.T @ F @ C_vir)**2 / (eps_occ[:, None] - eps_vir))
            occ += [(spin, e, c) for e, c in zip(eps_occ, C_occ.T)]
            vir += [(spin, e, c) for e, c in zip(eps_vir, C_vir.T)]

        def antisymmetrized(p, q, r, s):
            """<pq||rs> for lists of spin orbitals"""

            def b(bra, ket):
                same_spin = np.array([[i[0] == j[0] for j in ket] for i in bra])
                C_bra, C_ket = (np.array([orbital[2] for orbital in space]) for space in (bra, ket))
                return same_spin * np.einsum("Qmn,pm,qn->Qpq", b_corl, C_bra, C_ket, optimize=True)

            coulomb = np.einsum("Qpr,Qqs->pqrs", b(p, r), b(q, s), optimize=True)
            return coulomb - np.einsum("Qps,Qqr->pqrs", b(p, s), b(q, r), optimize=True)

        eps_occ, eps_vir = (np.array([orbital[1] for orbital in space]) for space in (occ, vir))
        Delta = eps_vir[:, None] + eps_vir - eps_occ[:, None, None, None] - eps_occ[:, None, None]
        oovv = antisymmetrized(occ, occ, vir, vir)
        # Eq. 7
        c1 = -oovv / Delta
        # Eq. 9
        ring = np.einsum("kbcj,ikac->ijab", antisymmetrized(occ, vir, vir, occ), c1, optimize=True)
        ring = ring - ring.transpose(1, 0, 2, 3)
        ring = ring - ring.transpose(0, 1, 3, 2)
        c2 = 0.5 * np.einsum("abcd,ijcd->ijab", antisymmetrized(vir, vir, vir, vir), c1, optimize=True)
        c2 += 0.5 * np.einsum("klij,klab->ijab", antisymmetrized(occ, occ, occ, occ), c1, optimize=True)
        c2 = -(c2 + ring) / Delta

        # Eqs. 17 and 18, for all spin orbitals at once
        spins = np.array([orbital[0] for orbital in occ])
        same_spin = spins[:, None] == spins
        self.W = {}
        for order, c in [(2, c1), (3, c2)]:
            for pairs, mask in [("ss", same_spin), ("os", ~same_spin)]:
                x = np.einsum("ik,ikab,jkab->ij", mask.astype(float), c, oovv, optimize=True)
                self.W[order, pairs] = (x + x.T) / 8.0

    @staticmethod
    def _fitted_integrals(mints, basis, aux):
        zero = psi4.core.BasisSet.zero_ao_basis_set()
        metric = psi4.core.Matrix.from_array(np.squeeze(mints.ao_eri(aux, zero, aux, zero).np))
        metric.power(-0.5, 1.0e-10)  # same cutoff as DF_FITTING_CONDITION
        three_index = np.squeeze(mints.ao_eri(aux, zero, basis, basis).np)
        return np.einsum("PQ,Qmn->Pmn", metric.np, three_index, optimize=True)

    @staticmethod
    def pade(A, B):
        """Trace of Eq. 13"""
        return np.trace(A @ np.linalg.inv(A - B) @ A)

    def energies(self, x_ss):
        W = self.W
        ss = self.pade(W[2, "ss"], x_ss * W[3, "ss"])
        os = self.pade(W[2, "os"], W[3, "os"])
        base = self.reference + self.singles
        return {
            "CURRENT REFERENCE ENERGY": self.reference,
            "SSD-OPMP3 SINGLES ENERGY": self.singles,
            "SSD-OPMP3 SAME-SPIN CORRELATION ENERGY": ss,
            "SSD-OPMP3 OPPOSITE-SPIN CORRELATION ENERGY": os,
            "SSD-OPMP3 CORRELATION ENERGY": self.singles + ss + os,
            "SSD-OPMP3 TOTAL ENERGY": base + ss + os,
            "SOP-MP3 TOTAL ENERGY": base + self.pade(W[2, "ss"], W[3, "ss"]) + os,
            "OP-MP3 TOTAL ENERGY": base + self.pade(W[2, "ss"] + W[2, "os"], W[3, "ss"] + W[3, "os"]),
        }  # yapf: disable


def _compare_all(expected, computed, wfn):
    for label, value in expected.items():
        assert compare_values(value, wfn.variable(label), 8, f"{label} on the wavefunction")
        assert compare_values(value, psi4.variable(label), 8, f"{label} in the global variables")
    assert compare_values(expected["SSD-OPMP3 TOTAL ENERGY"], computed, 8, "returned energy")
    assert compare_values(expected["SSD-OPMP3 TOTAL ENERGY"], wfn.energy(), 8, "energy of the wavefunction")


@pytest.mark.quick
@pytest.mark.parametrize("options,x_ss", [
    pytest.param({}, 0.45, id="default"),
    pytest.param({"opmp3_ss_scale": 0.8}, 0.8, id="scaled"),
])  # yapf: disable
@pytest.mark.parametrize("molecule,reference,freeze_core", [
    pytest.param(_h2o, "rhf", False, id="rhf-ae"),
    pytest.param(_h2o, "rhf", True, id="rhf-fc"),
    pytest.param(_oh, "uhf", False, id="uhf-ae"),
    pytest.param(_oh, "uhf", True, id="uhf-fc"),
])  # yapf: disable
def test_ssd_opmp3_definition(molecule, reference, freeze_core, options, x_ss):
    """The energy follows from kappa-OMP2 orbitals, which are always optimized with all electrons."""

    psi4.geometry(molecule)
    psi4.set_options({
        "basis": "6-31g",
        "reference": reference,
        "e_convergence": 1.0e-10,
        "d_convergence": 1.0e-8,
        **options,
    })
    orbital_energy, orbital_wfn = psi4.energy("kappa-omp2", return_wfn=True)

    psi4.set_options({"freeze_core": freeze_core})
    energy, wfn = psi4.energy("ssd-opmp3", return_wfn=True)

    nfrzc = 1 if freeze_core else 0
    assert compare_integers(nfrzc, wfn.frzcpi().sum(), "frozen core orbitals")
    assert compare_values(orbital_energy, wfn.variable("KAPPA-OMP2 TOTAL ENERGY"), 8, "energy of the kappa-OMP2 step")
    _compare_all(SpinOrbitalMP3(orbital_wfn, nfrzc).energies(x_ss), energy, wfn)


@pytest.mark.quick
@pytest.mark.parametrize("molecule,reference,method", [
    pytest.param(_h2o, "rks", "pbe0", id="rks"),
    pytest.param(_oh, "uks", "pbe0", id="uks"),
    pytest.param(_oh, "rohf", "scf", id="rohf"),
])  # yapf: disable
def test_ssd_opmp3_other_orbitals(molecule, reference, method):
    """Orbitals from `ref_wfn` are used as they are. Nothing else from there is."""

    psi4.geometry(molecule + "    symmetry c1\n")
    psi4.set_options({
        "basis": "6-31g",
        "reference": reference,
        "e_convergence": 1.0e-10,
        "d_convergence": 1.0e-8,
        "freeze_core": True,
    })
    ref_wfn = psi4.energy(method, return_wfn=True)[1]

    with pytest.raises(psi4.ValidationError, match="OPMP3_SS_SCALE"):
        psi4.energy("ssd-opmp3", ref_wfn=ref_wfn)

    psi4.set_options({"opmp3_ss_scale": 0.5})
    energy, wfn = psi4.energy("ssd-opmp3", ref_wfn=ref_wfn, return_wfn=True)
    expected = SpinOrbitalMP3(ref_wfn, 1).energies(0.5)
    assert expected["SSD-OPMP3 SINGLES ENERGY"] < -1.0e-4
    _compare_all(expected, energy, wfn)


@pytest.mark.quick
@pytest.mark.parametrize("scf_type", ["pk", "direct", "df", "disk_df", "cd"])
def test_ssd_opmp3_hf_orbitals(scf_type):
    """With HF orbitals, the HF part is the same as in the SCF, and there is MP3 to compare with."""

    psi4.geometry(_oh + "    symmetry c1\n")
    psi4.set_options({
        "basis": "6-31g",
        "scf_type": scf_type,
        "reference": "uhf",
        "e_convergence": 1.0e-10,
        "d_convergence": 1.0e-8,
        "opmp3_ss_scale": 0.0,
    })
    ref_energy, ref_wfn = psi4.energy("scf", return_wfn=True)
    wfn = psi4.energy("ssd-opmp3", ref_wfn=ref_wfn, return_wfn=True)[1]
    assert compare_values(ref_energy, wfn.variable("CURRENT REFERENCE ENERGY"), 8, "HF energy")
    assert compare_arrays(ref_wfn.epsilon_a().np, wfn.epsilon_a().np, 6, "alpha orbital energies")
    assert compare_arrays(ref_wfn.epsilon_b().np, wfn.epsilon_b().np, 6, "beta orbital energies")
    assert compare_values(0.0, wfn.variable("SSD-OPMP3 SINGLES ENERGY"), 8, "singles")

    # Without the third order, there is nothing to resum
    psi4.energy("mp3", ref_wfn=ref_wfn)
    mp2_same_spin = psi4.variable("MP2 SAME-SPIN CORRELATION ENERGY")
    assert compare_values(mp2_same_spin, wfn.variable("SSD-OPMP3 SAME-SPIN CORRELATION ENERGY"), 8, "MP2 same-spin")


@pytest.mark.parametrize("molecule,ccsd_t,ssd_opmp3,sop_mp3,op_mp3", [
    pytest.param("0 4\nN", -54.56967249, 3.24826, 1.482971, 1.588487, id="N"),
    pytest.param("0 2\nF", -99.68901095, 2.359482, 3.152082, 3.505932, id="F"),
    pytest.param("0 4\nP", -341.14965298, 2.684733, 2.186269, 2.561843, id="P"),
])  # yapf: disable
def test_ssd_opmp3_literature(molecule, ccsd_t, ssd_opmp3, sop_mp3, op_mp3):
    """Atoms with kappa-OMP2 orbitals, from the Supporting Information of the paper: CCSD(T) total energies, and
    the differences to them in mEh. No density fitting there, so use exact integrals or large fitting basis sets."""

    fitting_error = 2.0e-5

    psi4.geometry(molecule)
    psi4.set_options({
        "basis": "aug-cc-pcvtz",
        "scf_type": "pk",
        "df_basis_scf": "aug-cc-pv5z-jkfit",
        "df_basis_cc": "aug-cc-pwcv5z-ri",
        "reference": "uhf",
        "e_convergence": 1.0e-8,
    })
    psi4.energy("ssd-opmp3")
    for method, difference in [("SSD-OPMP3", ssd_opmp3), ("SOP-MP3", sop_mp3), ("OP-MP3", op_mp3)]:
        computed = psi4.variable(f"{method} TOTAL ENERGY")
        assert compare_values(ccsd_t + 1.0e-3 * difference, computed, fitting_error, method)


def test_ssd_opmp3_size_consistency():
    """Resumming total energies instead of matrices would fail this."""

    water = "O 0 0 0\nH 0 0.757 0.587\nH 0 -0.757 0.587\n"
    helium = "He 0 0 500\nHe 0 500 0\n"
    psi4.set_options({"basis": "cc-pvdz", "e_convergence": 1.0e-10, "d_convergence": 1.0e-8})
    methods = ["SSD-OPMP3", "SOP-MP3", "OP-MP3"]
    energies = []
    for geometry in [water + helium, water, "He\n"]:
        psi4.core.clean()
        psi4.geometry(geometry)
        psi4.energy("ssd-opmp3")
        energies.append([psi4.variable(f"{method} CORRELATION ENERGY") for method in methods])
    for method, together, one_water, one_helium in zip(methods, *energies):
        assert compare_values(one_water + 2.0 * one_helium, together, 7, method)


@pytest.mark.quick
@pytest.mark.parametrize("reference", ["uhf", "rohf"])
def test_ssd_opmp3_hydrogen_atom(reference):
    psi4.geometry("0 2\nH")
    psi4.set_options({"basis": "cc-pvdz", "reference": reference})
    energy, wfn = psi4.energy("ssd-opmp3", return_wfn=True)
    assert compare_values(-0.4992784, energy, 6, "returned energy")  # HF value from the Supporting Information
    for method in ["SCF", "SSD-OPMP3", "SOP-MP3", "OP-MP3"]:
        assert compare_values(energy, wfn.variable(f"{method} TOTAL ENERGY"), 10, f"{method} on the wavefunction")
        assert compare_values(energy, psi4.variable(f"{method} TOTAL ENERGY"), 10, f"{method} in the global variables")
    assert compare_values(0.0, psi4.variable("SSD-OPMP3 CORRELATION ENERGY"), 10, "correlation energy")


@pytest.mark.quick
@pytest.mark.parametrize("distance,reliable", [(0.74, True), (4.0, False)])
def test_ssd_opmp3_warning(distance, reliable, tmp_path):
    """Perturbation theory breaks down for a stretched bond with restricted orbitals."""

    psi4.geometry(f"H\nH 1 {distance}")
    psi4.set_options({"basis": "6-31g"})
    output = tmp_path / "output.dat"
    psi4.core.set_output_file(str(output), False)
    try:
        psi4.energy("ssd-opmp3")
    finally:
        psi4.core.close_outfile()
        psi4.core.set_output_file("pytest_output.dat", True)
    for method in ["OP-MP3", "SOP-MP3", "SSD-OPMP3"]:
        warning = f"Warning: The {method} energy is not reliable"
        assert (warning in output.read_text()) != reliable


@pytest.mark.quick
@pytest.mark.parametrize("molecule,options", [
    pytest.param("0 3\nHe", {}, id="triplet"),
    pytest.param("0 2\nLi", {"freeze_core": True}, id="valence"),
])  # yapf: disable
def test_ssd_opmp3_one_spin(molecule, options):
    psi4.geometry(molecule)
    psi4.set_options({"basis": "cc-pvdz", "reference": "uhf", **options})
    with pytest.raises(psi4.ValidationError, match="both spins"):
        psi4.energy("ssd-opmp3")


@pytest.mark.quick
@pytest.mark.parametrize("mp_type", ["conv", "cd"])
def test_ssd_opmp3_df_only(mp_type):
    psi4.geometry(_h2o)
    psi4.set_options({"basis": "6-31g", "mp_type": mp_type})
    with pytest.raises(psi4.MissingMethodError):
        psi4.energy("ssd-opmp3")
