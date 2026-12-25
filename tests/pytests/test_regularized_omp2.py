"""Regularized orbital-optimized MP2.

* kappa-OMP2, J. Lee and M. Head-Gordon, J. Chem. Theory Comput. 14, 5203 (2018)
* OMP2 with a level shift, keyword REGULARIZATION

"""

import numpy as np
import pytest

import psi4

from utils import compare_arrays, compare_values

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

_no = """
    0 2
    N
    O 1 1.158
"""


def kappa_regularizer(kappa):
    return lambda Delta: (1.0 - np.exp(-kappa * Delta))**2 / Delta


def level_shift(shift):
    return lambda Delta: 1.0 / (Delta + shift)


class RegularizedEnergy:
    """The energy of regularized OMP2 as a function of the orbitals. Shares no code with DFOCC.

    `inverse_gap` is the function of the orbital energy differences that replaces their inverse in MP2.
    """

    def __init__(self, wfn, inverse_gap):
        basis = wfn.basisset()
        mints = psi4.core.MintsHelper(basis)
        self.h = mints.ao_kinetic().np + mints.ao_potential().np
        self.b_ref = self._fitted_integrals(mints, basis, wfn.get_basisset("DF_BASIS_SCF"))
        self.b_corl = self._fitted_integrals(mints, basis, wfn.get_basisset("DF_BASIS_CC"))
        self.enuc = wfn.molecule().nuclear_repulsion_energy()
        self.nocc = (wfn.nalpha(), wfn.nbeta())
        self.nfrzc = wfn.frzcpi().sum()
        self.inverse_gap = inverse_gap

    @staticmethod
    def _fitted_integrals(mints, basis, aux):
        zero = psi4.core.BasisSet.zero_ao_basis_set()
        metric = psi4.core.Matrix.from_array(np.squeeze(mints.ao_eri(aux, zero, aux, zero).np))
        metric.power(-0.5, 1.0e-10)  # same cutoff as DF_FITTING_CONDITION
        three_index = np.squeeze(mints.ao_eri(aux, zero, basis, basis).np)
        return np.einsum("PQ,Qmn->Pmn", metric.np, three_index, optimize=True)

    def __call__(self, orbitals):
        """`orbitals` is alpha and beta coefficients, occupied before virtual."""
        densities = [C[:, :n] @ C[:, :n].T for C, n in zip(orbitals, self.nocc)]
        J = np.einsum("Qpq,Qrs,rs->pq", self.b_ref, self.b_ref, sum(densities), optimize=True)

        energy = self.enuc
        spins = []
        for C, n, D in zip(orbitals, self.nocc, densities):
            half = np.einsum("Qpr,ri->Qpi", self.b_ref, C[:, :n], optimize=True)
            F = self.h + J - np.einsum("Qpi,Qqi->pq", half, half, optimize=True)
            energy += 0.5 * np.sum(D * (self.h + F))
            occ, vir = C[:, self.nfrzc:n], C[:, n:]
            eps_occ, U_occ = np.linalg.eigh(occ.T @ F @ occ)
            eps_vir, U_vir = np.linalg.eigh(vir.T @ F @ vir)
            b = np.einsum("Qpq,pi,qa->Qia", self.b_corl, occ @ U_occ, vir @ U_vir, optimize=True)
            spins.append((eps_occ, eps_vir, b))

        for one, two, weight in [(0, 0, 0.25), (1, 1, 0.25), (0, 1, 1.0)]:
            (eps_i, eps_a, b_ia), (eps_j, eps_b, b_jb) = spins[one], spins[two]
            V = np.einsum("Qia,Qjb->ijab", b_ia, b_jb, optimize=True)
            if one == two:
                V = V - V.transpose(0, 1, 3, 2)
            Delta = eps_a[:, None] + eps_b - eps_i[:, None, None, None] - eps_j[:, None, None]
            energy -= weight * np.sum(V**2 * self.inverse_gap(Delta))

        return energy

    def orbital_gradient(self, orbitals, restricted, step=1.0e-3):
        """Derivatives with respect to all rotations that can change the energy, by finite difference."""
        gradient = []
        for spins in ([(0, 1)] if restricted else [(0,), (1,)]):
            nocc, nmo = self.nocc[spins[0]], orbitals[0].shape[1]
            pairs = [(p, q) for p in range(self.nfrzc) for q in range(self.nfrzc, nmo)]
            pairs += [(p, q) for p in range(self.nfrzc, nocc) for q in range(nocc, nmo)]
            for p, q in pairs:
                energies = []
                for angle in (step, -step):
                    rotated = [C.copy() for C in orbitals]
                    for s in spins:
                        rotated[s][:, p] = np.cos(angle) * orbitals[s][:, p] + np.sin(angle) * orbitals[s][:, q]
                        rotated[s][:, q] = np.cos(angle) * orbitals[s][:, q] - np.sin(angle) * orbitals[s][:, p]
                    energies.append(self(rotated))
                gradient.append((energies[0] - energies[1]) / (2.0 * step))
        return np.array(gradient)


_references = pytest.mark.parametrize("molecule,reference,freeze_core", [
    pytest.param(_h2o, "rhf", False, id="rhf-ae"),
    pytest.param(_h2o, "rhf", True, id="rhf-fc"),
    pytest.param(_oh, "uhf", False, id="uhf-ae"),
    pytest.param(_oh, "uhf", True, id="uhf-fc"),
])  # yapf: disable


@pytest.mark.quick
@_references
@pytest.mark.parametrize("method,options,inverse_gap", [
    pytest.param("kappa-omp2", {}, kappa_regularizer(1.45), id="kappa"),
    pytest.param("kappa-omp2", {"mp2_kappa": 0.4}, kappa_regularizer(0.4), id="kappa-strong"),
    pytest.param("omp2", {"regularization": True}, level_shift(0.4), id="shift"),
    pytest.param("omp2", {"regularization": True, "reg_param": 0.1}, level_shift(0.1), id="shift-weak"),
])  # yapf: disable
def test_regularized_omp2_definition(method, options, inverse_gap, molecule, reference, freeze_core):
    """The orbitals are a stationary point of the regularized energy, and that energy is what gets reported."""

    psi4.geometry(molecule)
    psi4.set_options({
        "basis": "6-31g",
        "reference": reference,
        "freeze_core": freeze_core,
        "e_convergence": 10,
        "d_convergence": 10,
    })
    psi4.set_options(options)
    energy, wfn = psi4.energy(method, return_wfn=True)
    orbitals = [wfn.Ca().to_array(), wfn.Cb().to_array()]
    regularized_energy = RegularizedEnergy(wfn, inverse_gap)

    gradient = regularized_energy.orbital_gradient(orbitals, restricted=(reference == "rhf"))
    assert compare_arrays(np.zeros_like(gradient), gradient, 5, "orbital gradient")
    assert compare_values(regularized_energy(orbitals), energy, 8, f"{method} total energy")

    label = method.upper()
    assert wfn.variable(f"{label} TOTAL ENERGY") == energy
    assert compare_values(energy - wfn.variable("CURRENT REFERENCE ENERGY"),
                          wfn.variable(f"{label} CORRELATION ENERGY"), 8, f"{method} correlation energy")


@pytest.mark.quick
@pytest.mark.parametrize("molecule,reference,ref", [
    pytest.param(_h2o, "rhf", -76.22932983844305, id="rhf"),  # ctest dfomp2-1
    pytest.param(_no, "uhf", -129.5897006150, id="uhf"),  # ctest dfomp2-2
])  # yapf: disable
def test_kappa_omp2_large_kappa(molecule, reference, ref):
    """Without regularization, kappa-OMP2 is OMP2."""

    psi4.geometry(molecule)
    psi4.set_options({
        "basis": "cc-pvdz",
        "df_basis_scf": "cc-pvdz-jkfit",
        "df_basis_cc": "cc-pvdz-ri",
        "reference": reference,
        "freeze_core": True,
        "mp2_kappa": 1.0e4,
    })
    energy, wfn = psi4.energy("kappa-omp2", return_wfn=True)
    assert compare_values(ref, energy, 6, "kappa-OMP2 for large kappa")
    # the starting point is usually regularized, too, so it must not be mistaken for MP2
    assert not wfn.has_variable("MP2 TOTAL ENERGY")


@pytest.mark.quick
def test_kappa_omp2_small_kappa():
    """With everything regularized away, kappa-OMP2 is Hartree--Fock."""

    psi4.geometry(_h2o)
    psi4.set_options({"basis": "6-31g", "mp2_kappa": 1.0e-6, "e_convergence": 8, "d_convergence": 8})
    ref = psi4.energy("hf")
    assert compare_values(ref, psi4.energy("kappa-omp2"), 7, "kappa-OMP2 for small kappa")


@pytest.mark.quick
@pytest.mark.parametrize("freeze_core", [False, True], ids=["ae", "fc"])
@pytest.mark.parametrize("molecule,references", [
    pytest.param(_h2o, ["rhf", "uhf", "rks"], id="closed"),
    pytest.param(_oh, ["uhf", "rohf", "uks"], id="open"),
])  # yapf: disable
def test_kappa_omp2_references(molecule, references, freeze_core):
    """The starting orbitals don't matter, and neither does running a closed shell as unrestricted."""

    psi4.geometry(molecule)
    psi4.set_options({"basis": "6-31g", "freeze_core": freeze_core, "e_convergence": 9, "d_convergence": 9})
    energies, gradients = [], []
    for reference in references:
        psi4.set_options({"reference": reference})
        kwargs = {"dft_functional": "b3lyp"} if reference in ["rks", "uks"] else {}
        gradient, wfn = psi4.gradient("kappa-omp2", dertype=1, return_wfn=True, **kwargs)
        energies.append(wfn.energy())
        gradients.append(gradient)

    for reference, energy, gradient in zip(references[1:], energies[1:], gradients[1:]):
        assert compare_values(energies[0], energy, 8, f"{reference} vs. {references[0]} energy")
        assert compare_values(gradients[0], gradient, 6, f"{reference} vs. {references[0]} gradient")


@pytest.mark.findif
@_references
@pytest.mark.parametrize("method,options", [
    pytest.param("kappa-omp2", {}, id="kappa"),
    pytest.param("omp2", {"regularization": True}, id="shift"),
])  # yapf: disable
def test_regularized_omp2_gradient(method, options, molecule, reference, freeze_core):
    psi4.geometry(molecule)
    psi4.set_options({
        "basis": "cc-pvdz",
        "reference": reference,
        "freeze_core": freeze_core,
        "points": 5,
        "e_convergence": 10,
        "d_convergence": 10,
    })
    psi4.set_options(options)
    analytic = psi4.gradient(method, dertype=1)
    findif = psi4.gradient(method, dertype=0)

    assert compare_values(findif, analytic, 6, "analytic vs. findif gradient")


@pytest.mark.quick
@pytest.mark.parametrize("molecule,reference", [
    pytest.param(_h2o, "rhf", id="rhf"),
    pytest.param(_oh, "uhf", id="uhf"),
])  # yapf: disable
def test_omp2_level_shift_cd(molecule, reference):
    """Cholesky decomposition only changes the integrals."""

    psi4.geometry(molecule)
    energies = []
    for integrals in ["df", "cd"]:
        psi4.core.clean()
        psi4.set_options({
            "basis": "6-31g",
            "reference": reference,
            "scf_type": integrals,
            "mp2_type": integrals,
            "regularization": True,
        })
        psi4.energy("omp2")
        energies.append(psi4.variable("OMP2 CORRELATION ENERGY"))

    assert compare_values(energies[0], energies[1], 3, "CD vs. DF level-shifted OMP2 correlation energy")


@pytest.mark.quick
def test_kappa_omp2_cbs():
    psi4.geometry("He")
    energies = {}
    for zeta, basis in [(2, "cc-pvdz"), (3, "cc-pvtz")]:
        psi4.set_options({"basis": basis})
        psi4.energy("kappa-omp2")
        energies[zeta] = psi4.variable("KAPPA-OMP2 CORRELATION ENERGY")
        psi4.core.clean()
    ref = (27 * energies[3] - 8 * energies[2]) / 19

    psi4.energy("kappa-omp2/cc-pv[dt]z")
    assert compare_values(ref, psi4.variable("CBS CORRELATION ENERGY"), 6, "extrapolated correlation energy")


@pytest.mark.quick
def test_kappa_omp2_stretched_bond():
    """The regularizer keeps the energy finite where OMP2 fails, and failures are not mistaken for convergence."""

    psi4.geometry("""
        H
        H 1 6.0
    """)
    psi4.set_options({"basis": "cc-pvdz"})
    energy = psi4.energy("kappa-omp2")
    assert psi4.energy("hf") > energy > -1.0

    psi4.set_options({"mp2_kappa": 1.0e4})
    with pytest.raises(RuntimeError) as exc:
        psi4.energy("kappa-omp2")
    assert "diverging" in str(exc.value)


@pytest.mark.quick
@pytest.mark.parametrize("options,error,message", [
    pytest.param({"mp2_type": "conv"}, psi4.MissingMethodError, "MP2_TYPE=CONV", id="conv"),
    pytest.param({"mp2_type": "cd"}, psi4.MissingMethodError, "MP2_TYPE=CD", id="cd"),
    pytest.param({"mp2_kappa": 0.0}, RuntimeError, "MP2_KAPPA", id="zero-kappa"),
    pytest.param({"regularization": True}, RuntimeError, "REGULARIZATION", id="level-shift"),
    pytest.param({"comput_s2": True}, RuntimeError, "COMPUT_S2", id="s2"),
])  # yapf: disable
def test_kappa_omp2_not_available(options, error, message):
    psi4.geometry("He")
    psi4.set_options({"basis": "cc-pvdz"})
    psi4.set_options(options)

    with pytest.raises(error) as exc:
        psi4.energy("kappa-omp2")
    assert message in str(exc.value)
