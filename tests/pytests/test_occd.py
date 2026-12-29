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

_conv = {**_tight, "scf_type": "pk", "cc_type": "conv"}

_h2o = "O\nH 1 0.958\nH 1 0.958 2 104.4776"
_nh = "0 3\nN\nH 1 1.0362"


# Reference energies are from a standalone spin-orbital code. It minimizes the DF-CCD energy with respect to the orbital
# rotations, with Lambda and the orbital gradient from automatic differentiation of the CCD Lagrangian.
@pytest.mark.parametrize("geom, options, ref_energy, ref_correction", [
    pytest.param("O\nH 1 0.958\nH 1 0.958 2 104.4776", {},
                 -76.240106460760, 0.000650439727, id="h2o ae"),
    pytest.param("O\nH 1 0.958\nH 1 0.958 2 104.4776", {"freeze_core": True},
                 -76.238134767247, 0.000651853442, id="h2o fc"),
    pytest.param("O\nH 1 0.958\nH 1 0.958 2 104.4776", {"ppl_type": "low_mem", "freeze_core": False},
                 -76.240106460760, 0.000650439727, id="h2o ae low_mem"),
    pytest.param("O\nH 1 0.958\nH 1 0.958 2 104.4776", {"do_diis": "false"},
                 -76.240106460760, 0.000650439727, id="h2o ae no diis"),
    # The orbital and energy thresholds are met after a few iterations, so only R_CONVERGENCE keeps the iterations going
    pytest.param("O\nH 1 0.958\nH 1 0.958 2 104.4776",
                 {"dfocc__e_convergence": 1.0e-4, "rms_mograd_convergence": 1.0e-2, "max_mograd_convergence": 1.0e-2},
                 -76.240106460760, 0.000650439727, id="h2o ae r_convergence only"),
    pytest.param("O\nH 1 1.45\nH 1 1.45 2 104.4776", {},
                 -76.070497316305, 0.004824977842, id="stretched h2o ae"),
    pytest.param("N\nN 1 1.10", {"freeze_core": "true"},
                 -109.263391157664, 0.002511902874, id="n2 fc"),
    # Open shells. The orbitals are optimized, so the total energy does not depend on the reference
    pytest.param("O\nH 1 0.958\nH 1 0.958 2 104.4776", {"reference": "uhf"},
                 -76.240106460760, 0.000650439727, id="h2o uhf ae"),
    pytest.param(_nh, {"reference": "uhf"}, -55.091505838916, 0.000773470467, id="nh uhf ae"),
    pytest.param(_nh, {"reference": "rohf"}, -55.091505838916, -0.006182181686, id="nh rohf ae"),
    pytest.param(_nh, {"reference": "uhf", "freeze_core": True}, -55.090034782674, 0.000775660338, id="nh uhf fc"),
    pytest.param(_nh, {"reference": "rohf", "freeze_core": True}, -55.090034782674, -0.006179987293, id="nh rohf fc"),
    pytest.param(_nh, {"reference": "uhf", "do_diis": "false"},
                 -55.091505838916, 0.000773470467, id="nh uhf ae no diis"),
    pytest.param(_nh, {"reference": "uhf", "dfocc__e_convergence": 1.0e-4, "rms_mograd_convergence": 1.0e-2,
                       "max_mograd_convergence": 1.0e-2},
                 -55.091505838916, 0.000773470467, id="nh uhf ae r_convergence only"),
    pytest.param("0 2\nH\nH 1 0.93\nH 1 0.93 2 180", {"reference": "uhf"},  # a single beta electron
                 -1.646128352761, 0.001584663559, id="h3 uhf"),
    # At default thresholds, this accuracy needs densities that use the latest amplitudes throughout
    pytest.param("0 2\nN\nH 1 1.008\nH 1 1.008 2 105", {"reference": "rohf", "freeze_core": True, "e_convergence": 1.0e-6,
                                                       "r_convergence": 1.0e-5},
                 -55.728840950752, -0.003527463020, id="nh2 rohf fc default thresholds"),
])  # yapf: disable
def test_dfoccd_energy(geom, options, ref_energy, ref_correction):
    psi4.geometry(geom)
    psi4.set_options({**_tight, **options})
    _check_energy(ref_energy, ref_correction)


def _check_energy(ref_energy, ref_correction):
    energy, wfn = psi4.energy("occd", return_wfn=True)

    assert compare_values(ref_energy, energy, 8, "OCCD total energy")
    for obj in [psi4.core, wfn]:
        assert compare_values(ref_energy, obj.variable("OCCD TOTAL ENERGY"), 8, "OCCD TOTAL ENERGY")
        assert compare_values(ref_energy - wfn.variable("SCF TOTAL ENERGY"),
                              obj.variable("OCCD CORRELATION ENERGY"), 8, "OCCD CORRELATION ENERGY")
        assert compare_values(ref_correction, obj.variable("OCCD REFERENCE CORRECTION ENERGY"), 6,
                              "OCCD REFERENCE CORRECTION ENERGY")


# The same code with exact integrals. Here, the frozen core orbitals are not optimized, so that the energy also depends
# on the reference. For ROHF, they are semicanonical orbitals.
@pytest.mark.parametrize("geom, options, ref_energy, ref_correction", [
    pytest.param(_h2o, {}, -76.240005685712, 0.000649465380, id="h2o ae"),
    pytest.param(_h2o + "\nsymmetry c1", {}, -76.240005685712, 0.000649465380, id="h2o ae c1"),
    pytest.param(_h2o, {"freeze_core": "true"}, -76.237911774438, 0.000649981326, id="h2o fc"),
    pytest.param("O\nH 1 1.45\nH 1 1.45 2 104.4776", {}, -76.070405234351, 0.004821400402, id="stretched h2o ae"),
    pytest.param(_nh, {"reference": "uhf"}, -55.091474576820, 0.000773273661, id="nh uhf ae"),
    pytest.param(_nh, {"reference": "rohf"}, -55.091474576820, -0.006181094620, id="nh rohf ae"),
    pytest.param(_nh, {"reference": "uhf", "freeze_core": "true"}, -55.089775974263, 0.000769334999, id="nh uhf fc"),
    pytest.param(_nh, {"reference": "rohf", "freeze_core": "true"}, -55.089729500222, -0.006130509060, id="nh rohf fc"),
    pytest.param("0 2\nH\nH 1 0.93\nH 1 0.93 2 180", {"reference": "uhf"},  # a single beta electron
                 -1.646075281999, 0.001583230425, id="h3 uhf"),
    # At default thresholds, the reference correction needs orbitals that are much better converged than the energy
    pytest.param(_nh, {"reference": "rohf", "e_convergence": 1.0e-6, "r_convergence": 1.0e-7},
                 -55.091474576820, -0.006181094620, id="nh rohf ae default thresholds"),
])  # yapf: disable
def test_occd_conventional_energy(geom, options, ref_energy, ref_correction):
    psi4.geometry(geom)
    psi4.set_options({**_conv, **options})
    _check_energy(ref_energy, ref_correction)


@pytest.mark.parametrize("reference", ["uhf", "rohf"])
def test_occd_conventional_start(reference):
    """The orbitals of a density-fitted SCF lead to the same energy, and the SCF wavefunction stays as it is"""
    psi4.geometry(_nh)
    psi4.set_options({**_conv, "reference": reference})
    for scf_type in ["pk", "df"]:
        psi4.set_options({"scf_type": scf_type})
        _, ref_wfn = psi4.energy("scf", return_wfn=True)
        before = [ref_wfn.Ca().clone(), ref_wfn.Cb().clone(), ref_wfn.Fa().clone(), ref_wfn.Da().clone()]
        energy, wfn = psi4.energy("occd", ref_wfn=ref_wfn, return_wfn=True)
        assert compare_values(-55.091474576820, energy, 8, f"OCCD energy after {scf_type}")
        assert not wfn.same_a_b_orbs() and wfn.epsilon_a().nph[0][0] != wfn.epsilon_b().nph[0][0]
        for old, new in zip(before, [ref_wfn.Ca(), ref_wfn.Cb(), ref_wfn.Fa(), ref_wfn.Da()]):
            assert psi4.compare_matrices(old, new, 14, "SCF wavefunction")

    # The optimized orbitals can also be the start
    psi4.core.clean()
    psi4.set_options({"scf_type": "direct"})  # writes new integrals
    assert compare_values(-55.091474576820, psi4.energy("occd", ref_wfn=wfn), 8, "OCCD energy with optimized orbitals")


def test_occd_conventional_variables():
    """MP2 energies belong to the HF orbitals. The CCD energies of the last step must not remain"""
    psi4.geometry(_h2o)
    psi4.set_options({**_conv, "mp2_type": "conv"})
    ref_mp2 = psi4.energy("mp2")
    energy, wfn = psi4.energy("occd", return_wfn=True)

    for obj in [psi4.core, wfn]:
        assert compare_values(energy, obj.variable("CURRENT ENERGY"), 10, "CURRENT ENERGY")
        assert compare_values(ref_mp2, obj.variable("MP2 TOTAL ENERGY"), 8, "MP2 TOTAL ENERGY")
        assert not [pv for pv in obj.variables() if pv.startswith(("CCD", "CCSD", "OCCD ORBITAL"))]
        parts = ["REFERENCE CORRECTION", "SAME-SPIN CORRELATION", "OPPOSITE-SPIN CORRELATION"]
        assert compare_values(obj.variable("OCCD CORRELATION ENERGY"),
                              sum(obj.variable(f"OCCD {part} ENERGY") for part in parts), 10, "parts of the energy")


@pytest.mark.parametrize("distance", [0.74, 2.5])
def test_occd_conventional_two_electrons(distance):
    psi4.geometry(f"H\nH 1 {distance}")
    psi4.set_options(_conv)
    assert compare_values(psi4.energy("ccsd"), psi4.energy("occd"), 8, "OCCD = CCSD energy")


def test_occd_conventional_stops():
    psi4.geometry(_h2o)
    psi4.set_options({**_conv, "bccd_maxiter": 2})
    with pytest.raises(psi4.ConvergenceError, match="OCCD orbital optimization in 2 iterations"):
        psi4.energy("occd")


# The corrections are from the same code, with the spin-orbital (T) expressions for a general reference determinant
# [J. Chem. Phys. 98, 8718 (1993)]. T1 is zero, but the off-diagonal Fock matrix elements contribute.
@pytest.mark.parametrize("geom, options, ref_energy, ref_triples", [
    pytest.param("O\nH 1 0.958\nH 1 0.958 2 104.4776", {},
                 -76.240106460760, -0.003162417327, id="h2o ae"),
    pytest.param("O\nH 1 0.958\nH 1 0.958 2 104.4776", {"freeze_core": True, "triples_iabc_type": "direct"},
                 -76.238134767247, -0.003140221006, id="h2o fc direct"),
    pytest.param("O\nH 1 1.45\nH 1 1.45 2 104.4776", {"triples_iabc_type": "incore"},
                 -76.070497316305, -0.008520032643, id="stretched h2o ae incore"),
    pytest.param("N\nN 1 1.10", {"freeze_core": "true", "triples_iabc_type": "auto"},
                 -109.263391157664, -0.012624612223, id="n2 fc auto"),
    # Open shells. The orbitals are optimized, so the energies do not depend on the reference
    pytest.param("O\nH 1 0.958\nH 1 0.958 2 104.4776", {"reference": "uhf", "freeze_core": True},
                 -76.238134767247, -0.003140221006, id="h2o uhf fc"),
    pytest.param(_nh, {"reference": "uhf"}, -55.091505838916, -0.001578131592, id="nh uhf ae"),
    pytest.param(_nh, {"reference": "rohf", "freeze_core": True}, -55.090034782674, -0.001557092002, id="nh rohf fc"),
    pytest.param("0 2\nH\nH 1 0.93\nH 1 0.93 2 180", {"reference": "uhf"},  # a single beta electron
                 -1.646128352761, -0.000335823767, id="h3 uhf"),
])
def test_dfoccd_t_energy(geom, options, ref_energy, ref_triples):
    psi4.geometry(geom)
    psi4.set_options({**_tight, **options})

    energy, wfn = psi4.energy("occd(t)", return_wfn=True)

    ref_total = ref_energy + ref_triples
    assert compare_values(ref_total, energy, 8, "OCCD(T) total energy")
    assert compare_values(ref_total, wfn.energy(), 8, "OCCD(T) wavefunction energy")
    for obj in [psi4.core, wfn]:
        assert compare_values(ref_energy, obj.variable("OCCD TOTAL ENERGY"), 8, "OCCD TOTAL ENERGY")
        assert compare_values(ref_triples, obj.variable("O(T) CORRECTION ENERGY"), 8, "O(T) CORRECTION ENERGY")
        assert compare_values(ref_total, obj.variable("OCCD(T) TOTAL ENERGY"), 8, "OCCD(T) TOTAL ENERGY")
        assert compare_values(ref_total - wfn.variable("SCF TOTAL ENERGY"),
                              obj.variable("OCCD(T) CORRELATION ENERGY"), 8, "OCCD(T) CORRELATION ENERGY")


@pytest.mark.parametrize("geom, options, ref_triples", [
    pytest.param("N\nN 1 1.5", {}, -0.034694332, id="stretched n2 ae"),
    pytest.param("0 2\nC\nN 1 1.18", {"reference": "uhf", "freeze_core": True}, -0.015985940, id="cn uhf fc"),
])
def test_dfoccd_t_default_thresholds(geom, options, ref_triples):
    """Unlike the OCCD energy, (T) is not stationary. Without a tighter R_CONVERGENCE, it is off by 6e-6 for N2. For CN,
    the off-diagonal Fock matrix elements contribute -6e-4. The reference values are from the same code as above."""

    psi4.geometry(geom)
    psi4.set_options({**{k: v for k, v in _tight.items() if not k.endswith("_convergence")}, **options})
    psi4.energy("occd(t)")

    assert compare_values(ref_triples, psi4.variable("O(T) CORRECTION ENERGY"), 6, "O(T) CORRECTION ENERGY")


@pytest.mark.parametrize("distance, basis", [
    pytest.param(0.74, "cc-pvdz", id="h2"),
    pytest.param(2.5, "cc-pvdz", id="stretched h2"),
    pytest.param(0.74, "cc-pv[dt]z", id="h2 cbs"),
])
def test_dfoccd_two_electrons(distance, basis):
    """For two electrons, OCCD and CCSD are both exact. The Hamiltonian is the same
    for all orbitals only if the reference and correlation fitting bases are equal."""

    psi4.geometry(f"H\nH 1 {distance}")
    psi4.set_options({**_tight, "df_basis_cc": "cc-pvdz-jkfit"})

    ref_grad, ref_wfn = psi4.gradient(f"ccsd/{basis}", return_wfn=True)
    grad, wfn = psi4.gradient(f"occd/{basis}", return_wfn=True)

    assert compare_values(ref_wfn.variable("CURRENT ENERGY"), wfn.variable("CURRENT ENERGY"), 8, "OCCD = CCSD energy")
    assert compare_values(ref_grad, grad, 7, "OCCD = CCSD gradient")
    assert compare_values(ref_wfn.variable("CURRENT ENERGY"), psi4.energy(f"occd(t)/{basis}"), 8, "OCCD(T) = CCSD energy")


def test_dfoccd_broken_symmetry():
    """Stretched H2 has a symmetry-broken UHF solution. For two electrons,
    OCCD is exact from there, too, and the (T) correction is zero."""

    psi4.geometry("H\nH 1 1.4\nsymmetry c1")
    psi4.set_options({**_tight, "df_basis_cc": "cc-pvdz-jkfit"})
    rhf_energy = psi4.energy("scf")
    ref_grad, ref_wfn = psi4.gradient("ccsd", return_wfn=True)

    psi4.set_options({"reference": "uhf", "guess_mix": True})
    grad, wfn = psi4.gradient("occd", return_wfn=True)

    assert wfn.variable("SCF TOTAL ENERGY") < rhf_energy - 0.005
    assert compare_values(ref_wfn.variable("CURRENT ENERGY"), wfn.variable("CURRENT ENERGY"), 8, "OCCD = CCSD energy")
    assert compare_values(ref_grad, grad, 7, "OCCD = CCSD gradient")
    assert compare_values(ref_wfn.variable("CURRENT ENERGY"), psi4.energy("occd(t)"), 8, "OCCD(T) = CCSD energy")


@pytest.mark.parametrize("method, geom, options, ref_dipole", [
    pytest.param("occd", "O\nH 1 0.958\nH 1 0.958 2 104.4776", {"freeze_core": "false"}, 0.767420685, id="h2o ae"),
    pytest.param("occd", "O\nH 1 0.958\nH 1 0.958 2 104.4776", {"freeze_core": "true"}, 0.766604815, id="h2o fc"),
    pytest.param("occd(t)", "O\nH 1 0.958\nH 1 0.958 2 104.4776", {"freeze_core": "true"}, 0.766604815, id="h2o fc (t)"),
    pytest.param("occd", _nh, {"reference": "uhf", "freeze_core": "true"}, 0.607751665, id="nh uhf fc"),
    pytest.param("occd(t)", _nh, {"reference": "uhf", "freeze_core": "true"}, 0.607751665, id="nh uhf fc (t)"),
    pytest.param("occd", _h2o, _conv, 0.767423177, id="h2o conv"),
    pytest.param("occd", _nh, {**_conv, "reference": "rohf"}, 0.608740383, id="nh rohf conv"),
])
def test_dfoccd_density(method, geom, options, ref_dipole):
    """The orbitals are optimized, so the dipole moment from the OCCD density is the derivative of the energy
    with respect to an electric field. The reference values are 5-point finite differences of such energies.
    After OCCD(T), the wavefunction still has the orbitals and density of OCCD."""

    psi4.geometry(geom)
    psi4.set_options({**_tight, **options})

    _, wfn = psi4.energy(method, return_wfn=True)
    psi4.oeprop(wfn, "DIPOLE", title="OCCD")

    assert compare_values([0.0, 0.0, ref_dipole], wfn.variable("OCCD DIPOLE"), 6, "OCCD dipole moment")


@pytest.mark.parametrize("options, memory, message", [
    pytest.param({}, 400_000, "NOT enough memory for DF-OCCD", id="memory"),
    pytest.param({"mo_maxiter": 3}, 500_000_000, "iterations did not converge", id="mo_maxiter"),
])
def test_dfoccd_stops(options, memory, message):
    psi4.geometry("O\nH 1 0.958\nH 1 0.958 2 104.4776\nsymmetry c1")
    psi4.set_options({**_tight, "scf_type": "disk_df", "df_ints_io": "save", **options})
    _, ref_wfn = psi4.energy("scf", return_wfn=True)
    psi4.core.set_memory_bytes(memory)  # has no lower limit, unlike psi4.set_memory

    with pytest.raises(RuntimeError, match=message):
        psi4.energy("occd", ref_wfn=ref_wfn)


@pytest.mark.parametrize("driver", ["energy", "gradient"])
@pytest.mark.parametrize("method, options", [
    pytest.param("occd", {"reference": "rks"}, id="rks"),
    pytest.param("occd", {"reference": "rks", "cc_type": "conv"}, id="rks conv"),
    pytest.param("occd", {"cc_type": "cd"}, id="cd"),
    pytest.param("occd(t)", {"cc_type": "conv"}, id="conv (t)"),
    pytest.param("occd(t)", {"cc_type": "cd"}, id="cd (t)"),
])
def test_occd_not_available(method, options, driver):
    psi4.geometry("H\nH 1 0.74")
    psi4.set_options({**_tight, **options})

    with pytest.raises(psi4.MissingMethodError):
        getattr(psi4, driver)(method)
