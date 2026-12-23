#!/usr/bin/env python3
r"""Compare the compiled canonical and DLPNO implementations of BCCD(T)_Lambda and BCCD(T)_Lambda2.

The two codes cannot be compared directly to high accuracy, because the canonical code uses conventional two-electron
integrals and the DLPNO code density fitting. Both are therefore compared with one reference solver, which can use
either kind of integral. The solver uses the equations of check_equations.py, which that script verifies against
determinant-space operator algebra.

Needs a Psi4 build that contains both implementations (b7bf19e90 of TiborGY/psi4 applied on top of this branch).

Usage: python check_codes.py [case ...]     cases: h2o hf n2 hooh pno pno-n2 dipole equilibrium   (default: all)

The cases are independent, so they can also be run side by side. pno and pno-n2 take several minutes; set OMP_NUM_THREADS
to use more than one thread. Exit status 0 means that everything is as documented.
"""

import os
import sys
import time

import numpy as np

import psi4
from check_equations import (
    LAMBDA_VARIANTS,
    Hamiltonian,
    e_triples_canonical,
    es,
    l_to_canonical,
    lagrangian_derivative,
    solve_bccd,
    solve_lambda,
    triples_denominator,
    triples_moments,
)

CASES = {
    # tests/cc59 of the canonical branch
    "h2o": dict(geometry="O\nH 1 1.6\nH 1 1.6 2 103.0", basis="6-31g**", freeze_core=True),
    "hf": dict(geometry="H\nF 1 1.8", basis="6-31g**", freeze_core=True),
    "n2": dict(geometry="N\nN 1 1.5", basis="6-31g", freeze_core=False),
    # no symmetry
    "hooh": dict(geometry="H\nO 1 1.0\nO 2 1.7 1 100.0\nH 3 1.2 2 95.0 1 110.0", basis="6-31g", freeze_core=True),
}

# Zero cutoffs, from tests/dlpnobcc-1 of the DLPNO branch
NO_TRUNCATION = {
    **{k: 0.0 for k in """t_cut_pno t_cut_pno_mp2 t_cut_do t_cut_do_pre t_cut_do_ij t_cut_do_uv t_cut_mkn t_cut_pairs
       t_cut_pairs_mp2 t_cut_pre t_cut_clmo t_cut_cpao f_cut t_cut_tno t_cut_tno_pre t_cut_do_triples
       t_cut_do_triples_pre t_cut_mkn_triples t_cut_mkn_triples_pre t_cut_triples_weak f_cut_t t_cut_iter""".split()},
    "dlpno_ao_ints_tol": 1e-14,
    "dlpno_toggle_memory": False,
}
TIGHT = {
    "e_convergence": 1e-10,
    "d_convergence": 1e-10,
    "r_convergence": 1e-9,
    "brueckner_orbs_r_convergence": 1e-8,
    "guess": "sad",
}
failures = []


def check(text, deviation, limit, expect_large=False):
    ok = abs(deviation) > limit if expect_large else abs(deviation) < limit
    if not ok:
        failures.append(text)
    relation = ">" if expect_large else "<"
    print(f"    {text:<72s} {deviation:+10.1e}  {'ok' if ok else 'FAILED'} ({relation} {limit:.0e})", flush=True)


def setup(case, symmetry, **options):
    psi4.core.clean()
    psi4.core.clean_options()
    psi4.core.clean_variables()
    mol = psi4.geometry(f"0 1\n{case['geometry']}\n" + ("symmetry c1\n" if not symmetry else "") + "units angstrom")
    psi4.set_options({**TIGHT, "basis": case["basis"], "freeze_core": case["freeze_core"], **options})
    return mol


class Reference:
    """BCCD and E(T)_Lambda with NumPy, using the integrals and frozen core orbitals of a Psi4 RHF wave function"""

    def __init__(self, wfn, density_fitting, fock_from_df=False):
        basis = wfn.basisset()
        mints = psi4.core.MintsHelper(basis)
        n = basis.nbf()
        self.H, self.enuc = wfn.H().np.copy(), wfn.molecule().nuclear_repulsion_energy()
        self.C, self.ncore, self.nocc = wfn.Ca().np.copy(), wfn.nfrzc(), wfn.nalpha()
        self.mints = mints
        if density_fitting:
            aux = psi4.core.BasisSet.build(wfn.molecule(), "DF_BASIS_CC", psi4.core.get_global_option("DF_BASIS_CC"),
                                           "RIFIT", psi4.core.get_global_option("BASIS"))  # fmt: skip
            zero = psi4.core.BasisSet.zero_ao_basis_set()
            self.naux = aux.nbf()
            metric = np.squeeze(mints.ao_eri(aux, zero, aux, zero).np)
            three = np.squeeze(mints.ao_eri(aux, zero, basis, basis).np)
            w, V = np.linalg.eigh(metric)
            self.B = np.einsum("PQ,Qmn->Pmn", (V / np.sqrt(w)) @ V.T, three, optimize=True)
        eri = None if fock_from_df else mints.ao_eri().np
        if not density_fitting:  # exact factorisation, so that the same equations can be used
            w, V = np.linalg.eigh(eri.reshape(n * n, n * n))
            keep = w > 1e-14
            self.B = (V[:, keep] * np.sqrt(w[keep])).T.reshape(-1, n, n)
        self.eri = eri

    def fock(self, D, H):
        if self.eri is None:
            J = es("Qmn,Q->mn", self.B, es("Qmn,mn->Q", self.B, D))
            K = es("Qml,ls,Qsn->mn", self.B, D, self.B)
        else:
            J, K = es("mnls,ls->mn", self.eri, D), es("mlns,ls->mn", self.eri, D)
        return H + 2 * J - K

    def bccd(self, field=None, guess=(None, None)):
        H = self.H if field is None else self.H + field
        no = self.nocc - self.ncore
        Cact = self.C[:, self.ncore :]

        def h_of_U(U):
            C = Cact @ U
            occ = np.c_[self.C[:, : self.ncore], C[:, :no]]
            D = occ @ occ.T
            F = self.fock(D, H)
            return np.sum(D * (H + F)) + self.enuc, Hamiltonian(C.T @ F @ C, es("Qmn,mp,nq->Qpq", self.B, C, C), no)

        energy, h, U, t2 = solve_bccd(h_of_U, Cact.shape[1], no, *guess, tol=1e-9)
        self.last = h, U, t2, Cact @ U
        return energy

    def triples(self, variant):
        h, _, t2, _ = self.last
        lam = solve_lambda(h, t2, variant, tol=1e-9)
        W, left = triples_moments(h, t2, *l_to_canonical(*lam))
        return e_triples_canonical(W, left, triples_denominator(h)), lam


def run_reference(case, density_fitting):
    setup(case, symmetry=False, scf_type="direct")
    wfn = psi4.energy("scf", return_wfn=True)[1]
    ref = Reference(wfn, density_fitting)
    out = {"bccd": ref.bccd()}
    for variant in LAMBDA_VARIANTS:
        out[variant], lam = ref.triples(variant)
        out["norm " + variant] = np.linalg.norm(lam[0])
    return out


def run_canonical(case):
    out = {}
    setup(case, symmetry=True, scf_type="pk", cc_type="conv")
    psi4.energy("a-bccd(t)")
    out["bccd"] = psi4.variable("BCCD TOTAL ENERGY")
    out["scf"] = psi4.variable("SCF TOTAL ENERGY")
    out["orbital-lambda1"] = psi4.variable("A-B(T) CORRECTION ENERGY")
    setup(case, symmetry=True, scf_type="pk", cc_type="conv")
    psi4.core.set_local_option("CCLAMBDA", "BCCD_LAMBDA_SINGLES", False)
    psi4.energy("a-bccd(t)")
    out["lambda2-only"] = psi4.variable("A-B(T) CORRECTION ENERGY")
    # CCSD Lambda equations with Brueckner orbitals: ordinary a-CCSD(T) on top of the BCCD wave function
    setup(case, symmetry=True, scf_type="pk", cc_type="conv")
    wfn = psi4.energy("bccd", return_wfn=True)[1]
    psi4.energy("a-ccsd(t)", ref_wfn=wfn)
    out["ccsd-lambda1"] = psi4.variable("A-(T) CORRECTION ENERGY")
    return out


def run_dlpno(case, **options):
    out = {}
    for lambda1 in (False, True):
        setup(case, symmetry=False, scf_type="direct", dlpno_brueckner_lambda1=lambda1, **options)
        psi4.energy("dlpno-bccd(t)_l")
        out["orbital-lambda1" if lambda1 else "lambda2-only"] = psi4.variable("A-(T) CORRECTION ENERGY")
        out["bccd"] = psi4.variable("BCCD TOTAL ENERGY")
        out["b(t)"] = psi4.variable("B(T) CORRECTION ENERGY")
        out["scf"] = psi4.variable("SCF TOTAL ENERGY")
    return out


def compare(name):
    case = CASES[name]
    start = time.time()
    conv, df = run_reference(case, False), run_reference(case, True)
    canon = run_canonical(case)
    t_canon = time.time()
    dlpno = run_dlpno(case, **NO_TRUNCATION)
    print(f"\n{name}: {case['basis']}, freeze_core {case['freeze_core']}   "
          f"(reference+canonical {t_canon - start:.0f} s, DLPNO {time.time() - t_canon:.0f} s)")  # fmt: skip
    row = "    {:<34s}" + "{:>18s}" * 4
    print(row.format("", "E(BCCD)", *LAMBDA_VARIANTS))
    line = "    {:<34s}{:18.10f}{:18.10f}{:18.10f}{:18.10f}"
    print(line.format("reference, conventional", conv["bccd"], *[conv[v] for v in LAMBDA_VARIANTS]))
    print(line.format("canonical code", canon["bccd"], *[canon[v] for v in LAMBDA_VARIANTS]))
    print(line.format("reference, density-fitted", df["bccd"], *[df[v] for v in LAMBDA_VARIANTS]))
    print("    {:<34s}{:18.10f}{:18.10f}{:>18s}{:18.10f}".format(
        "DLPNO code, no truncation", dlpno["bccd"], dlpno["lambda2-only"], "", dlpno["orbital-lambda1"]))  # fmt: skip
    print("    norm of lambda1 (DLPNO convention): "
          + ", ".join(f"{v} {df['norm ' + v]:.4f}" for v in LAMBDA_VARIANTS[1:]))  # fmt: skip
    check("canonical - reference(conv), BCCD", canon["bccd"] - conv["bccd"], 1e-8)
    for v in LAMBDA_VARIANTS:
        check(f"canonical - reference(conv), E(T) {v}", canon[v] - conv[v], 1e-8)
    check("DLPNO - reference(DF), BCCD", dlpno["bccd"] - df["bccd"], 1e-7)
    for v in ("lambda2-only", "orbital-lambda1"):
        check(f"DLPNO - reference(DF), E(T) {v}", dlpno[v] - df[v], 1e-7)
    if name == "h2o":  # reference values given in tests/cc59
        check("reference(conv) - cc59 value, BCCD", conv["bccd"] - -76.0010694083, 1e-8)
        check("reference(conv) - cc59 value, orbital-lambda1", conv["orbital-lambda1"] - -0.0103354516, 1e-8)
        check("reference(conv) - cc59 value, lambda2-only", conv["lambda2-only"] - -0.0101851008, 1e-8)
    print(f"    'SCF TOTAL ENERGY' after the run: canonical {canon['scf']:.10f}, DLPNO {dlpno['scf']:.10f}")


def equilibrium():
    """Size of the Lambda1 effect near equilibrium geometries, from the reference solver only"""
    print("\nequilibrium: cc-pVDZ, frozen core, reference(DF), kcal/mol relative to Lambda2 only\n"
          f"    {'':8s}{'ccsd-lambda1':>16s}{'orbital-lambda1':>18s}{'difference':>14s}")  # fmt: skip
    for name, geometry in (
        ("H2O", "O\nH 1 0.958\nH 1 0.958 2 104.48"),
        ("HF", "H\nF 1 0.917"),
        ("N2", "N\nN 1 1.098"),
        ("O3", "O\nO 1 1.272\nO 2 1.272 1 116.8"),
    ):
        r = run_reference(dict(geometry=geometry, basis="cc-pvdz", freeze_core=True), True)
        a, b = [(r[v] - r["lambda2-only"]) * psi4.constants.hartree2kcalmol for v in LAMBDA_VARIANTS[1:]]
        print(f"    {name:8s}{a:16.4f}{b:18.4f}{b - a:14.4f}", flush=True)


WATER = "O {0} 0.0 0.0\nH {1} 0.0 0.0\nH {2} 0.93 0.0"
PNO_CASES = {
    "pno": ("two water molecules 4 Angstrom apart", "\n".join(WATER.format(x, x + 0.96, x - 0.24) for x in (0.0, 4.0))),
    "pno-n2": ("N2, stretched to 1.5 Angstrom, next to a water molecule",
               "N 0.0 0.0 0.75\nN 0.0 0.0 -0.75\nO 3.3 0.2 0.1\nH 2.4 0.1 0.3\nH 3.7 1.05 -0.1"),
}  # fmt: skip


def pno_series(name):
    """Truncated domains: do BCCD(T)_Lambda2 and the Lambda1 contribution converge to the untruncated limit?

    PNO_CONVERGENCE does not tighten the domain cutoffs that are specific to the triples, so that their error remains
    even at the GLACIER level. It is the same for the ordinary (T) correction, which does not depend on Lambda.
    """
    description, geometry = PNO_CASES[name]
    case = dict(geometry=geometry, basis="6-31g", freeze_core=True)
    setup(case, symmetry=False, scf_type="direct")
    ref = Reference(psi4.energy("scf", return_wfn=True)[1], density_fitting=True)
    bccd, el2, el1 = ref.bccd(), ref.triples("lambda2-only")[0], ref.triples("orbital-lambda1")[0]
    h, _, t2, _ = ref.last
    ebt = e_triples_canonical(*triples_moments(h, t2, 0 * h.fov, t2), triples_denominator(h))
    print(f"\n{name}: {description}, 6-31G   reference(DF): BCCD {bccd:.8f}, B(T) {ebt:.8f}, E(T)_Lambda2 {el2:.8f}, "
          f"Lambda1 contribution {el1 - el2:.8f}\n    errors: {'':30s}{'BCCD':>10s}{'B(T)':>10s}{'(T)_Lambda2':>13s}"
          f"{'Lambda1 contribution':>27s}")  # fmt: skip
    no_triples_cutoffs = {k: v for k, v in NO_TRUNCATION.items() if "triples" in k or "tno" in k or k == "f_cut_t"}
    tightest = {**no_triples_cutoffs, "t_cut_pno": 1e-14, "t_cut_pno_mp2": 1e-14}
    levels = [("NORMAL", "NORMAL", {}), ("GLACIER", "GLACIER", {}),
              ("GLACIER, no triples cutoffs", "GLACIER", no_triples_cutoffs),
              ("GLACIER, no tr. c., T_CUT_PNO = 1e-14", "GLACIER", tightest)]  # fmt: skip
    for label, level, extra in levels if name == "pno" else (levels[0], levels[-1]):
        out = run_dlpno(case, pno_convergence=level, **extra)
        e1, e2, e3 = out["bccd"] - bccd, out["b(t)"] - ebt, out["lambda2-only"] - el2
        e4 = out["orbital-lambda1"] - out["lambda2-only"] - (el1 - el2)
        print(f"    {label:<38s}{e1:+10.1e}{e2:+10.1e}{e3:+13.1e}{e4:+16.1e}  ({abs(e4 / (el1 - el2)):.2%})", flush=True)
        check("relative error of the Lambda1 contribution", e4 / (el1 - el2), 1e-2)
        if name == "pno":
            check("E(T)_Lambda2 error is that of the ordinary B(T)", e3 - e2, 3e-7)
    check("E(T)_Lambda2 with the tightest cutoffs - reference(DF)", e3, 1e-7)
    check("Lambda1 contribution with the tightest cutoffs - reference(DF)", e4, 1e-7)


def dipole():
    """The DLPNO-BCCD density contains the same Lambda1. Is it the derivative of the BCCD energy?

    The SCF and the correlation treatment use the same auxiliary basis, so that there is one well-defined Hamiltonian.
    This needs an orbital basis of spherical functions: with a Cartesian one such as 6-31G**, Psi4 builds a Cartesian
    fitting basis for the SCF but a spherical one for DF_BASIS_CC.
    """
    case = dict(geometry="H\nF 1 1.3", basis="cc-pvdz", freeze_core=False)
    options = dict(scf_type="df", df_basis_scf="cc-pvtz-jkfit", df_basis_cc="cc-pvtz-jkfit")
    setup(case, symmetry=False, **options)
    wfn = psi4.energy("scf", return_wfn=True)[1]
    ref = Reference(wfn, density_fitting=True, fock_from_df=True)
    assert wfn.get_basisset("DF_BASIS_SCF").nbf() == ref.naux, "SCF and CC fitting bases differ"
    mu = ref.mints.ao_dipole()[2].np
    charges = [(wfn.molecule().Z(a), wfn.molecule().z(a)) for a in range(wfn.molecule().natom())]
    nuclear = sum(q * z for q, z in charges)
    ref.bccd()
    h, U, t2, C = ref.last
    analytic = {}
    for v in LAMBDA_VARIANTS:
        lam = solve_lambda(h, t2, v, tol=1e-10)
        analytic[v] = nuclear + lagrangian_derivative(h, t2, *lam, C.T @ mu @ C)
    d, e = 2e-3, {}
    for k in (-2, -1, 1, 2):
        e[k] = ref.bccd(k * d * mu, (U, t2))
    numerical = nuclear + (8 * (e[1] - e[-1]) - (e[2] - e[-2])) / (12 * d)
    setup(case, symmetry=False, **options, **NO_TRUNCATION)
    wfn = psi4.properties("dlpno-bccd", properties=["dipole"], return_wfn=True)[1]
    code = wfn.array_variable("DLPNO-BCCD DIPOLE").np.ravel()[2]
    print("\ndipole: HF at 1.3 Angstrom, cc-pVDZ, all electrons, z component in atomic units")
    print(f"    finite-field derivative of the BCCD energy        {numerical:.8f}")
    for v in LAMBDA_VARIANTS:
        print(f"    Lagrangian density, {v:<30s}{analytic[v]:.8f}")
    print(f"    properties('dlpno-bccd')                          {code:.8f}")
    check("orbital-lambda1 density - finite field", analytic["orbital-lambda1"] - numerical, 1e-6)
    check("ccsd-lambda1 density - finite field", analytic["ccsd-lambda1"] - numerical, 1e-5, True)
    check("DLPNO code - finite field", code - numerical, 1e-6)


def main(names):
    psi4.set_output_file("check_codes_" + "_".join(names) + ".out", False, loglevel=30)
    psi4.set_memory("2 GB")
    psi4.set_num_threads(int(os.environ.get("OMP_NUM_THREADS", 1)))
    special = {"dipole": dipole, "equilibrium": equilibrium, **{k: lambda k=k: pno_series(k) for k in PNO_CASES}}
    for name in names:
        special.get(name, lambda: compare(name))()
    print(f"\n{', '.join(names)}: " + (f"{len(failures)} check(s) FAILED" if failures else "all checks as documented"))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or [*CASES, *PNO_CASES, "dipole", "equilibrium"]))
