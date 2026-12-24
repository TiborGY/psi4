#!/usr/bin/env python3
r"""Equation-level check of BCCD(T)_Lambda and its Lambda1 = 0 variant, BCCD(T)_Lambda2.

The equations of the two prototype implementations are transcribed below, term by term, from their source code:

* DLPNO:      psi4/src/psi4/dlpno/{ccsd,ccsd_lambda,triples}.cc of this branch, in the limit of complete domains, where
              every PNO overlap is a unit matrix in a common virtual basis. Except for the orbital response of
              Brueckner CCD, the equations are those of andyj10224/psi4 @ brueckner_lambda (558f19470).
* canonical:  TiborGY/psi4 @ claude/epic-bohr-tc5rbb (b7bf19e90), psi4/src/psi4/cc/{cchbar,cclambda,cctriples}, T1 = 0

Both are compared with operator algebra in the full space of determinants, which uses neither set of equations. The
Hamiltonian is random, with f_ov != 0 because Brueckner orbitals do not obey the Brillouin condition.

The amplitudes of the two codes are related by   lambda1 = 2 L1,   lambda2 = 2 (2 L2 - L2^T),
where lambda is the DLPNO convention, L the cclambda convention, and ^T exchanges the two virtual indices.

Usage: python check_equations.py        (needs only NumPy, runs in seconds; exit status 0 if everything is as documented)
"""

import itertools
import sys

import numpy as np

_paths = {}


def es(spec, *ops):
    """einsum with a cached contraction path"""
    key = (spec, *[x.shape for x in ops])
    if key not in _paths:
        _paths[key] = np.einsum_path(spec, *ops, optimize="greedy")[0]
    return np.einsum(spec, *ops, optimize=_paths[key])


def tab(x):
    """Exchange the virtual indices: x_ij^ab -> x_ij^ba"""
    return x.transpose(0, 1, 3, 2)


def pij(x):
    """x_ij^ab + x_ji^ba"""
    return x + x.transpose(1, 0, 3, 2)


def ladder(Q, t):
    """sum_Q,cd Q_ac Q_bd t_ij^cd, by far the most expensive contraction, with matrix products"""
    nq, na, _ = Q.shape
    w = (Q.reshape(nq, -1).T @ Q.reshape(nq, -1)).reshape(na, na, na, na).transpose(0, 2, 1, 3)
    return (t.reshape(-1, na * na) @ w.reshape(na * na, na * na).T).reshape(t.shape)


def l_to_dlpno(L1, L2):
    return 2 * L1, 2 * (2 * L2 - tab(L2))


def l_to_canonical(l1, l2):
    """The renormalisation at the top of DLPNOCCSD_T::compute_triples_correction()"""
    return 0.5 * l1, l2 / 3 + tab(l2) / 6


class Hamiltonian:
    """Fock matrix and factorised two-electron integrals, (pq|rs) = sum_Q B_pq^Q B_rs^Q, in an active MO basis."""

    def __init__(self, F, B, no):
        self.no, self.nv = no, F.shape[0] - no
        o, v = slice(0, no), slice(no, None)
        self.F, self.B = F, B
        self.foo, self.fov, self.fvv = F[o, o], F[o, v], F[v, v]
        self.Boo, self.Bov, self.Bvv = B[:, o, o], B[:, o, v], B[:, v, v]
        self.oooo = es("Qij,Qkl->ijkl", self.Boo, self.Boo)
        self.ooov = es("Qij,Qka->ijka", self.Boo, self.Bov)
        self.ovov = es("Qia,Qjb->iajb", self.Bov, self.Bov)
        self.oovv = es("Qij,Qab->ijab", self.Boo, self.Bvv)
        self.ovvv = es("Qia,Qbc->iabc", self.Bov, self.Bvv)
        # Names of the DLPNO code
        self.K = self.ovov.transpose(0, 2, 1, 3)  # K_iajb_[ij](a,b) = (ia|jb)
        self.L = 2 * self.K - tab(self.K)  # L_iajb_
        self.J_ijmb = self.ooov  # J_ijmb_[ij](m,b) = (ij|mb)
        self.K_mibj = self.ooov.transpose(0, 2, 1, 3)  # K_mibj_[ij](m,b) = (im|jb)
        self.K_ivvv = self.ovvv  # K_ivvv_[ij](a,bc) = (ia|bc)
        self.J_ikac = self.oovv  # J_ikac_non_proj_[ij][k](a,c) = (ik|ac)


# ======================================================================================================================
#  DLPNO equations. "T" numbers refer to Toth et al., JCTC 22, 7667 (2026); "J" numbers to Jiang et al., JCP 161, 082502.
# ======================================================================================================================


def dlpno_intermediates(h, t1, t2):
    """DLPNOCCSD::t1_ints(), t1_fock(), compute_beta(), compute_gamma(), compute_delta() and doubly dressed F"""
    m = type("Intermediates", (), {})()
    m.u = u = 2 * t2 - tab(t2)
    m.Qk = h.Boo + es("Qka,ia->Qik", h.Bov, t1)  # J91
    m.Qa = h.Bov - es("Qik,ka->Qia", m.Qk, t1) + es("Qab,ib->Qia", h.Bvv, t1)  # J92
    m.Qab = h.Bvv - es("ka,Qkb->Qab", t1, h.Bov)  # J93
    G = es("Qme,me->Q", h.Bov, t1)
    Fij = h.foo + 2 * es("mb,ijmb->ij", t1, h.J_ijmb) - es("mb,jimb->ij", t1, h.K_mibj)  # J98
    m.Fkc_bar = h.fov + 2 * es("Qkc,Q->kc", h.Bov, G) - es("Qke,me,Qmc->kc", h.Bov, t1, h.Bov)  # J99
    Fab = h.fvv + 2 * es("Qab,Q->ab", h.Bvv, G) - es("Qae,me,Qmb->ab", h.Bvv, t1, h.Bov)  # J101
    Fai = h.fov + 2 * es("Q,Qia->ia", G, h.Bov) - es("Qae,me,Qim->ia", h.Bvv, t1, h.Boo)  # J100
    m.Fkj = Fij + es("ic,jc->ij", m.Fkc_bar, t1)  # J94
    m.Fkc = h.fov + es("ikac,kc->ia", h.L, t1)  # J95
    m.Fai = Fai + es("ab,ib->ia", Fab, t1) - es("ka,kb,ib->ia", t1, m.Fkc_bar, t1) - es("ka,ki->ia", t1, Fij)  # J96
    m.Fab = Fab - es("ka,kb->ab", t1, m.Fkc_bar)  # J97
    m.beta = es("Qik,Qjl->ijkl", m.Qk, m.Qk) + es("ijcd,kcld->ijkl", t2, h.ovov)  # J82
    m.gamma = (
        -es("la,kilc->kiac", t1, h.J_ijmb)
        + es("ib,kbac->kiac", t1, h.K_ivvv)
        - es("la,klbc,ib->kiac", t1, h.K, t1)
        - 0.5 * es("liad,kldc->kiac", t2, h.K)
    )  # J83
    m.delta = (
        -es("la,iklc->ikac", t1, 2 * h.K_mibj - h.J_ijmb)
        + 2 * es("kcab,ib->ikac", h.K_ivvv, t1)
        - es("ib,kbac->ikac", t1, h.K_ivvv)
        - es("la,ib,lkbc->ikac", t1, t1, h.L)
        + 0.5 * es("ilad,lkdc->ikac", u, h.L)
    )  # J84
    m.Fvv2 = m.Fab - es("klbd,klcd->bc", u, h.K)  # J85
    m.Foo2 = m.Fkj + es("lmcd,licd->im", u, h.K)  # J86
    return m


def dlpno_ccsd(h, t1, t2):
    """CCSD energy relative to the reference, and the residuals of compute_R_ia() and compute_R_iajb()"""
    m = dlpno_intermediates(h, t1, t2)
    r1 = (
        m.Fai
        + es("kicd,kcda->ia", m.u, h.K_ivvv)
        - es("kicd,klcd,la->ia", m.u, h.K, t1)
        + es("ikac,kc->ia", m.u, m.Fkc)
        - es("klac,klic->ia", m.u, h.K_mibj + es("ib,klbc->klic", t1, h.K))
    )
    r2 = (
        es("Qia,Qjb->ijab", m.Qa, m.Qa)
        + ladder(m.Qab, t2)
        + es("klab,ijkl->ijab", t2, m.beta)
    )
    C = -es("ikac,kjbc->ijab", h.J_ikac + m.gamma.transpose(1, 0, 2, 3), t2)
    D = 0.5 * es("ikac,jkbc->ijab", 2 * h.K - h.J_ikac + m.delta, m.u)
    r2 = r2 + pij(
        0.5 * C + tab(C) + D + es("ijac,bc->ijab", t2, m.Fvv2) - es("ikab,kj->ijab", t2, m.Foo2)
    )
    energy = 2 * np.sum(h.fov * t1) + np.sum((t2 + es("ia,jb->ijab", t1, t1)) * h.L)
    return energy, r1, r2


def dlpno_lambda(h, t1, t2, l1, l2, m=None, parts=False):
    """The residuals of compute_L_ia() and compute_L_iajb(), i.e. dL/dt1 and dL/dt2 of the CCSD Lagrangian.

    With parts=True, dictionaries of the individual contributions are returned instead of their sums.
    """
    m = m or dlpno_intermediates(h, t1, t2)
    u = m.u
    lbar = 0.5 * l2 + tab(l2)  # T55
    rho_oo = es("mnef,mkef->nk", l2, t2)  # T53
    rho_vv = es("mnef,mnec->fc", l2, t2)  # T54, summed over pairs

    # ---- compute_L_ia ----
    if not hasattr(m, "lambda1_ready"):
        m.delta_imae = (  # T57
            2 * h.K
            - es("miae->imae", h.J_ikac)
            + es("mf,iafe->imae", t1, 2 * h.K_ivvv)
            - es("mf,ifae->imae", t1, h.K_ivvv)
            - es("ke,ikaf,mf->imae", t1, h.L, t1)
            + es("ikac,kmce->imae", h.L, u)
            - es("mkia,ke->imae", 2 * h.J_ijmb - h.K_mibj, t1)
        )
        m.K_maef = (  # T59
            es("Qfa,Qme->maef", m.Qab, m.Qa)
            - es("ka,mkef->maef", m.Fkc_bar, t2)
            + es("klef,Qla,Qmk->maef", t2, h.Bov, m.Qk)
        )
        m.K_eimn = (  # T60
            es("Qme,Qni->mnei", m.Qa, m.Qk)
            + es("Qec,Qid,mncd->mnei", m.Qab, h.Bov, t2)
            + es("mnec,ic->mnei", t2, m.Fkc_bar)
        )
        m.F_fcia = 2 * es("Qfc,Qia->fcia", m.Qab, h.Bov) - es("Qic,Qfa->fcia", h.Bov, m.Qab)  # T65
        m.F_knia = (  # T66
            2 * h.J_ijmb
            - es("nkia->knia", h.K_mibj)
            + 2 * es("nc,kcia->knia", t1, h.ovov)
            - es("nc,icka->knia", t1, h.ovov)
        )
        m.J_kmic = h.J_ijmb + es("mf,kifc->kmic", t1, h.K)  # T63
        m.J_kaec = h.K_ivvv - es("klac,le->kaec", h.K, t1)  # T64
        m.M_kace = 2 * es("kcae->kace", h.K_ivvv) - h.K_ivvv - es("lkac,le->kace", h.L, t1)  # T61
        m.M_mkic = 2 * h.K_mibj - h.J_ijmb + es("mf,ikfc->mkic", t1, h.L)  # T62
        m.L_ieab = 2 * es("iaeb->ieab", h.K_ivvv) - es("ibea->ieab", h.K_ivvv) - es("le,ilab->ieab", t1, h.L)  # T73
        m.K_ijmb = h.K_mibj + es("me,ijeb->ijmb", t1, h.K)  # T74
        m.lambda1_ready = True
    r1 = {
        "F": 2 * m.Fkc,
        "T58a": es("imae,me->ia", m.delta_imae, l1),
        "T58b": -es("im,ma->ia", m.Foo2, l1),
        "T58c": es("ea,ie->ia", m.Fvv2, l1),
        "T67a": es("maef,mief->ia", m.K_maef, l2),
        "T67b": -es("mnei,mnea->ia", m.K_eimn, l2),
        "T68a": es("fcia,fc->ia", m.F_fcia, rho_vv),
        "T68b": -es("mnia,nm->ia", m.F_knia, rho_oo),
        "T69": es("mnaf,knfc,kmic->ia", lbar, t2, m.J_kmic),
        "T70": -es("inef,knfc,kaec->ia", lbar, t2, m.J_kaec),
        "T71": 0.5 * es("inef,nkfc,kace->ia", l2, u, m.M_kace),
        "T72": -0.5 * es("mnaf,nkfc,mkic->ia", l2, u, m.M_mkic),
    }

    # ---- compute_L_iajb ----
    alpha = es("klab,ijab->ijkl", t2, l2)  # T81
    x89a = es("inaf,njfb->ijab", l2, 2 * h.K - h.J_ikac + m.delta)
    x89b = 0.5 * es("inaf,nkfd,kjdb->ijab", l2, u, h.L)  # with T105
    r2 = {
        "L": pij(h.L),
        "T73": pij(es("je,ieab->ijab", l1, m.L_ieab)),
        "T74": pij(es("mb,ijma->ijab", l1, m.K_ijmb) - 2 * es("ma,ijmb->ijab", l1, m.K_ijmb)),
        "T75": pij(2 * es("ia,jb->ijab", l1, m.Fkc) - es("ib,ja->ijab", l1, m.Fkc)),
        "T86a": ladder(m.Qab.transpose(0, 2, 1), l2),
        "T86b": es("ijkl,klab->ijab", alpha, h.K),
        "T87": es("mnab,mnij->ijab", l2, m.beta),
        "T88a": -pij(es("jnae,nieb->ijab", lbar, h.J_ikac) + es("jnae,ineb->ijab", lbar, m.gamma)),
        "T88b": 0.5 * pij(es("jnae,kned,ikdb->ijab", lbar, t2, h.K)),  # with T103
        "T89a": pij(x89a - 0.5 * tab(x89a)),
        "T89b": pij(x89b - 0.5 * tab(x89b)),
        "T90": pij(es("ijaf,fb->ijab", l2, m.Fvv2) - es("ac,ijcb->ijab", rho_vv, h.L)),
        "T91": -pij(es("inab,jn->ijab", l2, m.Foo2) + es("inab,jn->ijab", h.L, rho_oo)),
    }
    return (r1, r2) if parts else (sum(r1.values()), sum(r2.values()))


def dlpno_brueckner_gamma(h, t, l2):
    """compute_brueckner_gamma(): Gamma, V, Z, and the densities of form_goo() for the same lambda2"""
    u, lbar = 2 * t - tab(t), 0.5 * l2 + tab(l2)
    rho_oo = es("mnef,mkef->nk", l2, t)  # T53
    rho_vv = es("mnef,mnec->fc", l2, t)  # T54, summed over pairs
    V, Z = es("ikac,kjcb->ijab", l2, u), es("ikac,jkcb->ijab", lbar, t)
    W, X = es("imac,mjcb->ijab", u, V), es("miac,mjcb->ijab", t, Z)
    gamma = 2 * u + W - 0.5 * tab(W) + tab(X) + es("mnef,ijef,mnab->ijab", l2, t, t)
    gamma = gamma - es("mj,imab->ijab", rho_oo, u) - es("mi,mjab->ijab", rho_oo, u)
    gamma = gamma - es("ijae,eb->ijab", u, rho_vv) - es("ea,ijeb->ijab", rho_vv, u)
    return gamma, V, Z, rho_oo, rho_vv


def dlpno_brueckner_terms(h, t, l1, l2):
    """The orbital response in the Lambda1 residual (T1 = 0): what compute_L_ia() adds for Brueckner orbitals.

    The terms with lambda1 are only valid if t satisfies the T2 equations, see add_brueckner_delta_imae().
    """
    u, f, one_o, one_v = 2 * t - tab(t), h.fov, np.eye(h.no), np.eye(h.nv)
    alpha = es("klab,ijab->ijkl", t, l2)  # T81
    M_kace = 2 * es("kcae->kace", h.K_ivvv) - h.K_ivvv  # T61
    M_mkic = 2 * h.K_mibj - h.J_ijmb  # T62
    J_kmic, J_kaec = h.J_ijmb, h.K_ivvv  # T63, T64
    F_knia = 2 * h.J_ijmb - es("nkia->knia", h.K_mibj)  # T66

    # ---- add_brueckner_delta_imae ----
    M = u - 0.5 * dlpno_brueckner_gamma(h, t, 2 * h.L)[0]
    A = 2 * h.K - h.J_ikac + es("lm,de->lmde", one_o, h.fvv) - es("lm,de->lmde", h.foo, one_v)
    M = M - es("ilad,lmde->imae", u, A)

    # ---- compute_L_ia ----
    gamma, V, Z, rho_oo, rho_vv = dlpno_brueckner_gamma(h, t, l2)
    V, Z = 0.5 * (V + gamma), Z - 0.5 * gamma
    exchange = es("Qic,cf,Qfa->ia", h.Bov, rho_vv, h.Bvv)
    return {
        "V, Z, Gamma (mi|ne)": es("mnie,nmea->ia", J_kmic, Z) - es("mnie,nmea->ia", M_mkic, V),
        "V, Z, Gamma (me|fa)": es("maef,mief->ia", M_kace, V) - es("maef,mief->ia", J_kaec, Z),
        "f": 2 * f - es("ie,ea->ia", f, rho_vv) - es("mi,ma->ia", rho_oo, f),
        "alpha": es("mnil,nmla->ia", alpha, h.K_mibj),
        "T68a, transposed": 2 * es("Qia,Qfc,fc->ia", h.Bov, h.Bvv, rho_vv) - exchange,
        "K_lambda": -es("Qie,mnef,Qfg,mnag->ia", h.Bov, l2, h.Bvv, t),
        "T68b, transposed": -es("mn,mnia->ia", rho_oo, F_knia),
        "delta": es("imae,me->ia", M, l1),
    }


# ======================================================================================================================
#  Canonical equations for T1 = 0. <pq|rs> integrals are written with the names of the DPD files they are read from.
# ======================================================================================================================


def canonical_lambda(h, T, L1, L2, parts=False):
    """Return the right-hand sides of L2_build() and L1_build(), and M_ia of brueckner_L1().

    With parts=True, the first two are dictionaries of the individual contributions.
    """
    A = h.oooo.transpose(0, 2, 1, 3)  # A <ij|kl>
    D = h.K  # D <ij|ab>
    C = es("ijab->iajb", h.oovv)  # C <ia|jb>
    Ei = es("ikja->ijka", h.ooov)  # E <ij|ka>
    Fi = es("ibac->iabc", h.ovvv)  # F <ia|bc>
    Fa = Fi.transpose(1, 0, 3, 2)  # <ai|bc>
    fov, foo, fvv = h.fov, h.foo, h.fvv
    Tt, Lt = 2 * T - tab(T), 2 * L2 - tab(L2)

    def vvvv(x):
        """x_ij^ef <ab|ef>"""
        return ladder(h.Bvv, x)

    # ---- cchbar ----
    FME = fov
    FAE = fvv - es("mnfa,mnfe->ae", T, 2 * D - tab(D))
    FMI = foo + es("mnef,inef->mi", 2 * D - tab(D), T)
    Wmnij = A + es("mnef,ijef->mnij", D, T)
    WMbEj = (
        es("mjeb->mejb", D) + es("mnef,jnbf->mejb", 2 * D - tab(D), T) - es("mnef,njbf->mejb", D, T)
    )  # stored as (ME,jb)
    WMbeJ = -es("mbje->mejb", C) + es("mnfe,jnfb->mejb", D, T)
    Wabei = (
        Fa
        - es("me,miab->eiab", FME, T)
        + es("mnie,nmab->eiab", Ei, T)
        + es("mifb,mafe->eiab", Tt, Fi)
        - es("imbf,mfea->eiab", T, Fi)
        - es("imfa,mfeb->eiab", T, Fi)
    )
    Wmbij = (
        es("ijmb->mbij", Ei)
        + es("me,ijeb->mbij", FME, T)
        + es("mbef,ijef->mbij", Fi, T)
        + es("mnie,jnbe->mbij", 2 * Ei - Ei.transpose(1, 0, 2, 3), T)
        - es("mnie,njbe->mbij", Ei, T)
        - es("nmje,ineb->mbij", Ei, T)
    )

    # ---- G_build ----
    GMI = es("mjab,ijab->mi", T, Lt)
    GAE = -es("ijab,ijeb->ae", Lt, T)

    # ---- L2_build ----
    z = es("mejb,jkcb->mekc", WMbeJ, L2)
    z = 0.5 * es("mejb,jkbc->mekc", 2 * WMbEj + WMbeJ, Lt) + 0.5 * z + z.transpose(0, 3, 2, 1)
    x = {
        "DL2": D,
        "WijmnL2": es("ijmn,mnab->ijab", Wmnij, L2),
        "WefabL2": vvvv(L2) + es("ijef,mnef,mnab->ijab", L2, T, D),
        "WejabL2": pij(es("ie,ejab->ijab", L1, Fa)),
        "WijmbL2": -pij(es("ijmb,ma->ijab", Ei, L1)),
        "GaeL2": pij(es("ijae,be->ijab", D, GAE)),
        "GmiL2": -pij(es("mi,mjab->ijab", GMI, D)),
        "FaeL2": pij(es("ijae,eb->ijab", L2, FAE)),
        "FmiL2": -pij(es("im,mjab->ijab", FMI, L2)),
        "WmbejL2": pij(z.transpose(0, 2, 1, 3)),
        "L1FL2": pij(es("ia,jb->ijab", L1, FME)),
    }

    # ---- L1_build ----
    y = {
        "Fme": FME,
        "Lie*Fea": es("ie,ea->ia", L1, FAE),
        "Lma*Fim": -es("im,ma->ia", FMI, L1),
        "Lme*Wieam": es("iame,me->ia", 2 * WMbEj + WMbeJ, L1),
        "Limef*Wefam": es("imef,amef->ia", Lt, Wabei),
        "Lmnae*Wiemn": -es("ibmn,mnab->ia", Wmbij, Lt),
        "Gef*Weifa": -es("ef,eifa->ia", GAE, 2 * Fa - tab(Fa)),
        "Gmn*Wmina": -es("mn,mina->ia", GMI, 2 * Ei - Ei.transpose(1, 0, 2, 3)),
    }

    # ---- brueckner_hbar_extra ----
    tIAjb, tIbjA = T.transpose(0, 2, 1, 3), es("ijba->iajb", T)
    LIAjb, LIbjA = L2.transpose(0, 2, 1, 3), es("ijba->iajb", L2)
    P = D + es("ijmn,mnab->ijab", A, T) + vvvv(T)
    Kx = es("imae->iame", 2 * P - tab(P))
    Kx = Kx + es("ianf,menf->iame", 2 * es("inaf->ianf", D) - C, 2 * tIAjb - tIbjA)
    H = es("ienf,manf->iema", 2 * tIAjb - tIbjA, es("mnaf->manf", D)) + es("ienf,manf->iema", 2 * tIbjA - tIAjb, C)
    Kx = Kx - es("iema->iame", H + H.transpose(2, 3, 0, 1))

    # ---- brueckner_L1 ----
    M = fov - es("im,ma->ia", GMI, fov) + es("ie,ea->ia", fov, GAE) + es("iame,me->ia", Kx, L1)
    DIA = es("iame,me->ia", 2 * tIAjb - tIbjA, L1)
    M = M + es("ie,ea->ia", DIA, fvv) - es("im,ma->ia", foo, DIA)
    V = es("iakc,jbkc->iajb", 2 * tIAjb - tIbjA, 2 * LIAjb - LIbjA)
    Y = es("iakc,jbkc->ijab", es("iakc,jbkc->iajb", tIbjA, LIbjA), tIbjA)
    Dd = T + es("ijef,mnef,mnab->ijab", T, L2, T)
    Dd = Dd + pij(es("ijae,eb->ijab", T, GAE) - es("im,mjab->ijab", GMI, T))
    Dd = Dd + 0.5 * es("iakc,jbkc->ijab", V, 2 * tIAjb - tIbjA) + 0.5 * Y + tab(Y)
    Q = 2 * Dd - tab(Dd) + V.transpose(0, 2, 1, 3)
    S = es("iakc,jbkc->ijab", tIAjb, 2 * LIAjb - LIbjA) + es("iakc,jbkc->ijab", tIbjA, 2 * LIbjA - LIAjb)
    M = M + es("imfe,mfea->ia", Q, Fi) - es("imef,mfae->ia", S, Fi)
    M = M - 2 * es("gf,ifag->ia", GAE, Fi) + es("gf,ifga->ia", GAE, Fi)
    M = M - es("igef,mnef,mnag->ia", Fi, Lt, T)
    M = M + es("imef,klef,lkma->ia", T, Lt, Ei)  # <am|kl> = <lk|ma>
    M = M - es("mnae,mnie->ia", Q, Ei) + es("mnae,mine->ia", S, Ei)
    GIM = es("ijab,mjab->im", Lt, T)
    M = M - es("mk,mika->ia", GIM, 2 * Ei - Ei.transpose(1, 0, 2, 3))
    return (x, y, M) if parts else (sum(x.values()), sum(y.values()), M)


# Which contributions correspond to each other
LAMBDA2_MAP = {
    "DL2": "L",
    "WijmnL2": "T87",
    "WefabL2": "T86a T86b",
    "FaeL2 GaeL2": "T90",
    "FmiL2 GmiL2": "T91",
    "WmbejL2": "T88a T88b T89a T89b",
    "WejabL2": "T73",
    "WijmbL2": "T74",
    "L1FL2": "T75",
}
LAMBDA1_MAP = {
    "Fme": "F",
    "Lie*Fea": "T58c",
    "Lma*Fim": "T58b",
    "Lme*Wieam": "T58a",
    "Limef*Wefam": "T67a T70 T71",
    "Lmnae*Wiemn": "T67b T69 T72",
    "Gef*Weifa": "T68a",
    "Gmn*Wmina": "T68b",
}


# ======================================================================================================================
#  Asymmetric triples energy
# ======================================================================================================================


def _long_permutation(w):
    """P_L of Jiang et al.: X_ijk^abc + X_ikj^acb + X_jik^bac + X_jki^bca + X_kij^cab + X_kji^cba"""
    out = w.copy()
    for spec in ("ikjacb", "jikbac", "jkibca", "kijcab", "kjicba"):
        out += np.einsum(spec + "->ijkabc", w)
    return out


def triples_moments(h, T, L1, L2, fov_l2=True):
    """W_ijk^abc (connected, from T2) and the left moment built from Lambda in the cclambda convention"""

    def w(t):
        return _long_permutation(es("iabd,kjcd->ijkabc", h.ovvv, t) - es("jlkc,ilab->ijkabc", h.ooov, t))

    x = es("ia,jbkc->ijkabc", L1, h.ovov)
    if fov_l2:
        x = x + es("ia,jkbc->ijkabc", h.fov, L2)
    left = w(L2) + x + np.einsum("jikbac->ijkabc", x) + np.einsum("kijcab->ijkabc", x)
    return w(T), left


def triples_denominator(h):
    eo, ev = np.diag(h.foo), np.diag(h.fvv)
    d = eo[:, None, None] + eo[None, :, None] + eo[None, None, :]
    e = ev[:, None, None] + ev[None, :, None] + ev[None, None, :]
    return d[:, :, :, None, None, None] - e[None, None, None]


def e_triples_canonical(W, left, den):
    """EaT_RHF(): unrestricted sum over ijk"""
    w = 4 * W + np.einsum("ijkbca->ijkabc", W) + np.einsum("ijkcab->ijkabc", W)
    return np.sum(w * (left - np.einsum("ijkcba->ijkabc", left)) / den) / 3


def e_triples_dlpno(W, left, den):
    """DLPNOCCSD_T::compute_lccsd_t0(): sum over i <= j <= k with prefactors"""
    T3, no, e = W / den, W.shape[0], 0.0
    for i, j, k in itertools.combinations_with_replacement(range(no), 3):
        pre = 1 / 6 if i == j == k else 1 / 2 if (i == j or j == k) else 1.0
        x = left[i, j, k]
        y = 8 * x - 4 * x.transpose(2, 1, 0) - 4 * x.transpose(0, 2, 1) - 4 * x.transpose(1, 0, 2)
        e += pre * np.sum(T3[i, j, k] * (y + 2 * x.transpose(1, 2, 0) + 2 * x.transpose(2, 0, 1)))
    return e


# ======================================================================================================================
#  Reference: operators in the space of all Ms = 0 determinants
# ======================================================================================================================


class DeterminantSpace:
    def __init__(self, F, B, no):
        n = F.shape[0]
        self.no, self.nv = no, n - no
        strings = list(itertools.combinations(range(n), no))
        index = {s: i for i, s in enumerate(strings)}
        ns = len(strings)
        unit = np.eye(ns)

        def one_spin(p, q):
            m = np.zeros((ns, ns))
            for s in strings:
                if q in s and (p == q or p not in s):
                    rest = [x for x in s if x != q]
                    sign = (-1) ** (s.index(q) + sum(x < p for x in rest))
                    m[index[tuple(sorted(rest + [p]))], index[s]] = sign
            return m

        self.E = [
            [np.kron(g, unit) + np.kron(unit, g) for g in (one_spin(p, q) for q in range(n))] for p in range(n)
        ]
        eri = es("Qpq,Qrs->pqrs", B, B)
        bare = F - 2 * es("pqkk->pq", eri[:, :, :no, :no]) + es("pkqk->pq", eri[:, :no, :, :no])
        bare = bare - 0.5 * es("prrq->pq", eri)
        N = ns * ns
        self.H, FN, self.Fov = np.zeros((N, N)), np.zeros((N, N)), np.zeros((N, N))
        for p in range(n):
            for q in range(n):
                two = sum(eri[p, q, r, s] * self.E[r][s] for r in range(n) for s in range(n))
                self.H += bare[p, q] * self.E[p][q] + 0.5 * self.E[p][q] @ two
                FN += F[p, q] * self.E[p][q]
                if (p < no) != (q < no):
                    self.Fov += F[p, q] * self.E[p][q]
        self.ref = np.zeros(N)
        self.ref[0] = 1.0
        self.W = self.H - self.H[0, 0] * np.eye(N) - (FN - 2 * np.trace(F[:no, :no]) * np.eye(N))
        occ, eps = set(range(no)), np.diag(F)
        level = [len(set(s) - occ) for s in strings]
        gap = [np.sum(eps[:no]) - np.sum(eps[list(s)]) for s in strings]
        self.level = np.add.outer(level, level).ravel()
        self.gap = np.add.outer(gap, gap).ravel()

    def excitation(self, x1, x2):
        """sum x_i^a E_ai + 1/2 sum x_ij^ab E_ai E_bj"""
        no, nv, E = self.no, self.nv, self.E
        X = np.zeros_like(self.H)
        for i in range(no):
            for a in range(nv):
                inner = sum(x2[i, j, a, b] * E[no + b][j] for j in range(no) for b in range(nv))
                X += x1[i, a] * E[no + a][i] + 0.5 * E[no + a][i] @ inner
        return X

    def exp(self, X):
        out = term = np.eye(len(X))
        for k in range(1, 2 * self.no + 1):
            term = term @ X / k
            out = out + term
        return out

    def ccsd(self, t1, t2):
        """E_CCSD - E_ref, <0|E_ia Hbar|0>/2 and <0|E_ia E_jb Hbar|0>"""
        no, nv, E = self.no, self.nv, self.E
        T = self.excitation(t1, t2)
        v = self.exp(-T) @ (self.H @ (self.exp(T) @ self.ref))
        r1 = np.array([[0.5 * E[no + a][i][:, 0] @ v for a in range(nv)] for i in range(no)])
        r2 = np.zeros((no, no, nv, nv))
        for i, j, a, b in np.ndindex(*r2.shape):
            r2[i, j, a, b] = (E[no + a][i] @ E[no + b][j][:, 0]) @ v
        return v[0] - self.H[0, 0], r1, r2

    def stationarity(self, t1, t2, L1, L2):
        """<0|(1+L) e^-T [H,X] e^T|0> for X = E_ai and E_ai E_bj, and <0|(1+L) e^-T [E_ia,H] e^T|0>"""
        no, nv, E = self.no, self.nv, self.E
        T = self.excitation(t1, t2)
        ket = self.exp(T) @ self.ref
        Hket = self.H @ ket
        bra = self.exp(-T).T @ (self.ref + self.excitation(L1, L2)[:, 0])
        braH = bra @ self.H
        d1, k1, d2 = np.zeros((no, nv)), np.zeros((no, nv)), np.zeros((no, no, nv, nv))
        for i, a in np.ndindex(no, nv):
            up, down = E[no + a][i], E[i][no + a]
            d1[i, a] = braH @ (up @ ket) - bra @ (up @ Hket)
            k1[i, a] = bra @ (down @ Hket) - braH @ (down @ ket)
            for j, b in np.ndindex(no, nv):
                d2[i, j, a, b] = braH @ (up @ (E[no + b][j] @ ket)) - bra @ (up @ (E[no + b][j] @ Hket))
        return d1, d2, k1

    def e_triples(self, t2, L1, L2):
        """<0|(L1+L2)(F_ov+W)|T> <T|[W,T2]|0> / D_T, summed over triply excited determinants"""
        T = self.excitation(np.zeros_like(L1), t2)
        s = self.level == 3
        bra = self.excitation(L1, L2)[:, 0] @ (self.Fov + self.W)
        ket = self.W @ T[:, 0] - T @ self.W[:, 0]
        return np.sum(bra[s] * ket[s] / self.gap[s])


# ======================================================================================================================
#  Brueckner CCD, the three Lambda variants, and the derivative test
# ======================================================================================================================


def fock(h1, B, no):
    return h1 + 2 * es("Qpq,Q->pq", B, es("Qkk->Q", B[:, :no, :no])) - es("Qpk,Qkq->pq", B[:, :, :no], B[:, :no, :])


def expm(K):
    w, V = np.linalg.eigh(1j * K)
    return (V * np.exp(-1j * w) @ V.conj().T).real


def denominators(h):
    e1 = np.diag(h.fvv)[None, :] - np.diag(h.foo)[:, None]
    return e1, e1[:, None, :, None] + e1[None, :, None, :]


class DIIS:
    def __init__(self, size=8):
        self.size, self.x, self.r = size, [], []

    def __call__(self, x, r):
        self.x, self.r = (self.x + [x])[-self.size :], (self.r + [r])[-self.size :]
        n = len(self.x)
        if n < 2:
            return x
        G = np.array([[a @ b for b in self.r] for a in self.r])
        G = np.block([[G / np.abs(G).max(), -np.ones((n, 1))], [-np.ones((1, n)), np.zeros((1, 1))]])
        c = np.linalg.lstsq(G, np.r_[np.zeros(n), -1.0], rcond=None)[0][:n]
        return sum(ci * xi for ci, xi in zip(c, self.x))


LAMBDA_VARIANTS = ("lambda2-only", "ccsd-lambda1", "orbital-lambda1")


def solve_lambda(h, t2, variant, tol=1e-10, maxiter=200):
    """Solve for lambda (DLPNO convention) at T1 = 0.

    lambda2-only     lambda1 = 0
    ccsd-lambda1     lambda1 from the residual of DLPNOCCSD::compute_L_ia()
    orbital-lambda1  the same plus 2 M_ia of brueckner_L1(), i.e. stationarity w.r.t. orbital rotations. The canonical
                     code is used here so that this solver is independent of the DLPNO implementation.
    """
    assert variant in LAMBDA_VARIANTS
    zero = np.zeros((h.no, h.nv))
    m, (e1, e2) = dlpno_intermediates(h, zero, t2), denominators(h)
    l1, l2 = zero, 2 * (2 * t2 - tab(t2))
    diis = DIIS()
    for _ in range(maxiter):
        r1, r2 = dlpno_lambda(h, zero, t2, l1, l2, m)
        if variant == "lambda2-only":
            r1 = zero
        elif variant == "orbital-lambda1":
            r1 = r1 + 2 * canonical_lambda(h, t2, *l_to_canonical(l1, l2))[2]
        if max(np.abs(r1).max(), np.abs(r2).max()) < tol:
            return l1, l2
        x = diis(np.r_[(l1 - r1 / e1).ravel(), (l2 - r2 / e2).ravel()], np.r_[r1.ravel(), r2.ravel()])
        l1, l2 = x[: zero.size].reshape(zero.shape), x[zero.size :].reshape(t2.shape)
    raise RuntimeError(f"Lambda equations ({variant}) did not converge")


def solve_bccd(h_of_U, n, no, U=None, t2=None, tol=1e-10, maxiter=60):
    """Brueckner orbitals by repeated exp(T1) rotations. h_of_U(U) returns the reference energy and Hamiltonian in
    the orbitals U. Both blocks of the Fock matrix are diagonal at the end."""
    U = np.eye(n) if U is None else U
    for macro in range(maxiter):
        # semicanonical orbitals
        eref, h = h_of_U(U)
        X = np.zeros((n, n))
        X[:no, :no], X[no:, no:] = np.linalg.eigh(h.foo)[1], np.linalg.eigh(h.fvv)[1]
        if t2 is not None:
            t2 = es("ijab,ik,jl,ac,bd->klcd", t2, X[:no, :no], X[:no, :no], X[no:, no:], X[no:, no:])
        U = U @ X
        eref, h = h_of_U(U)
        e1, e2 = denominators(h)
        t1, t2 = np.zeros((no, n - no)), (-h.K / e2 if t2 is None else t2)
        # Is T1 = 0 a solution already?
        ecorr, r1, r2 = dlpno_ccsd(h, t1, t2)
        if max(np.abs(r1).max(), np.abs(r2).max()) < tol:
            return eref + ecorr, h, U, t2
        diis = DIIS()
        for _ in range(100):
            _, r1, r2 = dlpno_ccsd(h, t1, t2)
            # no need to converge the amplitudes much further than the orbitals
            if max(np.abs(r1).max(), np.abs(r2).max()) < max(0.1 * tol, 0.03 * np.abs(t1).max()):
                break
            x = diis(np.r_[(t1 - r1 / e1).ravel(), (t2 - r2 / e2).ravel()], np.r_[r1.ravel(), r2.ravel()])
            t1, t2 = x[: t1.size].reshape(t1.shape), x[t1.size :].reshape(t2.shape)
        K = np.zeros((n, n))
        K[no:, :no], K[:no, no:] = t1.T, -t1
        U = U @ expm(K)
    raise RuntimeError("Brueckner orbitals did not converge")


def lagrangian_derivative(h, t2, l1, l2, x):
    """dE_BCCD/d(field) from the Lagrangian, for a one-electron perturbation x in the Brueckner basis"""
    zero = np.zeros((h.no, h.nv))
    e1, a1, a2 = dlpno_ccsd(Hamiltonian(h.F + x, h.B, h.no), zero, t2)  # linear in x
    e0, b1, b2 = dlpno_ccsd(h, zero, t2)
    return 2 * np.trace(x[: h.no, : h.no]) + e1 - e0 + np.sum(l1 * (a1 - b1)) + 0.5 * np.sum(l2 * (a2 - b2))


class Model:
    """A small random Hamiltonian in which BCCD converges, with a random one-electron perturbation"""

    def __init__(self, seed, no, nv, nq=12):
        rng = np.random.default_rng(seed)
        self.no, self.n = no, no + nv
        B = rng.normal(size=(nq, self.n, self.n)) * 0.06
        self.B = B + B.transpose(0, 2, 1)
        mix = rng.normal(size=(self.n, self.n)) * 0.08
        levels = np.r_[np.sort(rng.uniform(-2.0, -1.1, no)), np.sort(rng.uniform(0.1, 1.2, nv))]
        self.h1 = np.diag(levels) + mix + mix.T - fock(np.zeros((self.n, self.n)), self.B, no)
        x = rng.normal(size=(self.n, self.n)) * 0.5
        self.x = x + x.T

    def bccd(self, step=0.0, U=None, t2=None):
        def h_of_U(U):
            b, h1 = es("Qpq,pr,qs->Qrs", self.B, U, U), U.T @ (self.h1 + step * self.x) @ U
            f = fock(h1, b, self.no)
            return np.trace((h1 + f)[: self.no, : self.no]), Hamiltonian(f, b, self.no)

        return solve_bccd(h_of_U, self.n, self.no, U, t2, tol=3e-13)


# ======================================================================================================================


def main():
    failures = []

    def report(text, value, limit, expect_large=False):
        ok = value > limit if expect_large else value < limit
        failures.extend([] if ok else [text])
        print(f"  {text:<83s} {value:9.1e}  {'ok' if ok else 'FAILED'}")

    def dev(a, b):
        return float(np.abs(np.asarray(a) - np.asarray(b)).max())

    rng = np.random.default_rng(2026)
    no, nv, nq = 3, 3, 14
    n = no + nv
    B = rng.normal(size=(nq, n, n)) * 0.18
    B = B + B.transpose(0, 2, 1)
    F = np.diag(np.r_[np.sort(rng.uniform(-2.2, -1.0, no)), np.sort(rng.uniform(0.6, 2.2, nv))])
    F[:no, no:] = rng.normal(size=(no, nv)) * 0.1
    F[no:, :no] = F[:no, no:].T
    h, space = Hamiltonian(F, B, no), DeterminantSpace(F, B, no)
    L1, L2 = rng.normal(size=(no, nv)) * 0.15, pij(rng.normal(size=(no, no, nv, nv))) * 0.08
    T2, zero = pij(rng.normal(size=(no, no, nv, nv))) * 0.08, np.zeros((no, nv))
    l1, l2 = l_to_dlpno(L1, L2)

    print("Largest deviation from determinant-space operator algebra (random T, Lambda and Hamiltonian, f_ov != 0)\n")
    for label, T1 in (("T1 != 0", rng.normal(size=(no, nv)) * 0.15), ("T1 = 0", zero)):
        e, r1, r2 = dlpno_ccsd(h, T1, T2)
        e_ref, r1_ref, r2_ref = space.ccsd(T1, T2)
        report(f"DLPNO  CCSD energy and residuals, {label}", max(dev(e, e_ref), dev(r1, r1_ref), dev(4 * r2 - 2 * tab(r2), r2_ref)), 1e-11)
        d1, d2, k1 = space.stationarity(T1, T2, L1, L2)
        s1, s2 = dlpno_lambda(h, T1, T2, l1, l2)
        report(f"DLPNO  Lambda2 residual, {label}", dev(s2, d2), 1e-11)
        report(f"DLPNO  Lambda1 residual, CCSD part (compute_L_ia) vs. <[H,E_ai]>, {label}", dev(s1, d1), 1e-11)
    x, y, M = canonical_lambda(h, T2, L1, L2)
    report("canon. Lambda2 (L2_build)", dev(2 * (2 * x - tab(x)), d2), 1e-11)
    report("canon. Lambda1, CCSD part (L1_build) vs. <[H,E_ai]>", dev(2 * y, d1), 1e-11)
    report("canon. Lambda1, orbital response (brueckner_L1) vs. <[E_ia,H]>", dev(2 * M, k1), 1e-11)
    report("DLPNO vs. canon. Lambda2 residual", dev(s2, 2 * (2 * x - tab(x))), 1e-11)
    report("DLPNO vs. canon. Lambda1 residual, CCSD part", dev(s1, 2 * y), 1e-11)
    # add_brueckner_delta_imae() makes use of the T2 equations, so this part needs a converged BCCD solution
    _, hb, _, t2 = Model(3, no, nv).bccd()
    response = dlpno_brueckner_terms(hb, t2, l1, l2)
    k1 = DeterminantSpace(hb.F, hb.B, no).stationarity(zero, t2, L1, L2)[2]
    report("DLPNO  Lambda1 residual, orbital response vs. <[E_ia,H]>, converged T2", dev(sum(response.values()), k1), 1e-11)
    report("       smallest of its eight groups of terms", min(np.abs(r).max() for r in response.values()), 1e-6, True)
    M = canonical_lambda(hb, t2, L1, L2)[2]
    report("DLPNO vs. canon. Lambda1 residual, orbital response, converged T2", dev(sum(response.values()), 2 * M), 1e-11)
    s1, s2 = dlpno_lambda(h, zero, T2, l1, l2, parts=True)
    x, y, _ = canonical_lambda(h, T2, L1, L2, parts=True)
    for name, mapping, dlpno, canon, convert in (
        ("Lambda2", LAMBDA2_MAP, s2, x, lambda p: 2 * (2 * p - tab(p))),
        ("Lambda1", LAMBDA1_MAP, s1, y, lambda p: 2 * p),
    ):
        assert sorted(" ".join(mapping).split()) == sorted(canon) and sorted(" ".join(mapping.values()).split()) == sorted(dlpno)
        worst = max(
            dev(sum(dlpno[k] for k in b.split()), convert(sum(canon[k] for k in a.split()))) for a, b in mapping.items()
        )
        report(f"DLPNO vs. canon. {name}, largest deviation of any of {len(mapping)} groups of terms", worst, 1e-11)
    den = triples_denominator(h)
    for label, a in (("Lambda1 and Lambda2", L1), ("Lambda2 only", zero)):
        W, left = triples_moments(h, T2, a, L2)
        e_ref = space.e_triples(T2, a, L2)
        report(f"canon. E(T)_Lambda (EaT_RHF), {label}", dev(e_triples_canonical(W, left, den), e_ref), 1e-11)
        W, left = triples_moments(h, T2, *l_to_canonical(*l_to_dlpno(a, L2)))
        report(f"DLPNO  E(T)_Lambda (compute_lccsd_t0), {label}", dev(e_triples_dlpno(W, left, den), e_ref), 1e-11)

    print("\nWhich Lambda1 is the Lagrange multiplier of BCCD? d(E_BCCD)/dx for a random one-electron perturbation x\n")
    for seed in (5, 21):
        model = Model(seed, 3, 4)
        _, h, U, t2 = model.bccd()
        d = 1e-3
        e = {k: model.bccd(k * d, U, t2)[0] for k in (-2, -1, 1, 2)}
        numerical = (8 * (e[1] - e[-1]) - (e[2] - e[-2])) / (12 * d)
        for variant in LAMBDA_VARIANTS:
            lam = solve_lambda(h, t2, variant, tol=1e-12)
            err = abs(lagrangian_derivative(h, t2, *lam, U.T @ model.x @ U) - numerical)
            W, left = triples_moments(h, t2, *l_to_canonical(*lam))
            et = e_triples_canonical(W, left, triples_denominator(h))
            text = f"model {seed:2d}, {variant:<16s} E(T)_L = {et:.9f}   error of dE/dx"
            report(text, err, 1e-8 if variant == "orbital-lambda1" else 1e-5, variant != "orbital-lambda1")

    print("\n" + (f"{len(failures)} check(s) FAILED" if failures else "All checks as documented"))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
