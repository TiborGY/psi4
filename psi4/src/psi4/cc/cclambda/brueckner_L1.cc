/*
 * @BEGIN LICENSE
 *
 * Psi4: an open-source quantum chemistry software package
 *
 * Copyright (c) 2007-2026 The Psi4 Developers.
 *
 * The copyrights for code used from other parties are included in
 * the corresponding files.
 *
 * This file is part of Psi4.
 *
 * Psi4 is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, version 3.
 *
 * Psi4 is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License along
 * with Psi4; if not, write to the Free Software Foundation, Inc.,
 * 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
 *
 * @END LICENSE
 */

/*! \file
    \ingroup CCLAMBDA
    \brief Orbital-response contributions to the Lambda1 equations of closed-shell Brueckner CCD
*/

/*
** In Brueckner CCD, the orbital rotation (kappa) replaces T1 as a wave function parameter.  The stationarity
** condition that determines Lambda1 is therefore
**
**   <0| (1+L) e^(-T2) ( [H, a+i] + [i+a, H] ) e^(T2) |0> = 0.
**
** The first commutator gives the ordinary CCSD Lambda1 equation, which L1_build() evaluates.  This file adds the
** second.  The Lambda2 equations are the same as in CCSD.  See Eqs. 3-66 and 3-70 of A. G. Taube, Ph.D. dissertation,
** University of Florida (2008).  NB: The expanded form in Appendix C (Eq. C-1) of that work is incomplete as printed,
** so the equations below were derived from Eq. 3-70a instead.
**
** With T1 = 0, the spin-adapted closed-shell expression for the second commutator is
**
**   M_ia = f_ia - G_im f_ma + f_ie G_ea
**        + [ Q_im^fe <mf|ea> - S_im^ef <mf|ae> ] - G_gf ( 2 <if|ag> - <if|ga> )
**        - Lt_mn^ef <ig|ef> T_mn^ag
**        - [ Q_mn^ae <mn|ie> - S_mn^ae <mi|ne> ] - G_mn ( 2 <in|am> - <in|ma> )
**        + T_im^ef Lt_kl^ef <am|kl>
**        + K_ia,me L_me + D_ie f_ea - f_im D_ma
**
** where Xt_ij^ab = 2 X_ij^ab - X_ij^ba for X = T, L and D, the G are the usual intermediates of G_build(), and
**
**   D_ia    = Tt_im^ae L_me
**   Q_ij^ab = Dt_ij^ab + V_ij^ab,          V_ij^ab = Tt_ik^ac Lt_jk^bc
**   S_ij^ab = T_ik^ac Lt_jk^bc + T_ik^ca Lt_jk^cb
**   D_ij^ab = T_ij^ab + T_ij^ef L_mn^ef T_mn^ab + P+(ia,jb) ( T_ij^ae G_eb - G_im T_mj^ab )
**           + 1/2 V_ik^ac Tt_jk^bc + 1/2 Y_ij^ab + Y_ij^ba,    Y_ij^ab = T_ik^ca L_kl^dc T_jl^db.
**
** D_ij^ab is the ijab block of the two-particle density.  K does not depend on Lambda and is built only once.
**
** No quantity larger than o^2 v^2 is written to disk.
*/

#include "psi4/libdpd/dpd.h"
#include "psi4/libqt/qt.h"

#include "MOInfo.h"
#include "Params.h"
#include "globals.h"

namespace psi {
namespace cclambda {

namespace {

/* Z(ia,jb) = alpha * sum_kc X(ia,kc) * Y(jb,kc) + beta * Z(ia,jb), all stored as (ov,ov) */
void ring(int Xfile, const char *Xlbl, int Yfile, const char *Ylbl, int Zfile, const char *Zlbl, double alpha,
          double beta) {
    dpdbuf4 X, Y, Z;

    global_dpd_->buf4_init(&X, Xfile, 0, 10, 10, 10, 10, 0, Xlbl);
    global_dpd_->buf4_init(&Y, Yfile, 0, 10, 10, 10, 10, 0, Ylbl);
    global_dpd_->buf4_init(&Z, Zfile, 0, 10, 10, 10, 10, 0, Zlbl);
    global_dpd_->contract444(&X, &Y, &Z, 0, 0, alpha, beta);
    global_dpd_->buf4_close(&Z);
    global_dpd_->buf4_close(&Y);
    global_dpd_->buf4_close(&X);
}

/* Out = a * X + b * Y, all stored as (ov,ov) */
void combine(int Xfile, const char *Xlbl, double a, int Yfile, const char *Ylbl, double b, int Zfile,
             const char *Zlbl) {
    dpdbuf4 X, Y, Z;

    global_dpd_->buf4_init(&X, Xfile, 0, 10, 10, 10, 10, 0, Xlbl);
    global_dpd_->buf4_scmcopy(&X, Zfile, Zlbl, a);
    global_dpd_->buf4_close(&X);
    global_dpd_->buf4_init(&Y, Yfile, 0, 10, 10, 10, 10, 0, Ylbl);
    global_dpd_->buf4_init(&Z, Zfile, 0, 10, 10, 10, 10, 0, Zlbl);
    global_dpd_->buf4_axpy(&Y, &Z, b);
    global_dpd_->buf4_close(&Z);
    global_dpd_->buf4_close(&Y);
}

/* The only contributions that need the F integrals in the (mf,ea) ordering:
**
**   M(i,a) += Q(im,fe) <mf|ea> - S(im,ef) <mf|ae>,  with Q and S both supplied as (mf,ie)
**   M(m,a) -= G(g,f) ( 2 <mf|ag> - <mf|ga> )
**
** The integrals are read one row at a time.
*/
void density_dot_F(dpdfile2 *M) {
    dpdbuf4 F, Q, S;
    dpdfile2 GAE;

    global_dpd_->file2_init(&GAE, PSIF_CC_LAMBDA, 0, 1, 1, "GAE");
    global_dpd_->file2_mat_init(&GAE);
    global_dpd_->file2_mat_rd(&GAE);
    global_dpd_->file2_mat_init(M);
    global_dpd_->file2_mat_rd(M);

    global_dpd_->buf4_init(&F, PSIF_CC_FINTS, 0, 10, 5, 10, 5, 0, "F <ia|bc>");
    global_dpd_->buf4_init(&Q, PSIF_CC_TMP0, 0, 10, 10, 10, 10, 0, "Q(mf,ie)");
    global_dpd_->buf4_init(&S, PSIF_CC_TMP0, 0, 10, 10, 10, 10, 0, "S(mf,ie)");

    for (int Gmf = 0; Gmf < moinfo.nirreps; Gmf++) {
        if (!F.params->rowtot[Gmf] || !F.params->coltot[Gmf]) continue;

        global_dpd_->buf4_mat_irrep_row_init(&F, Gmf);
        global_dpd_->buf4_mat_irrep_init(&Q, Gmf);
        global_dpd_->buf4_mat_irrep_rd(&Q, Gmf);
        global_dpd_->buf4_mat_irrep_init(&S, Gmf);
        global_dpd_->buf4_mat_irrep_rd(&S, Gmf);

        for (int mf = 0; mf < F.params->rowtot[Gmf]; mf++) {
            global_dpd_->buf4_mat_irrep_row_rd(&F, Gmf, mf);
            double *Fmf = F.matrix[Gmf][0];

            for (int Ge = 0; Ge < moinfo.nirreps; Ge++) {
                int Ga = Ge ^ Gmf;
                int Gi = Ga; /* M is totally symmetric */
                int ni = moinfo.occpi[Gi];
                int ne = moinfo.virtpi[Ge];
                int na = moinfo.virtpi[Ga];
                if (!ni || !ne || !na) continue;

                int ie = Q.col_offset[Gmf][Gi];
                C_DGEMM('n', 'n', ni, na, ne, 1.0, &Q.matrix[Gmf][mf][ie], ne, &Fmf[F.col_offset[Gmf][Ge]], na, 1.0,
                        M->matrix[Gi][0], na);
                C_DGEMM('n', 't', ni, na, ne, -1.0, &S.matrix[Gmf][mf][ie], ne, &Fmf[F.col_offset[Gmf][Ga]], ne, 1.0,
                        M->matrix[Gi][0], na);
            }

            /* G is totally symmetric, so f and g belong to the same irrep, and so do m and a */
            int m = F.params->roworb[Gmf][mf][0];
            int f = F.params->roworb[Gmf][mf][1];
            int Gm = F.params->psym[m];
            int Gf = F.params->qsym[f];
            m -= moinfo.occ_off[Gm];
            f -= moinfo.vir_off[Gf];
            int na = moinfo.virtpi[Gm];
            int ng = moinfo.virtpi[Gf];
            if (na) {
                C_DGEMV('n', na, ng, -2.0, &Fmf[F.col_offset[Gmf][Gm]], ng, &GAE.matrix[Gf][0][f], ng, 1.0,
                        M->matrix[Gm][m], 1);
                C_DGEMV('t', ng, na, 1.0, &Fmf[F.col_offset[Gmf][Gf]], na, &GAE.matrix[Gf][0][f], ng, 1.0,
                        M->matrix[Gm][m], 1);
            }
        }

        global_dpd_->buf4_mat_irrep_close(&S, Gmf);
        global_dpd_->buf4_mat_irrep_close(&Q, Gmf);
        global_dpd_->buf4_mat_irrep_row_close(&F, Gmf);
    }

    global_dpd_->buf4_close(&S);
    global_dpd_->buf4_close(&Q);
    global_dpd_->buf4_close(&F);

    global_dpd_->file2_mat_wrt(M);
    global_dpd_->file2_mat_close(M);
    global_dpd_->file2_mat_close(&GAE);
    global_dpd_->file2_close(&GAE);
}

}  // namespace

/* brueckner_hbar_extra(): Builds the Lambda-independent matrix K(ia,me), which collects all of the four-index terms
** that are linear in Lambda1:
**
**   K_ia,me = 2 P_im^ae - P_im^ea + ( 2 <in|af> - <ia|nf> ) Tt_nm^fe - H_ie,ma - H_ma,ie
**
**   P_ij^ab = <ij|ab> + T_ij^ef <ab|ef> + <mn|ij> T_mn^ab
**   H_ie,ma = Tt_in^ef <mn|af> + Tt_in^fe <ma|nf>
**
** The result is stored in CC_HBAR as "K(ia,me) (Brueckner)".
*/
void brueckner_hbar_extra() {
    dpdbuf4 A, B, D, T, P, Z, H, K;

    /* P(ij,ab) */
    global_dpd_->buf4_init(&D, PSIF_CC_DINTS, 0, 0, 5, 0, 5, 0, "D <ij|ab>");
    global_dpd_->buf4_copy(&D, PSIF_CC_TMP0, "P(ij,ab)");
    global_dpd_->buf4_close(&D);

    global_dpd_->buf4_init(&T, PSIF_CC_TAMPS, 0, 0, 5, 0, 5, 0, "tIjAb");

    global_dpd_->buf4_init(&P, PSIF_CC_TMP0, 0, 0, 5, 0, 5, 0, "P(ij,ab)");
    global_dpd_->buf4_init(&A, PSIF_CC_AINTS, 0, 0, 0, 0, 0, 0, "A <ij|kl>");
    global_dpd_->contract444(&A, &T, &P, 0, 1, 1.0, 1.0);
    global_dpd_->buf4_close(&A);
    global_dpd_->buf4_close(&P);

    global_dpd_->buf4_init(&B, PSIF_CC_BINTS, 0, 5, 5, 5, 5, 0, "B <ab|cd>");
    global_dpd_->buf4_init(&Z, PSIF_CC_TMP0, 0, 5, 0, 5, 0, 0, "Z(ab,ij)");
    global_dpd_->contract444(&B, &T, &Z, 0, 0, 1.0, 0.0);
    global_dpd_->buf4_close(&B);
    global_dpd_->buf4_sort_axpy(&Z, PSIF_CC_TMP0, rspq, 0, 5, "P(ij,ab)", 1.0);
    global_dpd_->buf4_close(&Z);

    global_dpd_->buf4_close(&T);

    /* K(ia,me) <-- 2 P(im,ae) - P(im,ea) */
    global_dpd_->buf4_init(&P, PSIF_CC_TMP0, 0, 0, 5, 0, 5, 0, "P(ij,ab)");
    global_dpd_->buf4_scmcopy(&P, PSIF_CC_TMP0, "2 P(ij,ab) - P(ij,ba)", 2.0);
    global_dpd_->buf4_sort_axpy(&P, PSIF_CC_TMP0, pqsr, 0, 5, "2 P(ij,ab) - P(ij,ba)", -1.0);
    global_dpd_->buf4_close(&P);
    global_dpd_->buf4_init(&P, PSIF_CC_TMP0, 0, 0, 5, 0, 5, 0, "2 P(ij,ab) - P(ij,ba)");
    global_dpd_->buf4_sort(&P, PSIF_CC_HBAR, prqs, 10, 10, "K(ia,me) (Brueckner)");
    global_dpd_->buf4_close(&P);

    /* K(ia,me) <-- [ 2 <in|af> - <ia|nf> ] * [ 2 T(nm,fe) - T(nm,ef) ] */
    combine(PSIF_CC_DINTS, "D <ij|ab> (ia,jb)", 2.0, PSIF_CC_CINTS, "C <ia|jb>", -1.0, PSIF_CC_TMP0,
            "2 D(ia,nf) - C(ia,nf)");
    ring(PSIF_CC_TMP0, "2 D(ia,nf) - C(ia,nf)", PSIF_CC_TAMPS, "2 tIAjb - tIBja", PSIF_CC_HBAR, "K(ia,me) (Brueckner)",
         1.0, 1.0);

    /* H(ie,ma) = [ 2 T(in,ef) - T(in,fe) ] <mn|af> + [ 2 T(in,fe) - T(in,ef) ] <ma|nf> */
    combine(PSIF_CC_TAMPS, "tIbjA", 2.0, PSIF_CC_TAMPS, "tIAjb", -1.0, PSIF_CC_TMP0, "2 tIBja - tIAjb");
    ring(PSIF_CC_TAMPS, "2 tIAjb - tIBja", PSIF_CC_DINTS, "D <ij|ab> (ia,jb)", PSIF_CC_TMP0, "H(ie,ma)", 1.0, 0.0);
    ring(PSIF_CC_TMP0, "2 tIBja - tIAjb", PSIF_CC_CINTS, "C <ia|jb>", PSIF_CC_TMP0, "H(ie,ma)", 1.0, 1.0);

    /* K(ia,me) <-- - H(ie,ma) - H(ma,ie) */
    global_dpd_->buf4_init(&H, PSIF_CC_TMP0, 0, 10, 10, 10, 10, 0, "H(ie,ma)");
    global_dpd_->buf4_copy(&H, PSIF_CC_TMP0, "H(ie,ma) + H(ma,ie)");
    global_dpd_->buf4_sort_axpy(&H, PSIF_CC_TMP0, rspq, 10, 10, "H(ie,ma) + H(ma,ie)", 1.0);
    global_dpd_->buf4_close(&H);
    global_dpd_->buf4_init(&H, PSIF_CC_TMP0, 0, 10, 10, 10, 10, 0, "H(ie,ma) + H(ma,ie)");
    global_dpd_->buf4_sort_axpy(&H, PSIF_CC_HBAR, psrq, 10, 10, "K(ia,me) (Brueckner)", -1.0);
    global_dpd_->buf4_close(&H);
}

/* brueckner_L1(): Adds M_ia (see the top of this file) to "New LIA".  This must be called after G_build() and
** sort_amps(), and before the residual is divided by the orbital energy denominators.
*/
void brueckner_L1() {
    dpdfile2 newLIA, LIA, DIA, fIA, fIJ, fAB, GMI, GIM, GAE;
    dpdbuf4 T, L, X, D, Z, Y, V, S, Q, E, F, K;

    timer_on("brueckner_L1");

    global_dpd_->file2_init(&newLIA, PSIF_CC_LAMBDA, 0, 0, 1, "New LIA");
    global_dpd_->file2_init(&GMI, PSIF_CC_LAMBDA, 0, 0, 0, "GMI");
    global_dpd_->file2_init(&GAE, PSIF_CC_LAMBDA, 0, 1, 1, "GAE");
    global_dpd_->file2_init(&fIA, PSIF_CC_OEI, 0, 0, 1, "fIA");

    /** Fock matrix contributions **/

    global_dpd_->file2_axpy(&fIA, &newLIA, 1.0, 0);
    global_dpd_->contract222(&GMI, &fIA, &newLIA, 0, 1, -1.0, 1.0);
    global_dpd_->contract222(&fIA, &GAE, &newLIA, 0, 1, 1.0, 1.0);
    global_dpd_->file2_close(&fIA);

    /** Lambda1 contributions **/

    global_dpd_->file2_init(&LIA, PSIF_CC_LAMBDA, 0, 0, 1, "LIA");

    global_dpd_->buf4_init(&K, PSIF_CC_HBAR, 0, 10, 10, 10, 10, 0, "K(ia,me) (Brueckner)");
    global_dpd_->contract422(&K, &LIA, &newLIA, 0, 0, 1.0, 1.0);
    global_dpd_->buf4_close(&K);

    global_dpd_->file2_init(&DIA, PSIF_CC_TMP0, 0, 0, 1, "DIA");
    global_dpd_->buf4_init(&T, PSIF_CC_TAMPS, 0, 10, 10, 10, 10, 0, "2 tIAjb - tIBja");
    global_dpd_->contract422(&T, &LIA, &DIA, 0, 0, 1.0, 0.0);
    global_dpd_->buf4_close(&T);
    global_dpd_->file2_init(&fAB, PSIF_CC_OEI, 0, 1, 1, "fAB");
    global_dpd_->contract222(&DIA, &fAB, &newLIA, 0, 1, 1.0, 1.0);
    global_dpd_->file2_close(&fAB);
    global_dpd_->file2_init(&fIJ, PSIF_CC_OEI, 0, 0, 0, "fIJ");
    global_dpd_->contract222(&fIJ, &DIA, &newLIA, 0, 1, -1.0, 1.0);
    global_dpd_->file2_close(&fIJ);
    global_dpd_->file2_close(&DIA);

    global_dpd_->file2_close(&LIA);

    /** Build D(ij,ab) **/

    global_dpd_->buf4_init(&T, PSIF_CC_TAMPS, 0, 0, 5, 0, 5, 0, "tIjAb");
    global_dpd_->buf4_copy(&T, PSIF_CC_TMP0, "D(ij,ab)");

    /* D(ij,ab) <-- T(ij,ef) L(mn,ef) T(mn,ab) */
    global_dpd_->buf4_init(&X, PSIF_CC_TMP0, 0, 0, 0, 0, 0, 0, "X(ij,mn)");
    global_dpd_->buf4_init(&L, PSIF_CC_LAMBDA, 0, 0, 5, 0, 5, 0, "LIjAb");
    global_dpd_->contract444(&T, &L, &X, 0, 0, 1.0, 0.0);
    global_dpd_->buf4_close(&L);
    global_dpd_->buf4_init(&D, PSIF_CC_TMP0, 0, 0, 5, 0, 5, 0, "D(ij,ab)");
    global_dpd_->contract444(&X, &T, &D, 0, 1, 1.0, 1.0);
    global_dpd_->buf4_close(&D);
    global_dpd_->buf4_close(&X);

    /* D(ij,ab) <-- P+(ia,jb) [ T(ij,ae) G(e,b) - G(i,m) T(mj,ab) ] */
    global_dpd_->buf4_init(&Z, PSIF_CC_TMP0, 0, 0, 5, 0, 5, 0, "Z(ij,ab)");
    global_dpd_->contract424(&T, &GAE, &Z, 3, 0, 0, 1.0, 0.0);
    global_dpd_->contract244(&GMI, &T, &Z, 1, 0, 0, -1.0, 1.0);
    global_dpd_->buf4_init(&D, PSIF_CC_TMP0, 0, 0, 5, 0, 5, 0, "D(ij,ab)");
    global_dpd_->buf4_axpy(&Z, &D, 1.0);
    global_dpd_->buf4_close(&D);
    global_dpd_->buf4_sort_axpy(&Z, PSIF_CC_TMP0, qpsr, 0, 5, "D(ij,ab)", 1.0);
    global_dpd_->buf4_close(&Z);

    /* D(ij,ab) <-- 1/2 V(ia,kc) [ 2 T(jk,bc) - T(jk,cb) ] */
    ring(PSIF_CC_TAMPS, "2 tIAjb - tIBja", PSIF_CC_LAMBDA, "2 LIAjb - LIbjA", PSIF_CC_TMP0, "V(ia,jb)", 1.0, 0.0);
    ring(PSIF_CC_TMP0, "V(ia,jb)", PSIF_CC_TAMPS, "2 tIAjb - tIBja", PSIF_CC_TMP0, "VT(ia,jb)", 0.5, 0.0);
    global_dpd_->buf4_init(&V, PSIF_CC_TMP0, 0, 10, 10, 10, 10, 0, "VT(ia,jb)");
    global_dpd_->buf4_sort_axpy(&V, PSIF_CC_TMP0, prqs, 0, 5, "D(ij,ab)", 1.0);
    global_dpd_->buf4_close(&V);

    /* D(ij,ab) <-- 1/2 Y(ij,ab) + Y(ij,ba) */
    ring(PSIF_CC_TAMPS, "tIbjA", PSIF_CC_LAMBDA, "LIbjA", PSIF_CC_TMP0, "U(ia,jb)", 1.0, 0.0);
    ring(PSIF_CC_TMP0, "U(ia,jb)", PSIF_CC_TAMPS, "tIbjA", PSIF_CC_TMP0, "Y(ia,jb)", 1.0, 0.0);
    global_dpd_->buf4_init(&Y, PSIF_CC_TMP0, 0, 10, 10, 10, 10, 0, "Y(ia,jb)");
    global_dpd_->buf4_sort(&Y, PSIF_CC_TMP0, prqs, 0, 5, "Y(ij,ab)");
    global_dpd_->buf4_close(&Y);
    global_dpd_->buf4_init(&Y, PSIF_CC_TMP0, 0, 0, 5, 0, 5, 0, "Y(ij,ab)");
    global_dpd_->buf4_init(&D, PSIF_CC_TMP0, 0, 0, 5, 0, 5, 0, "D(ij,ab)");
    global_dpd_->buf4_axpy(&Y, &D, 0.5);
    global_dpd_->buf4_close(&D);
    global_dpd_->buf4_sort_axpy(&Y, PSIF_CC_TMP0, pqsr, 0, 5, "D(ij,ab)", 1.0);
    global_dpd_->buf4_close(&Y);

    /** Build Q and S **/

    /* Q(ij,ab) = 2 D(ij,ab) - D(ij,ba) + V(ia,jb) */
    global_dpd_->buf4_init(&D, PSIF_CC_TMP0, 0, 0, 5, 0, 5, 0, "D(ij,ab)");
    global_dpd_->buf4_scmcopy(&D, PSIF_CC_TMP0, "Q(ij,ab)", 2.0);
    global_dpd_->buf4_sort_axpy(&D, PSIF_CC_TMP0, pqsr, 0, 5, "Q(ij,ab)", -1.0);
    global_dpd_->buf4_close(&D);
    global_dpd_->buf4_init(&V, PSIF_CC_TMP0, 0, 10, 10, 10, 10, 0, "V(ia,jb)");
    global_dpd_->buf4_sort_axpy(&V, PSIF_CC_TMP0, prqs, 0, 5, "Q(ij,ab)", 1.0);
    global_dpd_->buf4_close(&V);

    /* S(ia,jb) = T(ik,ac) [ 2 L(jk,bc) - L(jk,cb) ] + T(ik,ca) [ 2 L(jk,cb) - L(jk,bc) ] */
    combine(PSIF_CC_LAMBDA, "LIbjA", 2.0, PSIF_CC_LAMBDA, "LIAjb", -1.0, PSIF_CC_TMP0, "2 LIbjA - LIAjb");
    ring(PSIF_CC_TAMPS, "tIAjb", PSIF_CC_LAMBDA, "2 LIAjb - LIbjA", PSIF_CC_TMP0, "S(ia,jb)", 1.0, 0.0);
    ring(PSIF_CC_TAMPS, "tIbjA", PSIF_CC_TMP0, "2 LIbjA - LIAjb", PSIF_CC_TMP0, "S(ia,jb)", 1.0, 1.0);

    /* Q(im,fe) --> Q(if,me) --> Q(mf,ie) and S(ie,mf) --> S(mf,ie) */
    global_dpd_->buf4_init(&Q, PSIF_CC_TMP0, 0, 0, 5, 0, 5, 0, "Q(ij,ab)");
    global_dpd_->buf4_sort(&Q, PSIF_CC_TMP0, prqs, 10, 10, "Q(if,me)");
    global_dpd_->buf4_close(&Q);
    global_dpd_->buf4_init(&Q, PSIF_CC_TMP0, 0, 10, 10, 10, 10, 0, "Q(if,me)");
    global_dpd_->buf4_sort(&Q, PSIF_CC_TMP0, rqps, 10, 10, "Q(mf,ie)");
    global_dpd_->buf4_close(&Q);
    global_dpd_->buf4_init(&S, PSIF_CC_TMP0, 0, 10, 10, 10, 10, 0, "S(ia,jb)");
    global_dpd_->buf4_sort(&S, PSIF_CC_TMP0, rspq, 10, 10, "S(mf,ie)");
    global_dpd_->buf4_sort(&S, PSIF_CC_TMP0, prqs, 0, 5, "S(ij,ab)");
    global_dpd_->buf4_close(&S);

    /** F-integral contributions **/

    density_dot_F(&newLIA);

    /* - [ 2 L(mn,ef) - L(mn,fe) ] <ig|ef> T(mn,ag) */
    global_dpd_->buf4_init(&F, PSIF_CC_FINTS, 0, 10, 5, 10, 5, 0, "F <ia|bc>");
    global_dpd_->buf4_init(&L, PSIF_CC_LAMBDA, 0, 0, 5, 0, 5, 0, "2 LIjAb - LIjBa");
    global_dpd_->buf4_init(&Z, PSIF_CC_TMP0, 0, 10, 0, 10, 0, 0, "Z(ig,mn)");
    global_dpd_->contract444(&F, &L, &Z, 0, 0, 1.0, 0.0);
    global_dpd_->buf4_close(&F);
    global_dpd_->contract442(&Z, &T, &newLIA, 0, 2, -1.0, 1.0);
    global_dpd_->buf4_close(&Z);

    /** E-integral contributions **/

    /* T(im,ef) [ 2 L(kl,ef) - L(kl,fe) ] <am|kl> */
    global_dpd_->buf4_init(&X, PSIF_CC_TMP0, 0, 0, 0, 0, 0, 0, "Xt(im,kl)");
    global_dpd_->contract444(&T, &L, &X, 0, 0, 1.0, 0.0);
    global_dpd_->buf4_init(&E, PSIF_CC_EINTS, 0, 11, 0, 11, 0, 0, "E <ai|jk>");
    global_dpd_->contract442(&X, &E, &newLIA, 0, 0, 1.0, 1.0);
    global_dpd_->buf4_close(&E);
    global_dpd_->buf4_close(&X);

    /* - Q(mn,ae) <mn|ie> */
    global_dpd_->buf4_init(&E, PSIF_CC_EINTS, 0, 0, 10, 0, 10, 0, "E <ij|ka>");
    global_dpd_->buf4_init(&Q, PSIF_CC_TMP0, 0, 0, 5, 0, 5, 0, "Q(ij,ab)");
    global_dpd_->contract442(&E, &Q, &newLIA, 2, 2, -1.0, 1.0);
    global_dpd_->buf4_close(&Q);

    /* + S(mn,ae) <mi|ne> */
    global_dpd_->buf4_sort(&E, PSIF_CC_TMP0, prqs, 0, 10, "E <mi|ne> (mn,ie)");
    global_dpd_->buf4_close(&E);
    global_dpd_->buf4_init(&E, PSIF_CC_TMP0, 0, 0, 10, 0, 10, 0, "E <mi|ne> (mn,ie)");
    global_dpd_->buf4_init(&S, PSIF_CC_TMP0, 0, 0, 5, 0, 5, 0, "S(ij,ab)");
    global_dpd_->contract442(&E, &S, &newLIA, 2, 2, 1.0, 1.0);
    global_dpd_->buf4_close(&S);
    global_dpd_->buf4_close(&E);

    /* - G(m,n) ( 2 <in|am> - <in|ma> ), evaluated like the G * Wmina term of L1_build(), but with the transpose of G.
    ** With T1 = 0, Wmina is a bare integral. */
    global_dpd_->file2_init(&GIM, PSIF_CC_TMP0, 0, 0, 0, "GIM");
    global_dpd_->contract442(&L, &T, &GIM, 0, 0, 1.0, 0.0);
    global_dpd_->buf4_init(&E, PSIF_CC_HBAR, 0, 0, 11, 0, 11, 0, "2WMnIe - WnMIe (Mn,eI)");
    global_dpd_->dot14(&GIM, &E, &newLIA, 0, 0, -1.0, 1.0);
    global_dpd_->buf4_close(&E);
    global_dpd_->file2_close(&GIM);

    global_dpd_->buf4_close(&L);
    global_dpd_->buf4_close(&T);

    global_dpd_->file2_close(&GAE);
    global_dpd_->file2_close(&GMI);
    global_dpd_->file2_close(&newLIA);

    timer_off("brueckner_L1");
}

}  // namespace cclambda
}  // namespace psi
