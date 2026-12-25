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
    \ingroup CCTRIPLES
    \brief Contributions of the asymmetric triples correction, a-(T) aka Lambda-(T), to the RHF gradient
*/

#include <memory>
#include <vector>

// MKL Header
#ifdef USING_LAPACK_MKL
#include <mkl.h>
#endif

#include "psi4/libdpd/dpd.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libqt/qt.h"

#include "MOInfo.h"
#include "Params.h"
#include "globals.h"

namespace psi {
namespace cctriples {

/* EaT_grad_RHF(): Derivatives of the closed-shell a-(T) energy, which EaT_RHF() computes as
**
**   E = sum_ijkabc W(T2) R[W(L2) + V(L1)] / D,
**   R[Y](abc) = [4 Y(abc) + Y(bca) + Y(cab) - 2 Y(cba) - 2 Y(acb) - 2 Y(bac)] / 3,
**
** with respect to
**   L1 and L2:       T3BAR_IA and T3BAR_IjAb, the inhomogeneity for the response of T to the triples in ccresponse
**   T2:              SIjAb(T), one of the inhomogeneities for the Lambda-like amplitudes of the gradient
**   fIJ, fAB, <||>:  DIJ(T), DAB(T), GIjKa(T), GCiAb(T), and GIjAb(T), the contributions to the densities in ccdensity
**
** With t = W(T2) / D and l = [W(L2) + V(L1)] / D, these follow from N = 6R[t] (derivatives with respect to L) and
** M = 6R[l] (derivatives with respect to T2). For L = T, the sum of both is what T3_grad_RHF() computes, and labels,
** spin adaptation, and scaling are the same. Unlike there, DIJ(T) and DAB(T) include the off-diagonal elements. The
** energy is then invariant to rotations among the occupied and among the virtual orbitals, so that ccdensity doesn't
** need to add the contributions of canonical perturbed orbitals.
**
** All triples are symmetric to simultaneous permutations of (ia), (jb), and (kc). This is used to have I in the row
** index of everything that is accumulated, so that threads with different I don't interfere. fIA is zero for RHF.
*/
void EaT_grad_RHF() {
    timer_on("EaT_grad_RHF");

    const int nirreps = moinfo.nirreps, nocc = moinfo.occpi.sum();
    const Dimension &occpi = moinfo.occpi, &virtpi = moinfo.virtpi;
    int *occ_off = moinfo.occ_off, *vir_off = moinfo.vir_off;

    dpdfile2 fIJ, fAB, L1, S1;
    global_dpd_->file2_init(&fIJ, PSIF_CC_OEI, 0, 0, 0, "fIJ");
    global_dpd_->file2_init(&fAB, PSIF_CC_OEI, 0, 1, 1, "fAB");
    global_dpd_->file2_init(&L1, PSIF_CC_LAMBDA, 0, 0, 1, "LIA");
    global_dpd_->file2_init(&S1, PSIF_CC_OEI, 0, 0, 1, "T3BAR_IA");
    for (auto *file : {&fIJ, &fAB, &L1, &S1}) global_dpd_->file2_mat_init(file);
    for (auto *file : {&fIJ, &fAB, &L1}) global_dpd_->file2_mat_rd(file);

    dpdbuf4 T2, L2, D, E, F;
    global_dpd_->buf4_init(&T2, PSIF_CC_TAMPS, 0, 0, 5, 0, 5, 0, "tIjAb");
    global_dpd_->buf4_init(&L2, PSIF_CC_LAMBDA, 0, 0, 5, 0, 5, 0, "LIjAb");
    global_dpd_->buf4_init(&D, PSIF_CC_DINTS, 0, 0, 5, 0, 5, 0, "D <ij|ab>");
    global_dpd_->buf4_init(&E, PSIF_CC_EINTS, 0, 0, 10, 0, 10, 0, "E <ij|ka>");
    global_dpd_->buf4_init(&F, PSIF_CC_FINTS, 0, 10, 5, 10, 5, 0, "F <ia|bc>");

    /* Derivatives with respect to T2 and L2, and with respect to D, E, and F */
    dpdbuf4 ST, SL, GD, GE, GF;
    global_dpd_->buf4_init(&ST, PSIF_CC_TMP, 0, 0, 5, 0, 5, 0, "dE/dT2");
    global_dpd_->buf4_init(&SL, PSIF_CC_TMP, 0, 0, 5, 0, 5, 0, "dE/dL2");
    global_dpd_->buf4_init(&GD, PSIF_CC_TMP, 0, 0, 5, 0, 5, 0, "dE/d<ij|ab>");
    global_dpd_->buf4_init(&GE, PSIF_CC_TMP, 0, 0, 10, 0, 10, 0, "dE/d<ij|ka>");
    global_dpd_->buf4_init(&GF, PSIF_CC_TMP, 0, 10, 5, 10, 5, 0, "dE/d<ia|bc>");

    for (int h = 0; h < nirreps; h++) {
        for (auto *buf : {&T2, &L2, &D, &E, &F, &ST, &SL, &GD, &GE, &GF}) global_dpd_->buf4_mat_irrep_init(buf, h);
        for (auto *buf : {&T2, &L2, &D, &E, &F}) global_dpd_->buf4_mat_irrep_rd(buf, h);
    }

    /* A triples quantity of given I, J, and K is a matrix X(ab,c) or X(a,cb) with the symmetry of IJK. */
    const auto *AB = F.params;
    const auto &row = D.params->rowidx, &col = AB->colidx;
    Dimension abpi(nirreps);
    for (int h = 0; h < nirreps; h++) abpi[h] = AB->coltot[h];

    auto blocks = [&](const SharedMatrix &X) {
        std::vector<double **> pointers(nirreps);
        for (int h = 0; h < nirreps; h++) pointers[h] = X->pointer(h);
        return pointers;
    };
    auto for_abc = [&](int Gijk, auto &&function) {
        for (int Gab = 0; Gab < nirreps; Gab++)
            for (int ab = 0; ab < abpi[Gab]; ab++) {
                const int A = AB->colorb[Gab][ab][0], B = AB->colorb[Gab][ab][1], Gc = Gab ^ Gijk;
                for (int c = 0; c < virtpi[Gc]; c++)
                    function(AB->rsym[A], AB->ssym[B], Gc, A, B, vir_off[Gc] + c, ab, c);
            }
    };
    /* 6R[Y] */
    auto six_R = [&](const SharedMatrix &Y) {
        auto RY = std::make_shared<Matrix>(abpi, virtpi, Y->symmetry());
        const auto in = blocks(Y), out = blocks(RY);
        for_abc(Y->symmetry(), [&](int Ga, int Gb, int Gc, int A, int B, int C, int ab, int c) {
            const int a = A - vir_off[Ga], b = B - vir_off[Gb];
            out[Ga ^ Gb][ab][c] = 8 * in[Ga ^ Gb][ab][c] + 2 * in[Gb ^ Gc][col[B][C]][a] +
                                  2 * in[Gc ^ Ga][col[C][A]][b] - 4 * in[Gc ^ Gb][col[C][B]][a] -
                                  4 * in[Ga ^ Gc][col[A][C]][b] - 4 * in[Gb ^ Ga][col[B][A]][c];
        });
        return RY;
    };
    /* X(ab,c) --> X(ac,b) */
    auto swap_bc = [&](const SharedMatrix &X) {
        auto Xs = std::make_shared<Matrix>(abpi, virtpi, X->symmetry());
        const auto in = blocks(X), out = blocks(Xs);
        for_abc(X->symmetry(), [&](int Ga, int Gb, int Gc, int A, int B, int C, int ab, int c) {
            out[Ga ^ Gc][col[A][C]][B - vir_off[Gb]] = in[Ga ^ Gb][ab][c];
        });
        return Xs;
    };
    /* X(ab,c) --> X(a,cb) */
    auto sort_a_cb = [&](const SharedMatrix &X) {
        auto Xa = std::make_shared<Matrix>(virtpi, abpi, X->symmetry());
        const auto in = blocks(X), out = blocks(Xa);
        for_abc(X->symmetry(), [&](int Ga, int Gb, int Gc, int A, int B, int C, int ab, int c) {
            out[Ga][A - vir_off[Ga]][col[C][B]] = in[Ga ^ Gb][ab][c];
        });
        return Xa;
    };

    /* Contributions of the triples M (derivative_L = false) or N (true) of given I, J, and K to everything but D */
    auto accumulate = [&](const SharedMatrix &X, bool derivative_L, int I, int J, int K) {
        const int Gi = moinfo.occ_sym[I], Gj = moinfo.occ_sym[J], Gk = moinfo.occ_sym[K], Gij = Gi ^ Gj, Gjk = Gj ^ Gk;
        const auto Xa = sort_a_cb(X);
        dpdbuf4 &C2 = derivative_L ? L2 : T2, &S2 = derivative_L ? SL : ST;

        for (int Gd = 0; Gd < nirreps; Gd++) {
            const int Gid = Gi ^ Gd, Gkd = Gk ^ Gd, Ga = Gij ^ Gd, Gc = Gjk ^ Gd;
            const int nd = virtpi[Gd], na = virtpi[Ga], nc = virtpi[Gc];
            /* S(ij,ad) <-- X(a,cb) <kd|cb> */
            if (nd && na && abpi[Gkd])
                C_DGEMM('n', 't', na, nd, abpi[Gkd], 1.0, Xa->pointer(Ga)[0], abpi[Gkd],
                        F.matrix[Gkd][F.row_offset[Gkd][K]], abpi[Gkd], 1.0,
                        &S2.matrix[Gij][row[I][J]][S2.col_offset[Gij][Ga]], nd);
            /* G(id,ab) <-- C(kj,cd) X(ab,c) */
            if (nd && nc && abpi[Gid])
                C_DGEMM('t', 't', nd, abpi[Gid], nc, 1.0, &C2.matrix[Gjk][row[K][J]][C2.col_offset[Gjk][Gc]], nd,
                        X->pointer(Gid)[0], nc, 1.0, GF.matrix[Gid][GF.row_offset[Gid][I]], abpi[Gid]);
        }
        for (int Gl = 0; Gl < nirreps; Gl++) {
            const int Gil = Gi ^ Gl, Gkl = Gk ^ Gl, Ga = Gij ^ Gl, Gc = Gjk ^ Gl;
            const int nl = occpi[Gl], na = virtpi[Ga], nc = virtpi[Gc];
            /* S(il,ab) <-- - <jk|lc> X(ab,c) */
            if (nl && nc && abpi[Gil])
                C_DGEMM('n', 't', nl, abpi[Gil], nc, -1.0, &E.matrix[Gjk][row[J][K]][E.col_offset[Gjk][Gl]], nc,
                        X->pointer(Gil)[0], nc, 1.0, S2.matrix[Gil][S2.row_offset[Gil][I]], abpi[Gil]);
            /* G(ji,la) <-- C(kl,cb) X(a,cb) */
            if (nl && na && abpi[Gkl])
                C_DGEMM('n', 't', nl, na, abpi[Gkl], 1.0, C2.matrix[Gkl][C2.row_offset[Gkl][K]], abpi[Gkl],
                        Xa->pointer(Ga)[0], abpi[Gkl], 1.0, &GE.matrix[Gij][row[J][I]][GE.col_offset[Gij][Gl]], na);
        }
        if (!derivative_L) return;
        /* S(i,a) <-- 1/4 X(a,cb) <kj|cb> */
        if (virtpi[Gi] && abpi[Gjk])
            C_DGEMV('n', virtpi[Gi], abpi[Gjk], 0.25, Xa->pointer(Gi)[0], abpi[Gjk], D.matrix[Gjk][row[K][J]], 1, 1.0,
                    S1.matrix[Gi][I - occ_off[Gi]], 1);
        /* G(ij,ab) <-- 1/4 X(ab,c) L(k,c) */
        if (virtpi[Gk] && abpi[Gij])
            C_DGEMV('n', abpi[Gij], virtpi[Gk], 0.25, X->pointer(Gij)[0], virtpi[Gk], L1.matrix[Gk][K - occ_off[Gk]], 1,
                    1.0, GD.matrix[Gij][row[I][J]], 1);
    };

    /* DIJ needs t and M of all I at once. In addition, each thread needs memory for up to five such quantities. */
    const size_t nvir = virtpi.sum(), words = (2 * nocc + 5 * params.nthreads) * (nvir * nvir * nvir / nirreps);
    if (dpd_memfree() < static_cast<int64_t>(words))
        throw PSIEXCEPTION("Not enough memory for the triples in the a-CCSD(T) gradient.");

#ifdef USING_LAPACK_MKL
    int old_threads = mkl_get_max_threads();
    mkl_set_num_threads(1);
#endif

    Matrix DIJ(occpi, occpi), DAB(virtpi, virtpi);
    for (int J = 0; J < nocc; J++) {
        for (int K = 0; K <= J; K++) {
            std::vector<SharedMatrix> t(nocc), M(nocc);
            const double scale = (J == K) ? 0.25 : 0.5; /* For DIJ and DAB, IKJ contributes the same as IJK. */

#pragma omp parallel num_threads(params.nthreads)
            {
                Matrix DAB_local(virtpi, virtpi);
#pragma omp for schedule(dynamic)
                for (int I = 0; I < nocc; I++) {
                    const int Gi = moinfo.occ_sym[I], Gj = moinfo.occ_sym[J], Gk = moinfo.occ_sym[K];
                    const int i = I - occ_off[Gi], j = J - occ_off[Gj], k = K - occ_off[Gk], Gijk = Gi ^ Gj ^ Gk;

                    t[I] = std::make_shared<Matrix>(abpi, virtpi, Gijk);
                    auto l = std::make_shared<Matrix>(abpi, virtpi, Gijk);
                    const auto pl = blocks(l);
                    for (bool lambda : {false, true})
                        global_dpd_->T3_RHF_ic(blocks(lambda ? l : t[I]).data(), nirreps, I, Gi, J, Gj, K, Gk,
                                               lambda ? &L2 : &T2, &F, &E, &fIJ, &fAB, occpi, occ_off, virtpi, vir_off,
                                               0.0);
                    const double dijk = fIJ.matrix[Gi][i][i] + fIJ.matrix[Gj][j][j] + fIJ.matrix[Gk][k][k];
                    for_abc(Gijk, [&](int Ga, int Gb, int Gc, int A, int B, int C, int ab, int c) {
                        const int a = A - vir_off[Ga], b = B - vir_off[Gb];
                        double V = 0.0;
                        if (Gi == Ga) V += L1.matrix[Gi][i][a] * D.matrix[Gj ^ Gk][row[J][K]][col[B][C]];
                        if (Gj == Gb) V += L1.matrix[Gj][j][b] * D.matrix[Gi ^ Gk][row[I][K]][col[A][C]];
                        if (Gk == Gc) V += L1.matrix[Gk][k][c] * D.matrix[Gi ^ Gj][row[I][J]][ab];
                        pl[Ga ^ Gb][ab][c] +=
                            V / (dijk - fAB.matrix[Ga][a][a] - fAB.matrix[Gb][b][b] - fAB.matrix[Gc][c][c]);
                    });

                    M[I] = six_R(l);
                    DAB_local.gemm(false, true, scale, sort_a_cb(M[I]), sort_a_cb(t[I]), 1.0);
                    for (bool derivative_L : {false, true}) {
                        const auto X = derivative_L ? six_R(t[I]) : M[I];
                        accumulate(X, derivative_L, I, J, K);
                        if (J != K) accumulate(swap_bc(X), derivative_L, I, K, J);
                    }
                }
#pragma omp critical
                DAB.add(DAB_local);
            }

            for (int h = 0; h < nirreps; h++)
                for (int i = 0; i < occpi[h]; i++)
                    for (int j = 0; j < occpi[h]; j++)
                        DIJ.add(h, i, j, -scale * t[occ_off[h] + i]->vector_dot(M[occ_off[h] + j]));
        }
    }

#ifdef USING_LAPACK_MKL
    mkl_set_num_threads(old_threads);
#endif

    for (auto *buf : {&T2, &L2, &D, &E, &F}) {
        for (int h = 0; h < nirreps; h++) global_dpd_->buf4_mat_irrep_close(buf, h);
        global_dpd_->buf4_close(buf);
    }
    for (auto *buf : {&ST, &SL, &GD, &GE, &GF})
        for (int h = 0; h < nirreps; h++) {
            global_dpd_->buf4_mat_irrep_wrt(buf, h);
            global_dpd_->buf4_mat_irrep_close(buf, h);
        }
    global_dpd_->file2_mat_wrt(&S1);
    for (auto *file : {&fIJ, &fAB, &L1, &S1}) {
        global_dpd_->file2_mat_close(file);
        global_dpd_->file2_close(file);
    }

    dpdfile2 file;
    global_dpd_->file2_init(&file, PSIF_CC_OEI, 0, 0, 0, "DIJ(T)");
    DIJ.write_to_dpdfile2(&file);
    global_dpd_->file2_close(&file);
    global_dpd_->file2_init(&file, PSIF_CC_OEI, 0, 1, 1, "DAB(T)");
    DAB.write_to_dpdfile2(&file);
    global_dpd_->file2_close(&file);

    /* From derivatives of the spin-adapted energy to the alpha-beta spin case */
    auto spin_adapt = [](dpdbuf4 *buf, int unit, const char *label, double scale) {
        global_dpd_->buf4_scmcopy(buf, unit, label, scale);
        global_dpd_->buf4_sort_axpy(buf, unit, qpsr, 0, 5, label, scale);
        global_dpd_->buf4_sort_axpy(buf, unit, pqsr, 0, 5, label, 0.5 * scale);
        global_dpd_->buf4_sort_axpy(buf, unit, qprs, 0, 5, label, 0.5 * scale);
    };
    spin_adapt(&ST, PSIF_CC_MISC, "SIjAb(T)", 1.0 / 3.0);
    spin_adapt(&SL, PSIF_CC_LR, "T3BAR_IjAb", 1.0 / 3.0);
    spin_adapt(&GD, PSIF_CC_DINTS, "GIjAb(T)", 2.0 / 3.0);
    global_dpd_->buf4_scmcopy(&GE, PSIF_CC_EINTS, "GIjKa(T)", 1.0 / 3.0);
    global_dpd_->buf4_sort_axpy(&GE, PSIF_CC_EINTS, qprs, 0, 10, "GIjKa(T)", 1.0 / 6.0);
    global_dpd_->buf4_scm(&GF, 1.0 / 3.0);
    global_dpd_->buf4_sort(&GF, PSIF_CC_FINTS, qpsr, 11, 5, "GCiAb(T)");
    global_dpd_->buf4_sort_axpy(&GF, PSIF_CC_FINTS, qprs, 11, 5, "GCiAb(T)", 0.5);
    for (auto *buf : {&ST, &SL, &GD, &GE, &GF}) global_dpd_->buf4_close(buf);

    timer_off("EaT_grad_RHF");
}

}  // namespace cctriples
}  // namespace psi
