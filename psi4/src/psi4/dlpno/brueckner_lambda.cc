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

#include "dlpno.h"
#include "sparse.h"

#include "psi4/libmints/matrix.h"
#include "psi4/libmints/vector.h"
#include "psi4/libpsi4util/process.h"
#include "psi4/libqt/qt.h"

#ifdef _OPENMP
#include <omp.h>
#endif

namespace psi {
namespace dlpno {

/*
 * Orbital response in the Lambda-singles equation of Brueckner CCD
 * ----------------------------------------------------------------
 * In BCCD, orbital rotations take the place of T1 as wave function parameters. Lambda1 is therefore determined by the
 * stationarity of the BCCD Lagrangian with respect to orbital rotations,
 *
 *   <0| (1 + \Lambda) e^{-T2} ( [H, a^{+} i] + [i^{+} a, H] ) e^{T2} |0> = 0
 *
 * (A. G. Taube, Ph.D. dissertation, University of Florida, 2008, Eq. 3-70a). The first commutator gives the CCSD
 * Lambda-singles residual, which compute_L_ia() evaluates. This file adds the second one. The Lambda-doubles equations
 * are the same as in CCSD.
 *
 * With T1 = 0, summed over repeated indices, and omitting the PNO overlaps, the contributions to l_i^{a} are
 *
 *   2 f_{ia} - \rho^{OO}_{mi} f_{ma} - f_{ie} \rho^{VV}_{ea}                                                      (a)
 *   + \Gamma_{im}^{fe} (me|fa) - \Gamma_{mn}^{ae} (mi|ne)                                                         (b)
 *   + 1/2 V_{im}^{fe} [2 (me|fa) - (ma|fe)] - Z_{im}^{fe} (ma|fe)                                                 (c)
 *   - 1/2 V_{mn}^{ae} [2 (mi|ne) - (mn|ie)] + Z_{mn}^{ae} (mn|ie)                                                 (d)
 *   + \rho^{VV}_{gf} [2 (ia|gf) - (ig|fa)] - \rho^{OO}_{mn} [2 (mn|ia) - (ni|ma)]                                 (e)
 *   - \lambda_{mn}^{ef} (ie|gf) t_{mn}^{ag} + \alpha_{mn}^{il} (nl|ma)                                            (f)
 *   + M_{im}^{ae} \lambda_{m}^{e}                                                                                 (g)
 *
 * with
 *
 *   V_{ij}^{ab} = u_{ik}^{ac} \lambda_{kj}^{cb}         Z_{ij}^{ab} = t_{ki}^{ac} \overline{\lambda}_{kj}^{cb}
 *   W_{ij}^{ab} = V_{ik}^{ac} u_{kj}^{cb}               X_{ij}^{ab} = Z_{ik}^{ac} t_{jk}^{cb}
 *
 *   \Gamma_{ij}^{ab} = G_{ij}^{ab} + G_{ji}^{ba}
 *   G_{ij}^{ab} = u_{ij}^{ab} + 1/2 W_{ij}^{ab} - 1/4 W_{ij}^{ba} + 1/2 X_{ij}^{ba}
 *                 + 1/2 \alpha_{mn}^{ij} t_{mn}^{ab} - u_{ij}^{ae} \rho^{VV}_{eb} - \rho^{OO}_{mj} u_{im}^{ab}
 *
 *   M_{im}^{ae} = L_{im}^{ae} + (ac|ed) u_{im}^{cd} + (ik|ml) u_{kl}^{ae} + f_{ac} u_{im}^{ce} - f_{ni} u_{nm}^{ae}
 *                 + [2 (ia|nf) - (in|af)] u_{nm}^{fe} - (ma|nf) u_{ni}^{fe} - (mn|af) u_{in}^{fe}
 *                 - (ie|nf) u_{nm}^{fa} - (in|ef) u_{nm}^{af}.
 *
 * \rho^{OO}, \rho^{VV}, \overline{\lambda}, and \alpha are defined in Toth Eqs. 53, 54, 55, and 81. Terms (c)-(e) are
 * the counterparts of Toth Eqs. 68-72, with the transposed densities, and use the same integral intermediates.
 */

void DLPNOCCSD::add_brueckner_delta_imae() {
    // Add M_{im}^{a_ii e_mm} of term (g) to \widetilde{\delta}_{im}^{a_ii e_mm} (Toth Eq. 57). It does not depend on
    // Lambda, and compute_L_ia() contracts the sum with \lambda_m^{e_mm}.

    timer_on("DLPNO-BCCD Lambda : Response delta");

    const int n_lmo_pairs = ij_to_i_j_.size();

#pragma omp parallel for schedule(dynamic, 1)
    for (int im = 0; im < n_lmo_pairs; ++im) {
        auto &[i, m] = ij_to_i_j_[im];
        const int mi = ij_to_ji_[im], ii = i_j_to_ij_[i][i], mm = i_j_to_ij_[m][m];
        const int nlmo_im = lmopair_to_lmos_[im].size();
        const int npno_im = n_pno_[im];

        const auto S_ii_im = S_PNO(ii, im), S_im_mm = S_PNO(im, mm);

        // Terms with both virtual indices in the PNO space of im:
        // L_{im}^{ae} + f_{ac} u_{im}^{ce} + (ac|ed) u_{im}^{cd}
        auto M_pair = L_iajb_[im]->clone();
        for (int a_im = 0; a_im < npno_im; ++a_im) {
            for (int e_im = 0; e_im < npno_im; ++e_im) {
                (*M_pair)(a_im, e_im) += e_pno_[im]->get(a_im) * (*Tt_iajb_[im])(a_im, e_im);
            } // end e_im
        } // end a_im

        const auto qab_im = QAB_PNO(im); // naux_im * (npno_im, npno_im)
        for (const auto &q_vv : qab_im) {
            M_pair->add(linalg::triplet(q_vv, Tt_iajb_[im], q_vv, false, false, true)); // (a, c) (c, d) (e, d)
        } // end q_im

        auto M_imae = linalg::triplet(S_ii_im, M_pair, S_im_mm); // (a_ii, e_mm)

        // (ik|ml) u_{kl}^{ae}
        const auto K_ikml = linalg::doublet(i_Qk_ij_[im], i_Qk_ij_[mi], true, false); // (Q, k) (Q, l) -> (k, l)
        for (int k_im = 0; k_im < nlmo_im; ++k_im) {
            const int k = lmopair_to_lmos_[im][k_im];
            for (int l_im = 0; l_im < nlmo_im; ++l_im) {
                const int l = lmopair_to_lmos_[im][l_im];
                const int kl = i_j_to_ij_[k][l];
                if (kl == -1) continue;

                M_imae->axpy(K_ikml->get(k_im, l_im),
                             linalg::triplet(S_PNO(ii, kl), Tt_iajb_[kl], S_PNO(kl, mm))); // (a_ii, e_mm)
            } // end l_im
        } // end k_im

        for (int n_im = 0; n_im < nlmo_im; ++n_im) {
            const int n = lmopair_to_lmos_[im][n_im];
            const int in = i_j_to_ij_[i][n], ni = i_j_to_ij_[n][i], nm = i_j_to_ij_[n][m];

            const auto &K_ipnf = K_iakc_non_proj_[im][n_im]; // (i p_{im} | n f_{nm})
            const auto &J_inpf = J_ikac_non_proj_[im][n_im]; // (i n | p_{im} f_{nm})
            const auto &K_mpnf = K_iakc_non_proj_[mi][n_im]; // (m p_{im} | n f_{ni})
            const auto &J_mnpf = J_ikac_non_proj_[mi][n_im]; // (m n | p_{im} f_{ni})

            const auto S_ii_nm = S_PNO(ii, nm), S_nm_mm = S_PNO(nm, mm);

            // -f_{ni} u_{nm}^{ae}
            M_imae->axpy(-F_lmo_->get(n, i), linalg::triplet(S_ii_nm, Tt_iajb_[nm], S_nm_mm));

            // [2 (ia|nf) - (in|af)] u_{nm}^{fe}
            auto M_ianf = K_ipnf->clone();
            M_ianf->scale(2.0);
            M_ianf->subtract(J_inpf);
            auto M_temp = linalg::doublet(M_ianf, Tt_iajb_[nm]); // (a_im, f_nm) (f_nm, e_nm)
            M_imae->add(linalg::triplet(S_ii_im, M_temp, S_nm_mm));

            // -(ma|nf) u_{ni}^{fe} - (mn|af) u_{in}^{fe}
            M_temp = linalg::doublet(K_mpnf, Tt_iajb_[ni]); // (a_im, f_ni) (f_ni, e_ni)
            M_temp->add(linalg::doublet(J_mnpf, Tt_iajb_[in]));
            M_imae->subtract(linalg::triplet(S_ii_im, M_temp, S_PNO(in, mm)));

            // -(ie|nf) u_{nm}^{fa} - (in|ef) u_{nm}^{af}
            M_temp = linalg::doublet(K_ipnf, Tt_iajb_[nm]); // (e_im, f_nm) (f_nm, a_nm)
            M_temp->add(linalg::doublet(J_inpf, Tt_iajb_[nm], false, true));
            M_imae->subtract(linalg::triplet(S_ii_nm, M_temp, S_im_mm, false, true, false));
        } // end n_im

        delta_imae_tilde_[im]->add(M_imae);
    } // end im

    timer_off("DLPNO-BCCD Lambda : Response delta");
}

void DLPNOCCSD::add_brueckner_L_ia(std::vector<SharedMatrix>& L_ia,
                                   std::vector<std::vector<SharedMatrix>>& L_ia_buffer) {
    // Add terms (a)-(f) to the Lambda-singles residual. Requires up-to-date \rho^{OO} and \rho^{VV} from form_goo().

    timer_on("DLPNO-BCCD Lambda : Response L1");

    const int naocc = nalpha_ - nfrzc();
    const int n_lmo_pairs = ij_to_i_j_.size();

    // Thread and OMP Parallel Info
    int nthreads = 1;
#ifdef _OPENMP
    nthreads = Process::environment.get_n_threads();
#endif

    // Zero out buffers
    for (int thread = 0; thread < nthreads; ++thread) {
        for (int i = 0; i < naocc; ++i) {
            L_ia_buffer[thread][i]->zero();
        }
    }

    // Term (a), first two contributions
#pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < naocc; ++i) {
        const int ii = i_j_to_ij_[i][i];

        L_ia[i]->axpy(2.0, Fkc_[ii]);
        for (int m_ii = 0; m_ii < lmopair_to_lmos_[ii].size(); ++m_ii) {
            const int m = lmopair_to_lmos_[ii][m_ii];
            for (int a_ii = 0; a_ii < n_pno_[ii]; ++a_ii) {
                (*L_ia[i])(a_ii, 0) -= rho_oo_->get(m, i) * (*Fkc_bar_[ii])(m_ii, a_ii);
            } // end a_ii
        } // end m_ii
    } // end i

    // V and Z, and term (d). As in the implementation of Toth Eqs. 69 and 72, a is projected directly from the PNO
    // space of the amplitudes that it belongs to.
    std::vector<SharedMatrix> V(n_lmo_pairs), Z(n_lmo_pairs);

#pragma omp parallel for schedule(dynamic, 1)
    for (int mn = 0; mn < n_lmo_pairs; ++mn) {
        auto &[m, n] = ij_to_i_j_[mn];

        int thread = 0;
#ifdef _OPENMP
        thread = omp_get_thread_num();
#endif

        V[mn] = std::make_shared<Matrix>("V", n_pno_[mn], n_pno_[mn]);
        Z[mn] = std::make_shared<Matrix>("Z", n_pno_[mn], n_pno_[mn]);

        for (int k_mn = 0; k_mn < lmopair_to_lmos_[mn].size(); ++k_mn) {
            const int k = lmopair_to_lmos_[mn][k_mn];
            const int mk = i_j_to_ij_[m][k], km = i_j_to_ij_[k][m], kn = i_j_to_ij_[k][n];

            // \overline{\lambda}_{kn} from the current amplitudes; lambda_iajb_bar_ is updated only after the DIIS step
            auto lambda_bar_kn = lambda_iajb_[kn]->transpose();
            lambda_bar_kn->axpy(0.5, lambda_iajb_[kn]);

            const auto S_mk_kn = S_PNO(mk, kn), S_kn_mn = S_PNO(kn, mn);
            auto V_temp = linalg::triplet(Tt_iajb_[mk], S_mk_kn, lambda_iajb_[kn]);
            V_temp = linalg::doublet(V_temp, S_kn_mn); // (a_mk, e_mn)
            auto Z_temp = linalg::triplet(T_iajb_[km], S_mk_kn, lambda_bar_kn);
            Z_temp = linalg::doublet(Z_temp, S_kn_mn); // (a_mk, e_mn)

            const auto S_mn_mk = S_PNO(mn, mk);
            V[mn]->add(linalg::doublet(S_mn_mk, V_temp));
            Z[mn]->add(linalg::doublet(S_mn_mk, Z_temp));

            auto L1_temp = linalg::doublet(Z_temp, J_kmic_bar_[mn], false, true); // (a_mk, e_mn) (i_mn, e_mn)
            L1_temp->axpy(-0.5, linalg::doublet(V_temp, M_mkic_bar_[mn], false, true));

            for (int i_mn = 0; i_mn < lmopair_to_lmos_[mn].size(); ++i_mn) {
                const int i = lmopair_to_lmos_[mn][i_mn];
                const int ii = i_j_to_ij_[i][i];
                auto L1_temp_slice = submatrix_cols(*L1_temp, std::vector<int>(1, i_mn));
                L_ia_buffer[thread][i]->add(linalg::doublet(S_PNO(ii, mk), L1_temp_slice));
            } // end i_mn
        } // end k_mn
    } // end mn

    // G_{ij}, except for the terms with \alpha and \rho^{VV}, which are added directly to \Gamma_{ij} below
    std::vector<SharedMatrix> G(n_lmo_pairs);

#pragma omp parallel for schedule(dynamic, 1)
    for (int ij = 0; ij < n_lmo_pairs; ++ij) {
        auto &[i, j] = ij_to_i_j_[ij];

        G[ij] = Tt_iajb_[ij]->clone();

        auto W_ij = std::make_shared<Matrix>("W", n_pno_[ij], n_pno_[ij]);
        auto X_ij = std::make_shared<Matrix>("X", n_pno_[ij], n_pno_[ij]);

        for (int k_ij = 0; k_ij < lmopair_to_lmos_[ij].size(); ++k_ij) {
            const int k = lmopair_to_lmos_[ij][k_ij];
            const int ik = i_j_to_ij_[i][k], kj = i_j_to_ij_[k][j], jk = i_j_to_ij_[j][k];

            const auto S_ij_ik = S_PNO(ij, ik), S_ik_kj = S_PNO(ik, kj), S_kj_ij = S_PNO(kj, ij);

            auto W_temp = linalg::triplet(S_ij_ik, V[ik], S_ik_kj);
            W_ij->add(linalg::triplet(W_temp, Tt_iajb_[kj], S_kj_ij));

            auto X_temp = linalg::triplet(S_ij_ik, Z[ik], S_ik_kj);
            X_ij->add(linalg::triplet(X_temp, T_iajb_[jk], S_kj_ij));

            G[ij]->axpy(-rho_oo_->get(k, j), linalg::triplet(S_ij_ik, Tt_iajb_[ik], S_ij_ik, false, false, true));
        } // end k_ij

        G[ij]->axpy(0.5, W_ij);
        G[ij]->axpy(-0.25, W_ij->transpose());
        G[ij]->axpy(0.5, X_ij->transpose());
    } // end ij

    // Terms (b), (c), (e), (f), and the rest of (a). The pairs ij and ji share their integrals and PNO space.
    const auto alpha_ijkl = compute_alpha_ijkl(); // only for i <= j

#pragma omp parallel for schedule(dynamic, 1)
    for (int ij = 0; ij < n_lmo_pairs; ++ij) {
        auto &[i, j] = ij_to_i_j_[ij];
        const int ji = ij_to_ji_[ij];
        if (i > j) continue;

        int thread = 0;
#ifdef _OPENMP
        thread = omp_get_thread_num();
#endif

        const int nlmo_ij = lmopair_to_lmos_[ij].size();
        const int npno_ij = n_pno_[ij];

        // Complete \Gamma_{ij}
        auto rho_vv = std::make_shared<Matrix>("rho_vv", npno_ij, npno_ij); // summed over pairs
        auto Gamma_ij = G[ij]->clone();
        Gamma_ij->add(G[ji]->transpose());

        for (int m_ij = 0; m_ij < nlmo_ij; ++m_ij) {
            const int m = lmopair_to_lmos_[ij][m_ij];
            for (int n_ij = 0; n_ij < nlmo_ij; ++n_ij) {
                const int n = lmopair_to_lmos_[ij][n_ij];
                const int mn = i_j_to_ij_[m][n], nm = i_j_to_ij_[n][m];
                if (mn == -1) continue;

                const auto S_ij_mn = S_PNO(ij, mn);
                rho_vv->add(linalg::triplet(S_ij_mn, rho_vv_[mn], S_ij_mn, false, false, true));

                // \alpha_{mn}^{ij} = \alpha_{nm}^{ji}
                const int i_mn = lmopair_to_lmos_dense_[mn][i], j_mn = lmopair_to_lmos_dense_[mn][j];
                const double alpha_mnij = (m <= n) ? alpha_ijkl[mn]->get(i_mn, j_mn) : alpha_ijkl[nm]->get(j_mn, i_mn);
                Gamma_ij->axpy(alpha_mnij, linalg::triplet(S_ij_mn, T_iajb_[mn], S_ij_mn, false, false, true));
            } // end n_ij
        } // end m_ij

        Gamma_ij->subtract(linalg::doublet(Tt_iajb_[ij], rho_vv));
        Gamma_ij->subtract(linalg::doublet(rho_vv, Tt_iajb_[ij], true, false));
        auto Gamma_ji = Gamma_ij->transpose();

        // Contributions to l_k^{a_ij} for all k_ij
        auto L1_temp = std::make_shared<Matrix>("L1_temp", nlmo_ij, npno_ij);

        const int n_perm = (i == j) ? 1 : 2;
        for (int perm = 0; perm < n_perm; ++perm) {
            const int p = (perm == 0) ? i : j;
            const int pq = (perm == 0) ? ij : ji, qp = (perm == 0) ? ji : ij;
            const auto &Gamma_pq = (perm == 0) ? Gamma_ij : Gamma_ji;

            // Term (b), first contribution, and term (c). With \overline{M} and \overline{J} from Toth Eqs. 61 and 64,
            // (qe|fa) = 1/2 [\overline{M}_{q a}^{ef} + \overline{J}_{q a}^{ef}]
            auto M_cont = Gamma_pq->clone();
            M_cont->add(V[pq]);
            M_cont->scale(0.5);
            M_cont->transpose_this(); // (f, e) -> (e, f)
            M_cont->reshape(npno_ij * npno_ij, 1);
            L_ia_buffer[thread][p]->add(linalg::doublet(M_kace_bar_[qp], M_cont)); // (a_pp, e * f) (e * f, 1)

            auto J_cont = Gamma_pq->clone();
            J_cont->scale(0.5);
            J_cont->subtract(Z[pq]);
            J_cont->transpose_this();
            J_cont->reshape(npno_ij * npno_ij, 1);
            L_ia_buffer[thread][p]->add(linalg::doublet(J_kaec_bar_[qp], J_cont));

            // Term (b), second contribution: -\Gamma_{pq}^{ae} (pk|qe)
            L1_temp->subtract(linalg::doublet(K_mibj_[pq], Gamma_pq, false, true)); // (k, e) (a, e)

            // Term (f), second contribution: \alpha_{pq}^{kl} (ql|pa), where \alpha_{ji}^{kl} = \alpha_{ij}^{lk}
            L1_temp->add(linalg::doublet(alpha_ijkl[ij], K_mibj_[qp], perm == 1, false)); // (k, l) (l, a)
        } // end perm

        // \rho^{VV}_{ij} + \rho^{VV}_{ji}
        auto rho_vv_ij = rho_vv_[ij]->clone();
        if (i != j) rho_vv_ij->add(rho_vv_[ji]);

        // Term (a), third contribution
        L1_temp->subtract(linalg::doublet(Fkc_bar_[ij], rho_vv_ij)); // (k, e) (e, a)

        // Terms (e) and (f), first contributions
        const auto qia_ij = QIA_PNO(ij); // naux_ij * (nlmo_ij, npno_ij)
        const auto qab_ij = QAB_PNO(ij); // naux_ij * (npno_ij, npno_ij)
        auto K_lambda_ij = std::make_shared<Matrix>("(ke|gf) lambda_ij^ef", nlmo_ij, npno_ij);
        auto K_lambda_ji = std::make_shared<Matrix>("(ke|gf) lambda_ji^ef", nlmo_ij, npno_ij);

        for (int q_ij = 0; q_ij < qia_ij.size(); ++q_ij) {
            const auto &q_ov = qia_ij[q_ij], &q_vv = qab_ij[q_ij];

            L1_temp->axpy(2.0 * rho_vv_ij->vector_dot(q_vv), q_ov);
            L1_temp->subtract(linalg::triplet(q_ov, rho_vv_ij, q_vv)); // (k, g) (g, f) (f, a)

            K_lambda_ij->add(linalg::triplet(q_ov, lambda_iajb_[ij], q_vv)); // (k, e) (e, f) (f, g)
            if (i != j) K_lambda_ji->add(linalg::triplet(q_ov, lambda_iajb_[ji], q_vv));
        } // end q_ij

        L1_temp->subtract(linalg::doublet(K_lambda_ij, T_iajb_[ij], false, true)); // (k, g) (a, g)
        if (i != j) L1_temp->subtract(linalg::doublet(K_lambda_ji, T_iajb_[ji], false, true));

        for (int k_ij = 0; k_ij < nlmo_ij; ++k_ij) {
            const int k = lmopair_to_lmos_[ij][k_ij];
            const int kk = i_j_to_ij_[k][k];

            auto L1_temp_slice = submatrix_rows(*L1_temp, std::vector<int>(1, k_ij)); // (1, a_ij)
            L_ia_buffer[thread][k]->add(linalg::doublet(S_PNO(kk, ij), L1_temp_slice, false, true));

            // Term (e), second contribution, with \hat{F} from Toth Eq. 34
            L_ia_buffer[thread][k]->axpy(-rho_oo_->get(i, j), F_knia_hat_[ij][k_ij]);
            if (i != j) L_ia_buffer[thread][k]->axpy(-rho_oo_->get(j, i), F_knia_hat_[ji][k_ij]);
        } // end k_ij
    } // end ij

    // Add L_ia_buffers to L_ia
    for (int i = 0; i < naocc; ++i) {
        for (int thread = 0; thread < nthreads; ++thread) {
            L_ia[i]->add(L_ia_buffer[thread][i]);
        } // end thread
    } // end i

    timer_off("DLPNO-BCCD Lambda : Response L1");
}

} // namespace dlpno
} // namespace psi
