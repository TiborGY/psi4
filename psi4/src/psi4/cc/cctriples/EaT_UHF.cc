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
    \brief Asymmetric triples correction, a-(T) aka Lambda-(T), for UHF and semicanonical ROHF references
*/

#include <vector>

#include "psi4/libdpd/dpd.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"

#include "MOInfo.h"
#include "Params.h"
#include "globals.h"

namespace psi {
namespace cctriples {

void T3_UHF_AAA(double ***W, double ***V, int disc, int nirreps, int I, int Gi, int J, int Gj, int K, int Gk,
                dpdbuf4 *C2, dpdbuf4 *F, dpdbuf4 *E, dpdfile2 *C1, dpdbuf4 *D, dpdfile2 *fIA, dpdfile2 *fIJ,
                dpdfile2 *fAB, Dimension const &occpi, int *occ_off, Dimension const &virtpi, int *vir_off,
                double omega, bool incore);

void T3_UHF_AAB(double ***W, double ***V, int disc, int nirreps, int I, int Gi, int J, int Gj, int K, int Gk,
                dpdbuf4 *T2AA, dpdbuf4 *T2AB, dpdbuf4 *T2BA, dpdbuf4 *FAA, dpdbuf4 *FAB, dpdbuf4 *FBA, dpdbuf4 *EAA,
                dpdbuf4 *EAB, dpdbuf4 *EBA, dpdfile2 *T1A, dpdfile2 *T1B, dpdbuf4 *DAA, dpdbuf4 *DAB, dpdfile2 *fIA,
                dpdfile2 *fia, dpdfile2 *fIJ, dpdfile2 *fij, dpdfile2 *fAB, dpdfile2 *fab, Dimension const &aoccpi,
                int *aocc_off, Dimension const &boccpi, int *bocc_off, Dimension const &avirtpi, int *avir_off,
                Dimension const &bvirtpi, int *bvir_off, double omega, bool incore);

/* Contribution of the triples in which I, J, A, and B have spin s, and K and C have spin t (0 = alpha, 1 = beta):
**
**   E = p * sum_IJK sum_ABC W(T2) * [W(L2) + V(L1, L2)] / D
**
** p is 1/6 with I > J > K if s == t, or else 1/2 with I > J. W are the connected triples built from the given doubles,
** V the disconnected triples L1 * <JK||BC> + fIA * L2, and D = fII + fJJ + fKK - fAA - fBB - fCC. With T1 and T2 in
** place of L1 and L2, this is the (T) energy of the ET_UHF_*() functions. The fIA term only matters for ROHF.
*/
static double EaT_UHF_spin_case(int s, int t) {
    const int nirreps = moinfo.nirreps;
    const Dimension &occ_s = s ? moinfo.boccpi : moinfo.aoccpi, &occ_t = t ? moinfo.boccpi : moinfo.aoccpi;
    const Dimension &vir_s = s ? moinfo.bvirtpi : moinfo.avirtpi, &vir_t = t ? moinfo.bvirtpi : moinfo.avirtpi;
    int *o_s = s ? moinfo.bocc_off : moinfo.aocc_off, *o_t = t ? moinfo.bocc_off : moinfo.aocc_off;
    int *v_s = s ? moinfo.bvir_off : moinfo.avir_off, *v_t = t ? moinfo.bvir_off : moinfo.avir_off;

    /* Two-index quantities, by spin. Being cached, they stay in core when the T3 functions "close" them. */
    dpdfile2 fIJ[2], fAB[2], fIA[2], L1[2];
    for (int x = 0; x < 2; x++) {
        global_dpd_->file2_init(&fIJ[x], PSIF_CC_OEI, 0, 2 * x, 2 * x, x ? "fij" : "fIJ");
        global_dpd_->file2_init(&fAB[x], PSIF_CC_OEI, 0, 2 * x + 1, 2 * x + 1, x ? "fab" : "fAB");
        global_dpd_->file2_init(&fIA[x], PSIF_CC_OEI, 0, 2 * x, 2 * x + 1, x ? "fia" : "fIA");
        global_dpd_->file2_init(&L1[x], PSIF_CC_LAMBDA, 0, 2 * x, 2 * x + 1, x ? "Lia" : "LIA");
        for (auto *file : {&fIJ[x], &fAB[x], &fIA[x], &L1[x]}) global_dpd_->file2_cache_add(file);
    }

    /* Four-index quantities, by spins of the first two indices: ss, st, and ts */
    static const char *const labels[2][2][5] = {
        {{"tIJAB", "LIJAB", "E <IJ||KA> (I>J,KA)", "F <IA|BC>", "D <IJ||AB>"},
         {"tijab", "Lijab", "E <ij||ka> (i>j,ka)", "F <ia|bc>", "D <ij||ab>"}},
        {{"tIjAb", "LIjAb", "E <Ij|Ka>", "F <Ia|Bc>", "D <Ij|Ab>"},
         {"tiJaB", "LiJaB", "E <iJ|kA>", "F <iA|bC>", "D <iJ|aB>"}}};
    const int nbufs = (s == t) ? 1 : 3;
    dpdbuf4 T2[3], L2[3], E[3], F[3], D[3];
    std::vector<dpdbuf4 *> incore; /* everything but F */
    for (int x = 0; x < nbufs; x++) {
        const int n = (x == 2) ? t : s;
        const auto &label = labels[x > 0][n];
        const int ij = x ? 22 + n : 10 * n, ab = x ? 28 + n : 10 * n + 5, ka = x ? 24 + 3 * n : 10 * n + 20;
        const int packed = x ? 0 : 2; /* I > J and A > B on disk */
        global_dpd_->buf4_init(&T2[x], PSIF_CC_TAMPS, 0, ij, ab, ij + packed, ab + packed, 0, label[0]);
        global_dpd_->buf4_init(&L2[x], PSIF_CC_LAMBDA, 0, ij, ab, ij + packed, ab + packed, 0, label[1]);
        global_dpd_->buf4_init(&E[x], PSIF_CC_EINTS, 0, ij, ka, ij + packed, ka, 0, label[2]);
        global_dpd_->buf4_init(&F[x], PSIF_CC_FINTS, 0, ka, ab, ka, ab, x == 0, label[3]);
        incore.insert(incore.end(), {&T2[x], &L2[x], &E[x]});
        if (x == 2) continue; /* D is only needed for ss and st */
        global_dpd_->buf4_init(&D[x], PSIF_CC_DINTS, 0, ij, ab, ij, ab, 0, label[4]);
        incore.push_back(&D[x]);
    }
    for (auto *buf : incore) {
        for (int h = 0; h < nirreps; h++) {
            global_dpd_->buf4_mat_irrep_init(buf, h);
            global_dpd_->buf4_mat_irrep_rd(buf, h);
        }
    }

    const auto *AB = F[0].params;
    double energy = 0.0;
    for (int Gi = 0; Gi < nirreps; Gi++) {
        for (int Gj = 0; Gj < nirreps; Gj++) {
            for (int Gk = 0; Gk < nirreps; Gk++) {
                if (!occ_s[Gi] || !occ_s[Gj] || !occ_t[Gk]) continue;
                const int Gijk = Gi ^ Gj ^ Gk;

                std::vector<double **> WT(nirreps), WL(nirreps), VL(nirreps);
                for (auto *X : {&WT, &WL, &VL})
                    for (int h = 0; h < nirreps; h++)
                        (*X)[h] = global_dpd_->dpd_block_matrix(AB->coltot[h], vir_t[h ^ Gijk]);

                for (int I = o_s[Gi]; I < o_s[Gi] + occ_s[Gi]; I++) {
                    for (int J = o_s[Gj]; J < o_s[Gj] + occ_s[Gj]; J++) {
                        for (int K = o_t[Gk]; K < o_t[Gk] + occ_t[Gk]; K++) {
                            if (I <= J || (s == t && J <= K)) continue;

                            /* T must come first, as both calls may overwrite VL */
                            for (bool lambda : {false, true}) {
                                double ***W = lambda ? WL.data() : WT.data();
                                dpdbuf4 *X2 = lambda ? L2 : T2;
                                if (s == t)
                                    T3_UHF_AAA(W, VL.data(), lambda, nirreps, I, Gi, J, Gj, K, Gk, X2, F, E, &L1[s], D,
                                               &fIA[s], &fIJ[s], &fAB[s], occ_s, o_s, vir_s, v_s, 0.0, true);
                                else
                                    T3_UHF_AAB(W, VL.data(), lambda, nirreps, I, Gi, J, Gj, K, Gk, &X2[0], &X2[1],
                                               &X2[2], &F[0], &F[1], &F[2], &E[0], &E[1], &E[2], &L1[s], &L1[t], &D[0],
                                               &D[1], &fIA[s], &fIA[t], &fIJ[s], &fIJ[t], &fAB[s], &fAB[t], occ_s, o_s,
                                               occ_t, o_t, vir_s, v_s, vir_t, v_t, 0.0, true);
                            }

                            /* All of these have been divided by D, so multiply by it once */
                            const int i = I - o_s[Gi], j = J - o_s[Gj], k = K - o_t[Gk];
                            const double dijk =
                                fIJ[s].matrix[Gi][i][i] + fIJ[s].matrix[Gj][j][j] + fIJ[t].matrix[Gk][k][k];
                            for (int Gab = 0; Gab < nirreps; Gab++) {
                                const int Gc = Gab ^ Gijk;
                                for (int ab = 0; ab < AB->coltot[Gab]; ab++) {
                                    const int A = AB->colorb[Gab][ab][0], B = AB->colorb[Gab][ab][1];
                                    const int Ga = AB->rsym[A], Gb = AB->ssym[B], a = A - v_s[Ga], b = B - v_s[Gb];
                                    const double dijkab = dijk - fAB[s].matrix[Ga][a][a] - fAB[s].matrix[Gb][b][b];
                                    for (int c = 0; c < vir_t[Gc]; c++)
                                        energy += WT[Gab][ab][c] * (WL[Gab][ab][c] + VL[Gab][ab][c]) *
                                                  (dijkab - fAB[t].matrix[Gc][c][c]);
                                }
                            }
                        }
                    }
                }

                for (auto *X : {&WT, &WL, &VL})
                    for (int h = 0; h < nirreps; h++)
                        global_dpd_->free_dpd_block((*X)[h], AB->coltot[h], vir_t[h ^ Gijk]);
            }
        }
    }

    for (auto *buf : incore) {
        for (int h = 0; h < nirreps; h++) global_dpd_->buf4_mat_irrep_close(buf, h);
        global_dpd_->buf4_close(buf);
    }
    for (int x = 0; x < nbufs; x++) global_dpd_->buf4_close(&F[x]);
    for (int x = 0; x < 2; x++)
        for (auto *file : {&fIJ[x], &fAB[x], &fIA[x], &L1[x]}) global_dpd_->file2_close(file);

    return energy / (s == t ? 6.0 : 2.0);
}

double EaT_UHF() {
    if (params.dertype != 0) throw PsiException("UHF-CCSD(aT) gradients are not available", __FILE__, __LINE__);

    /* cclambda updates LIjAb but not LiJaB after its last iteration, so LiJaB must be regenerated. */
    dpdbuf4 L2;
    global_dpd_->buf4_init(&L2, PSIF_CC_LAMBDA, 0, 22, 28, 22, 28, 0, "LIjAb");
    global_dpd_->buf4_sort(&L2, PSIF_CC_LAMBDA, qpsr, 23, 29, "LiJaB");
    global_dpd_->buf4_close(&L2);

    const int spins[4][2] = {{0, 0}, {1, 1}, {0, 1}, {1, 0}};
    const char *names[4] = {"AAA", "BBB", "AAB", "ABB"};
    double ET = 0.0;
    for (int n = 0; n < 4; n++) {
        const double contribution = EaT_UHF_spin_case(spins[n][0], spins[n][1]);
        outfile->Printf("    %s (aT) energy                            = %20.15f\n", names[n], contribution);
        ET += contribution;
    }
    return ET;
}

}  // namespace cctriples
}  // namespace psi
