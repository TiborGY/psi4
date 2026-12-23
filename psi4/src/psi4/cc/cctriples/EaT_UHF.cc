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
    \brief Asymmetric triples correction, (aT) a.k.a. Lambda-(T), for UHF and semicanonical ROHF references
*/

/* For each spin case, the contribution to the a-CCSD(T) energy is
**
**   E = p * sum_IJK sum_ABC W(T2) * [W(L2) + V(L1, L2)] / D
**
** where W(X2) are the connected triples built from the doubles X2, V(L1, L2) are the disconnected triples
** L1 * <JK||BC> + fIA * L2, and D = fII + fJJ + fKK - fAA - fBB - fCC.  With T1 and T2 in place of L1 and L2, this is
** the usual (T) energy evaluated by the ET_UHF_*() functions.  The fIA term only matters for ROHF references.
**
** The triples come from the same builders that the (T) gradients use, called once with T and once with Lambda.
*/

#include <vector>

#include "psi4/libdpd/dpd.h"
#include "psi4/psifiles.h"

#include "MOInfo.h"
#include "Params.h"
#include "globals.h"

namespace psi {
namespace cctriples {

void T3_UHF_AAA_incore(double ***W, double ***V, int disc, int nirreps, int I, int Gi, int J, int Gj, int K, int Gk,
                       dpdbuf4 *C2, dpdbuf4 *F, dpdbuf4 *E, dpdfile2 *C1, dpdbuf4 *D, dpdfile2 *fIA, dpdfile2 *fIJ,
                       dpdfile2 *fAB, Dimension const &occpi, int *occ_off, Dimension const &virtpi, int *vir_off,
                       double omega);

void T3_UHF_AAB_incore(double ***W, double ***V, int disc, int nirreps, int I, int Gi, int J, int Gj, int K, int Gk,
                       dpdbuf4 *T2AA, dpdbuf4 *T2AB, dpdbuf4 *T2BA, dpdbuf4 *FAA, dpdbuf4 *FAB, dpdbuf4 *FBA,
                       dpdbuf4 *EAA, dpdbuf4 *EAB, dpdbuf4 *EBA, dpdfile2 *T1A, dpdfile2 *T1B, dpdbuf4 *DAA,
                       dpdbuf4 *DAB, dpdfile2 *fIA, dpdfile2 *fia, dpdfile2 *fIJ, dpdfile2 *fij, dpdfile2 *fAB,
                       dpdfile2 *fab, Dimension const &aoccpi, int *aocc_off, Dimension const &boccpi, int *bocc_off,
                       Dimension const &avirtpi, int *avir_off, Dimension const &bvirtpi, int *bvir_off, double omega);

namespace {

/* Read all irreps of the given (already initialized) quantities into core */
void EaT_load(const std::vector<dpdfile2 *> &files, const std::vector<dpdbuf4 *> &bufs) {
    for (auto *file : files) {
        global_dpd_->file2_mat_init(file);
        global_dpd_->file2_mat_rd(file);
    }
    for (auto *buf : bufs) {
        for (int h = 0; h < moinfo.nirreps; h++) {
            global_dpd_->buf4_mat_irrep_init(buf, h);
            global_dpd_->buf4_mat_irrep_rd(buf, h);
        }
    }
}

/* Undo EaT_load() and close the quantities */
void EaT_release(const std::vector<dpdfile2 *> &files, const std::vector<dpdbuf4 *> &bufs) {
    for (auto *file : files) {
        global_dpd_->file2_mat_close(file);
        global_dpd_->file2_close(file);
    }
    for (auto *buf : bufs) {
        for (int h = 0; h < moinfo.nirreps; h++) global_dpd_->buf4_mat_irrep_close(buf, h);
        global_dpd_->buf4_close(buf);
    }
}

/* Triples for a fixed IJK, stored as [Gab][ab][c].  A and B have the same spin, while C may differ. */
class EaT_Triples {
    std::vector<double **> blocks_;
    const dpdparams4 *ab_;
    const Dimension &cpi_;
    int Gijk_;

   public:
    EaT_Triples(const dpdparams4 *ab, const Dimension &cpi, int Gijk)
        : blocks_(moinfo.nirreps), ab_(ab), cpi_(cpi), Gijk_(Gijk) {
        for (int Gab = 0; Gab < moinfo.nirreps; Gab++)
            blocks_[Gab] = global_dpd_->dpd_block_matrix(ab_->coltot[Gab], cpi_[Gab ^ Gijk_]);
    }
    ~EaT_Triples() {
        for (int Gab = 0; Gab < moinfo.nirreps; Gab++)
            global_dpd_->free_dpd_block(blocks_[Gab], ab_->coltot[Gab], cpi_[Gab ^ Gijk_]);
    }
    EaT_Triples(const EaT_Triples &) = delete;
    EaT_Triples &operator=(const EaT_Triples &) = delete;

    double ***data() { return blocks_.data(); }
    double **operator[](int Gab) const { return blocks_[Gab]; }
};

/* sum_ABC W(T2) * [W(L2) + V(L1, L2)] / D for a fixed IJK.  The builders have already divided each of the three by D,
** so one factor of D must be restored. */
double EaT_contract(const EaT_Triples &WT, const EaT_Triples &WL, const EaT_Triples &VL, double dijk, int Gijk,
                    const dpdparams4 *ab_params, const dpdfile2 &fAB, const int *ab_off, const dpdfile2 &fCC,
                    const Dimension &cpi) {
    double energy = 0.0;

    for (int Gab = 0; Gab < moinfo.nirreps; Gab++) {
        int Gc = Gab ^ Gijk;

        for (int ab = 0; ab < ab_params->coltot[Gab]; ab++) {
            int A = ab_params->colorb[Gab][ab][0];
            int B = ab_params->colorb[Gab][ab][1];
            int Ga = ab_params->rsym[A];
            int Gb = ab_params->ssym[B];
            int a = A - ab_off[Ga];
            int b = B - ab_off[Gb];
            double dijkab = dijk - fAB.matrix[Ga][a][a] - fAB.matrix[Gb][b][b];

            for (int c = 0; c < cpi[Gc]; c++)
                energy += WT[Gab][ab][c] * (WL[Gab][ab][c] + VL[Gab][ab][c]) * (dijkab - fCC.matrix[Gc][c][c]);
        }
    }

    return energy;
}

/* AAA (alpha = true) or BBB (alpha = false) contribution */
double EaT_UHF_same_spin(bool alpha) {
    const int nirreps = moinfo.nirreps;
    const Dimension &occpi = alpha ? moinfo.aoccpi : moinfo.boccpi;
    const Dimension &virtpi = alpha ? moinfo.avirtpi : moinfo.bvirtpi;
    int *occ_off = alpha ? moinfo.aocc_off : moinfo.bocc_off;
    int *vir_off = alpha ? moinfo.avir_off : moinfo.bvir_off;

    dpdfile2 fIJ, fAB, fIA, L1;
    dpdbuf4 T2, L2, E, D, F;

    if (alpha) {
        global_dpd_->file2_init(&fIJ, PSIF_CC_OEI, 0, 0, 0, "fIJ");
        global_dpd_->file2_init(&fAB, PSIF_CC_OEI, 0, 1, 1, "fAB");
        global_dpd_->file2_init(&fIA, PSIF_CC_OEI, 0, 0, 1, "fIA");
        global_dpd_->file2_init(&L1, PSIF_CC_LAMBDA, 0, 0, 1, "LIA");
        global_dpd_->buf4_init(&T2, PSIF_CC_TAMPS, 0, 0, 5, 2, 7, 0, "tIJAB");
        global_dpd_->buf4_init(&L2, PSIF_CC_LAMBDA, 0, 0, 5, 2, 7, 0, "LIJAB");
        global_dpd_->buf4_init(&E, PSIF_CC_EINTS, 0, 0, 20, 2, 20, 0, "E <IJ||KA> (I>J,KA)");
        global_dpd_->buf4_init(&D, PSIF_CC_DINTS, 0, 0, 5, 0, 5, 0, "D <IJ||AB>");
        global_dpd_->buf4_init(&F, PSIF_CC_FINTS, 0, 20, 5, 20, 5, 1, "F <IA|BC>");
    } else {
        global_dpd_->file2_init(&fIJ, PSIF_CC_OEI, 0, 2, 2, "fij");
        global_dpd_->file2_init(&fAB, PSIF_CC_OEI, 0, 3, 3, "fab");
        global_dpd_->file2_init(&fIA, PSIF_CC_OEI, 0, 2, 3, "fia");
        global_dpd_->file2_init(&L1, PSIF_CC_LAMBDA, 0, 2, 3, "Lia");
        global_dpd_->buf4_init(&T2, PSIF_CC_TAMPS, 0, 10, 15, 12, 17, 0, "tijab");
        global_dpd_->buf4_init(&L2, PSIF_CC_LAMBDA, 0, 10, 15, 12, 17, 0, "Lijab");
        global_dpd_->buf4_init(&E, PSIF_CC_EINTS, 0, 10, 30, 12, 30, 0, "E <ij||ka> (i>j,ka)");
        global_dpd_->buf4_init(&D, PSIF_CC_DINTS, 0, 10, 15, 10, 15, 0, "D <ij||ab>");
        global_dpd_->buf4_init(&F, PSIF_CC_FINTS, 0, 30, 15, 30, 15, 1, "F <ia|bc>");
    }

    const std::vector<dpdfile2 *> files = {&fIJ, &fAB, &fIA, &L1};
    const std::vector<dpdbuf4 *> bufs = {&T2, &L2, &E, &D};
    EaT_load(files, bufs);

    double energy = 0.0;

    for (int Gi = 0; Gi < nirreps; Gi++) {
        for (int Gj = 0; Gj < nirreps; Gj++) {
            for (int Gk = 0; Gk < nirreps; Gk++) {
                if (!occpi[Gi] || !occpi[Gj] || !occpi[Gk]) continue;

                int Gijk = Gi ^ Gj ^ Gk;
                EaT_Triples WT(F.params, virtpi, Gijk), WL(F.params, virtpi, Gijk), VL(F.params, virtpi, Gijk);

                for (int i = 0; i < occpi[Gi]; i++) {
                    int I = occ_off[Gi] + i;
                    for (int j = 0; j < occpi[Gj]; j++) {
                        int J = occ_off[Gj] + j;
                        if (I <= J) continue;
                        for (int k = 0; k < occpi[Gk]; k++) {
                            int K = occ_off[Gk] + k;
                            if (J <= K) continue;

                            T3_UHF_AAA_incore(WT.data(), nullptr, 0, nirreps, I, Gi, J, Gj, K, Gk, &T2, &F, &E, nullptr,
                                              nullptr, nullptr, &fIJ, &fAB, occpi, occ_off, virtpi, vir_off, 0.0);
                            T3_UHF_AAA_incore(WL.data(), VL.data(), 1, nirreps, I, Gi, J, Gj, K, Gk, &L2, &F, &E, &L1,
                                              &D, &fIA, &fIJ, &fAB, occpi, occ_off, virtpi, vir_off, 0.0);

                            double dijk = fIJ.matrix[Gi][i][i] + fIJ.matrix[Gj][j][j] + fIJ.matrix[Gk][k][k];
                            energy += EaT_contract(WT, WL, VL, dijk, Gijk, F.params, fAB, vir_off, fAB, virtpi);
                        }
                    }
                }
            }
        }
    }

    EaT_release(files, bufs);
    global_dpd_->buf4_close(&F);

    return energy / 6.0;
}

/* AAB (alpha = true) or BBA (alpha = false) contribution.  Below, "1" is the spin of the like-spin electrons (I, J, A,
** and B), and "2" is the spin of the remaining one (K and C). */
double EaT_UHF_mixed_spin(bool alpha) {
    const int nirreps = moinfo.nirreps;
    const Dimension &occpi1 = alpha ? moinfo.aoccpi : moinfo.boccpi;
    const Dimension &occpi2 = alpha ? moinfo.boccpi : moinfo.aoccpi;
    const Dimension &virtpi1 = alpha ? moinfo.avirtpi : moinfo.bvirtpi;
    const Dimension &virtpi2 = alpha ? moinfo.bvirtpi : moinfo.avirtpi;
    int *occ_off1 = alpha ? moinfo.aocc_off : moinfo.bocc_off;
    int *occ_off2 = alpha ? moinfo.bocc_off : moinfo.aocc_off;
    int *vir_off1 = alpha ? moinfo.avir_off : moinfo.bvir_off;
    int *vir_off2 = alpha ? moinfo.bvir_off : moinfo.avir_off;

    dpdfile2 fIJ1, fIJ2, fAB1, fAB2, fIA1, fIA2, L1_1, L1_2;
    dpdbuf4 T2_11, T2_12, T2_21, L2_11, L2_12, L2_21;
    dpdbuf4 E_11, E_12, E_21, D_11, D_12, F_11, F_12, F_21;

    if (alpha) {
        global_dpd_->file2_init(&fIJ1, PSIF_CC_OEI, 0, 0, 0, "fIJ");
        global_dpd_->file2_init(&fIJ2, PSIF_CC_OEI, 0, 2, 2, "fij");
        global_dpd_->file2_init(&fAB1, PSIF_CC_OEI, 0, 1, 1, "fAB");
        global_dpd_->file2_init(&fAB2, PSIF_CC_OEI, 0, 3, 3, "fab");
        global_dpd_->file2_init(&fIA1, PSIF_CC_OEI, 0, 0, 1, "fIA");
        global_dpd_->file2_init(&fIA2, PSIF_CC_OEI, 0, 2, 3, "fia");
        global_dpd_->file2_init(&L1_1, PSIF_CC_LAMBDA, 0, 0, 1, "LIA");
        global_dpd_->file2_init(&L1_2, PSIF_CC_LAMBDA, 0, 2, 3, "Lia");

        global_dpd_->buf4_init(&T2_11, PSIF_CC_TAMPS, 0, 0, 5, 2, 7, 0, "tIJAB");
        global_dpd_->buf4_init(&T2_12, PSIF_CC_TAMPS, 0, 22, 28, 22, 28, 0, "tIjAb");
        global_dpd_->buf4_init(&T2_21, PSIF_CC_TAMPS, 0, 23, 29, 23, 29, 0, "tiJaB");
        global_dpd_->buf4_init(&L2_11, PSIF_CC_LAMBDA, 0, 0, 5, 2, 7, 0, "LIJAB");
        global_dpd_->buf4_init(&L2_12, PSIF_CC_LAMBDA, 0, 22, 28, 22, 28, 0, "LIjAb");
        global_dpd_->buf4_init(&L2_21, PSIF_CC_LAMBDA, 0, 23, 29, 23, 29, 0, "LiJaB");
        global_dpd_->buf4_init(&E_11, PSIF_CC_EINTS, 0, 0, 20, 2, 20, 0, "E <IJ||KA> (I>J,KA)");
        global_dpd_->buf4_init(&E_12, PSIF_CC_EINTS, 0, 22, 24, 22, 24, 0, "E <Ij|Ka>");
        global_dpd_->buf4_init(&E_21, PSIF_CC_EINTS, 0, 23, 27, 23, 27, 0, "E <iJ|kA>");
        global_dpd_->buf4_init(&D_11, PSIF_CC_DINTS, 0, 0, 5, 0, 5, 0, "D <IJ||AB>");
        global_dpd_->buf4_init(&D_12, PSIF_CC_DINTS, 0, 22, 28, 22, 28, 0, "D <Ij|Ab>");
        global_dpd_->buf4_init(&F_11, PSIF_CC_FINTS, 0, 20, 5, 20, 5, 1, "F <IA|BC>");
        global_dpd_->buf4_init(&F_12, PSIF_CC_FINTS, 0, 24, 28, 24, 28, 0, "F <Ia|Bc>");
        global_dpd_->buf4_init(&F_21, PSIF_CC_FINTS, 0, 27, 29, 27, 29, 0, "F <iA|bC>");
    } else {
        global_dpd_->file2_init(&fIJ1, PSIF_CC_OEI, 0, 2, 2, "fij");
        global_dpd_->file2_init(&fIJ2, PSIF_CC_OEI, 0, 0, 0, "fIJ");
        global_dpd_->file2_init(&fAB1, PSIF_CC_OEI, 0, 3, 3, "fab");
        global_dpd_->file2_init(&fAB2, PSIF_CC_OEI, 0, 1, 1, "fAB");
        global_dpd_->file2_init(&fIA1, PSIF_CC_OEI, 0, 2, 3, "fia");
        global_dpd_->file2_init(&fIA2, PSIF_CC_OEI, 0, 0, 1, "fIA");
        global_dpd_->file2_init(&L1_1, PSIF_CC_LAMBDA, 0, 2, 3, "Lia");
        global_dpd_->file2_init(&L1_2, PSIF_CC_LAMBDA, 0, 0, 1, "LIA");

        global_dpd_->buf4_init(&T2_11, PSIF_CC_TAMPS, 0, 10, 15, 12, 17, 0, "tijab");
        global_dpd_->buf4_init(&T2_12, PSIF_CC_TAMPS, 0, 23, 29, 23, 29, 0, "tiJaB");
        global_dpd_->buf4_init(&T2_21, PSIF_CC_TAMPS, 0, 22, 28, 22, 28, 0, "tIjAb");
        global_dpd_->buf4_init(&L2_11, PSIF_CC_LAMBDA, 0, 10, 15, 12, 17, 0, "Lijab");
        global_dpd_->buf4_init(&L2_12, PSIF_CC_LAMBDA, 0, 23, 29, 23, 29, 0, "LiJaB");
        global_dpd_->buf4_init(&L2_21, PSIF_CC_LAMBDA, 0, 22, 28, 22, 28, 0, "LIjAb");
        global_dpd_->buf4_init(&E_11, PSIF_CC_EINTS, 0, 10, 30, 12, 30, 0, "E <ij||ka> (i>j,ka)");
        global_dpd_->buf4_init(&E_12, PSIF_CC_EINTS, 0, 23, 27, 23, 27, 0, "E <iJ|kA>");
        global_dpd_->buf4_init(&E_21, PSIF_CC_EINTS, 0, 22, 24, 22, 24, 0, "E <Ij|Ka>");
        global_dpd_->buf4_init(&D_11, PSIF_CC_DINTS, 0, 10, 15, 10, 15, 0, "D <ij||ab>");
        global_dpd_->buf4_init(&D_12, PSIF_CC_DINTS, 0, 23, 29, 23, 29, 0, "D <iJ|aB>");
        global_dpd_->buf4_init(&F_11, PSIF_CC_FINTS, 0, 30, 15, 30, 15, 1, "F <ia|bc>");
        global_dpd_->buf4_init(&F_12, PSIF_CC_FINTS, 0, 27, 29, 27, 29, 0, "F <iA|bC>");
        global_dpd_->buf4_init(&F_21, PSIF_CC_FINTS, 0, 24, 28, 24, 28, 0, "F <Ia|Bc>");
    }

    const std::vector<dpdfile2 *> files = {&fIJ1, &fIJ2, &fAB1, &fAB2, &fIA1, &fIA2, &L1_1, &L1_2};
    const std::vector<dpdbuf4 *> bufs = {&T2_11, &T2_12, &T2_21, &L2_11, &L2_12, &L2_21,
                                         &E_11,  &E_12,  &E_21,  &D_11,  &D_12};
    EaT_load(files, bufs);

    double energy = 0.0;

    for (int Gi = 0; Gi < nirreps; Gi++) {
        for (int Gj = 0; Gj < nirreps; Gj++) {
            for (int Gk = 0; Gk < nirreps; Gk++) {
                if (!occpi1[Gi] || !occpi1[Gj] || !occpi2[Gk]) continue;

                int Gijk = Gi ^ Gj ^ Gk;
                EaT_Triples WT(F_11.params, virtpi2, Gijk), WL(F_11.params, virtpi2, Gijk),
                    VL(F_11.params, virtpi2, Gijk);

                for (int i = 0; i < occpi1[Gi]; i++) {
                    int I = occ_off1[Gi] + i;
                    for (int j = 0; j < occpi1[Gj]; j++) {
                        int J = occ_off1[Gj] + j;
                        if (I <= J) continue;
                        for (int k = 0; k < occpi2[Gk]; k++) {
                            int K = occ_off2[Gk] + k;

                            T3_UHF_AAB_incore(WT.data(), nullptr, 0, nirreps, I, Gi, J, Gj, K, Gk, &T2_11, &T2_12,
                                              &T2_21, &F_11, &F_12, &F_21, &E_11, &E_12, &E_21, nullptr, nullptr,
                                              nullptr, nullptr, nullptr, nullptr, &fIJ1, &fIJ2, &fAB1, &fAB2, occpi1,
                                              occ_off1, occpi2, occ_off2, virtpi1, vir_off1, virtpi2, vir_off2, 0.0);
                            T3_UHF_AAB_incore(WL.data(), VL.data(), 1, nirreps, I, Gi, J, Gj, K, Gk, &L2_11, &L2_12,
                                              &L2_21, &F_11, &F_12, &F_21, &E_11, &E_12, &E_21, &L1_1, &L1_2, &D_11,
                                              &D_12, &fIA1, &fIA2, &fIJ1, &fIJ2, &fAB1, &fAB2, occpi1, occ_off1, occpi2,
                                              occ_off2, virtpi1, vir_off1, virtpi2, vir_off2, 0.0);

                            double dijk = fIJ1.matrix[Gi][i][i] + fIJ1.matrix[Gj][j][j] + fIJ2.matrix[Gk][k][k];
                            energy += EaT_contract(WT, WL, VL, dijk, Gijk, F_11.params, fAB1, vir_off1, fAB2, virtpi2);
                        }
                    }
                }
            }
        }
    }

    EaT_release(files, bufs);
    global_dpd_->buf4_close(&F_11);
    global_dpd_->buf4_close(&F_12);
    global_dpd_->buf4_close(&F_21);

    return energy / 2.0;
}

}  // namespace

double EaT_UHF_AAA() { return EaT_UHF_same_spin(true); }

double EaT_UHF_BBB() { return EaT_UHF_same_spin(false); }

double EaT_UHF_AAB() { return EaT_UHF_mixed_spin(true); }

double EaT_UHF_ABB() { return EaT_UHF_mixed_spin(false); }

}  // namespace cctriples
}  // namespace psi
