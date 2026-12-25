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
    \ingroup CCDENSITY
    \brief Enter brief description of file here
*/
#include <cstdio>
#include "globals.h"
namespace psi {
namespace ccdensity {

void V_build();
void Gijkl();
void Gabcd();
void Gibja();
void Gijka();
void Gciab();
void Gijab();
void add_triples();

/* twopdm(): Computes all contributions to the two-particle density
** matrix for CC-like wave functions.
**
** Note that the contractions evaluated in the functions below
** actually build the bra-ket symmetrized two-particle density:
**
** Gamma'(pq,rs) = 1/2 [Gamma(pq,rs) + Gamma(rs,pq)],
**
** where Gamma(pq,rs) is the original, non-bra-ket-symmetric
** expression.  This is done to satisfy the
**
** TDC, July 2002
*/

void twopdm() {
    /*  V_build(); */
    Gijkl();
    Gabcd();
    Gijka();
    Gciab();
    Gibja();
    Gijab();
    if (params.wfn == "CCSD_AT") add_triples();
}

/* add_triples(): Adds the contributions of the triples to the two-particle density matrix of closed-shell a-CCSD(T).
** cctriples computes the alpha-beta spin case only. The others, needed since everything else is treated as ROHF (see
** get_params), follow from it, e.g. G(IJ,KA) = G(Ij,Ka) - G(Ji,Ka).
*/
void add_triples() {
    const struct {
        const char *label; /* contribution of the triples */
        int file, pq, rs, pq_packed, rs_packed;
        enum indices swap; /* to antisymmetrize */
        double factor;
        const char *AA, *BB, *AB, *BA;
    } blocks[] = {{"GIjAb(T)", PSIF_CC_DINTS, 0, 5, 2, 7, pqsr, 0.5, "GIJAB", "Gijab", "GIjAb", nullptr},
                  {"GIjKa(T)", PSIF_CC_EINTS, 0, 10, 2, 10, qprs, -0.5, "GIJKA", "Gijka", "GIjKa", "GiJkA"},
                  {"GCiAb(T)", PSIF_CC_FINTS, 11, 5, 11, 7, pqsr, 0.5, "GCIAB", "Gciab", "GCiAb", "GcIaB"}};

    for (const auto &block : blocks) {
        dpdbuf4 G, GT;
        global_dpd_->buf4_init(&GT, block.file, 0, block.pq, block.rs, block.pq, block.rs, 0, block.label);
        global_dpd_->buf4_copy(&GT, PSIF_CC_TMP0, block.label);
        global_dpd_->buf4_sort_axpy(&GT, PSIF_CC_TMP0, block.swap, block.pq, block.rs, block.label, -1.0);
        for (const char *label : {block.AB, block.BA}) {
            if (!label) continue;
            global_dpd_->buf4_init(&G, PSIF_CC_GAMMA, 0, block.pq, block.rs, block.pq, block.rs, 0, label);
            global_dpd_->buf4_axpy(&GT, &G, block.factor);
            global_dpd_->buf4_close(&G);
        }
        global_dpd_->buf4_close(&GT);

        const int pq = block.pq_packed, rs = block.rs_packed;
        global_dpd_->buf4_init(&GT, PSIF_CC_TMP0, 0, pq, rs, block.pq, block.rs, 0, block.label);
        for (const char *label : {block.AA, block.BB}) {
            global_dpd_->buf4_init(&G, PSIF_CC_GAMMA, 0, pq, rs, pq, rs, 0, label);
            global_dpd_->buf4_axpy(&GT, &G, block.factor);
            global_dpd_->buf4_close(&G);
        }
        global_dpd_->buf4_close(&GT);
    }
}

}  // namespace ccdensity
}  // namespace psi
