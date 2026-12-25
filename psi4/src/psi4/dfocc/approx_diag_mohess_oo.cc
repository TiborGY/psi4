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

/** Standard library includes */
#include <cmath>
#include "dfocc.h"

namespace psi {
namespace dfoccwave {

// Approximate second derivatives for rotations of active occupied (i) with frozen core orbitals (j). These rotations do
// not change the HF energy. To leading order, the correlation energy contributes 2 (F_ii - F_jj) (G_jj - G_ii) for each
// spin. The constant stands for the other terms, which matter if i and j are close in energy (F 2s and Na 2p in NaF).
void DFOCC::approx_diag_mohess_oo() {
    auto form = [this](SharedTensor2d &A, SharedTensor2d &F, SharedTensor2d &G, int naocc, double occ) {
        for (int i = 0; i < naocc; i++) {
            for (int j = 0; j < nfrzc; j++) {
                double dF = F->get(i + nfrzc, i + nfrzc) - F->get(j, j);
                double dG = (G->get(j, j) - G->get(i + nfrzc, i + nfrzc)) / occ;
                A->set(i, j, 2.0 * std::fabs(dF * dG) + 0.05);
            }
        }
        if (print_ > 2) A->print();
    };

    if (reference_ == "RESTRICTED")
        form(AooA, FockA, G1, naoccA, 2.0);
    else {
        form(AooA, FockA, G1A, naoccA, 1.0);
        form(AooB, FockB, G1B, naoccB, 1.0);
    }
}  // end approx_diag_mohess_oo

}  // namespace dfoccwave
}  // namespace psi
