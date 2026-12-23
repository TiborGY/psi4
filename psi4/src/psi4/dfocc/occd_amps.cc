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

#include "psi4/libqt/qt.h"
#include "defines.h"
#include "dfocc.h"

namespace psi {
namespace dfoccwave {

// Building blocks of the orbital-optimized CCD (OCCD) macro-iterations.
//
// T2 and L2 live on disk between steps, where oo_diis() may extrapolate them together with the orbital rotations.
// For RHF the CCD kernels work on the in-core members t2 and l2, which are valid only inside these functions.
// The UHF kernels read and write the amplitudes themselves.

//======================================================================
//    Update T2 and then L2, once each
//======================================================================
void DFOCC::occd_amps() {
    malloc_mo_df_ints();

    // T2
    timer_on("T2");
    if (reference_ == "RESTRICTED") {
        t2 = std::make_shared<Tensor2d>("T2 (IA|JB)", naoccA, navirA, naoccA, navirA);
        t2->read_symm(psio_, PSIF_DFOCC_AMPS);
    }
    ccd_3index_intr();
    ccd_F_intr();
    ccd_t2_amps();
    if (reference_ == "RESTRICTED") t2->write_symm(psio_, PSIF_DFOCC_AMPS);
    timer_off("T2");

    // L2: all intermediates have to be rebuilt from the new T2
    timer_on("L2");
    ccd_3index_intr();
    ccd_F_intr();
    ccdl_W_intr();
    if (reference_ == "RESTRICTED") {
        t2.reset();
        l2 = std::make_shared<Tensor2d>("L2 (IA|JB)", naoccA, navirA, naoccA, navirA);
        l2->read_symm(psio_, PSIF_DFOCC_AMPS);
    }
    ccdl_3index_intr();
    ccdl_l2_amps();
    if (reference_ == "RESTRICTED") {
        l2->write_symm(psio_, PSIF_DFOCC_AMPS);
        l2.reset();
    }
    timer_off("L2");

    reset_mo_df_ints();
}  // end occd_amps

//======================================================================
//    Unrelaxed response PDMs, from the intermediates of occd_amps
//======================================================================
void DFOCC::occd_pdms() {
    timer_on("CCD PDM intr");
    malloc_mo_df_ints();
    if (reference_ == "RESTRICTED") {
        l2 = std::make_shared<Tensor2d>("L2 (IA|JB)", naoccA, navirA, naoccA, navirA);
        l2->read_symm(psio_, PSIF_DFOCC_AMPS);
    }
    ccd_pdm_3index_intr();
    if (reference_ == "RESTRICTED") l2.reset();
    ccd_pdm_yQia();
    reset_mo_df_ints();
    timer_off("CCD PDM intr");

    ccd_opdm();
    ccd_tpdm();
    sep_tpdm_cc();
}  // end occd_pdms

}  // namespace dfoccwave
}  // namespace psi
