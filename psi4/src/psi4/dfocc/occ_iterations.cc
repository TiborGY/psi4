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

#include "defines.h"
#include "dfocc.h"

#include "psi4/libqt/qt.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/writer.h"
#include "psi4/libmints/writer_file_prefix.h"
#include "psi4/libpsi4util/process.h"
#include "psi4/liboptions/liboptions.h"

using namespace psi;

namespace psi {
namespace dfoccwave {

void DFOCC::occ_iterations() {
    outfile->Printf("\n");
    outfile->Printf(" ============================================================================== \n");
    if (wfn_type_ == "DF-OMP2" && do_cd == "FALSE")
        outfile->Printf(" ================ Performing DF-OMP2 iterations... ============================ \n");
    else if (wfn_type_ == "DF-OMP3" && do_cd == "FALSE")
        outfile->Printf(" ================ Performing DF-OMP3 iterations... ============================ \n");
    else if (wfn_type_ == "DF-OMP2.5" && do_cd == "FALSE")
        outfile->Printf(" ================ Performing DF-OMP2.5 iterations... ========================== \n");
    else if (wfn_type_ == "DF-OLCCD" && do_cd == "FALSE")
        outfile->Printf(" ================ Performing DF-OLCCD iterations... =========================== \n");
    else if (wfn_type_ == "DF-OREMP" && do_cd == "FALSE")
        outfile->Printf(" ================ Performing DF-OREMP iterations... =========================== \n");
    else if (wfn_type_ == "DF-OCCD" && do_cd == "FALSE")
        outfile->Printf(" ================ Performing DF-OCCD iterations... ============================ \n");
    else if (wfn_type_ == "DF-OMP2" && do_cd == "TRUE")
        outfile->Printf(" ================ Performing CD-OMP2 iterations... ============================ \n");
    else if (wfn_type_ == "DF-OMP3" && do_cd == "TRUE")
        outfile->Printf(" ================ Performing CD-OMP3 iterations... ============================ \n");
    else if (wfn_type_ == "DF-OMP2.5" && do_cd == "TRUE")
        outfile->Printf(" ================ Performing CD-OMP2.5 iterations... ============================ \n");
    else if (wfn_type_ == "DF-OLCCD" && do_cd == "TRUE")
        outfile->Printf(" ================ Performing CD-OLCCD iterations... ============================ \n");
    else if (wfn_type_ == "DF-OREMP" && do_cd == "TRUE")
        outfile->Printf(" ================ Performing CD-OREMP iterations... ============================ \n");
    outfile->Printf(" ============================================================================== \n");
    if (wfn_type_ == "DF-OMP2" && do_cd == "FALSE")
        outfile->Printf("\t            Minimizing DF-MP2-L Functional \n");
    else if (wfn_type_ == "DF-OMP3" && do_cd == "FALSE")
        outfile->Printf("\t            Minimizing DF-MP3-L Functional \n");
    else if (wfn_type_ == "DF-OMP2.5" && do_cd == "FALSE")
        outfile->Printf("\t            Minimizing DF-MP2.5-L Functional \n");
    else if (wfn_type_ == "DF-OLCCD" && do_cd == "FALSE")
        outfile->Printf("\t            Minimizing DF-LCCD-L Functional \n");
    else if (wfn_type_ == "DF-OREMP" && do_cd == "FALSE")
        outfile->Printf("\t            Minimizing DF-REMP-L Functional \n");
    else if (wfn_type_ == "DF-OCCD" && do_cd == "FALSE")
        outfile->Printf("\t            Minimizing DF-CCD-L Functional \n");
    else if (wfn_type_ == "DF-OMP2" && do_cd == "TRUE")
        outfile->Printf("\t            Minimizing CD-MP2-L Functional \n");
    else if (wfn_type_ == "DF-OMP3" && do_cd == "TRUE")
        outfile->Printf("\t            Minimizing CD-MP3-L Functional \n");
    else if (wfn_type_ == "DF-OMP2.5" && do_cd == "TRUE")
        outfile->Printf("\t            Minimizing CD-MP2.5-L Functional \n");
    else if (wfn_type_ == "DF-OLCCD" && do_cd == "TRUE")
        outfile->Printf("\t            Minimizing CD-LCCD-L Functional \n");
    else if (wfn_type_ == "DF-OREMP" && do_cd == "TRUE")
        outfile->Printf("\t            Minimizing CD-REMP-L Functional \n");
    outfile->Printf("\t            ------------------------------ \n");
    outfile->Printf(" Iter       E_total           DE           RMS MO Grad      MAX MO Grad      RMS T2    \n");
    outfile->Printf(" ----    ---------------    ----------     -----------      -----------     ---------- \n");

    //==========================================================================================
    //========================= NR iterations ==================================================
    //==========================================================================================
    itr_occ = 0;
    mu_ls = 0;
    conver = 1;  // Assuming that the MOs will be optimized.
    mo_optimized = 0;
    itr_diis = 0;
    ErempL = Emp2;

    // If diis?
    // if (noccA + noccB != 1) {
//    if (do_diis_ == 1) {
//        nvar = num_vecs + 1;
//        vecsA = std::make_shared<Tensor2d>("Alpha MO DIIS Vectors", num_vecs, nidpA);
//        errvecsA = std::make_shared<Tensor2d>("Alpha MO DIIS Error Vectors", num_vecs, nidpA);
//
//        if (reference_ == "UNRESTRICTED") {
//            vecsB = std::make_shared<Tensor2d>("Beta MO DIIS Vectors", num_vecs, nidpB);
//            errvecsB = std::make_shared<Tensor2d>("Beta MO DIIS Error Vectors", num_vecs, nidpB);
//        }
//    }
    //}

    // DIIS for the orbitals and the amplitudes together, see oo_diis()
    if (do_diis_ == 1)
        orbitalDIIS = std::make_shared<DIISManager>(cc_maxdiis_, "Orbital Optimized DIIS",
                                                    DIISManager::RemovalPolicy::LargestError,
                                                    DIISManager::StoragePolicy::OnDisk);



    //==========================================================================================
    //========================= Head of the Loop ===============================================
    //==========================================================================================
    double last_rms_wog;
    do {
        itr_occ++;
        last_rms_wog = rms_wog;

        //==========================================================================================
        //========================= New orbital step ===============================================
        //==========================================================================================
        timer_on("kappa orb rot");
        if (hess_type == "HF") {
            if (orb_resp_solver_ == "LINEQ")
                kappa_orb_resp();
            else if (orb_resp_solver_ == "PCG")
                kappa_orb_resp_pcg();
        } else
            kappa_diag_hess();
        timer_off("kappa orb rot");

        //==========================================================================================
        //========================= update mo coefficients =========================================
        //==========================================================================================
        timer_on("update_mo");
        update_mo();
        timer_off("update_mo");

        //==========================================================================================
        //========================= Trans TEI ======================================================
        //==========================================================================================
        // DF
        if (do_cd == "FALSE") {
            timer_on("DF CC Integrals");
            trans_corr();
            timer_off("DF CC Integrals");

            timer_on("DF REF Integrals");
            trans_ref();
            timer_off("DF REF Integrals");
        }  // end if (do_cd == "FALSE")

        // CD
        else if (do_cd == "TRUE") {
            timer_on("CD Trans");
            trans_cd();
            timer_off("CD Trans");
        }  // end if (do_cd == "TRUE")

        // Fock
        fock();

        // reference energy
        ref_energy();

        //==========================================================================================
        //========================= New Amplitudes =================================================
        //==========================================================================================
        if (wfn_type_ == "DF-OMP2")
            t2_1st_gen();

        else if (wfn_type_ == "DF-OMP3" || wfn_type_ == "DF-OMP2.5") {
            mp3_t2_1st_gen();
            timer_on("T2(2)");
            t2_2nd_gen();
            timer_off("T2(2)");
        }

        else if (wfn_type_ == "DF-OLCCD") {
            timer_on("T2");
            Fint_zero();
            lccd_t2_amps();
            timer_off("T2");
        }

        else if (wfn_type_ == "DF-OREMP") {
            timer_on("T2");
            Fint_zero();
            remp_t2_amps();
            timer_off("T2");
        }

        else if (wfn_type_ == "DF-OCCD")
            occd_amps_pdms();

        //==========================================================================================
        //========================= PDMs ===========================================================
        //==========================================================================================
        if (wfn_type_ == "DF-OMP2") {
            omp2_opdm();
            omp2_tpdm();
            separable_tpdm();
        }

        else if (wfn_type_ == "DF-OMP3" || wfn_type_ == "DF-OMP2.5") {
            mp3_pdm_3index_intr();
            omp3_opdm();
            omp3_tpdm();
            sep_tpdm_cc();
        }

        else if (wfn_type_ == "DF-OLCCD") {
            lccd_pdm_3index_intr();
            omp3_opdm();
            olccd_tpdm();
            sep_tpdm_cc();
        }

        else if (wfn_type_ == "DF-OREMP") {
            lccd_pdm_3index_intr();
            omp3_opdm();
            oremp_tpdm();
            sep_tpdm_cc();
        }

        //==========================================================================================
        //========================= GFM ============================================================
        //==========================================================================================
        if (wfn_type_ == "DF-OMP2") {
            gfock_vo();
            gfock_ov();
            gfock_oo();
            gfock_vv();
        }

        // else if (wfn_type_ == "DF-OMP3"  || wfn_type_ == "CD-OMP3") {
        else {
            gfock_cc_vo();
            gfock_cc_ov();
            gfock_cc_oo();
            gfock_cc_vv();
        }

        //==========================================================================================
        //========================= CCL ============================================================
        //==========================================================================================
        if (wfn_type_ == "DF-OMP2")
            mp2l_energy();
        else if (wfn_type_ == "DF-OMP3" || wfn_type_ == "DF-OMP2.5")
            mp3l_energy();
        else if (wfn_type_ == "DF-OLCCD" || wfn_type_ == "DF-OREMP" || wfn_type_ == "DF-OCCD")
            lccdl_energy();

        //==========================================================================================
        //========================= MO Grad ========================================================
        //==========================================================================================
        timer_on("MO Grad");
        mograd();
        timer_off("MO Grad");

        //==========================================================================================
        //========================= Print ==========================================================
        //==========================================================================================
        if (reference_ == "RESTRICTED") {
            nidp = nidpA;
            rms_wog = rms_wogA;
            biggest_mograd = biggest_mogradA;
            rms_kappa = rms_kappaA;
            biggest_kappa = biggest_kappaA;
        }

        else if (reference_ == "UNRESTRICTED") {
            nidp = MAX0(nidpA, nidpB);
            rms_wog = MAX0(rms_wogA, rms_wogB);
            biggest_mograd = MAX0(biggest_mogradA, biggest_mogradB);
            rms_kappa = MAX0(rms_kappaA, rms_kappaB);
            biggest_kappa = MAX0(biggest_kappaA, biggest_kappaB);
        }
        if (wfn_type_ == "DF-OCCD") rms_t2 = MAX0(rms_t2, rms_l2);

        if (wfn_type_ == "DF-OMP2") {
            outfile->Printf(" %3d     %12.10f  %12.2e   %12.2e     %12.2e    %12.2e \n", itr_occ, Emp2L, DE, rms_wog,
                            biggest_mograd, rms_t2);
        } else if (wfn_type_ == "DF-OMP3" || wfn_type_ == "DF-OMP2.5") {
            outfile->Printf(" %3d     %12.10f  %12.2e   %12.2e     %12.2e    %12.2e \n", itr_occ, Emp3L, DE, rms_wog,
                            biggest_mograd, rms_t2);
        } else if (wfn_type_ == "DF-OLCCD" || wfn_type_ == "DF-OREMP" || wfn_type_ == "DF-OCCD") {
            outfile->Printf(" %3d     %12.10f  %12.2e   %12.2e     %12.2e    %12.2e \n", itr_occ, ElccdL, DE, rms_wog,
                            biggest_mograd, rms_t2);
        }

        //==========================================================================================
        //========================= Convergence? ===================================================
        //==========================================================================================
        if (itr_occ >= mo_maxiter) {
            conver = 0;  // means MOs are NOT optimized
            break;
        }

        if (rms_wog >= DIVERGE) {
            throw PSIEXCEPTION("DF-OCC iterations are diverging");
        }

    } while (rms_wog >= tol_grad || biggest_mograd >= mograd_max || std::fabs(DE) >= tol_Eod || std::fabs(last_rms_wog - rms_wog) >= 10 * tol_Eod ||
             (wfn_type_ == "DF-OCCD" && rms_t2 >= tol_t2));

    if (conver == 1) {
        mo_optimized = 1;
        outfile->Printf("\n");
        outfile->Printf(" ============================================================================== \n");
        if (wfn_type_ == "DF-OMP2")
            outfile->Printf(" ======================== DF-OMP2 ITERATIONS ARE CONVERGED ==================== \n");
        else if (wfn_type_ == "DF-OMP3")
            outfile->Printf(" ======================== DF-OMP3 ITERATIONS ARE CONVERGED ==================== \n");
        else if (wfn_type_ == "DF-OMP2.5")
            outfile->Printf(" ======================== DF-OMP2.5 ITERATIONS ARE CONVERGED ================== \n");
        else if (wfn_type_ == "DF-OLCCD")
            outfile->Printf(" ======================== DF-OLCCD ITERATIONS ARE CONVERGED =================== \n");
        else if (wfn_type_ == "DF-OREMP")
            outfile->Printf(" ======================== DF-OREMP ITERATIONS ARE CONVERGED =================== \n");
        else if (wfn_type_ == "DF-OCCD")
            outfile->Printf(" ======================== DF-OCCD ITERATIONS ARE CONVERGED ==================== \n");
        outfile->Printf(" ============================================================================== \n");

    }

    else if (conver == 0) {
        if (wfn_type_ == "DF-OMP2")
            outfile->Printf("\n ======================== DF-OMP2 IS NOT CONVERGED IN %2d ITERATIONS ========== \n",
                            mo_maxiter);
        else if (wfn_type_ == "DF-OMP3")
            outfile->Printf("\n ======================== DF-OMP3 IS NOT CONVERGED IN %2d ITERATIONS ========== \n",
                            mo_maxiter);
        else if (wfn_type_ == "DF-OMP2.5")
            outfile->Printf("\n ======================== DF-OMP2.5 IS NOT CONVERGED IN %2d ITERATIONS ======== \n",
                            mo_maxiter);
        else if (wfn_type_ == "DF-OLCCD")
            outfile->Printf("\n ======================== DF-OLCCD IS NOT CONVERGED IN %2d ITERATIONS ========= \n",
                            mo_maxiter);
        else if (wfn_type_ == "DF-OREMP")
            outfile->Printf("\n ======================== DF-OREMP IS NOT CONVERGED IN %2d ITERATIONS ========= \n",
                            mo_maxiter);
        else if (wfn_type_ == "DF-OCCD")
            outfile->Printf("\n ======================== DF-OCCD IS NOT CONVERGED IN %2d ITERATIONS ========== \n",
                            mo_maxiter);

        throw PSIEXCEPTION("DF-OCC iterations did not converge");
    }

    if (do_diis_ == 1) {
      orbitalDIIS->delete_diis_file();
    }
}  // end occ_iterations

//=========================
// OCCD amplitudes and PDMs
//=========================
// Updates T2 and then L2, once each, and forms their response PDMs. The amplitudes are on disk between the calls,
// where oo_diis() may extrapolate them. Only the RHF kernels need them in core; the UHF ones do their own I/O.
void DFOCC::occd_amps_pdms() {
    malloc_mo_df_ints();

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

    // L2: rebuild all intermediates from the new T2
    timer_on("L2");
    ccd_3index_intr();
    ccd_F_intr();
    ccdl_init();
    ccdl_3index_intr();
    ccdl_l2_amps();
    if (reference_ == "RESTRICTED") l2->write_symm(psio_, PSIF_DFOCC_AMPS);
    timer_off("L2");

    timer_on("CCD PDM intr");
    if (reference_ == "UNRESTRICTED") ccdl_3index_intr();  // from the new L2; for RHF, ccd_pdm_3index_intr does it
    ccd_pdm_3index_intr();
    l2.reset();
    ccd_pdm_yQia();
    timer_off("CCD PDM intr");
    reset_mo_df_ints();

    ccd_opdm();
    ccd_tpdm();
    sep_tpdm_cc();
}  // end occd_amps_pdms

//=========================
// SAVE MOs to wfn
//=========================
void DFOCC::save_mo_to_wfn() {

    name_=wfn_type_;
    set_module("dfocc");

    // Save MOs to wfn_; We cannot semicanonicalize them, as we'd need to do the same to all MO-basis quantities
    SharedMatrix Ca = std::make_shared<Matrix>("Alpha MO Coefficients", nso_, nmo_);
    CmoA->to_shared_matrix(Ca);
    Ca_->copy(Ca);
    Ca.reset();

    if (reference_ == "UNRESTRICTED") {
        SharedMatrix Cb = std::make_shared<Matrix>("Beta MO Coefficients", nso_, nmo_);
        CmoB->to_shared_matrix(Cb);
        Cb_->copy(Cb);
        Cb.reset();
    }

}  // end save_mo_to_wfn

// do a coupled DIIS extrapolation of the amplitudes and orbital rotations
// as is done in the canonical case
void DFOCC::oo_diis() {
    if (!do_diis_) return;
    const bool uhf = (reference_ == "UNRESTRICTED");

    // The amplitudes of the method. An R in front of the name marks their residuals
    std::vector<std::string> names = {"T2"};  // OLCCD, OREMP
    if (wfn_type_ == "DF-OMP2")
        names = {"T2_1"};
    else if (wfn_type_ == "DF-OMP2.5" || wfn_type_ == "DF-OMP3")
        names = {"T2_1", "T2_2"};
    else if (wfn_type_ == "DF-OCCD")
        names = {"T2", "L2"};

    // RHF: one block with the full array. UHF: one block per spin case, packed as on disk
    std::vector<std::string> order = {wfn_type_ == "DF-OMP2" ? " (ia|jb)" : " (IA|JB)"};
    std::vector<int> rows = {naoccA * navirA}, cols = rows, orbs = {nidpA};
    if (uhf) {
        order = {" <IJ|AB>", " <ij|ab>", " <Ij|Ab>"};
        rows = {ntri_anti_ijAA, ntri_anti_ijBB, naoccA * naoccB};
        cols = {ntri_anti_abAA, ntri_anti_abBB, navirA * navirB};
        orbs = {nidpA, nidpB};
    }
    auto load = [&](const std::string& name) {
        auto M = std::make_shared<Matrix>(name, Dimension(rows), Dimension(cols));
        if (uhf) {
            for (int h = 0; h < 3; h++)
                psio_->read_entry(PSIF_DFOCC_AMPS, name + order[h], (char*)M->get_pointer(h), sizeof(double) * M->size(h));
        } else {
            Tensor2d T(name + order[0], naoccA, navirA, naoccA, navirA);
            T.read_symm(psio_, PSIF_DFOCC_AMPS);
            T.to_matrix(M);
        }
        return M;
    };
    auto orbital_vector = [&](const SharedTensor1d& A, const SharedTensor1d& B) {
        auto v = std::make_shared<Vector>("orbitals", Dimension(orbs));
        for (int i = 0; i < nidpA; i++) v->set(0, i, A->get(i));
        if (uhf)
            for (int i = 0; i < nidpB; i++) v->set(1, i, B->get(i));
        return v;
    };

    psio_->open(PSIF_DFOCC_AMPS, PSIO_OPEN_OLD);
    auto kappa = orbital_vector(kappa_barA, kappa_barB);
    std::vector<SharedMatrix> amps;
    {
        // The DIIS manager writes its own copies to disk, so nobody needs the residuals after this block
        py::list error, target;
        error.append(orbital_vector(wogA, wogB));
        target.append(kappa);
        for (const auto& name : names) {
            amps.push_back(load(name));
            target.append(amps.back());
            error.append(load("R" + name));
        }
        py::dict entry;
        entry["error"] = error;
        entry["target"] = target;
        orbitalDIIS->add_entry(entry);
    }

    if (orbitalDIIS->subspace_size() >= cc_mindiis_) {
        if (amps.size() == 1)
            orbitalDIIS->extrapolate(kappa.get(), amps[0].get());
        else
            orbitalDIIS->extrapolate(kappa.get(), amps[0].get(), amps[1].get());

        kappa_barA->set(kappa->pointer(0));
        if (uhf) kappa_barB->set(kappa->pointer(1));
        for (const auto& M : amps) {
            if (uhf) {
                for (int h = 0; h < 3; h++)
                    psio_->write_entry(PSIF_DFOCC_AMPS, M->name() + order[h], (char*)M->get_pointer(h), sizeof(double) * M->size(h));
            } else {
                Tensor2d T(M->name() + order[0], naoccA, navirA, naoccA, navirA);
                T.set2(M);
                T.write_symm(psio_, PSIF_DFOCC_AMPS);
            }
        }
        amps.clear();

        // The UHF kernels of OLCCD and OREMP read T2 from disk in a second order, too
        if (uhf && names == std::vector<std::string>{"T2"}) {
            const std::string order2[] = {" (IA|JB)", " (ia|jb)", " (IA|jb)"};
            const int occ[] = {naoccA, naoccB}, vir[] = {navirA, navirB};
            for (int h = 0; h < 3; h++) {
                const int s1 = (h == 1), s2 = (h != 0);  // the two spins
                auto T = std::make_shared<Tensor2d>("T2" + order[h], occ[s1], occ[s2], vir[s1], vir[s2]);
                auto U = std::make_shared<Tensor2d>("T2" + order2[h], occ[s1], vir[s1], occ[s2], vir[s2]);
                s1 == s2 ? T->read_anti_symm(psio_, PSIF_DFOCC_AMPS) : T->read(psio_, PSIF_DFOCC_AMPS);
                U->sort(1324, T, 1.0, 0.0);
                s1 == s2 ? U->write_symm(psio_, PSIF_DFOCC_AMPS) : U->write(psio_, PSIF_DFOCC_AMPS);
            }
        }
    }
    psio_->close(PSIF_DFOCC_AMPS, 1);
}  // end oo_diis


}  // namespace dfoccwave
}  // namespace psi
