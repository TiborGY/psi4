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

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "psi4/libqt/qt.h"
#include "psi4/libfock/jk.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/vector.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/process.h"
#include "dfocc.h"

using namespace psi;

/*
 * SSD-OPMP3: same-spin damped, orbital Pade resummed MP3 of K. Bystrom, T. C. Berkelbach, and D. Hait,
 * J. Phys. Chem. Lett. 17, 14373 (2026).
 *
 * The energy of order n = 2, 3 from double excitations is the trace of a matrix over the occupied orbitals,
 *
 *   W(n)_ij = 1/8 \sum_{kab} [c(n-1)_ikab <jk||ab> + c(n-1)_jkab <ik||ab>],
 *
 * where c(1) and c(2) are the first- and second-order amplitudes. Pairs of electrons with the same spin (ss) and with
 * opposite spin (os) are resummed separately, which leads to the correlation energy
 *
 *   E = Tr P(W(2)_ss, x W(3)_ss) + Tr P(W(2)_os, W(3)_os),    P(A, B) = A (A - B)^-1 A,
 *
 * plus the MP2 energy of the single excitations. Here, x is OPMP3_SS_SCALE.
 */

namespace psi {
namespace dfoccwave {

namespace {

// W(2) and W(3) for the occupied orbitals of one spin
struct CorrelationMatrices {
    SharedTensor2d ss2, os2, ss3, os3;
};

// Tr P(A, x B) for symmetric A and B, from the eigenvalues of A and A - x B. A does not have to be negative definite,
// and in practice it can have positive eigenvalues close to zero. If an eigenvalue of 1 - x A^-1 B gets close to zero,
// the result diverges. `denominator` is lowered to the smallest of them.
double resum(const SharedTensor2d &A, const SharedTensor2d &B, double x, double &denominator) {
    const int norb = A->dim1();
    auto U = std::make_shared<Tensor2d>("Eigenvectors of A", norb, norb);
    auto a = std::make_shared<Tensor1d>("Eigenvalues of A", norb);
    A->diagonalize(U, a, 0.0);
    auto UBU = std::make_shared<Tensor2d>("U' B U", norb, norb);
    UBU->transform(B, U);

    std::vector<int> correlated;  // both matrices are zero for the other orbitals
    std::vector<int> relevant;    // for the energy, with a threshold in Hartree
    for (int i = 0; i < norb; i++) {
        if (std::fabs(a->get(i)) > 1.0e-14) correlated.push_back(i);
        if (a->get(i) < -1.0e-5) relevant.push_back(i);
    }

    if (correlated.empty()) return 0.0;

    const int n = correlated.size();
    auto C = std::make_shared<Tensor2d>("A - x B", n, n);
    auto V = std::make_shared<Tensor2d>("Eigenvectors of A - x B", n, n);
    auto c = std::make_shared<Tensor1d>("Eigenvalues of A - x B", n);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) C->set(i, j, -x * UBU->get(correlated[i], correlated[j]));
        C->add(i, i, a->get(correlated[i]));
    }
    C->diagonalize(V, c, 0.0);
    double trace = 0.0;
    for (int k = 0; k < n; k++) {
        double norm2 = 0.0;  // of A times eigenvector k
        for (int i = 0; i < n; i++) norm2 += std::pow(a->get(correlated[i]) * V->get(i, k), 2);
        trace += norm2 / c->get(k);
    }

    if (!relevant.empty()) {
        const int m = relevant.size();
        auto D = std::make_shared<Tensor2d>("1 - x A^-1 B, symmetrized", m, m);
        auto d = std::make_shared<Tensor1d>("Eigenvalues of 1 - x A^-1 B", m);
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < m; j++) {
                const int p = relevant[i], q = relevant[j];
                D->set(i, j, x * UBU->get(p, q) / std::sqrt(a->get(p) * a->get(q)));
            }
            D->add(i, i, 1.0);
        }
        D->diagonalize(std::make_shared<Tensor2d>("Eigenvectors of 1 - x A^-1 B", m, m), d, 0.0);
        denominator = std::min(denominator, d->get(0));  // ascending order
    }
    return trace;
}

}  // namespace

//======================================================================
//    SSD-OPMP3 Manager
//======================================================================
void DFOCC::ssd_opmp3_manager() {
    const bool restricted = reference_ == "RESTRICTED";
    const double x_ss = options_.get_double("OPMP3_SS_SCALE");

    timer_on("DF CC Integrals");
    df_corr();
    timer_off("DF CC Integrals");
    outfile->Printf("\tNumber of basis functions in the DF-CC basis: %3d\n", nQ);

    // The peak is in the particle-particle ladder: DF integrals with a second copy of their VV block, the size of three
    // sets of amplitudes, and intermediates with three virtual indices
    double cost = 3.0 * naocc2AA * navir2AA + 2.0 * navir2AA * navirA + nQ * (naocc2AA + navoAA + 2.0 * navir2AA);
    if (!restricted) cost += nQ * (naocc2BB + navoBB + 1.0 * navir2BB);
    cost *= sizeof(double) / (1024.0 * 1024.0);
    memory_mb = Process::environment.get_memory() / (1024.0 * 1024.0);
    outfile->Printf("\n\tAvailable memory                      : %9.2lf MB \n", memory_mb);
    outfile->Printf("\tMemory requirement for MP3            : %9.2lf MB \n", cost);
    // Stopping here would waste the orbital optimization
    if (cost > memory_mb) outfile->Printf("\tWarning: MP3 will use more memory than is available!\n");
    outfile->Printf("\n");

    // The orbitals can be from any method, so nothing else of the reference wavefunction can be used. In particular,
    // its energy may include correlation, and its orbital energies may not be those of a Hartree-Fock Fock matrix.
    // Unlike fock(), which always uses DF, this honors SCF_TYPE. The error from DF is much larger for virtual orbitals
    // of core type than it is for the HF energy, and it enters the amplitudes through the orbital energies.
    timer_on("Fock");
    const size_t doubles = 0.9 * Process::environment.get_memory() / sizeof(double);
    auto jk = JK::build_JK(basisset_, get_basisset("DF_BASIS_SCF"), options_, false, doubles);
    jk->set_memory(doubles);
    jk->initialize();
    jk->print_header();
    const Dimension zero(1);
    jk->C_left().push_back(Ca_->get_block({zero, nsopi_}, {zero, nalphapi_}));
    if (!restricted) jk->C_left().push_back(Cb_->get_block({zero, nsopi_}, {zero, nbetapi_}));
    jk->compute();
    auto mo_fock = [&](const SharedTensor2d &F, const SharedTensor2d &C, const SharedMatrix &K) {
        auto F_so = H_->clone();
        F_so->add(jk->J().front());
        F_so->add(jk->J().back());
        F_so->subtract(K);
        auto F_tensor = std::make_shared<Tensor2d>("SO-basis Fock matrix", nso_, nso_);
        F_tensor->set(F_so);
        F->transform(F_tensor, C);
    };
    mo_fock(FockA, CmoA, jk->K().front());
    if (!restricted) mo_fock(FockB, CmoB, jk->K().back());
    jk.reset();
    timer_off("Fock");
    trans_oei();
    ref_energy();

    // Make the orbitals semicanonical, including the frozen core, and get the energy of the single excitations
    double singles = 0.0;
    auto semicanonicalize = [&](const SharedTensor2d &C, const SharedTensor2d &F, int nocc, int nvir, int naocc,
                                int navir, SharedVector &epsilon) {
        auto U = std::make_shared<Tensor2d>("MO rotation", nmo_, nmo_);
        auto Foo = std::make_shared<Tensor2d>("Fock <O|O>", nocc, nocc);
        auto Fvv = std::make_shared<Tensor2d>("Fock <V|V>", nvir, nvir);
        auto Uoo = std::make_shared<Tensor2d>("MO rotation <O|O>", nocc, nocc);
        auto Uvv = std::make_shared<Tensor2d>("MO rotation <V|V>", nvir, nvir);
        Foo->form_oo(F);
        Fvv->form_vv(nocc, F);
        Foo->diagonalize(Uoo, std::make_shared<Tensor1d>("epsilon <O>", nocc), cutoff);
        Fvv->diagonalize(Uvv, std::make_shared<Tensor1d>("epsilon <V>", nvir), cutoff);
        U->set_oo(Uoo);
        U->set_vv(nocc, Uvv);

        auto C_new = std::make_shared<Tensor2d>("New MO coefficients", nso_, nmo_);
        C_new->gemm(false, false, C, U, 1.0, 0.0);
        C->copy(C_new);
        F->transform(F, U);

        epsilon = std::make_shared<Vector>(epsilon->clone());  // the reference wavefunction keeps its own
        for (int p = 0; p < nmo_; p++) epsilon->set(0, p, F->get(p, p));

        for (int i = nfrzc; i < nfrzc + naocc; i++) {
            for (int a = nocc; a < nocc + navir; a++) {
                singles += F->get(i, a) * F->get(i, a) / (F->get(i, i) - F->get(a, a));
            }
        }
    };
    semicanonicalize(CmoA, FockA, noccA, nvirA, naoccA, navirA, epsilon_a_);
    if (restricted) {
        singles *= 2.0;
        epsilon_b_ = epsilon_a_;
    } else {
        semicanonicalize(CmoB, FockB, noccB, nvirB, naoccB, navirB, epsilon_b_);
    }
    mo_coeff_blocks();
    timer_on("DF CC Integrals");
    trans_corr();
    timer_off("DF CC Integrals");

    // First- and second-order amplitudes
    mp3_t2_1st_sc();
    timer_on("MP3");
    t2_2nd_sc();
    timer_off("MP3");

    // Contribution to W from amplitudes T and integrals K, whose occupied index number `index` becomes that of W
    auto contract = [](int nocc, int index, const SharedTensor2d &T, const SharedTensor2d &K, double weight) {
        auto X = std::make_shared<Tensor2d>("W <I|J>", nocc, nocc);
        X->contract442(index, index, T, K, weight, 0.0);
        auto W = X->transpose();
        W->add(X);
        return W;
    };

    std::vector<CorrelationMatrices> blocks;
    if (restricted) {
        CorrelationMatrices W;
        auto J = std::make_shared<Tensor2d>("(IA|JB)", naoccA, navirA, naoccA, navirA);
        tei_iajb_chem_directAA(J);
        auto K = std::make_shared<Tensor2d>("(IA|JB) - (IB|JA)", naoccA, navirA, naoccA, navirA);
        K->sort(1432, J, -1.0, 0.0);
        K->add(J);
        auto T = std::make_shared<Tensor2d>("T2_1 (IA|JB)", naoccA, navirA, naoccA, navirA);
        T->read_symm(psio_, PSIF_DFOCC_AMPS);
        W.ss2 = contract(naoccA, 1, T, K, 0.25);
        W.os2 = contract(naoccA, 1, T, J, 0.25);
        T.reset();
        T = std::make_shared<Tensor2d>("T2_2 (IA|JB)", naoccA, navirA, naoccA, navirA);
        T->read_symm(psio_, PSIF_DFOCC_AMPS);
        W.ss3 = contract(naoccA, 1, T, K, 0.25);
        W.os3 = contract(naoccA, 1, T, J, 0.25);
        blocks.push_back(W);
    } else {
        CorrelationMatrices A, B;
        auto same_spin = [&](CorrelationMatrices &W, bool alpha) {
            const int naocc = alpha ? naoccA : naoccB;
            const int navir = alpha ? navirA : navirB;
            const std::string indices = alpha ? " <IJ|AB>" : " <ij|ab>";
            auto L = std::make_shared<Tensor2d>("(ia|jb)", naocc, navir, naocc, navir);
            if (alpha) {
                tei_iajb_chem_directAA(L);
            } else {
                tei_iajb_chem_directBB(L);
            }
            auto J = std::make_shared<Tensor2d>("<ij|ab>", naocc, naocc, navir, navir);
            J->sort(1324, L, 1.0, 0.0);
            L.reset();
            auto K = std::make_shared<Tensor2d>("<ij||ab>", naocc, naocc, navir, navir);
            tei_pqrs_anti_symm_direct(K, J);  // frees J
            auto T = std::make_shared<Tensor2d>("T2_1" + indices, naocc, naocc, navir, navir);
            T->read_anti_symm(psio_, PSIF_DFOCC_AMPS);
            W.ss2 = contract(naocc, 1, T, K, 0.125);
            T.reset();
            T = std::make_shared<Tensor2d>("T2_2" + indices, naocc, naocc, navir, navir);
            T->read_anti_symm(psio_, PSIF_DFOCC_AMPS);
            W.ss3 = contract(naocc, 1, T, K, 0.125);
        };
        same_spin(A, true);
        same_spin(B, false);

        auto L = std::make_shared<Tensor2d>("(IA|jb)", naoccA, navirA, naoccB, navirB);
        tei_iajb_chem_directAB(L);
        auto J = std::make_shared<Tensor2d>("<Ij|Ab>", naoccA, naoccB, navirA, navirB);
        J->sort(1324, L, 1.0, 0.0);
        L.reset();
        auto T = std::make_shared<Tensor2d>("T2_1 <Ij|Ab>", naoccA, naoccB, navirA, navirB);
        T->read(psio_, PSIF_DFOCC_AMPS);
        A.os2 = contract(naoccA, 1, T, J, 0.25);
        B.os2 = contract(naoccB, 2, T, J, 0.25);
        T.reset();
        T = std::make_shared<Tensor2d>("T2_2 <Ij|Ab>", naoccA, naoccB, navirA, navirB);
        T->read(psio_, PSIF_DFOCC_AMPS);
        A.os3 = contract(naoccA, 1, T, J, 0.25);
        B.os3 = contract(naoccB, 2, T, J, 0.25);
        blocks = {A, B};
    }

    // Energies
    const double nspin = restricted ? 2.0 : 1.0;
    double ss2 = 0.0, os2 = 0.0, ss3 = 0.0, os3 = 0.0;  // not resummed
    double op = 0.0, ss_undamped = 0.0, ss = 0.0, os = 0.0;
    double op_denominator = 1.0, sop_denominator = 1.0, ssd_denominator = 1.0;
    for (const auto &W : blocks) {
        ss2 += nspin * W.ss2->trace();
        os2 += nspin * W.os2->trace();
        ss3 += nspin * W.ss3->trace();
        os3 += nspin * W.os3->trace();

        double os_denominator = 1.0;
        ss += nspin * resum(W.ss2, W.ss3, x_ss, ssd_denominator);
        ss_undamped += nspin * resum(W.ss2, W.ss3, 1.0, sop_denominator);
        os += nspin * resum(W.os2, W.os3, 1.0, os_denominator);
        ssd_denominator = std::min(ssd_denominator, os_denominator);
        sop_denominator = std::min(sop_denominator, os_denominator);

        // Pairs of any spin together
        W.ss2->add(W.os2);
        W.ss3->add(W.os3);
        op += nspin * resum(W.ss2, W.ss3, 1.0, op_denominator);
    }

    outfile->Printf("\n\tComputing the energies with the orbitals of the reference wavefunction... \n");
    outfile->Printf("\t======================================================================= \n");
    outfile->Printf("\tNuclear Repulsion Energy (a.u.)    : %20.14f\n", Enuc);
    outfile->Printf("\tHF Energy (a.u.)                   : %20.14f\n", Eref);
    outfile->Printf("\tSingles Energy (a.u.)              : %20.14f\n", singles);
    outfile->Printf("\t2nd Order Same-Spin Energy (a.u.)  : %20.14f\n", ss2);
    outfile->Printf("\t2nd Order Opposite-Spin Energy     : %20.14f\n", os2);
    outfile->Printf("\t3rd Order Same-Spin Energy (a.u.)  : %20.14f\n", ss3);
    outfile->Printf("\t3rd Order Opposite-Spin Energy     : %20.14f\n", os3);
    outfile->Printf("\tDF-MP2 Total Energy (a.u.)         : %20.14f\n", Eref + singles + ss2 + os2);
    outfile->Printf("\tDF-MP3 Total Energy (a.u.)         : %20.14f\n", Eref + singles + ss2 + os2 + ss3 + os3);
    outfile->Printf("\t======================================================================= \n");

    outfile->Printf("\n");
    outfile->Printf("\t======================================================================= \n");
    outfile->Printf("\t================ DF-SSD-OPMP3 FINAL RESULTS =========================== \n");
    outfile->Printf("\t======================================================================= \n");
    outfile->Printf("\tScaling of 3rd Order Same-Spin     : %20.14f\n", x_ss);
    outfile->Printf("\tSame-Spin Correlation (a.u.)       : %20.14f\n", ss);
    outfile->Printf("\tOpposite-Spin Correlation (a.u.)   : %20.14f\n", os);
    outfile->Printf("\tSmallest Pade Denominator          : %20.14f\n", ssd_denominator);
    outfile->Printf("\tDF-OP-MP3 Total Energy (a.u.)      : %20.14f\n", Eref + singles + op);
    outfile->Printf("\tDF-SOP-MP3 Total Energy (a.u.)     : %20.14f\n", Eref + singles + ss_undamped + os);
    outfile->Printf("\tDF-SSD-OPMP3 Correlation Energy    : %20.14f\n", singles + ss + os);
    outfile->Printf("\tDF-SSD-OPMP3 Total Energy (a.u.)   : %20.14f\n", Eref + singles + ss + os);
    outfile->Printf("\t======================================================================= \n");
    // At 0.5, resummation doubles the energy of an orbital. Most molecules are above 0.7, and Be is at 0.6.
    auto warn = [](double denominator, const std::string &method) {
        if (denominator < 0.5) {
            outfile->Printf("\n\tWarning: The %s energy is not reliable. The smallest Pade denominator is %.2f, and\n",
                            method.c_str(), denominator);
            outfile->Printf("\tthe energy diverges at zero. This happens when perturbation theory breaks down.\n");
        }
    };
    warn(op_denominator, "OP-MP3");
    warn(sop_denominator, "SOP-MP3");
    warn(ssd_denominator, "SSD-OPMP3");
    outfile->Printf("\n");

    energy_ = Eref + singles + ss + os;
    variables_["CURRENT ENERGY"] = energy_;
    variables_["CURRENT REFERENCE ENERGY"] = Eref;
    variables_["CURRENT CORRELATION ENERGY"] = energy_ - Eref;
    variables_["OP-MP3 TOTAL ENERGY"] = Eref + singles + op;
    variables_["OP-MP3 CORRELATION ENERGY"] = singles + op;
    variables_["SOP-MP3 TOTAL ENERGY"] = Eref + singles + ss_undamped + os;
    variables_["SOP-MP3 CORRELATION ENERGY"] = singles + ss_undamped + os;
    variables_["SSD-OPMP3 TOTAL ENERGY"] = energy_;
    variables_["SSD-OPMP3 CORRELATION ENERGY"] = energy_ - Eref;
    variables_["SSD-OPMP3 SINGLES ENERGY"] = singles;
    variables_["SSD-OPMP3 SAME-SPIN CORRELATION ENERGY"] = ss;
    variables_["SSD-OPMP3 OPPOSITE-SPIN CORRELATION ENERGY"] = os;

    save_mo_to_wfn();
}  // end ssd_opmp3_manager

}  // namespace dfoccwave
}  // namespace psi
