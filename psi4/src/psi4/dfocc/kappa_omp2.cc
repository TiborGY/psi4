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

#include <cmath>
#include <string>
#include <vector>

#include "psi4/libqt/qt.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "dfocc.h"

using namespace psi;

/*
 * kappa-OMP2: orbital-optimized MP2 with the kappa regularizer of J. Lee and M. Head-Gordon,
 * J. Chem. Theory Comput. 14, 5203 (2018).
 *
 *   E = E_ref - 1/4 \sum_{ijab} |<ij||ab>|^2 [1 - exp(-k D)]^2 / D,    D = e_a + e_b - e_i - e_j
 *
 * Here, k is the strength of the regularizer (MP2_KAPPA). It is unrelated to the orbital rotation parameters that are
 * called kappa in the rest of DFOCC.
 */

namespace psi {
namespace dfoccwave {

namespace {

// [1 - exp(-k x)] / x, including its limit of k at x = 0
double damped_inverse(double x, double k) { return std::fabs(k * x) < 1.0e-14 ? k : -std::expm1(-k * x) / x; }

// How pairs of electrons enter the energy and densities
struct PairType {
    bool antisymmetrize;  // use <ij||ab> instead of (ia|jb)
    bool spin_adapt;      // contract with 2(ia|jb) - (ib|ja) instead of (ia|jb)
    double opdm, tpdm, energy;
};
const PairType closed_shell{false, true, 2.0, 2.0, 1.0};
const PairType same_spin{true, false, 0.5, 1.0, 0.25};
const PairType opposite_spin{false, false, 1.0, 1.0, 1.0};

// Active orbitals of one spin, or of both for closed shells, in the semicanonical basis
struct SpinBlock {
    int naocc, navir;
    SharedTensor1d eo, ev;           // orbital energies
    SharedTensor2d Uo, Uv;           // rotations from the MO basis
    SharedTensor2d B;                // B(Q,ia)
    std::vector<SharedTensor2d> Bi;  // B(Q,a) for each i
    std::vector<SharedTensor2d> Gi;  // correlation TPDM G(Q,a) for each i
    SharedTensor2d Goo, Gvv;         // correlation OPDM from the amplitudes
    SharedTensor2d Moo, Mvv;         // correlation OPDM from the regularizer, with exp(-k D) on the first index
};

}  // namespace

//======================================================================
//    kappa-OMP2: Energy, OPDM, and TPDM
//======================================================================
void DFOCC::kappa_omp2_pdms() {
    timer_on("kappa-OMP2 PDMs");

    // The regularizer is a function of the active OO and VV blocks of the Fock matrix, so it is only simple in the
    // basis that diagonalizes them. Amplitudes are formed and used up in that basis, and just the densities are rotated
    // back.
    auto setup = [&](int naocc, int navir, int nocc, const SharedTensor2d &F, const SharedTensor1d &eo,
                     const SharedTensor1d &ev, const std::string &ia_label) {
        SpinBlock s;
        s.naocc = naocc;
        s.navir = navir;
        s.eo = eo;
        s.ev = ev;
        s.Uo = std::make_shared<Tensor2d>("Uoo", naocc, naocc);
        s.Uv = std::make_shared<Tensor2d>("Uvv", navir, navir);
        s.Goo = std::make_shared<Tensor2d>("OPDM <I|J>", naocc, naocc);
        s.Gvv = std::make_shared<Tensor2d>("OPDM <A|B>", navir, navir);
        s.Moo = std::make_shared<Tensor2d>("Regularizer OPDM <I|J>", naocc, naocc);
        s.Mvv = std::make_shared<Tensor2d>("Regularizer OPDM <A|B>", navir, navir);

        auto Foo = std::make_shared<Tensor2d>("Fock <I|J>", naocc, naocc);
        auto Fvv = std::make_shared<Tensor2d>("Fock <A|B>", navir, navir);
        Foo->form_act_oo(nfrzc, F);
        Fvv->form_act_vv(nocc, F);
        Foo->diagonalize(s.Uo, s.eo, cutoff);
        Fvv->diagonalize(s.Uv, s.ev, cutoff);

        s.B = std::make_shared<Tensor2d>("DF_BASIS_CC B (Q|" + ia_label + ")", nQ, naocc, navir);
        s.B->read(psio_, PSIF_DFOCC_INTS);
        auto half = std::make_shared<Tensor2d>("Half-rotated B (Q|ia)", nQ, naocc, navir);
        half->contract(false, false, nQ * naocc, navir, navir, s.B, s.Uv, 1.0, 0.0);
        s.B->contract233(true, false, naocc, navir, s.Uo, half, 1.0, 0.0);

        for (int i = 0; i < naocc; i++) {
            s.Bi.push_back(std::make_shared<Tensor2d>("B (Q|a) for one i", nQ, navir));
            s.Gi.push_back(std::make_shared<Tensor2d>("TPDM (Q|a) for one i", nQ, navir));
#pragma omp parallel for
            for (int Q = 0; Q < nQ; Q++) {
                for (int a = 0; a < navir; a++) s.Bi[i]->set(Q, a, s.B->get(Q, i * navir + a));
            }
        }
        return s;
    };

    // Pairs of an electron in p (i,a) with one in q (j,b), for one j at a time. Returns their energy, and accumulates
    // the OO OPDM of p as well as the VV OPDM and TPDM of q.
    auto add_pairs = [&](SpinBlock &p, SpinBlock &q, const PairType &pair) {
        const int nia = p.naocc * p.navir;
        const int nab = p.navir * q.navir;
        auto V = std::make_shared<Tensor2d>("V", nia, q.navir);  // integrals
        auto T = std::make_shared<Tensor2d>("T", nia, q.navir);  // amplitudes from V
        auto U = std::make_shared<Tensor2d>("U", nia, q.navir);  // amplitudes from W, the spin-adapted V
        auto eW = std::make_shared<Tensor2d>("exp(-kD) W", nia, q.navir);
        auto eU = std::make_shared<Tensor2d>("exp(-kD) U", nia, q.navir);
        double energy = 0.0;

        for (int j = 0; j < q.naocc; j++) {
            V->contract(true, false, nia, q.navir, nQ, p.B, q.Bi[j], 1.0, 0.0);

#pragma omp parallel for
            for (int i = 0; i < p.naocc; i++) {
                const int ia0 = i * p.navir;
                if (pair.antisymmetrize) {
                    for (int a = 0; a < p.navir; a++) {
                        for (int b = 0; b <= a; b++) {
                            const double value = V->get(ia0 + a, b) - V->get(ia0 + b, a);
                            V->set(ia0 + a, b, value);
                            V->set(ia0 + b, a, -value);
                        }
                    }
                }
                for (int a = 0; a < p.navir; a++) {
                    for (int b = 0; b < q.navir; b++) {
                        const double v = V->get(ia0 + a, b);
                        const double w = pair.spin_adapt ? 2.0 * v - V->get(ia0 + b, a) : v;
                        const double D = p.ev->get(a) + q.ev->get(b) - p.eo->get(i) - q.eo->get(j);
                        const double t = -damped_inverse(D, reg_kappa_);
                        const double e = 1.0 + D * t;  // exp(-kD)
                        T->set(ia0 + a, b, t * v);
                        U->set(ia0 + a, b, t * w);
                        eW->set(ia0 + a, b, e * w);
                        eU->set(ia0 + a, b, e * t * w);
                    }
                }
            }

            p.Goo->contract(false, true, p.naocc, p.naocc, nab, T, U, pair.opdm, 1.0);
            p.Moo->contract(false, true, p.naocc, p.naocc, nab, eW, T, pair.opdm, 1.0);
            p.Moo->contract(false, true, p.naocc, p.naocc, nab, eU, V, pair.opdm, 1.0);
            q.Gvv->contract(true, false, q.navir, q.navir, nia, U, T, pair.opdm, 1.0);
            q.Mvv->contract(true, false, q.navir, q.navir, nia, eW, T, pair.opdm, 1.0);
            q.Mvv->contract(true, false, q.navir, q.navir, nia, eU, V, pair.opdm, 1.0);

            // The energy and TPDM have the regularizer twice, so apply it again
            U->subtract(eU);
            q.Gi[j]->contract(false, false, nQ, q.navir, nia, p.B, U, pair.tpdm, 1.0);
            energy += pair.energy * U->vector_dot(V);
        }
        return energy;
    };

    // The derivative of exp(-kD) with respect to a Fock matrix element F_pq is [exp(-kD_p) - exp(-kD_q)] / (D_p - D_q).
    // Taking the larger exponential out leaves a factor that is finite for any k and any D_p - D_q, even zero.
    // The sign tells how D depends on the orbital energies: +1 for virtual and -1 for occupied orbitals.
    auto add_regularizer = [&](const SharedTensor2d &G, const SharedTensor2d &M, const SharedTensor1d &eps,
                               double sign) {
        for (int p = 0; p < eps->dim1(); p++) {
            for (int q = 0; q < eps->dim1(); q++) {
                const double dD = sign * (eps->get(p) - eps->get(q));
                const double value = dD <= 0.0 ? M->get(p, q) : M->get(q, p);
                G->add(p, q, damped_inverse(std::fabs(dD), reg_kappa_) * value);
            }
        }
    };

    // Densities in the MO basis, as omp2_opdm and omp2_tpdm leave them
    auto finish = [&](SpinBlock &s, int nocc, int nvir, double occupation, const SharedTensor2d &Gc_oo,
                      const SharedTensor2d &Gc_vv, const SharedTensor2d &Gc, const SharedTensor2d &G,
                      const std::string &ov_label, const std::string &vo_label) {
        add_regularizer(s.Goo, s.Moo, s.eo, -1.0);
        add_regularizer(s.Gvv, s.Mvv, s.ev, 1.0);
        auto Gij = std::make_shared<Tensor2d>("Correlation OPDM <I|J>", s.naocc, s.naocc);
        auto Gab = std::make_shared<Tensor2d>("Correlation OPDM <A|B>", s.navir, s.navir);
        Gij->back_transform(s.Goo, s.Uo, -1.0, 0.0);
        Gab->back_transform(s.Gvv, s.Uv, 1.0, 0.0);
        Gc_oo->set_act_oo(nfrzc, s.naocc, Gij);
        Gc_vv->set_act_vv(Gab);
        Gc->set_oo(Gc_oo);
        Gc->set_vv(nocc, Gc_vv);
        G->copy(Gc);
        for (int i = 0; i < nocc; i++) G->add(i, i, occupation);

        auto Gia = std::make_shared<Tensor2d>("Correlation 3-Index TPDM (Q|ia)", nQ, s.naocc, s.navir);
        for (int i = 0; i < s.naocc; i++) {
#pragma omp parallel for
            for (int Q = 0; Q < nQ; Q++) {
                for (int a = 0; a < s.navir; a++) Gia->set(Q, i * s.navir + a, s.Gi[i]->get(Q, a));
            }
        }
        auto half = std::make_shared<Tensor2d>("Half-rotated TPDM (Q|ia)", nQ, s.naocc, s.navir);
        half->contract(false, true, nQ * s.naocc, s.navir, s.navir, Gia, s.Uv, 1.0, 0.0);
        Gia->contract233(false, false, s.naocc, s.navir, s.Uo, half, 1.0, 0.0);

        auto Gov = std::make_shared<Tensor2d>("Correlation 3-Index TPDM (Q|" + ov_label + ")", nQ, nocc, nvir);
        Gov->set3_act_ov(nfrzc, s.naocc, s.navir, nvir, Gia);
        Gov->write(psio_, PSIF_DFOCC_DENS);
        auto Gvo = std::make_shared<Tensor2d>("Correlation 3-Index TPDM (Q|" + vo_label + ")", nQ, nvir, nocc);
        Gvo->swap_3index_col(Gov);
        Gvo->write(psio_, PSIF_DFOCC_DENS);
    };

    if (reference_ == "RESTRICTED") {
        auto A = setup(naoccA, navirA, noccA, FockA, eigooA, eigvvA, "IA");
        Ecorr = add_pairs(A, A, closed_shell);
        finish(A, noccA, nvirA, 2.0, G1c_oo, G1c_vv, G1c, G1, "OV", "VO");
    } else {
        auto A = setup(naoccA, navirA, noccA, FockA, eigooA, eigvvA, "IA");
        auto B = setup(naoccB, navirB, noccB, FockB, eigooB, eigvvB, "ia");
        Emp2AA = add_pairs(A, A, same_spin);
        Emp2BB = add_pairs(B, B, same_spin);
        Emp2AB = add_pairs(A, B, opposite_spin);
        add_pairs(B, A, opposite_spin);  // same energy, but the other blocks of the densities
        Ecorr = Emp2AA + Emp2BB + Emp2AB;
        finish(A, noccA, nvirA, 1.0, G1c_ooA, G1c_vvA, G1cA, G1A, "OV", "VO");
        finish(B, noccB, nvirB, 1.0, G1c_ooB, G1c_vvB, G1cB, G1B, "ov", "vo");
    }

    Emp2 = Eref + Ecorr;
    Emp2L_old = Emp2L;
    Emp2L = Emp2;
    DE = Emp2L - Emp2L_old;

    // The amplitudes are exact for the current orbitals
    rms_t2 = rms_t2AA = rms_t2BB = rms_t2AB = 0.0;

    timer_off("kappa-OMP2 PDMs");
}  // end kappa_omp2_pdms

//======================================================================
//    kappa-OMP2 Manager
//======================================================================
void DFOCC::kappa_omp2_manager() {
    time4grad = 0;     // means I will not compute the gradient
    mo_optimized = 0;  // means MOs are not optimized

    timer_on("DF CC Integrals");
    df_corr();
    trans_corr();
    df_ref();
    trans_ref();
    timer_off("DF CC Integrals");
    outfile->Printf("\tNumber of basis functions in the DF-HF basis: %3d\n", nQ_ref);
    outfile->Printf("\tNumber of basis functions in the DF-CC basis: %3d\n", nQ);

    // memalloc for density intermediates
    Jc = std::make_shared<Tensor1d>("DF_BASIS_SCF J_Q", nQ_ref);
    g1Qc = std::make_shared<Tensor1d>("DF_BASIS_SCF G1_Q", nQ_ref);
    g1Qt = std::make_shared<Tensor1d>("DF_BASIS_SCF G1t_Q", nQ_ref);
    g1Q = std::make_shared<Tensor1d>("DF_BASIS_CC G1_Q", nQ);
    g1Qt2 = std::make_shared<Tensor1d>("DF_BASIS_CC G1t_Q", nQ);

    auto print_energies = [&](const std::string &title, const std::string &method) {
        outfile->Printf("\n\t%s\n", title.c_str());
        outfile->Printf("\t======================================================================= \n");
        outfile->Printf("\tNuclear Repulsion Energy (a.u.)    : %20.14f\n", Enuc);
        outfile->Printf("\tDF-HF Energy (a.u.)                : %20.14f\n", Escf);
        outfile->Printf("\tREF Energy (a.u.)                  : %20.14f\n", Eref);
        if (reference_ == "UNRESTRICTED") {
            outfile->Printf("\tAlpha-Alpha Contribution (a.u.)    : %20.14f\n", Emp2AA);
            outfile->Printf("\tAlpha-Beta Contribution (a.u.)     : %20.14f\n", Emp2AB);
            outfile->Printf("\tBeta-Beta Contribution (a.u.)      : %20.14f\n", Emp2BB);
        }
        outfile->Printf("\t%-35s: %20.14f\n", (method + " Correlation Energy").c_str(), Emp2L - Escf);
        outfile->Printf("\t%-35s: %20.14f\n", (method + " Total Energy").c_str(), Emp2L);
        outfile->Printf("\t======================================================================= \n");
    };

    // Starting point
    fock();
    ref_energy();
    Emp2L = Eref;
    kappa_omp2_pdms();
    print_energies("Computing the regularized MP2 energy using SCF MOs...", "DF-KAPPA-MP2");

    // Optimize the orbitals
    separable_tpdm();
    gfock_vo();
    gfock_ov();
    gfock_oo();
    gfock_vv();
    idp();
    mograd();
    occ_iterations();
    print_energies("DF-KAPPA-OMP2 FINAL RESULTS", "DF-KAPPA-OMP2");

    energy_ = Emp2L;
    variables_["CURRENT ENERGY"] = Emp2L;
    variables_["CURRENT REFERENCE ENERGY"] = Escf;
    variables_["CURRENT CORRELATION ENERGY"] = Emp2L - Escf;
    variables_["KAPPA-OMP2 TOTAL ENERGY"] = Emp2L;
    variables_["KAPPA-OMP2 CORRELATION ENERGY"] = Emp2L - Escf;
    variables_["KAPPA-OMP2 REFERENCE CORRECTION ENERGY"] = Eref - Escf;
    if (reference_ == "UNRESTRICTED") {
        variables_["KAPPA-OMP2 OPPOSITE-SPIN CORRELATION ENERGY"] = Emp2AB;
        variables_["KAPPA-OMP2 SAME-SPIN CORRELATION ENERGY"] = Emp2AA + Emp2BB;
    }

    save_mo_to_wfn();
    response_helper();
}  // end kappa_omp2_manager

}  // namespace dfoccwave
}  // namespace psi
