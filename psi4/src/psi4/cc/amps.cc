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

#include "psi4/cc/cachelist.h"
#include "psi4/cc/ccwave.h"
#include "psi4/libciomr/libciomr.h"
#include "psi4/libpsio/psio.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/libmints/dimension.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/process.h"
#include "psi4/libmints/molecule.h"
#include <memory>
#include <numeric>
namespace psi {
namespace ccenergy {

std::map<std::string, SharedMatrix> CCEnergyWavefunction::get_amplitudes() {
    // re-init dpd
    int** cachelist;
    auto cachefiles = std::vector<int>(PSIO_MAXUNIT);

    const std::string pg = molecule_->sym_label();
    if (nirrep_ > 1) throw InputException("Point-group symmetry must be c1", "symmetry", pg, __FILE__, __LINE__);

    // The reference that cctransort used decides how the amplitudes are stored. With semicanonical orbitals, ROHF is
    // treated as UHF, and some methods (e.g. CC2 and CCSD(T)) use these without SEMICANONICAL being set.
    int reference;
    bool info_open = psio_open_check(PSIF_CC_INFO);
    if (!info_open) {
        psio_open(PSIF_CC_INFO, PSIO_OPEN_OLD);
    }
    psio_read_entry(PSIF_CC_INFO, "Reference Wavefunction", (char*)&reference, sizeof(int));
    if (!info_open) {
        psio_close(PSIF_CC_INFO, 1);
    }
    const std::string ref = reference == 0 ? "RHF" : reference == 1 ? "ROHF" : "UHF";

    std::vector<DPDMOSpace> spaces;
    if (dpd_list[0] == nullptr) {
        if (ref == "RHF" || ref == "ROHF") {
            // For ROHF, both spins share these spaces, so the singly occupied orbitals are in both of them
            Dimension occpi_ = nalphapi_ - frzcpi_;
            Dimension virtpi_ = nmopi_ - nbetapi_ - frzvpi_;
            cachelist = cacheprep_rhf(options_.get_int("CACHELEVEL"), cachefiles.data(), {PSIF_CC_LAMPS});
            spaces = {DPDMOSpace{'o', "ijkl", occpi_}, DPDMOSpace{'v', "abcd", virtpi_}};
        } else /*UHF*/{
            Dimension aoccpi_ = nalphapi_ - frzcpi_;
            Dimension boccpi_ = nbetapi_ - frzcpi_;
            Dimension avirtpi_ = nmopi_ - nalphapi_ - frzvpi_;
            Dimension bvirtpi_ = nmopi_ - nbetapi_ - frzvpi_;
            cachelist = cacheprep_uhf(options_.get_int("CACHELEVEL"), cachefiles.data(), {PSIF_CC_LAMPS});
            spaces = {DPDMOSpace('O', "IJKL", aoccpi_), DPDMOSpace('V', "ABCD", avirtpi_),
                      DPDMOSpace('o', "ijkl", boccpi_), DPDMOSpace('v', "abcd", bvirtpi_)};
        }
        dpd_list[0] = new DPD(0, nirrep_, Process::environment.get_memory(), 0, cachefiles.data(), cachelist, nullptr,
                              (int)spaces.size(), spaces);
    }
    dpd_set_default(0);

    bool oei_open = psio_open_check(PSIF_CC_OEI);
    bool tamps_open = psio_open_check(PSIF_CC_TAMPS);
    if (!oei_open) {
        psio_open(PSIF_CC_OEI, PSIO_OPEN_OLD);
    }
    if (!tamps_open) {
        psio_open(PSIF_CC_TAMPS, PSIO_OPEN_OLD);
    }

    // Grab T1 and T2 amplitudes
    std::map<std::string, SharedMatrix> amps;
    dpdfile2 T1;
    dpdbuf4 T2;
    if (ref == "RHF") {
        global_dpd_->file2_init(&T1, PSIF_CC_OEI, 0, 0, 1, "tIA");
        amps["tIA"] = std::make_shared<Matrix>(&T1);
        global_dpd_->file2_close(&T1);

        global_dpd_->buf4_init(&T2, PSIF_CC_TAMPS, 0, 0, 5, 0, 5, 0, "tIjAb");
        amps["tIjAb"] = std::make_shared<Matrix>(&T2);
        global_dpd_->buf4_close(&T2);
    } else if (ref == "ROHF") {
        global_dpd_->file2_init(&T1, PSIF_CC_OEI, 0, 0, 1, "tIA");
        amps["tIA"] = std::make_shared<Matrix>(&T1);
        global_dpd_->file2_close(&T1);
        global_dpd_->file2_init(&T1, PSIF_CC_OEI, 0, 0, 1, "tia");
        amps["tia"] = std::make_shared<Matrix>(&T1);
        global_dpd_->file2_close(&T1);
        global_dpd_->buf4_init(&T2, PSIF_CC_TAMPS, 0, 0, 5, 0, 5, 0, "tIjAb");
        amps["tIjAb"] = std::make_shared<Matrix>(&T2);
        global_dpd_->buf4_close(&T2);
        global_dpd_->buf4_init(&T2, PSIF_CC_TAMPS, 0, 0, 5, 2, 7, 0, "tijab");
        amps["tijab"] = std::make_shared<Matrix>(&T2);
        global_dpd_->buf4_close(&T2);
        global_dpd_->buf4_init(&T2, PSIF_CC_TAMPS, 0, 0, 5, 2, 7, 0, "tIJAB");
        amps["tIJAB"] = std::make_shared<Matrix>(&T2);
        global_dpd_->buf4_close(&T2);

        // The shared spaces are ordered as (docc, socc) and (uocc, socc). Keep only the orbitals that each spin has, in
        // the order of the MOs, so that the amplitudes have the same layout as for the other references.
        const int ndocc = nbetapi_[0] - frzcpi_[0];
        const int nsocc = nalphapi_[0] - nbetapi_[0];
        const int nuocc = nmopi_[0] - nalphapi_[0] - frzvpi_[0];
        std::vector<int> aocc(ndocc + nsocc), bocc(ndocc), avir(nuocc), bvir(nsocc + nuocc);
        std::iota(aocc.begin(), aocc.end(), 0);
        std::iota(bocc.begin(), bocc.end(), 0);
        std::iota(avir.begin(), avir.end(), 0);
        std::iota(bvir.begin(), bvir.begin() + nsocc, nuocc);
        std::iota(bvir.begin() + nsocc, bvir.end(), 0);

        auto pick = [](const SharedMatrix& full, const std::vector<int>& rows, const std::vector<int>& cols) {
            auto part = std::make_shared<Matrix>(full->name(), rows.size(), cols.size());
            for (int r = 0; r < part->nrow(); ++r)
                for (int c = 0; c < part->ncol(); ++c) part->set(r, c, full->get(rows[r], cols[c]));
            return part;
        };
        auto pick_t2 = [&](const std::string& name, const std::vector<int>& i, const std::vector<int>& j,
                           const std::vector<int>& a, const std::vector<int>& b) {
            std::vector<int> ij, ab;
            for (int p : i)
                for (int q : j) ij.push_back(p * (ndocc + nsocc) + q);
            for (int p : a)
                for (int q : b) ab.push_back(p * (nuocc + nsocc) + q);
            amps[name] = pick(amps[name], ij, ab);
            amps[name]->set_numpy_shape({(int)i.size(), (int)j.size(), (int)a.size(), (int)b.size()});
        };
        amps["tIA"] = pick(amps["tIA"], aocc, avir);
        amps["tia"] = pick(amps["tia"], bocc, bvir);
        pick_t2("tIjAb", aocc, bocc, avir, bvir);
        pick_t2("tIJAB", aocc, aocc, avir, avir);
        pick_t2("tijab", bocc, bocc, bvir, bvir);
    } else {  // if ref == UHF
        global_dpd_->file2_init(&T1, PSIF_CC_OEI, 0, 0, 1, "tIA");
        amps["tIA"] = std::make_shared<Matrix>(&T1);
        global_dpd_->file2_close(&T1);
        global_dpd_->file2_init(&T1, PSIF_CC_OEI, 0, 2, 3, "tia");
        amps["tia"] = std::make_shared<Matrix>(&T1);
        global_dpd_->file2_close(&T1);
        global_dpd_->buf4_init(&T2, PSIF_CC_TAMPS, 0, 22, 28, 22, 28, 0, "tIjAb");
        amps["tIjAb"] = std::make_shared<Matrix>(&T2);
        global_dpd_->buf4_close(&T2);
        global_dpd_->buf4_init(&T2, PSIF_CC_TAMPS, 0, 10, 15, 12, 17, 0, "tijab");
        amps["tijab"] = std::make_shared<Matrix>(&T2);
        global_dpd_->buf4_close(&T2);
        global_dpd_->buf4_init(&T2, PSIF_CC_TAMPS, 0, 0, 5, 2, 7, 0, "tIJAB");
        amps["tIJAB"] = std::make_shared<Matrix>(&T2);
        global_dpd_->buf4_close(&T2);
    }
    dpd_close(0);
    free_int_matrix(cachelist);
    if (!oei_open) {
        psio_close(PSIF_CC_OEI, 1);
    }
    if (!tamps_open) {
        psio_close(PSIF_CC_TAMPS, 1);
    }
    return amps;
}
}  // namespace ccenergy
}  // namespace psi
