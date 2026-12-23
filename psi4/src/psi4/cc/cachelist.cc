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
    \ingroup CC
    \brief DPD cache setup shared by cctransort and all the cc modules
*/

#include "psi4/cc/cachelist.h"

#include <vector>

#include "psi4/libciomr/libciomr.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/psifiles.h"

namespace psi {

namespace {

/// Half-open range of DPD pair indices, as numbered by DPD::pairnum()
struct PairRange {
    int begin, end;
};

/// The occ-occ, occ-vir, and vir-vir pairs of one spin case
struct SpinCasePairs {
    PairRange oo, ov, vv;
};

int **cacheprep(const std::vector<SpinCasePairs> &spin_cases, int npairs, int level, int *cachefiles,
                std::initializer_list<int> extra_files) {
    if (level < 0 || level > 4) throw InputException("Invalid cache level!", "CACHELEVEL", level, __FILE__, __LINE__);

    /* The listing of CC files whose entries may be cached */
    for (int file : {PSIF_CC_AINTS, PSIF_CC_CINTS, PSIF_CC_DINTS, PSIF_CC_EINTS, PSIF_CC_DENOM, PSIF_CC_TAMPS,
                     PSIF_CC_HBAR}) {
        cachefiles[file] = 1;
    }
    for (int file : extra_files) cachefiles[file] = 1;

    /* The listing of DPD patterns which may be cached */
    int **cachelist = init_int_matrix(npairs, npairs);
    auto cache = [cachelist](const PairRange &bra, const PairRange &ket) {
        for (int pq = bra.begin; pq < bra.end; ++pq) {
            for (int rs = ket.begin; rs < ket.end; ++rs) {
                cachelist[pq][rs] = 1;
                cachelist[rs][pq] = 1;
            }
        }
    };

    for (const auto &pairs : spin_cases) {
        if (level >= 1) {
            cache(pairs.oo, pairs.oo);
            cache(pairs.oo, pairs.ov);
        }
        if (level >= 2) {
            cache(pairs.oo, pairs.vv);
            cache(pairs.ov, pairs.ov);
        }
        if (level >= 3) cache(pairs.ov, pairs.vv);
        if (level >= 4) cache(pairs.vv, pairs.vv);
    }

    return cachelist;
}

}  // namespace

int **cacheprep_rhf(int level, int *cachefiles, std::initializer_list<int> extra_files) {
    return cacheprep({{{0, 5}, {10, 12}, {5, 10}}}, 12, level, cachefiles, extra_files);
}

int **cacheprep_uhf(int level, int *cachefiles, std::initializer_list<int> extra_files) {
    return cacheprep({{{0, 5}, {20, 22}, {5, 10}},      // alpha-alpha
                      {{10, 15}, {30, 32}, {15, 20}},   // beta-beta
                      {{22, 24}, {24, 26}, {28, 30}}},  // alpha-beta
                     32, level, cachefiles, extra_files);
}

}  // namespace psi
