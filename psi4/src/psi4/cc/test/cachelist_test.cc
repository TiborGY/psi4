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

// Standalone test of the DPD cache setup shared by cctransort and the cc modules.
//
// The regression tests cannot stand in for this. They only run cache levels 0
// and 2, and as the cache list mostly affects speed and memory, a wrong entry
// need not change any energy.
//
// The expected cache lists are stated independently of cachelist.cc, which fills
// ranges of pair indices. Here each DPD pair index is labeled by its orbital
// spaces, and whether <pq|rs> is cached is decided from the labels.

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <initializer_list>
#include <string>
#include <vector>

#include "psi4/cc/cachelist.h"
#include "psi4/libciomr/libciomr.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libpsio/psio.h"
#include "psi4/psifiles.h"

// Hosting globals (`outfile` etc.) are shared with the libpsio round-trip test;
// see libpsio/test/stubs.cc, which the link line pulls in.

namespace {

using namespace psi;

using CachePrep = int **(*)(int, int *, std::initializer_list<int>);

// Orbital spaces of each DPD pair index, in the order defined by DPD::pairnum():
// five packings of each same-space pair, then pq and qp of each mixed-space pair.
// Upper case is alpha and lower case beta, except that RHF has no spin labels.
const std::vector<std::string> RHF_PAIRS = {"oo", "oo", "oo", "oo", "oo",  //
                                            "vv", "vv", "vv", "vv", "vv",  //
                                            "ov", "vo"};
const std::vector<std::string> UHF_PAIRS = {"OO", "OO", "OO", "OO", "OO",  //
                                            "VV", "VV", "VV", "VV", "VV",  //
                                            "oo", "oo", "oo", "oo", "oo",  //
                                            "vv", "vv", "vv", "vv", "vv",  //
                                            "OV", "VO", "Oo", "oO", "Ov", "vO",
                                            "Vo", "oV", "Vv", "vV", "ov", "vo"};

int num_virtual(const std::string &pair) {
    return std::count_if(pair.begin(), pair.end(), [](unsigned char c) { return std::tolower(c) == 'v'; });
}

int num_beta(const std::string &pair) {
    return std::count_if(pair.begin(), pair.end(), [](unsigned char c) { return std::islower(c); });
}

// Whether <pq|rs> is cached at `level`: level N caches quantities with up to N
// virtual indices, except that level 0 caches nothing at all.
bool expect_cached(const std::string &pq, const std::string &rs, int level) {
    if (level == 0) return false;
    // The bra and ket must belong to the same spin case
    if (num_beta(pq) != num_beta(rs)) return false;
    // Alpha-virtual, beta-occupied pairs are never cached
    for (const auto &pair : {pq, rs}) {
        if (pair == "Vo" || pair == "oV") return false;
    }
    return num_virtual(pq) + num_virtual(rs) <= level;
}

bool check(const char *label, CachePrep cacheprep, const std::vector<std::string> &pairs, int level,
           std::initializer_list<int> extra_files) {
    std::vector<int> cachefiles(PSIO_MAXUNIT);
    int **cachelist = cacheprep(level, cachefiles.data(), extra_files);

    int nwrong = 0;
    for (std::size_t pq = 0; pq < pairs.size(); ++pq) {
        for (std::size_t rs = 0; rs < pairs.size(); ++rs) {
            const int expected = expect_cached(pairs[pq], pairs[rs], level);
            if (cachelist[pq][rs] == expected) continue;
            std::printf("    cachelist[%zu][%zu] <%s|%s>: expected %d, got %d\n", pq, rs, pairs[pq].c_str(),
                        pairs[rs].c_str(), expected, cachelist[pq][rs]);
            ++nwrong;
        }
    }
    free_int_matrix(cachelist);

    std::vector<int> expected_files(PSIO_MAXUNIT);
    for (int file : {PSIF_CC_AINTS, PSIF_CC_CINTS, PSIF_CC_DINTS, PSIF_CC_EINTS, PSIF_CC_DENOM, PSIF_CC_TAMPS,
                     PSIF_CC_HBAR}) {
        expected_files[file] = 1;
    }
    for (int file : extra_files) expected_files[file] = 1;
    for (int file = 0; file < PSIO_MAXUNIT; ++file) {
        if (cachefiles[file] == expected_files[file]) continue;
        std::printf("    cachefiles[%d]: expected %d, got %d\n", file, expected_files[file], cachefiles[file]);
        ++nwrong;
    }

    std::printf("  [%s] %s, level %d, %zu extra file(s)\n", nwrong ? "FAIL" : "PASS", label, level, extra_files.size());
    return nwrong == 0;
}

bool check_invalid(const char *label, CachePrep cacheprep, int level) {
    std::vector<int> cachefiles(PSIO_MAXUNIT);
    bool threw = false;
    try {
        free_int_matrix(cacheprep(level, cachefiles.data(), {}));
    } catch (const InputException &) {
        threw = true;
    }
    std::printf("  [%s] %s, invalid level %d is rejected\n", threw ? "PASS" : "FAIL", label, level);
    return threw;
}

}  // namespace

int main() {
    int failures = 0;
    for (int level = 0; level <= 4; ++level) {
        failures += !check("RHF", cacheprep_rhf, RHF_PAIRS, level, {});
        failures += !check("UHF", cacheprep_uhf, UHF_PAIRS, level, {});
        failures += !check("RHF", cacheprep_rhf, RHF_PAIRS, level, {PSIF_CC_LAMPS, PSIF_EOM_TMP});
        failures += !check("UHF", cacheprep_uhf, UHF_PAIRS, level, {PSIF_CC_LAMPS, PSIF_EOM_TMP});
    }
    for (int level : {-1, 5}) {
        failures += !check_invalid("RHF", cacheprep_rhf, level);
        failures += !check_invalid("UHF", cacheprep_uhf, level);
    }

    std::printf("%s: %d failure(s)\n", failures ? "FAIL" : "OK", failures);
    return failures ? 1 : 0;
}
