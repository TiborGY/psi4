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

// Regression test for DPD::buf4_sort and DPD::buf4_sort_axpy. Sorts small
// buffers by every pattern and checks where each element ends up, for each irrep
// of the buffer, and for every memory limit from barely enough for an
// out-of-core sort to enough for an in-core one.
//
// It guards against two bugs in particular:
//
// * rsqp and srpq read the wrong irrep block of a buffer that is not totally
//   symmetric. Hence the buffers of each irrep.
// * Out-of-core, rspq lost the last bucket if the number of rows was an exact
//   multiple of the bucket size. Hence the range of memory limits, which reaches
//   such bucket sizes whatever formula the sort uses to derive them.

#include <cstdint>
#include <exception>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

#include "psi4/libdpd/dpd.h"
#include "psi4/libpsio/psio.h"

// Hosting globals (`outfile`, `restart_id`, `psi_file_prefix`) and the functions
// that libdpd takes from libqt and libmints live in test/stubs.cc; the link line
// pulls that TU in.

namespace {

using namespace psi;

constexpr int UNIT = 86;
constexpr int NIRREPS = 2;

// In doubles. The rows of all buffers have at most 6 elements, so the lowest limit
// holds two rows of the source and two of the target.
constexpr int64_t LOWEST_MEMORY = 24;
constexpr int64_t AMPLE_MEMORY = 1000;

#define PATTERN(name) {name, #name}
const std::vector<std::pair<indices, std::string>> patterns = {
    PATTERN(pqrs), PATTERN(pqsr), PATTERN(prqs), PATTERN(prsq), PATTERN(psqr), PATTERN(psrq),
    PATTERN(qprs), PATTERN(qpsr), PATTERN(qrps), PATTERN(qrsp), PATTERN(qspr), PATTERN(qsrp),
    PATTERN(rqps), PATTERN(rqsp), PATTERN(rpqs), PATTERN(rpsq), PATTERN(rsqp), PATTERN(rspq),
    PATTERN(sqrp), PATTERN(sqpr), PATTERN(srqp), PATTERN(srpq), PATTERN(spqr), PATTERN(sprq)};

// The source element with orbitals p, q, r and s. No two are the same, and none is
// zero, which an element that a sort misses might be.
double element(const int p, const int q, const int r, const int s) { return 1000 * p + 100 * q + 10 * r + s + 1; }

void fill_source(dpdbuf4 &source) {
    for (int h = 0; h < NIRREPS; ++h) {
        const int g = h ^ source.file.my_irrep;
        global_dpd_->buf4_mat_irrep_init(&source, h);
        for (int row = 0; row < source.params->rowtot[h]; ++row) {
            for (int col = 0; col < source.params->coltot[g]; ++col) {
                const int *pq = source.params->roworb[h][row];
                const int *rs = source.params->colorb[g][col];
                source.matrix[h][row][col] = element(pq[0], pq[1], rs[0], rs[1]);
            }
        }
        global_dpd_->buf4_mat_irrep_wrt(&source, h);
        global_dpd_->buf4_mat_irrep_close(&source, h);
    }
}

// Whether each element of a target is `factor` times the one that the pattern
// takes from the source. For example, "psqr" means Out[ps][qr] = In[pq][rs].
bool check_target(const std::string &label, const std::string &pattern, const int irrep, const double factor) {
    bool passed = true;
    dpdbuf4 target;
    global_dpd_->buf4_init(&target, UNIT, irrep, pattern.substr(0, 2), pattern.substr(2, 2), 0, label);
    for (int h = 0; h < NIRREPS; ++h) {
        global_dpd_->buf4_mat_irrep_init(&target, h);
        global_dpd_->buf4_mat_irrep_rd(&target, h);
        for (int row = 0; row < target.params->rowtot[h]; ++row) {
            for (int col = 0; col < target.params->coltot[h ^ irrep]; ++col) {
                int orb[4];  // p, q, r, s
                orb[pattern[0] - 'p'] = target.params->roworb[h][row][0];
                orb[pattern[1] - 'p'] = target.params->roworb[h][row][1];
                orb[pattern[2] - 'p'] = target.params->colorb[h ^ irrep][col][0];
                orb[pattern[3] - 'p'] = target.params->colorb[h ^ irrep][col][1];
                if (target.matrix[h][row][col] != factor * element(orb[0], orb[1], orb[2], orb[3])) passed = false;
            }
        }
        global_dpd_->buf4_mat_irrep_close(&target, h);
    }
    global_dpd_->buf4_close(&target);
    return passed;
}

}  // namespace

int main() {
    psio_init();
    psio_open(UNIT, PSIO_OPEN_NEW);

    // One orbital space for each index of the source, named after it, so that the
    // pattern also spells the pairs of the target. No file is kept in the cache.
    std::vector<DPDMOSpace> spaces = {{'P', "p", std::vector<int>{1, 2}},
                                      {'Q', "q", std::vector<int>{2, 2}},
                                      {'R', "r", std::vector<int>{2, 1}},
                                      {'S', "s", std::vector<int>{2, 1}}};
    const int nspaces = spaces.size();
    const int npairs = nspaces * (nspaces - 1) + 5 * nspaces;
    std::vector<int> cachefiles(PSIO_MAXUNIT, 0), uncached(npairs, 0);
    std::vector<int *> cachelist(npairs, uncached.data());
    dpd_list[0] = new DPD(0, NIRREPS, AMPLE_MEMORY * sizeof(double), 0, cachefiles.data(), cachelist.data(), nullptr,
                          nspaces, spaces);
    dpd_set_default(0);

    int sorts = 0;
    int failures = 0;
    std::string current;
    try {
        for (int irrep = 0; irrep < NIRREPS; ++irrep) {
            dpdbuf4 source;
            global_dpd_->buf4_init(&source, UNIT, irrep, "pq", "rs", 0, "Source of irrep " + std::to_string(irrep));
            fill_source(source);

            int64_t size = 0;
            for (int h = 0; h < NIRREPS; ++h) size += source.params->rowtot[h] * source.params->coltot[h ^ irrep];
            const int64_t in_core = 2 * size;  // source and target

            for (const auto &[index, pattern] : patterns) {
                const std::string label = pattern + " of irrep " + std::to_string(irrep);
                const int bra = global_dpd_->pairnum(pattern.substr(0, 2));
                const int ket = global_dpd_->pairnum(pattern.substr(2, 2));

                for (int64_t memory = LOWEST_MEMORY; memory <= in_core; ++memory) {
                    const std::string conditions = label + " with memory for " + std::to_string(memory) + " doubles";

                    current = "buf4_sort " + conditions;
                    dpd_memset(memory);
                    global_dpd_->buf4_sort(&source, UNIT, index, bra, ket, label);
                    ++sorts;
                    dpd_memset(AMPLE_MEMORY);
                    bool passed = check_target(label, pattern, irrep, 1.0);

                    if (passed) {
                        current = "buf4_sort_axpy " + conditions;
                        dpd_memset(memory);
                        global_dpd_->buf4_sort_axpy(&source, UNIT, index, bra, ket, label.c_str(), 2.0);
                        ++sorts;
                        dpd_memset(AMPLE_MEMORY);
                        passed = check_target(label, pattern, irrep, 3.0);
                    }

                    if (!passed) {
                        std::cerr << "  FAIL: " << current << "\n";
                        ++failures;
                        break;  // on to the next pattern
                    }
                }
            }
            global_dpd_->buf4_close(&source);
        }
        psio_close(UNIT, /*keep*/ 0);  // erase the scratch file
        dpd_close(0);
    } catch (const std::exception &e) {
        // libdpd has closed itself by now, so there is no going on.
        std::cerr << "  FAIL: " << current << ": " << e.what() << "\n";
        ++failures;
    }

    if (failures) {
        std::cerr << "buf4_sort: FAILED\n";
        return 1;
    }
    std::cout << "buf4_sort: all checks passed (" << sorts << " sorts)\n";
    return 0;
}
