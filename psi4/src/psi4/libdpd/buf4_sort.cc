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
    \ingroup DPD
    \brief Permute the indices of a four-index buffer
*/

#include "dpd.h"

#include "psi4/libqt/qt.h"

#include <algorithm>
#include <array>
#include <climits>
#include <string>
#include <utility>
#include <vector>

namespace psi {

namespace {

/* Spelling of each member of enum indices, in the same order. A pattern such as "psqr" requests Out[ps][qr] =
** In[pq][rs], so patterns[index][i] - 'p' is the position in the source of the i-th index of the target. */
constexpr const char *patterns[] = {"pqrs", "pqsr", "prqs", "prsq", "psqr", "psrq", "qprs", "qpsr",
                                    "qrps", "qrsp", "qspr", "qsrp", "rqps", "rqsp", "rpqs", "rpsq",
                                    "rsqp", "rspq", "sqrp", "sqpr", "srqp", "srpq", "spqr", "sprq"};

/* For each element of rows [start, start + nrows) of irrep h of Out, call visit(row, col, Gin, inrow, incol), where
** In.matrix[Gin][inrow][incol] is the source element that belongs there. row is relative to start.
**
** The elements are visited in runs, which differ only in the last orbital of the target. Runs are skipped unless
** want(Gin, first, last) is true, where first and last are the lowest and highest source row of the run. */
template <int index, typename Filter, typename Visitor>
void visit_sources(const dpdbuf4 &In, const dpdbuf4 &Out, int h, int start, int nrows, Filter want, Visitor visit) {
    constexpr int a = patterns[index][0] - 'p', b = patterns[index][1] - 'p';
    constexpr int c = patterns[index][2] - 'p', d = patterns[index][3] - 'p';
    const auto &in = *In.params;
    const int ncols = Out.params->coltot[h ^ Out.file.my_irrep];
    int **const colorb = Out.params->colorb[h ^ Out.file.my_irrep];

    /* Columns with the same first orbital are adjacent, and their second orbitals are consecutive. */
    std::vector<int> runs;
    for (int col = 0; col < ncols; col++)
        if (col == 0 || colorb[col][0] != colorb[col - 1][0]) runs.push_back(col);
    runs.push_back(ncols);

    int orb[4]; /* the orbitals p, q, r, s of the source element */
    for (int row = 0; row < nrows; row++) {
        orb[a] = Out.params->roworb[h][start + row][0];
        orb[b] = Out.params->roworb[h][start + row][1];
        for (size_t run = 0; run + 1 < runs.size(); run++) {
            const int begin = runs[run], end = runs[run + 1];
            orb[c] = colorb[begin][0];
            orb[d] = colorb[end - 1][1];
            const int last = in.rowidx[orb[0]][orb[1]];
            orb[d] = colorb[begin][1];
            const int first = in.rowidx[orb[0]][orb[1]];
            const int Gin = in.psym[orb[0]] ^ in.qsym[orb[1]];
            if (!want(Gin, first, last)) continue;
            for (int col = begin; col < end; col++, orb[d]++)
                visit(row, col, Gin, in.rowidx[orb[0]][orb[1]], in.colidx[orb[2]][orb[3]]);
        }
    }
}

template <int index>
void sort(DPD &dpd, dpdbuf4 *InBuf, int outfilenum, int pqnum, int rsnum, const std::string &label, double alpha,
          bool accumulate) {
    const int nirreps = InBuf->params->nirreps;
    const int my_irrep = InBuf->file.my_irrep;
    auto store = [=](double &target, double value) { target = accumulate ? target + alpha * value : value; };

#ifdef DPD_TIMER
    timer_on("buf4_sort");
    timer_on(patterns[index]);
#endif

    dpdbuf4 OutBuf;
    dpd.buf4_init(&OutBuf, outfilenum, my_irrep, pqnum, rsnum, pqnum, rsnum, 0, label);

    int64_t core_total = 0;
    for (int h = 0; h < nirreps; h++)
        core_total += 2LL * InBuf->params->rowtot[h] * InBuf->params->coltot[h ^ my_irrep];

    if (core_total <= dpd_memfree()) {
        /* Read everything before writing anything, because a target that does not exist yet has to read as zero. */
        for (int h = 0; h < nirreps; h++) {
            dpd.buf4_mat_irrep_init(InBuf, h);
            dpd.buf4_mat_irrep_rd(InBuf, h);
            dpd.buf4_mat_irrep_init(&OutBuf, h);
            if (accumulate) dpd.buf4_mat_irrep_rd(&OutBuf, h);
        }
        for (int h = 0; h < nirreps; h++)
            visit_sources<index>(
                *InBuf, OutBuf, h, 0, OutBuf.params->rowtot[h], [](int, int, int) { return true; },
                [&](int row, int col, int Gin, int inrow, int incol) {
                    store(OutBuf.matrix[h][row][col], InBuf->matrix[Gin][inrow][incol]);
                });
        for (int h = 0; h < nirreps; h++) {
            dpd.buf4_mat_irrep_wrt(&OutBuf, h);
            dpd.buf4_mat_irrep_close(&OutBuf, h);
            dpd.buf4_mat_irrep_close(InBuf, h);
        }
    } else {
        /* Hold as many rows of the target as fit in half of the memory, and of the source as fit in what remains. */
        auto check = [&dpd](int nrows) {
            if (!nrows) dpd.dpd_error("buf4_sort: Not enough memory for one row!", "outfile");
            return nrows;
        };
        for (int h = 0; h < nirreps; h++) {
            const int rowtot = OutBuf.params->rowtot[h];
            const int coltot = OutBuf.params->coltot[h ^ my_irrep];
            if (!rowtot || !coltot) continue;

            const int out_bucket = check(dpd_rows_per_bucket(dpd_memfree(), 2LL * coltot, rowtot));
            dpd.buf4_mat_irrep_init_block(&OutBuf, h, out_bucket);
            for (int out_start = 0; out_start < rowtot; out_start += out_bucket) {
                const int out_rows = std::min(out_bucket, rowtot - out_start);
                if (accumulate) dpd.buf4_mat_irrep_rd_block(&OutBuf, h, out_start, out_rows);

                /* Find which source rows contribute to this bucket, so that no others are read. */
                std::vector<int> begin(nirreps, INT_MAX), end(nirreps, 0);
                visit_sources<index>(
                    *InBuf, OutBuf, h, out_start, out_rows,
                    [&](int Gin, int first, int last) {
                        begin[Gin] = std::min(begin[Gin], first);
                        end[Gin] = std::max(end[Gin], last + 1);
                        return false;
                    },
                    [](int, int, int, int, int) {});

                for (int G = 0; G < nirreps; G++) {
                    if (begin[G] >= end[G]) continue;
                    /* Reading a buffer may take an extra row, if it is not packed like the file. */
                    const int64_t memory = dpd_memfree() - InBuf->file.params->coltot[G ^ my_irrep];
                    const int in_bucket =
                        check(dpd_rows_per_bucket(memory, InBuf->params->coltot[G ^ my_irrep], end[G] - begin[G]));
                    dpd.buf4_mat_irrep_init_block(InBuf, G, in_bucket);
                    for (int in_start = begin[G]; in_start < end[G]; in_start += in_bucket) {
                        const int in_end = std::min(in_start + in_bucket, end[G]);
                        dpd.buf4_mat_irrep_rd_block(InBuf, G, in_start, in_end - in_start);
                        visit_sources<index>(
                            *InBuf, OutBuf, h, out_start, out_rows,
                            [=](int Gin, int first, int last) {
                                return Gin == G && last >= in_start && first < in_end;
                            },
                            [&](int row, int col, int, int inrow, int incol) {
                                if (inrow >= in_start && inrow < in_end)
                                    store(OutBuf.matrix[h][row][col], InBuf->matrix[G][inrow - in_start][incol]);
                            });
                    }
                    dpd.buf4_mat_irrep_close_block(InBuf, G, in_bucket);
                }
                dpd.buf4_mat_irrep_wrt_block(&OutBuf, h, out_start, out_rows);
            }
            dpd.buf4_mat_irrep_close_block(&OutBuf, h, out_bucket);
        }
    }

    dpd.buf4_close(&OutBuf);

#ifdef DPD_TIMER
    timer_off(patterns[index]);
    timer_off("buf4_sort");
#endif
}

/* One instance of sort() per member of enum indices, so that the compiler can specialize the loops for each. */
template <int... index>
constexpr auto make_sorters(std::integer_sequence<int, index...>) {
    return std::array{&sort<index>...};
}
constexpr auto sorters = make_sorters(std::make_integer_sequence<int, std::size(patterns)>());

}  // namespace

/*
** dpd_buf4_sort(): Permute the indices of a four-index buffer. All 24 permutations are supported, for quantities of
** any irrep, using an out-of-core algorithm if source and target do not both fit in memory.
**
** Arguments:
**   dpdbuf4 *InBuf: A pointer to the already-initialized input buffer.
**   int outfilenum: The PSI unit number for the target data.
**   enum indices index: The desired sorting pattern (see dpd.h).
**   int pqnum, rsnum: The index combinations for the bra and ket indices of the target. N.B. these are NOT error
**     checked for consistency with the input buffer.
**   std::string &label: A string labelling the target.
**
** buf4_sort_axpy() instead adds alpha times the sorted buffer to the target. If all fits in memory, the target need not
** exist yet. Because the target is initialized here, it SHOULD NOT be used to sort a buffer into itself.
*/
int DPD::buf4_sort(dpdbuf4 *InBuf, int outfilenum, enum indices index, int pqnum, int rsnum, const std::string &label) {
    sorters[index](*this, InBuf, outfilenum, pqnum, rsnum, label, 1.0, false);
    return 0;
}

int DPD::buf4_sort(dpdbuf4 *InBuf, int outfilenum, enum indices index, std::string pq, std::string rs,
                   const std::string &label) {
    return buf4_sort(InBuf, outfilenum, index, pairnum(pq), pairnum(rs), label);
}

int DPD::buf4_sort_axpy(dpdbuf4 *InBuf, int outfilenum, enum indices index, int pqnum, int rsnum, const char *label,
                        double alpha) {
    sorters[index](*this, InBuf, outfilenum, pqnum, rsnum, label, alpha, true);
    return 0;
}

}  // namespace psi
