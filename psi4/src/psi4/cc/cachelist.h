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

#ifndef CC_CACHELIST_H
#define CC_CACHELIST_H

#include <initializer_list>

namespace psi {

/*! \file
    \ingroup CC
    \brief DPD cache setup shared by cctransort and all the cc modules
*/

/// Mark the CC files whose entries DPD may cache and build the matrix of cacheable DPD patterns.
/// Level 0 caches nothing, 1 adds oooo and ooov, 2 adds oovv and ovov, 3 adds ovvv, and 4 adds vvvv.
///
/// \param level       cache level, 0-4 (see CACHELEVEL)
/// \param cachefiles  array of length PSIO_MAXUNIT, in which the entries of cacheable files are set to 1
/// \param extra_files module-specific files to cache, besides the integrals, denominators, T amplitudes, and HBAR
/// \return the matrix to pass to DPD, to be released with free_int_matrix() after DPD is closed
int **cacheprep_rhf(int level, int *cachefiles, std::initializer_list<int> extra_files);
int **cacheprep_uhf(int level, int *cachefiles, std::initializer_list<int> extra_files);

}  // namespace psi

#endif
