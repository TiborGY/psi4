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

// Minimal hosting globals for the standalone test of the libdpd sorts. The
// libraries on its link line are not standalone archives -- they reference a few
// runtime globals normally defined in core.cc, and the parts of libdpd that share
// unity objects with the sorts reference functions of libqt and libmints. Linking
// those two for real cascades into the whole of libmints and Libint, so stubs are
// the bounded fix.

#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>

#include "psi4/libmints/dimension.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libqt/qt.h"

namespace psi {

std::string restart_id;
char *psi_file_prefix = strdup("dpd_test");

// Has to work, because libdpd prints to it before it throws an error.
std::shared_ptr<PsiOutStream> outfile = std::make_shared<PsiOutStream>();

// Needed for struct thread_data in dpd.h.
Dimension::Dimension() {}

// The sorts call none of the functions below. Should that change, a stub that just
// returned would make them fail for no apparent reason, so say what is wrong.
namespace {
[[noreturn]] void missing(const char *name) {
    std::fprintf(stderr, "%s is only a stub here, see psi4/src/psi4/libdpd/test/stubs.cc\n", name);
    std::abort();
}
}  // namespace

void C_DAXPY(std::size_t, double, const double *, int, double *, int) { missing("C_DAXPY"); }
void C_DCOPY(std::size_t, double *, int, double *, int) { missing("C_DCOPY"); }
double C_DDOT(std::size_t, const double *, int, const double *, int) { missing("C_DDOT"); }
void C_DGEMM(char, char, int, int, int, double, double *, int, double *, int, double, double *, int) {
    missing("C_DGEMM");
}
void C_DGEMV(char, int, int, double, double *, int, double *, int, double, double *, int) { missing("C_DGEMV"); }
void C_DSCAL(std::size_t, double, double *, int) { missing("C_DSCAL"); }
int C_DSYEV(char, char, int, double *, int, double *, double *, int) { missing("C_DSYEV"); }
void dirprd_block(double **, double **, int, int) { missing("dirprd_block"); }
double dot_block(double **, double **, int, int, double) { missing("dot_block"); }
void newmm_rking(double **, int, double **, int, double **, int, int, int, double, double) { missing("newmm_rking"); }
void timer_off(const std::string &) { missing("timer_off"); }
void timer_on(const std::string &) { missing("timer_on"); }

}  // namespace psi
