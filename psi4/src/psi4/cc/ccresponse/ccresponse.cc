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
    \ingroup ccresponse
    \brief Enter brief description of file here
*/
/*
**  ccresponse: Program to compute CC linear response properties.
*/

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include "psi4/libpsio/psio.h"
#include "psi4/libciomr/libciomr.h"
#include "psi4/libdpd/dpd.h"
#include "psi4/libqt/qt.h"
#include "psi4/physconst.h"
#include "psi4/psifiles.h"
#include "psi4/libmints/wavefunction.h"
#include "psi4/psi4-dec.h"
#include "Params.h"
#include "MOInfo.h"
#include "Local.h"
#include "globals.h"

namespace psi {
namespace ccresponse {

/* Function prototypes */
void init_io();
void title();
void get_moinfo(std::shared_ptr<Wavefunction>);
void get_params(std::shared_ptr<Wavefunction>, Options &);
void cleanup();
void exit_io();
int **cacheprep_rhf(int level, int *cachefiles);
int **cacheprep_uhf(int level, int *cachefiles);
void cachedone_uhf(int **cachelist);
void cachedone_rhf(int **cachelist);
void hbar_extra();
void cc2_hbar_extra();
void sort_lamps();
void lambda_residuals();

void local_init();
void local_done();

void polar(std::shared_ptr<Wavefunction> ref_wfn);
void optrot(std::shared_ptr<Wavefunction> ref_wfn);
void roa(std::shared_ptr<Wavefunction> ref_wfn);

void preppert(std::shared_ptr<BasisSet> primary);
void compute_X(const char *pert, int irrep, double omega);
void triples_response();

PsiReturnType ccresponse(std::shared_ptr<Wavefunction> ref_wfn, Options &options) {
    int **cachelist, *cachefiles;

    init_io();
    title();
    get_moinfo(ref_wfn);
    get_params(ref_wfn, options);

    cachefiles = init_int_array(PSIO_MAXUNIT);

    if (params.ref == 2) { /*** UHF references ***/
        cachelist = cacheprep_uhf(params.cachelev, cachefiles);

        std::vector<std::pair<Dimension, int *>> spaces;
        spaces.emplace_back(moinfo.aoccpi, moinfo.aocc_sym);
        spaces.emplace_back(moinfo.avirtpi, moinfo.avir_sym);
        spaces.emplace_back(moinfo.boccpi, moinfo.bocc_sym);
        spaces.emplace_back(moinfo.bvirtpi, moinfo.bvir_sym);
        dpd_init(0, moinfo.nirreps, params.memory, 0, cachefiles, cachelist, nullptr, spaces);
    } else { /*** RHF/ROHF references ***/
        cachelist = cacheprep_rhf(params.cachelev, cachefiles);

        std::vector<std::pair<Dimension, int *>> spaces;
        spaces.emplace_back(moinfo.occpi, moinfo.occ_sym);
        spaces.emplace_back(moinfo.virtpi, moinfo.vir_sym);
        dpd_init(0, moinfo.nirreps, params.memory, 0, cachefiles, cachelist, nullptr, spaces);
    }

    if (params.local) local_init();

    if (params.wfn == "CC2") {
        cc2_hbar_extra();
    } else {
        hbar_extra();
    }

    if (params.wfn == "CCSD_AT") {
        triples_response();
    } else {
        sort_lamps();                                /* should be removed sometime - provided by cclambda */
        if (params.wfn != "CC2") lambda_residuals(); /* don't do this for CC2 */

        preppert(ref_wfn->basisset());

        if (params.prop == "POLARIZABILITY") polar(ref_wfn);
        if (params.prop == "ROTATION") optrot(ref_wfn);
        if (params.prop == "ROA_TENSOR") roa(ref_wfn);
    }

    if (params.local) local_done();

    dpd_close(0);

    if (params.ref == 2)
        cachedone_uhf(cachelist);
    else
        cachedone_rhf(cachelist);
    free(cachefiles);

    cleanup();

    exit_io();

    return PsiReturnType::Success;
}

/* triples_response(): For the gradient of closed-shell a-CCSD(T), solve for the first-order response of T to the
** triples,
**
**   <mu| [HBAR, X] |0> = - dE[a-(T)] / dL(mu),
**
** where the derivatives ("T3BAR") come from cctriples. X then plays the part of the right-hand state in what is
** otherwise an EOM-CCSD gradient, so store it as such for ccdensity. That also needs one element of HBAR that cceom
** usually sorts.
*/
void triples_response() {
    dpdfile2 X1;
    dpdbuf4 X2, W;

    compute_X("T3", 0, 0.0);

    global_dpd_->file2_init(&X1, PSIF_CC_OEI, 0, 0, 1, "X_T3_IA (0.000)");
    global_dpd_->file2_copy(&X1, PSIF_CC_RAMPS, "RIA 0 -1");
    global_dpd_->file2_copy(&X1, PSIF_CC_RAMPS, "Ria 0 -1");
    global_dpd_->file2_close(&X1);

    global_dpd_->buf4_init(&X2, PSIF_CC_LR, 0, 0, 5, 0, 5, 0, "X_T3_IjAb (0.000)");
    global_dpd_->buf4_copy(&X2, PSIF_CC_RAMPS, "RIjAb 0 -1");
    global_dpd_->buf4_close(&X2);
    global_dpd_->buf4_init(&X2, PSIF_CC_LR, 0, 0, 5, 0, 5, 0, "X_T3_(2IjAb-IjbA) (0.000)");
    global_dpd_->buf4_copy(&X2, PSIF_CC_RAMPS, "2RIjAb - RIjbA 0 -1");
    global_dpd_->buf4_close(&X2);
    global_dpd_->buf4_init(&X2, PSIF_CC_LR, 0, 2, 7, 0, 5, 1, "X_T3_IjAb (0.000)");
    global_dpd_->buf4_copy(&X2, PSIF_CC_RAMPS, "RIJAB 0 -1");
    global_dpd_->buf4_copy(&X2, PSIF_CC_RAMPS, "Rijab 0 -1");
    global_dpd_->buf4_close(&X2);

    global_dpd_->buf4_init(&W, PSIF_CC_HBAR, 0, 11, 5, 11, 5, 0, "WAmEf");
    global_dpd_->buf4_scmcopy(&W, PSIF_CC_HBAR, "WAmEf 2(Am,Ef) - (Am,fE)", 2);
    global_dpd_->buf4_sort_axpy(&W, PSIF_CC_HBAR, pqsr, 11, 5, "WAmEf 2(Am,Ef) - (Am,fE)", -1);
    global_dpd_->buf4_close(&W);
}

void init_io() {
    int i;

    timer_on("ccresponse");

    for (i = PSIF_CC_MIN; i <= PSIF_CC_MAX; i++) psio_open(i, 1);

    /* Clear out DIIS TOC Entries */
    psio_close(PSIF_CC_DIIS_AMP, 0);
    psio_close(PSIF_CC_DIIS_ERR, 0);

    psio_open(PSIF_CC_DIIS_AMP, 0);
    psio_open(PSIF_CC_DIIS_ERR, 0);
}

void title() {
    outfile->Printf("\t\t\t**************************\n");
    outfile->Printf("\t\t\t*                        *\n");
    outfile->Printf("\t\t\t*       ccresponse       *\n");
    outfile->Printf("\t\t\t*                        *\n");
    outfile->Printf("\t\t\t**************************\n");
}

void exit_io() {
    int i;

    /* Close all dpd data files here */
    for (i = PSIF_CC_MIN; i < PSIF_CC_TMP; i++) psio_close(i, 1);
    for (i = PSIF_CC_TMP; i <= PSIF_CC_TMP11; i++) psio_close(i, 0); /* get rid of TMP files */
    for (i = PSIF_CC_TMP11 + 1; i <= PSIF_CC_MAX; i++) psio_close(i, 1);

    timer_off("ccresponse");
}

}
}  // namespace psi
