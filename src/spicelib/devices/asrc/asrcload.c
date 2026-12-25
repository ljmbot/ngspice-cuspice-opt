/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1987 Kanwar Jit Singh
**********/

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "asrcdefs.h"
#include "ngspice/sperror.h"
#include "ngspice/suffix.h"


int    asrc_nvals = 0;
double *asrc_vals = NULL;
double *asrc_derivs = NULL;


/* The expressions of all sources of the circuit are handed to the parse
 * tree compiler in one go, which generates native code for them when it can
 * (ptcjit.c).  Each instance then keeps what is needed to call the code of
 * its expression directly, without going through IFeval().
 */

static void
ASRCnativeSetup(ASRCmodel *model)
{
    ASRCmodel *m;
    ASRCinstance *here;
    IFparseTree **trees;
    int n = 0;

    for (m = model; m; m = ASRCnextModel(m))
        for (here = ASRCinstances(m); here; here = ASRCnextInstance(here))
            n++;

    trees = TMALLOC(IFparseTree *, n + 1);

    n = 0;
    for (m = model; m; m = ASRCnextModel(m))
        for (here = ASRCinstances(m); here; here = ASRCnextInstance(here))
            trees[n++] = here->ASRCtree;

    PTCnativePrepare(trees, n);

    for (m = model; m; m = ASRCnextModel(m))
        for (here = ASRCinstances(m); here; here = ASRCnextInstance(here)) {
            here->ASRCnatState = 1;
            if (!PTCnativeGet(here->ASRCtree, &here->ASRCnat))
                here->ASRCnat.fn = NULL;
        }

    txfree(trees);
}


/* actually load the current voltage value into the
 * sparse matrix previously provided
 */

int
ASRCload(GENmodel *inModel, CKTcircuit *ckt)
{
    ASRCmodel *model = (ASRCmodel*) inModel;
    ASRCinstance *here;
    int i, j;
    double rhs;
    double difference;
    double factor;

    /* the fudge factor of PTdivide(), as IFeval() computes it from gmin */
    const double fudge = ckt->CKTgmin * 1.0e-20;

    for (; model; model = ASRCnextModel(model)) {
        for (here = ASRCinstances(model); here; here=ASRCnextInstance(here)) {

            if (here->ASRCnatState == 0)
                ASRCnativeSetup((ASRCmodel *) inModel);

            difference = (here->ASRCtemp + here->ASRCdtemp) - 300.15;
            factor = 1.0
                + here->ASRCtc1 * difference
                + here->ASRCtc2 * difference * difference;

            if (here->ASRCreciproctc == 1)
                factor = 1 / factor;

            /*
             * Get the function and its derivatives evaluated
             */
            i = here->ASRCtree->numVars;
            if (asrc_nvals < i) {
                asrc_nvals = i;
                asrc_vals = TREALLOC(double, asrc_vals, i);
                asrc_derivs = TREALLOC(double, asrc_derivs, i);
            }

            j = 0;

            /*
             * Fill the vector of values from the previous solution
             */
            for (i = 0; i < here->ASRCtree->numVars; i++)
                asrc_vals[i] = ckt->CKTrhsOld[here->ASRCvars[i]];

            /* Native code first.  When there is none, or when it backs off
             * (it has not stored anything then), IFeval() does the job and
             * reports errors as it always did. */
            if (!here->ASRCnat.fn ||
                here->ASRCnat.fn(asrc_vals, here->ASRCnat.k, here->ASRCnat.x,
                                 fudge, &rhs, asrc_derivs) != 0)
            {
                if (here->ASRCtree->IFeval(here->ASRCtree, ckt->CKTgmin, &rhs, asrc_vals, asrc_derivs) != OK)
                    return(E_BADPARM);
            }

            /* The convergence test */
            here->ASRCprev_value = rhs;

            /* The ac load precomputation and storage */
            if (ckt->CKTmode & MODEINITSMSIG)
                for (i = 0; i < here->ASRCtree->numVars; i++)
                    here->ASRCacValues[i] = asrc_derivs[i];

            if (here->ASRCtype == ASRC_VOLTAGE) {

                *(here->ASRCposPtr[j++]) += 1.0;
                *(here->ASRCposPtr[j++]) -= 1.0;
                *(here->ASRCposPtr[j++]) -= 1.0;
                *(here->ASRCposPtr[j++]) += 1.0;

                for (i = 0; i < here->ASRCtree->numVars; i++) {
                    rhs -= (asrc_vals[i] * asrc_derivs[i]);

                    *(here->ASRCposPtr[j++]) -= asrc_derivs[i] * factor;
                }

                ckt->CKTrhs[here->ASRCbranch] += factor * rhs;

            } else {

                for (i = 0; i < here->ASRCtree->numVars; i++) {
                    rhs -= (asrc_vals[i] * asrc_derivs[i]);

                    *(here->ASRCposPtr[j++]) += asrc_derivs[i] * factor;
                    *(here->ASRCposPtr[j++]) -= asrc_derivs[i] * factor;
                }

                ckt->CKTrhs[here->ASRCposNode] -= factor * rhs;
                ckt->CKTrhs[here->ASRCnegNode] += factor * rhs;
            }

            /* Store the rhs for small signal analysis */
            if (ckt->CKTmode & MODEINITSMSIG)
                here->ASRCacValues[here->ASRCtree->numVars] = factor * rhs;
        }
    }

    return(OK);
}
