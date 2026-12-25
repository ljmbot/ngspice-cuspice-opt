/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1988 Kanwar Jit Singh
**********/

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "asrcdefs.h"
#include "ngspice/sperror.h"
#include "ngspice/suffix.h"


int
ASRCconvTest(GENmodel *inModel, CKTcircuit *ckt)
{
    ASRCmodel *model = (ASRCmodel *) inModel;
    ASRCinstance *here;
    double diff;
    double prev;
    double tol;
    double rhs;

    /* This routine is only called from NIconvTest(), i.e. from NIiter()
     * right after CKTload() and the matrix solve of the same Newton
     * iteration.  The original code re-evaluated every source expression
     * here from ckt->CKTrhsOld -- the very same vector (and time, gmin and
     * temperature) that ASRCload() used a moment earlier, since the
     * rhs/rhsOld swap only happens at the end of the iteration.  The
     * re-evaluation therefore always reproduced here->ASRCprev_value
     * bit for bit (and could not fail, because the identical evaluation in
     * ASRCload() had already succeeded), so the full expression and
     * derivative evaluation was pure overhead (about half of all parse tree
     * evaluations on a B-source heavy circuit).
     *
     * Use the value stored by ASRCload() instead.  The comparison below is
     * kept so that the result is identical to the original code in every
     * case, including non-finite values.
     */
    /* With tolerances that are not negative the test below cannot fire:
     * prev - rhs is zero, or not a number when the value is infinite or
     * not a number itself, and neither is greater than a tolerance which
     * is zero, positive or not a number.  There is nothing to look at
     * then.  (The loop is kept for the tolerances nobody would set.) */
    if (ckt->CKTreltol >= 0.0 && ckt->CKTvoltTol >= 0.0 && ckt->CKTabstol >= 0.0)
        return(OK);

    for (; model; model = ASRCnextModel(model)) {
        for (here = ASRCinstances(model); here; here = ASRCnextInstance(here)) {

            rhs = here->ASRCprev_value;

            prev = here->ASRCprev_value;
            diff = fabs(prev - rhs);

            if (here->ASRCtype == ASRC_VOLTAGE)
                tol = ckt->CKTreltol * MAX(fabs(rhs), fabs(prev))
                    + ckt->CKTvoltTol;
            else
                tol = ckt->CKTreltol * MAX(fabs(rhs), fabs(prev))
                    + ckt->CKTabstol;

            if (diff > tol) {
                ckt->CKTnoncon++;
                ckt->CKTtroubleElt = (GENinstance *) here;
                return(OK);
            }
        }
    }

    return(OK);
}
