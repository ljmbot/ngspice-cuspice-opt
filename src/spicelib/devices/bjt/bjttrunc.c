/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
**********/
/*
 */

/*
 * This routine performs truncation error calculations for
 * BJTs in the circuit.
 */

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "bjtdefs.h"
#include "ngspice/sperror.h"
#include "ngspice/suffix.h"


int
BJTtrunc(GENmodel *inModel, CKTcircuit *ckt, double *timeStep)

{
    BJTmodel *model = (BJTmodel*)inModel;
    BJTinstance *here;
    int q[CKT_TERR_CHUNK];
    int n = 0;

    /* CKTterr() for the three charges of every instance, in this order */
    for( ; model != NULL; model = BJTnextModel(model)) {
        for(here=BJTinstances(model);here!=NULL;here = BJTnextInstance(here)){

            q[n++] = here->BJTqbe;
            q[n++] = here->BJTqbc;
            q[n++] = here->BJTqsub;
            if (n > CKT_TERR_CHUNK - 3) {
                CKTterrN(q, n, ckt, timeStep);
                n = 0;
            }
        }
    }
    CKTterrN(q, n, ckt, timeStep);
    return(OK);
}
