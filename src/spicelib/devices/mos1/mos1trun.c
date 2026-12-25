/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
**********/
/*
 */

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "mos1defs.h"
#include "ngspice/sperror.h"
#include "ngspice/suffix.h"


int
MOS1trunc(GENmodel *inModel, CKTcircuit *ckt, double *timeStep)
{
    MOS1model *model = (MOS1model *)inModel;
    MOS1instance *here;
    int q[CKT_TERR_CHUNK];
    int n = 0;

    /* CKTterr() for the three charges of every instance, in this order */
    for( ; model != NULL; model = MOS1nextModel(model)) {
        for(here=MOS1instances(model);here!=NULL;here = MOS1nextInstance(here)){

            q[n++] = here->MOS1qgs;
            q[n++] = here->MOS1qgd;
            q[n++] = here->MOS1qgb;
            if (n > CKT_TERR_CHUNK - 3) {
                CKTterrN(q, n, ckt, timeStep);
                n = 0;
            }
        }
    }
    CKTterrN(q, n, ckt, timeStep);
    return(OK);
}
