/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
**********/
/*
 */

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "inddefs.h"
#include "ngspice/sperror.h"
#include "ngspice/suffix.h"


int
INDtrunc (GENmodel *inModel, CKTcircuit *ckt, double *timeStep)
{
    INDmodel *model = (INDmodel*)inModel ;
    INDinstance *here ;
    int q [CKT_TERR_CHUNK] ;
    int n = 0 ;

    /* CKTterr() for every instance, in this order */
    for ( ; model!= NULL ; model = INDnextModel(model))
    {
        for (here = INDinstances(model); here != NULL ; here = INDnextInstance(here))
        {
            q [n++] = here->INDflux ;
            if (n == CKT_TERR_CHUNK) {
                CKTterrN (q, n, ckt, timeStep) ;
                n = 0 ;
            }
        }
    }
    CKTterrN (q, n, ckt, timeStep) ;

    return (OK) ;
}
