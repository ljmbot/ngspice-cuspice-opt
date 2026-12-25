/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
Modified: September 2003 Paolo Nenzi
**********/
/*
 */

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "capdefs.h"
#include "ngspice/sperror.h"
#include "ngspice/suffix.h"


int
CAPtrunc (GENmodel *inModel, CKTcircuit *ckt, double *timeStep)
{
    CAPmodel *model = (CAPmodel*)inModel ;
    CAPinstance *here ;
    int q [CKT_TERR_CHUNK] ;
    int n = 0 ;

    /* CKTterr() for every instance, in this order */
    for ( ; model != NULL ; model = CAPnextModel(model))
    {
        for (here = CAPinstances(model); here != NULL ; here = CAPnextInstance(here))
        {
            q [n++] = here->CAPqcap ;
            if (n == CKT_TERR_CHUNK) {
                CKTterrN (q, n, ckt, timeStep) ;
                n = 0 ;
            }
        }
    }
    CKTterrN (q, n, ckt, timeStep) ;

    return (OK) ;
}
