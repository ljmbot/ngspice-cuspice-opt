/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
Modified: September 2003 Paolo Nenzi
**********/

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "capdefs.h"
#include "ngspice/trandefs.h"
#include "ngspice/sperror.h"
#include "ngspice/suffix.h"

#ifndef PREDICTOR

/* ------------------------------------------------------------------------
 *  THE TRANSIENT ITERATION
 *
 *  Nearly every call of CAPload() is an ordinary Newton iteration of the
 *  transient analysis: no initial conditions, not the first timepoint, and
 *  the first or second order of one of the two integration methods.
 *  cap_tran() is the loop of CAPload() for just that.  Per capacitor it
 *  does the arithmetic of that loop and of NIintegrate() in the same
 *  order, so the results are bit-identical, with all that is the same for
 *  every capacitor (the mode, the method, the order, the coefficients)
 *  taken out of the loop.
 *
 *  Keep it in step with the loop below and with niinteg.c.
 * ------------------------------------------------------------------------ */

#define CAP_GEAR1   1
#define CAP_GEAR2   2
#define CAP_TRAP1   3
#define CAP_TRAP2   4

#if defined(__GNUC__)
#define CAP_INLINE static inline __attribute__((always_inline))
#else
#define CAP_INLINE static inline
#endif

CAP_INLINE void
cap_tran(CAPmodel *model, CKTcircuit *ckt, const int kind)
{
    double * const s0 = ckt->CKTstate0;
    double * const s1 = ckt->CKTstate1;
    double * const s2 = ckt->CKTstate2;
    double * const rhs = ckt->CKTrhs;
    double * const rhsOld = ckt->CKTrhsOld;
    const double ag0 = ckt->CKTag[0];
    const double ag1 = ckt->CKTag[1];
    const double ag2 = ckt->CKTag[2];
    const int pred = (ckt->CKTmode & MODEINITPRED) != 0;
    CAPinstance *here;

    for ( ; model != NULL; model = CAPnextModel(model))
        for (here = CAPinstances(model); here != NULL;
                here = CAPnextInstance(here)) {

            const double m = here->CAPm;
            const double cap = here->CAPcapac;
            const int qcap = here->CAPqcap;
            const int pos = here->CAPposNode;
            const int neg = here->CAPnegNode;
            double q, cc, geq, ceq;

            if (pred)
                q = s1[qcap];
            else
                q = cap * (rhsOld[pos] - rhsOld[neg]);
            s0[qcap] = q;

            if (kind == CAP_GEAR2) {
                cc = 0;
                cc += ag2 * s2[qcap];
                cc += ag1 * s1[qcap];
                cc += ag0 * q;
            } else if (kind == CAP_GEAR1) {
                cc = 0;
                cc += ag1 * s1[qcap];
                cc += ag0 * q;
            } else if (kind == CAP_TRAP2) {
                cc = - s1[qcap + 1] * ag1 + ag0 * (q - s1[qcap]);
            } else {
                cc = ag0 * q + ag1 * s1[qcap];
            }
            s0[qcap + 1] = cc;

            ceq = cc - ag0 * q;
            geq = ag0 * cap;

            *(here->CAPposPosPtr) += m * geq;
            *(here->CAPnegNegPtr) += m * geq;
            *(here->CAPposNegPtr) -= m * geq;
            *(here->CAPnegPosPtr) -= m * geq;
            rhs[pos] -= m * ceq;
            rhs[neg] += m * ceq;
        }
}

#endif /* PREDICTOR */


int
CAPload(GENmodel *inModel, CKTcircuit *ckt)
/* actually load the current capacitance value into the
 * sparse matrix previously provided
 */
{
    CAPmodel *model = (CAPmodel*)inModel;
    CAPinstance *here;
    int cond1;
    double vcap;
    double geq;
    double ceq;
    int error;
    double m;

#ifndef PREDICTOR
    if ((ckt->CKTmode & MODETRAN) &&
        !(ckt->CKTmode & (MODEINITTRAN | MODEINITJCT)))
    {
        if (ckt->CKTintegrateMethod == GEAR) {
            if (ckt->CKTorder == 2) {
                cap_tran(model, ckt, CAP_GEAR2);
                return(OK);
            }
            if (ckt->CKTorder == 1) {
                cap_tran(model, ckt, CAP_GEAR1);
                return(OK);
            }
        } else if (ckt->CKTintegrateMethod == TRAPEZOIDAL) {
            if (ckt->CKTorder == 2) {
                cap_tran(model, ckt, CAP_TRAP2);
                return(OK);
            }
            if (ckt->CKTorder == 1) {
                cap_tran(model, ckt, CAP_TRAP1);
                return(OK);
            }
        }
    }
#endif /* PREDICTOR */

    /* check if capacitors are in the circuit or are open circuited */
    if(ckt->CKTmode & (MODETRAN|MODEAC|MODETRANOP) ) {
        /* evaluate device independent analysis conditions */
        cond1=
            ( ( (ckt->CKTmode & MODEDC) &&
                (ckt->CKTmode & MODEINITJCT) )
              || ( ( ckt->CKTmode & MODEUIC) &&
                   ( ckt->CKTmode & MODEINITTRAN) ) ) ;
        /*  loop through all the capacitor models */
        for( ; model != NULL; model = CAPnextModel(model)) {

            /* loop through all the instances of the model */
            for (here = CAPinstances(model); here != NULL ;
                    here=CAPnextInstance(here)) {

                m = here->CAPm;

                if(cond1) {
                    vcap = here->CAPinitCond;
                } else {
                    vcap = *(ckt->CKTrhsOld+here->CAPposNode) -
                           *(ckt->CKTrhsOld+here->CAPnegNode) ;
                }
                if(ckt->CKTmode & (MODETRAN | MODEAC)) {
#ifndef PREDICTOR
                    if(ckt->CKTmode & MODEINITPRED) {
                        *(ckt->CKTstate0+here->CAPqcap) =
                            *(ckt->CKTstate1+here->CAPqcap);
                    } else { /* only const caps - no poly's */
#endif /* PREDICTOR */
                        *(ckt->CKTstate0+here->CAPqcap) = here->CAPcapac * vcap;
                        if((ckt->CKTmode & MODEINITTRAN)) {
                            *(ckt->CKTstate1+here->CAPqcap) =
                                *(ckt->CKTstate0+here->CAPqcap);
                        }
#ifndef PREDICTOR
                    }
#endif /* PREDICTOR */
                    error = NIintegrate(ckt,&geq,&ceq,here->CAPcapac,
                                        here->CAPqcap);
                    if(error) return(error);
                    if(ckt->CKTmode & MODEINITTRAN) {
                        *(ckt->CKTstate1+here->CAPccap) =
                            *(ckt->CKTstate0+here->CAPccap);
                    }
                    *(here->CAPposPosPtr) += m * geq;
                    *(here->CAPnegNegPtr) += m * geq;
                    *(here->CAPposNegPtr) -= m * geq;
                    *(here->CAPnegPosPtr) -= m * geq;
                    *(ckt->CKTrhs+here->CAPposNode) -= m * ceq;
                    *(ckt->CKTrhs+here->CAPnegNode) += m * ceq;
                } else
                    *(ckt->CKTstate0+here->CAPqcap) = here->CAPcapac * vcap;
            }
        }
    }
    return(OK);
}

