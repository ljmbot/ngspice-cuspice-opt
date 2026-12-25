/* ------------------------------------------------------------------------
 *  NIintegrateInline()
 *
 *  The twin of NIintegrate() (maths/ni/niinteg.c) for the device load
 *  functions, which run once per Newton iteration and integrate one or
 *  several charges per instance.  It does the arithmetic of NIintegrate()
 *  in the same order for the first two orders of both integration methods,
 *  and leaves everything else, the error cases included, to NIintegrate()
 *  itself.  The results are bit-identical; what is saved is the call, the
 *  jump table and the round trip of the two results through memory.
 *
 *  Keep it in step with niinteg.c.
 * ------------------------------------------------------------------------ */

#ifndef ngspice_NIINLINE_H
#define ngspice_NIINLINE_H

#include "ngspice/cktdefs.h"
#include "ngspice/sperror.h"

#if defined(__GNUC__)
#define NI_INLINE static inline __attribute__((always_inline))
#else
#define NI_INLINE static inline
#endif

NI_INLINE int
NIintegrateInline(CKTcircuit *ckt, double *geq, double *ceq, double cap, int qcap)
{
    double * const s0 = ckt->CKTstate0;
    const int order = ckt->CKTorder;
    double cc;

    if (ckt->CKTintegrateMethod == GEAR) {
        if (order == 2) {
            cc = 0;
            cc += ckt->CKTag[2] * ckt->CKTstate2[qcap];
            cc += ckt->CKTag[1] * ckt->CKTstate1[qcap];
            cc += ckt->CKTag[0] * s0[qcap];
        } else if (order == 1) {
            cc = 0;
            cc += ckt->CKTag[1] * ckt->CKTstate1[qcap];
            cc += ckt->CKTag[0] * s0[qcap];
        } else {
            return NIintegrate(ckt, geq, ceq, cap, qcap);
        }
    } else if (ckt->CKTintegrateMethod == TRAPEZOIDAL) {
        if (order == 2) {
            cc = - ckt->CKTstate1[qcap + 1] * ckt->CKTag[1] +
                 ckt->CKTag[0] * (s0[qcap] - ckt->CKTstate1[qcap]);
        } else if (order == 1) {
            cc = ckt->CKTag[0] * s0[qcap] + ckt->CKTag[1] * ckt->CKTstate1[qcap];
        } else {
            return NIintegrate(ckt, geq, ceq, cap, qcap);
        }
    } else {
        return NIintegrate(ckt, geq, ceq, cap, qcap);
    }

    s0[qcap + 1] = cc;
    *ceq = cc - ckt->CKTag[0] * s0[qcap];
    *geq = ckt->CKTag[0] * cap;

    return OK;
}

#endif
