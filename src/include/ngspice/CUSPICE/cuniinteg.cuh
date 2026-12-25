#include <stdio.h>
#include "ngspice/sperror.h"

#ifndef TRAPEZOIDAL
#define TRAPEZOIDAL 1
#endif
#ifndef GEAR
#define GEAR 2
#endif

/* Full integrator: branches on CKTintegrateMethod. GEAR = multistep BDF
 * (mirrors the host NIintegrate() in src/maths/ni/niinteg.c); otherwise
 * trapezoidal. CKTmaxOrder defaults to 2, so only orders 1 and 2 are handled.
 *
 * Fix for GEAR order-2 collapse on CUSPICE: the original kernel had no method
 * branch and stamped the trapezoidal companion even for GEAR runs. Because
 * NIcomCof() produces different CKTag[] for GEAR (and gear order-2 is a 3-term
 * BDF needing CKTag[2]/CKTstate2), the trapezoidal formula built a wrong
 * companion matrix, Newton diverged at the reactive node, and the timestep
 * collapsed. Gear order-1 happened to coincide with the trapezoidal order-1
 * form, which is why only the order>=2 escalation failed. */
extern "C"
__device__
static
int
cuNIintegrate_device_kernel_ex
(
double *CKTstate_0, double *CKTstate_1, double *CKTstate_2, double *geq, double *ceq,
double value, int charge, double CKTag_0, double CKTag_1, double CKTag_2,
int CKTorder, int CKTintegrateMethod
)
{

#define current charge+1

    if (CKTintegrateMethod == GEAR) {
        /* multistep BDF (gear):
         *   order 1: CKTag_1*state_1[charge] + CKTag_0*state_0[charge]
         *   order 2: CKTag_2*state_2[charge] + CKTag_1*state_1[charge] + CKTag_0*state_0[charge] */
        double ccap = 0.0 ;
        if (CKTorder == 2)
            ccap += CKTag_2 * CKTstate_2 [charge] ;
        else if (CKTorder != 1) {
            printf ("Error inside the integration formula\n") ;
            return (E_ORDER) ;
        }
        ccap += CKTag_1 * CKTstate_1 [charge] ;
        ccap += CKTag_0 * CKTstate_0 [charge] ;
        CKTstate_0 [current] = ccap ;
    } else {
        /* trapezoidal */
        switch (CKTorder)
        {
            case 1:
                CKTstate_0 [current] = CKTag_0 * (CKTstate_0 [charge]) + CKTag_1 * (CKTstate_1 [charge]) ;
                break ;

            case 2:
                CKTstate_0 [current] = -CKTstate_1 [current] * CKTag_1 + CKTag_0 * (CKTstate_0 [charge] - CKTstate_1 [charge]) ;
                break ;

            default:
                printf ("Error inside the integration formula\n") ;
                return (E_ORDER) ;
        }
    }

    *ceq = CKTstate_0 [current] - CKTag_0 * CKTstate_0 [charge] ;
    *geq = CKTag_0 * value ;

    return (OK) ;
}

/* Back-compatibility wrapper: legacy callers (e.g. cubsim4v7load.cu) keep the
 * original 9-argument signature and trapezoidal behaviour. */
extern "C"
__device__
static
int
cuNIintegrate_device_kernel
(
double *CKTstate_0, double *CKTstate_1, double *geq, double *ceq,
double value, int charge, double CKTag_0, double CKTag_1, int CKTorder
)
{
    return cuNIintegrate_device_kernel_ex (CKTstate_0, CKTstate_1, (double *) 0, geq, ceq,
            value, charge, CKTag_0, CKTag_1, 0.0, CKTorder, TRAPEZOIDAL) ;
}
