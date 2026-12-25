/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
**********/

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"

#if defined(__SSE2__)
#include <emmintrin.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#endif

#define ccap (qcap+1)


void
CKTterr (int qcap, CKTcircuit *ckt, double *timeStep)
{ 
    double volttol, chargetol, tol, del ;
    double diff [8] ;
    double deltmp [8] ;
    double factor = 0 ;
    int i, j ;
    static double gearCoeff [] = {
        .5,
        .2222222222,
        .1363636364,
        .096,
        .07299270073,
        .05830903790
    } ;
    static double trapCoeff [] = {
        .5,
        .08333333333
    } ;

    volttol = ckt->CKTabstol + ckt->CKTreltol * MAX (fabs (ckt->CKTstate0 [ccap]), fabs (ckt->CKTstate1 [ccap])) ;

    chargetol = MAX (fabs (ckt->CKTstate0 [qcap]), fabs (ckt->CKTstate1 [qcap])) ;
    chargetol = ckt->CKTreltol * MAX (chargetol, ckt->CKTchgtol) / ckt->CKTdelta ;

    tol = MAX (volttol, chargetol) ;

    /* now divided differences */
    for (i = ckt->CKTorder + 1 ; i >= 0 ; i--)
    {
        diff [i] = ckt->CKTstates[i] [qcap] ;
    }
    for (i = 0 ; i <= ckt->CKTorder ; i++)
    {
        deltmp [i] = ckt->CKTdeltaOld [i] ;
    }
    j = ckt->CKTorder ;
    for (;;)
    {
        for (i = 0 ; i <= j ; i++)
        {
            diff [i] = (diff [i] - diff [i + 1]) / deltmp [i] ;
        }

        if (--j < 0)
            break ;

        for (i = 0 ; i <= j ; i++)
        {
            deltmp [i] = deltmp [i + 1] + ckt->CKTdeltaOld [i] ;
        }
    }
    switch (ckt->CKTintegrateMethod)
    {
        case GEAR:
            factor = gearCoeff [ckt->CKTorder - 1] ;
            break ;

        case TRAPEZOIDAL:
            factor = trapCoeff [ckt->CKTorder - 1] ;
            break ;
    }
    del = ckt->CKTtrtol * tol / MAX (ckt->CKTabstol, factor * fabs (diff [0])) ;
    if (ckt->CKTorder == 2)
    {
        del = sqrt (del) ;
    } else if (ckt->CKTorder > 2) {
        del = exp (log (del) / ckt->CKTorder) ;
    }

    *timeStep = MIN (*timeStep, del) ;

    return ;
}


/*
 *  CKTterrN (qcap, n, ckt, timeStep)
 *
 *  The same as n calls of CKTterr(), for the charges qcap[0 .. n-1] in this
 *  order.
 *
 *  Most of the time of CKTterr() goes into its eight divisions and its
 *  square root, and a device with many instances calls it once per charge
 *  at every time point.  For the first and second order methods the charges
 *  are processed here two at a time, with the two lanes of the SSE2
 *  registers: every lane executes the operations of CKTterr() with the same
 *  operands in the same order (the packed instructions round like the
 *  scalar ones, and _mm_max_pd(a, b) is the MAX(a, b) of macros.h,
 *  including its treatment of NaN), and the time step is reduced charge by
 *  charge in the order of the list.  The results are those of CKTterr() bit
 *  for bit.  Anything else is handed to CKTterr().
 *
 *  The environment variable NGSPICE_TERR turns this off ("0", "off": only
 *  CKTterr() is used) or into a self test ("check": both are run and the
 *  resulting time steps compared, a difference ends the run).
 */

#if defined(__SSE2__)

#define TERR_OFF    0
#define TERR_CHECK  1
#define TERR_ON     2

static int
terr_mode (void)
{
    static int mode = -1 ;

    if (mode < 0) {
        const char *s = getenv ("NGSPICE_TERR") ;
        if (!s || !*s)
            mode = TERR_ON ;
        else if (!strcmp (s, "0") || !strcmp (s, "off"))
            mode = TERR_OFF ;
        else if (!strcmp (s, "check"))
            mode = TERR_CHECK ;
        else
            mode = TERR_ON ;
    }
    return mode ;
}

#endif

void
CKTterrN (const int *qcap, int n, CKTcircuit *ckt, double *timeStep)
{
    int k = 0 ;

#if defined(__SSE2__)

    const int order = ckt->CKTorder ;
    const int mode = terr_mode () ;
    double checked = 0.0 ;

    if (mode == TERR_CHECK) {
        double plain = *timeStep ;
        int j ;
        for (j = 0 ; j < n ; j++)
            CKTterr (qcap [j], ckt, &plain) ;
        checked = plain ;
    }

    if ((order == 1 || order == 2) && n >= 2 && mode != TERR_OFF &&
        (ckt->CKTintegrateMethod == GEAR || ckt->CKTintegrateMethod == TRAPEZOIDAL))
    {
        /* the coefficients of CKTterr() */
        static const double gearCoeff [] = { .5, .2222222222 } ;
        static const double trapCoeff [] = { .5, .08333333333 } ;

        const double * const s0 = ckt->CKTstates[0] ;
        const double * const s1 = ckt->CKTstates[1] ;
        const double * const s2 = ckt->CKTstates[2] ;
        const double * const s3 = (order == 2) ? ckt->CKTstates[3] : NULL ;

        const __m128d absmask = _mm_castsi128_pd (_mm_set_epi32 (0x7fffffff, -1, 0x7fffffff, -1)) ;
        const __m128d abstol = _mm_set1_pd (ckt->CKTabstol) ;
        const __m128d reltol = _mm_set1_pd (ckt->CKTreltol) ;
        const __m128d chgtol = _mm_set1_pd (ckt->CKTchgtol) ;
        const __m128d delta = _mm_set1_pd (ckt->CKTdelta) ;
        const __m128d trtol = _mm_set1_pd (ckt->CKTtrtol) ;
        const __m128d factor = _mm_set1_pd ((ckt->CKTintegrateMethod == GEAR) ?
                                            gearCoeff [order - 1] : trapCoeff [order - 1]) ;

        /* the divisors of the divided differences, as CKTterr() builds
         * them up in deltmp [] */
        const double dOld0 = ckt->CKTdeltaOld [0] ;
        const double dOld1 = ckt->CKTdeltaOld [1] ;
        const double dOld2 = (order == 2) ? ckt->CKTdeltaOld [2] : 0.0 ;
        const double dB0 = dOld1 + dOld0 ;
        const double dB1 = dOld2 + dOld1 ;      /* second order only */
        const double dC0 = dB1 + dOld0 ;        /* second order only */

        const __m128d vA0 = _mm_set1_pd (dOld0) ;
        const __m128d vA1 = _mm_set1_pd (dOld1) ;
        const __m128d vA2 = _mm_set1_pd (dOld2) ;
        const __m128d vB0 = _mm_set1_pd (dB0) ;
        const __m128d vB1 = _mm_set1_pd (dB1) ;
        const __m128d vC0 = _mm_set1_pd (dC0) ;

        for ( ; k + 1 < n ; k += 2)
        {
            const int qa = qcap [k] ;
            const int qb = qcap [k + 1] ;
            double dels [2] ;
            __m128d volttol, chargetol, tol, d0, d1, del ;

            const __m128d q0 = _mm_set_pd (s0 [qb], s0 [qa]) ;
            const __m128d q1 = _mm_set_pd (s1 [qb], s1 [qa]) ;
            const __m128d q2 = _mm_set_pd (s2 [qb], s2 [qa]) ;
            const __m128d c0 = _mm_set_pd (s0 [qb + 1], s0 [qa + 1]) ;
            const __m128d c1 = _mm_set_pd (s1 [qb + 1], s1 [qa + 1]) ;

            volttol = _mm_add_pd (abstol, _mm_mul_pd (reltol,
                          _mm_max_pd (_mm_and_pd (c0, absmask), _mm_and_pd (c1, absmask)))) ;

            chargetol = _mm_max_pd (_mm_and_pd (q0, absmask), _mm_and_pd (q1, absmask)) ;
            chargetol = _mm_div_pd (_mm_mul_pd (reltol, _mm_max_pd (chargetol, chgtol)), delta) ;

            tol = _mm_max_pd (volttol, chargetol) ;

            /* now divided differences */
            d0 = _mm_div_pd (_mm_sub_pd (q0, q1), vA0) ;
            d1 = _mm_div_pd (_mm_sub_pd (q1, q2), vA1) ;

            if (order == 2)
            {
                const __m128d q3 = _mm_set_pd (s3 [qb], s3 [qa]) ;
                const __m128d d2 = _mm_div_pd (_mm_sub_pd (q2, q3), vA2) ;

                d0 = _mm_div_pd (_mm_sub_pd (d0, d1), vB0) ;
                d1 = _mm_div_pd (_mm_sub_pd (d1, d2), vB1) ;
                d0 = _mm_div_pd (_mm_sub_pd (d0, d1), vC0) ;
            } else {
                d0 = _mm_div_pd (_mm_sub_pd (d0, d1), vB0) ;
            }

            del = _mm_div_pd (_mm_mul_pd (trtol, tol),
                              _mm_max_pd (abstol, _mm_mul_pd (factor, _mm_and_pd (d0, absmask)))) ;
            if (order == 2)
                del = _mm_sqrt_pd (del) ;

            _mm_storeu_pd (dels, del) ;

            *timeStep = MIN (*timeStep, dels [0]) ;
            *timeStep = MIN (*timeStep, dels [1]) ;
        }
    }

#endif

    for ( ; k < n ; k++)
        CKTterr (qcap [k], ckt, timeStep) ;

#if defined(__SSE2__)
    if (mode == TERR_CHECK && memcmp (&checked, timeStep, sizeof (double)) != 0) {
        fprintf (stderr, "\nCKTterrN self test: time step %.17g, CKTterr() gives %.17g\n",
                 *timeStep, checked) ;
        controlled_exit (EXIT_FAILURE) ;
    }
#endif
}
