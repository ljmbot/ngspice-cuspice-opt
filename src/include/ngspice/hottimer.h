/*
 * hottimer.h -- cheap interval timer for the per-iteration statistics kept
 * on the simulator hot path (load / factor / solve / truncation times).
 *
 * SPfrontEnd->IFseconds() is implemented with getrusage(), a real system
 * call.  NIiter()/CKTload()/CKTtrunc() call it six or more times per Newton
 * iteration, which on the boost-converter deck was ~10 % of the total run
 * time (profile: seconds() + kernel entry/exit).  clock_gettime() on
 * CLOCK_MONOTONIC is served from the vDSO without entering the kernel
 * (~20 ns), so the statistics stay available at negligible cost.
 *
 * The sub-totals accumulated with this timer are therefore elapsed (wall)
 * time rather than user CPU time; the analysis totals (STATtranTime etc.)
 * still come from IFseconds().  Simulation results are not affected.
 */

#ifndef ngspice_HOTTIMER_H
#define ngspice_HOTTIMER_H

#include <time.h>

#if defined(CLOCK_MONOTONIC) && !defined(_MSC_VER) && !defined(__MINGW32__)

static inline double
NGhotSeconds(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double) ts.tv_sec + 1.0e-9 * (double) ts.tv_nsec;
}

#else

#define NGhotSeconds()  (SPfrontEnd->IFseconds())

#endif

#endif /* ngspice_HOTTIMER_H */
