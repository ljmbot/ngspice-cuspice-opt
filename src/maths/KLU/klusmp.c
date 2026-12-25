/*
 *  Spice3 COMPATIBILITY MODULE
 *
 *  Author:                     Advising professor:
 *     Kenneth S. Kundert           Alberto Sangiovanni-Vincentelli
 *     UC Berkeley
 *
 *  This module contains routines that make Sparse1.3 a direct
 *  replacement for the SMP sparse matrix package in Spice3c1 or Spice3d1.
 *  Sparse1.3 is in general a faster and more robust package than SMP.
 *  These advantages become significant on large circuits.
 *
 *  >>> User accessible functions contained in this file:
 *  SMPaddElt
 *  SMPmakeElt
 *  SMPcClear
 *  SMPclear
 *  SMPcLUfac
 *  SMPluFac
 *  SMPcReorder
 *  SMPreorder
 *  SMPcaSolve
 *  SMPcSolve
 *  SMPsolve
 *  SMPmatSize
 *  SMPnewMatrix
 *  SMPdestroy
 *  SMPpreOrder
 *  SMPprint
 *  SMPgetError
 *  SMPcProdDiag
 *  LoadGmin
 *  SMPfindElt
 *  SMPcombine
 *  SMPcCombine
 */

/*
 *  To replace SMP with Sparse, rename the file spSpice3.h to
 *  spMatrix.h and place Sparse in a subdirectory of SPICE called
 *  `sparse'.  Then on UNIX compile Sparse by executing `make spice'.
 *  If not on UNIX, after compiling Sparse and creating the sparse.a
 *  archive, compile this file (spSMP.c) and spSMP.o to the archive,
 *  then copy sparse.a into the SPICE main directory and rename it
 *  SMP.a.  Finally link SPICE.
 *
 *  To be compatible with SPICE, the following Sparse compiler options
 *  (in spConfig.h) should be set as shown below:
 *
 *      EXPANDABLE                      YES
 *      TRANSLATE                       NO
 *      INITIALIZE                      NO or YES, YES for use with test prog.
 *      DIAGONAL_PIVOTING               YES
 *      MODIFIED_MARKOWITZ              NO
 *      DELETE                          NO
 *      STRIP                           NO
 *      MODIFIED_NODAL                  YES
 *      QUAD_ELEMENT                    NO
 *      TRANSPOSE                       YES
 *      SCALING                         NO
 *      DOCUMENTATION                   YES
 *      MULTIPLICATION                  NO
 *      DETERMINANT                     YES
 *      STABILITY                       NO
 *      CONDITION                       NO
 *      PSEUDOCONDITION                 NO
 *      DEBUG                           YES
 *
 *      spREAL  double
 */

/*
 *  Revision and copyright information.
 *
 *  Copyright (c) 1985,86,87,88,89,90
 *  by Kenneth S. Kundert and the University of California.
 *
 *  Permission to use, copy, modify, and distribute this software and its
 *  documentation for any purpose and without fee is hereby granted, provided
 *  that the above copyright notice appear in all copies and supporting
 *  documentation and that the authors and the University of California
 *  are properly credited.  The authors and the University of California
 *  make no representations as to the suitability of this software for
 *  any purpose.  It is provided `as is', without express or implied warranty.
 */

/*
 *  IMPORTS
 *
 *  >>> Import descriptions:
 *  spMatrix.h
 *     Sparse macros and declarations.
 *  SMPdefs.h
 *     Spice3's matrix macro definitions.
 */

#include "ngspice/config.h"
#include <assert.h>
#include <stdio.h>
#include <math.h>
#include "ngspice/spmatrix.h"
#include "../sparse/spdefs.h"
#include "ngspice/smpdefs.h"

#if defined (_MSC_VER)
extern double scalbn(double, int);
#define logb _logb
extern double logb(double);
#endif

static void LoadGmin_CSC (double **diag, int n, double Gmin) ;
static void LoadGmin (SMPmatrix *eMatrix, double Gmin) ;

/* ================= WP-H solve-spike extraction hook =================
 * Env-gated diagnostic for the GPU-solve spike (WP-H, 2026-12-17).
 * INERT unless NGSPICE_WPH_DUMP_DIR is set; when set, every Nth Newton
 * solve dumps the exact matrix KLU consumes (Ap/Ai/Ax AFTER the gmin
 * load, BEFORE klu_refactor/klu_factor — KLU overwrites Ax in place with
 * the LU factors), the internal-order RHS, and the KLU solution.
 *   NGSPICE_WPH_DUMP_DIR : output directory (file wph_dump.bin, appended)
 *   NGSPICE_WPH_EVERY    : dump every Nth solve (default 1)
 *   NGSPICE_WPH_MAX      : stop dumping after N records (default 0 = unlimited)
 * Record layout (little-endian; header = 7 x int32, then int64, then 2 x float64):
 *   magic('WPH1'=0x57504831), n, nnz, phase (0=refactor, 1=factor),
 *   klu_ret (klu_solve return), klu_status (Common->status), pad,
 *   count (1-based solve ordinal in this run), gmin, wall (monotonic s),
 *   then arrays: int32 Ap[n+1], int32 Ai[nnz], float64 Ax[nnz],
 *   float64 b[n], float64 x[n] (both internal order via IntToExtRowMap),
 *   int32 IntToExtRowMap[n+1], int32 IntToExtColMap[n+1].
 * Tree hygiene: klusmp.c is uncommitted working state — backup before
 * editing, never git checkout. This block is the only change to the file.
 * ==================================================================== */
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

static int      wph_on = -1 ;
static char     wph_dir[1024] ;
static long     wph_every = 1 ;
static long     wph_max = 0 ;
static long     wph_count = 0 ;   /* solves seen */
static long     wph_dumped = 0 ;  /* records written */
static int      wph_phase = -1 ;  /* -1 = no pending snapshot */
static int      wph_nsnap = 0 ;
static int      wph_nnzsnap = 0 ;
static double   wph_gmin = 0.0 ;
static int      wph_cap_n = 0 ;
static int      wph_cap_nnz = 0 ;
static int     *wph_sAp = NULL ;
static int     *wph_sAi = NULL ;
static double  *wph_sAx = NULL ;
static double  *wph_sb = NULL ;
static double  *wph_sx = NULL ;
static int     *wph_srow = NULL ;
static int     *wph_scol = NULL ;

static void
wph_init (void)
{
    const char *d = getenv ("NGSPICE_WPH_DUMP_DIR") ;
    const char *e, *m ;
    wph_on = (d && *d) ? 1 : 0 ;
    if (!wph_on)
        return ;
    snprintf (wph_dir, sizeof (wph_dir), "%s", d) ;
    e = getenv ("NGSPICE_WPH_EVERY") ;
    if (e && *e) { wph_every = atol (e) ; if (wph_every < 1) wph_every = 1 ; }
    m = getenv ("NGSPICE_WPH_MAX") ;
    if (m && *m) wph_max = atol (m) ;
    fprintf (stderr, "WPH: dump enabled dir=%s every=%ld max=%ld\n",
             wph_dir, wph_every, wph_max) ;
}

static void
wph_ensure (int n, int nnz)
{
    int cn, cz ;
    if (n <= wph_cap_n && nnz <= wph_cap_nnz)
        return ;
    cn = (n > wph_cap_n) ? n : wph_cap_n ;
    cz = (nnz > wph_cap_nnz) ? nnz : wph_cap_nnz ;
    free (wph_sAp) ;  wph_sAp  = (int *) malloc ((size_t)(cn + 1) * sizeof (int)) ;
    free (wph_sAi) ;  wph_sAi  = (int *) malloc ((size_t) cz * sizeof (int)) ;
    free (wph_sAx) ;  wph_sAx  = (double *) malloc ((size_t) cz * sizeof (double)) ;
    free (wph_sb) ;   wph_sb   = (double *) malloc ((size_t) cn * sizeof (double)) ;
    free (wph_sx) ;   wph_sx   = (double *) malloc ((size_t) cn * sizeof (double)) ;
    free (wph_srow) ; wph_srow = (int *) malloc ((size_t)(cn + 1) * sizeof (int)) ;
    free (wph_scol) ; wph_scol = (int *) malloc ((size_t)(cn + 1) * sizeof (int)) ;
    if (!wph_sAp || !wph_sAi || !wph_sAx || !wph_sb || !wph_sx || !wph_srow || !wph_scol) {
        fprintf (stderr, "WPH: alloc failed — dump disabled\n") ;
        wph_on = 0 ;
        return ;
    }
    wph_cap_n = cn ;
    wph_cap_nnz = cz ;
}

/* Snapshot the matrix KLU is about to consume. Call AFTER LoadGmin_CSC,
 * immediately BEFORE klu_refactor/klu_factor. */
static void
wph_snapshot (SMPmatrix *Matrix, int phase, double gmin)
{
    int n, nnz ;
    if (wph_on < 0)
        wph_init () ;
    if (!wph_on)
        return ;
    n = Matrix->CKTkluN ;
    if (n <= 0)
        return ;
    nnz = Matrix->CKTkluAp[n] ;
    if (nnz <= 0 || nnz > 100000000)
        return ; /* sanity guard — never touch the sim on a weird matrix */
    wph_ensure (n, nnz) ;
    if (!wph_on)
        return ;
    wph_phase = phase ;
    wph_nsnap = n ;
    wph_nnzsnap = nnz ;
    wph_gmin = gmin ;
    memcpy (wph_sAp, Matrix->CKTkluAp, (size_t)(n + 1) * sizeof (int)) ;
    memcpy (wph_sAi, Matrix->CKTkluAi, (size_t) nnz * sizeof (int)) ;
    memcpy (wph_sAx, Matrix->CKTkluAx, (size_t) nnz * sizeof (double)) ;
    memcpy (wph_srow, Matrix->SPmatrix->IntToExtRowMap, (size_t)(n + 1) * sizeof (int)) ;
    memcpy (wph_scol, Matrix->SPmatrix->IntToExtColMap, (size_t)(n + 1) * sizeof (int)) ;
}

/* Capture the internal-order RHS. Call after the RHS->CKTkluIntermediate
 * mapping loop, BEFORE klu_solve (which overwrites the buffer). */
static void
wph_note_rhs (SMPmatrix *Matrix)
{
    if (wph_on < 0)
        wph_init () ;
    if (!wph_on || wph_phase < 0)
        return ;
    memcpy (wph_sb, Matrix->CKTkluIntermediate, (size_t) wph_nsnap * sizeof (double)) ;
}

/* Capture the KLU solution and write the record if scheduled. Call AFTER
 * klu_solve. Fail-open: any I/O problem disables the dump, never the sim. */
static void
wph_flush (SMPmatrix *Matrix, int ret)
{
    struct timespec ts ;
    char path[1200] ;
    int32_t hdr[7] ;
    int64_t cnt ;
    double fd[2] ;
    FILE *f ;

    if (wph_on < 0)
        wph_init () ;
    if (!wph_on)
        return ;
    wph_count++ ;
    if (wph_phase < 0)
        return ; /* no factorization snapshot this iteration (e.g. solve-only path) */
    if (wph_max > 0 && wph_dumped >= wph_max) {
        wph_phase = -1 ;
        return ;
    }
    if ((wph_count % wph_every) != 0) {
        wph_phase = -1 ;
        return ;
    }
    memcpy (wph_sx, Matrix->CKTkluIntermediate, (size_t) wph_nsnap * sizeof (double)) ;
    snprintf (path, sizeof (path), "%s/wph_dump.bin", wph_dir) ;
    f = fopen (path, "ab") ;
    if (!f) {
        fprintf (stderr, "WPH: cannot open %s — dump disabled\n", path) ;
        wph_on = 0 ;
        return ;
    }
    hdr[0] = 0x57504831 ; /* 'WPH1' */
    hdr[1] = wph_nsnap ;
    hdr[2] = wph_nnzsnap ;
    hdr[3] = wph_phase ;
    hdr[4] = ret ;
    hdr[5] = (int32_t) Matrix->CKTkluCommon->status ;
    hdr[6] = 0 ;
    cnt = (int64_t) wph_count ;
    clock_gettime (CLOCK_MONOTONIC, &ts) ;
    fd[0] = wph_gmin ;
    fd[1] = (double) ts.tv_sec + 1e-9 * (double) ts.tv_nsec ;
    fwrite (hdr, sizeof (hdr), 1, f) ;
    fwrite (&cnt, sizeof (cnt), 1, f) ;
    fwrite (fd, sizeof (fd), 1, f) ;
    fwrite (wph_sAp, sizeof (int), (size_t) wph_nsnap + 1, f) ;
    fwrite (wph_sAi, sizeof (int), (size_t) wph_nnzsnap, f) ;
    fwrite (wph_sAx, sizeof (double), (size_t) wph_nnzsnap, f) ;
    fwrite (wph_sb, sizeof (double), (size_t) wph_nsnap, f) ;
    fwrite (wph_sx, sizeof (double), (size_t) wph_nsnap, f) ;
    fwrite (wph_srow, sizeof (int), (size_t) wph_nsnap + 1, f) ;
    fwrite (wph_scol, sizeof (int), (size_t) wph_nsnap + 1, f) ;
    fclose (f) ;
    wph_dumped++ ;
    wph_phase = -1 ;
    if ((wph_dumped % 5000) == 0)
        fprintf (stderr, "WPH: %ld records dumped\n", wph_dumped) ;
}
/* ================= end WP-H extraction hook ================= */

void
SMPmatrix_CSC (SMPmatrix *Matrix)
{
    spMatrix_CSC (Matrix->SPmatrix, Matrix->CKTkluAp, Matrix->CKTkluAi, Matrix->CKTkluAx,
                  Matrix->CKTkluAx_Complex, Matrix->CKTkluN, Matrix->CKTbindStruct, Matrix->CKTdiag_CSC) ;

//    spMatrix_CSC_dump (Matrix->SPmatrix, 1, NULL) ;

    return ;
}

void
SMPnnz (SMPmatrix *Matrix)
{
    Matrix->CKTklunz = Matrix->SPmatrix->Elements ;

    return ;
}

/*
 * SMPaddElt()
 */
int
SMPaddElt (SMPmatrix *Matrix, int Row, int Col, double Value)
{
    *spGetElement (Matrix->SPmatrix, Row, Col) = Value ;
    return spError (Matrix->SPmatrix) ;
}

/*
 * SMPmakeElt()
 */
double *
SMPmakeElt (SMPmatrix *Matrix, int Row, int Col)
{
    return spGetElement (Matrix->SPmatrix, Row, Col) ;
}

/*
 * SMPcClear()
 */

void
SMPcClear (SMPmatrix *Matrix)
{
    int i ;
    if (Matrix->CKTkluMODE)
    {
        spClear (Matrix->SPmatrix) ;
        if (Matrix->CKTkluAx_Complex != NULL)
        {
            for (i = 0 ; i < 2 * Matrix->CKTklunz ; i++)
                Matrix->CKTkluAx_Complex [i] = 0 ;
        }
    } else {
        spClear (Matrix->SPmatrix) ;
    }
}

/*
 * SMPclear()
 */

void
SMPclear (SMPmatrix *Matrix)
{
    int i ;
    if (Matrix->CKTkluMODE)
    {
        spClear (Matrix->SPmatrix) ;
        if (Matrix->CKTkluAx != NULL)
        {
            for (i = 0 ; i < Matrix->CKTklunz ; i++)
                Matrix->CKTkluAx [i] = 0 ;
        }
    } else {
        spClear (Matrix->SPmatrix) ;
    }
}

#define NG_IGNORE(x)  (void)x

/*
 * SMPcLUfac()
 */
/*ARGSUSED*/

int
SMPcLUfac (SMPmatrix *Matrix, double PivTol)
{
    int ret ;

    NG_IGNORE (PivTol) ;

    if (Matrix->CKTkluMODE)
    {
        spSetComplex (Matrix->SPmatrix) ;
        ret = klu_z_refactor (Matrix->CKTkluAp, Matrix->CKTkluAi, Matrix->CKTkluAx_Complex,
                              Matrix->CKTkluSymbolic, Matrix->CKTkluNumeric, Matrix->CKTkluCommon) ;

        if (Matrix->CKTkluCommon->status == KLU_EMPTY_MATRIX)
        {
            return 0 ;
        }
        return (!ret) ;
    } else {
        spSetComplex (Matrix->SPmatrix) ;
        return spFactor (Matrix->SPmatrix) ;
    }
}

/*
 * SMPluFac()
 */
/*ARGSUSED*/

int
SMPluFac (SMPmatrix *Matrix, double PivTol, double Gmin)
{
    int ret ;

    NG_IGNORE (PivTol) ;

    if (Matrix->CKTkluMODE)
    {
        spSetReal (Matrix->SPmatrix) ;
        LoadGmin_CSC (Matrix->CKTdiag_CSC, Matrix->CKTkluN, Gmin) ;
        wph_snapshot (Matrix, 0, Gmin) ; /* WP-H: capture matrix KLU is about to refactor */
        ret = klu_refactor (Matrix->CKTkluAp, Matrix->CKTkluAi, Matrix->CKTkluAx,
                            Matrix->CKTkluSymbolic, Matrix->CKTkluNumeric, Matrix->CKTkluCommon) ;

        if (Matrix->CKTkluCommon->status == KLU_EMPTY_MATRIX)
        {
            return 0 ;
        }
        return (!ret) ;

//        if (ret == 1)
//            return 0 ;
//        else if (ret == 0)
//            return (E_SINGULAR) ;
//        else {
//            fprintf (stderr, "KLU Error in re-factor!") ;
//            return 1 ;
//        }
    } else {
        spSetReal (Matrix->SPmatrix) ;
        LoadGmin (Matrix, Gmin) ;
        return spFactor (Matrix->SPmatrix) ;
    }
}

/*
 * SMPcReorder()
 */

int
SMPcReorder (SMPmatrix *Matrix, double PivTol, double PivRel, int *NumSwaps)
{
    if (Matrix->CKTkluMODE)
    {
        *NumSwaps = 1 ;
        spSetComplex (Matrix->SPmatrix) ;
        Matrix->CKTkluCommon->tol = PivRel ;

        if (Matrix->CKTkluNumeric != NULL)
        {
            klu_z_free_numeric (&(Matrix->CKTkluNumeric), Matrix->CKTkluCommon) ;
            Matrix->CKTkluNumeric = klu_z_factor (Matrix->CKTkluAp, Matrix->CKTkluAi, Matrix->CKTkluAx_Complex, Matrix->CKTkluSymbolic, Matrix->CKTkluCommon) ;
        } else
            Matrix->CKTkluNumeric = klu_z_factor (Matrix->CKTkluAp, Matrix->CKTkluAi, Matrix->CKTkluAx_Complex, Matrix->CKTkluSymbolic, Matrix->CKTkluCommon) ;

        if (Matrix->CKTkluNumeric == NULL)
        {
            if (Matrix->CKTkluCommon->status == KLU_EMPTY_MATRIX)
            {
                return 0 ;
            }
            return 1 ;
        }
        else
            return 0 ;
    } else {
        *NumSwaps = 1 ;
        spSetComplex (Matrix->SPmatrix) ;
        return spOrderAndFactor (Matrix->SPmatrix, NULL, (spREAL)PivRel, (spREAL)PivTol, YES) ;
    }
}

/*
 * SMPreorder()
 */

int
SMPreorder (SMPmatrix *Matrix, double PivTol, double PivRel, double Gmin)
{
    if (Matrix->CKTkluMODE)
    {
        spSetReal (Matrix->SPmatrix) ;
        LoadGmin_CSC (Matrix->CKTdiag_CSC, Matrix->CKTkluN, Gmin) ;
        Matrix->CKTkluCommon->tol = PivRel ;
        wph_snapshot (Matrix, 1, Gmin) ; /* WP-H: capture matrix KLU is about to factor */

        if (Matrix->CKTkluNumeric != NULL)
        {
            klu_free_numeric (&(Matrix->CKTkluNumeric), Matrix->CKTkluCommon) ;
            Matrix->CKTkluNumeric = klu_factor (Matrix->CKTkluAp, Matrix->CKTkluAi, Matrix->CKTkluAx, Matrix->CKTkluSymbolic, Matrix->CKTkluCommon) ;
        } else
            Matrix->CKTkluNumeric = klu_factor (Matrix->CKTkluAp, Matrix->CKTkluAi, Matrix->CKTkluAx, Matrix->CKTkluSymbolic, Matrix->CKTkluCommon) ;

        if (Matrix->CKTkluNumeric == NULL)
        {
            if (Matrix->CKTkluCommon->status == KLU_EMPTY_MATRIX)
            {
                return 0 ;
            }
            return 1 ;
        }
        else
            return 0 ;
    } else {
        spSetReal (Matrix->SPmatrix) ;
        LoadGmin (Matrix, Gmin) ;
        return spOrderAndFactor (Matrix->SPmatrix, NULL, (spREAL)PivRel, (spREAL)PivTol, YES) ;
    }
}

/*
 * SMPcaSolve()
 */
void
SMPcaSolve (SMPmatrix *Matrix, double RHS[], double iRHS[], double Spare[], double iSpare[])
{
    int ret, i, *pExtOrder ;

    NG_IGNORE (iSpare) ;
    NG_IGNORE (Spare) ;

    if (Matrix->CKTkluMODE)
    {
        pExtOrder = &Matrix->SPmatrix->IntToExtRowMap [Matrix->CKTkluN] ;
        for (i = 2 * Matrix->CKTkluN - 1 ; i > 0 ; i -= 2)
        {
            Matrix->CKTkluIntermediate_Complex [i] = iRHS [*(pExtOrder)] ;
            Matrix->CKTkluIntermediate_Complex [i - 1] = RHS [*(pExtOrder--)] ;
        }

        ret = klu_z_tsolve (Matrix->CKTkluSymbolic, Matrix->CKTkluNumeric, Matrix->CKTkluN, 1, Matrix->CKTkluIntermediate_Complex, 0, Matrix->CKTkluCommon) ;

        pExtOrder = &Matrix->SPmatrix->IntToExtColMap [Matrix->CKTkluN] ;
        for (i = 2 * Matrix->CKTkluN - 1 ; i > 0 ; i -= 2)
        {
            iRHS [*(pExtOrder)] = Matrix->CKTkluIntermediate_Complex [i] ;
            RHS [*(pExtOrder--)] = Matrix->CKTkluIntermediate_Complex [i - 1] ;
        }
    } else {
        spSolveTransposed (Matrix->SPmatrix, RHS, RHS, iRHS, iRHS) ;
    }
}

/*
 * SMPcSolve()
 */

void
SMPcSolve (SMPmatrix *Matrix, double RHS[], double iRHS[], double Spare[], double iSpare[])
{
    int ret, i, *pExtOrder ;

    NG_IGNORE (iSpare) ;
    NG_IGNORE (Spare) ;

    if (Matrix->CKTkluMODE)
    {
        pExtOrder = &Matrix->SPmatrix->IntToExtRowMap [Matrix->CKTkluN] ;
        for (i = 2 * Matrix->CKTkluN - 1 ; i > 0 ; i -= 2)
        {
            Matrix->CKTkluIntermediate_Complex [i] = iRHS [*(pExtOrder)] ;
            Matrix->CKTkluIntermediate_Complex [i - 1] = RHS [*(pExtOrder--)] ;
        }

        ret = klu_z_solve (Matrix->CKTkluSymbolic, Matrix->CKTkluNumeric, Matrix->CKTkluN, 1, Matrix->CKTkluIntermediate_Complex, Matrix->CKTkluCommon) ;

        pExtOrder = &Matrix->SPmatrix->IntToExtColMap [Matrix->CKTkluN] ;
        for (i = 2 * Matrix->CKTkluN - 1 ; i > 0 ; i -= 2)
        {
            iRHS [*(pExtOrder)] = Matrix->CKTkluIntermediate_Complex [i] ;
            RHS [*(pExtOrder--)] = Matrix->CKTkluIntermediate_Complex [i - 1] ;
        }

    } else {

        spSolve (Matrix->SPmatrix, RHS, RHS, iRHS, iRHS) ;
    }
}

/*
 * SMPsolve()
 */

void
SMPsolve (SMPmatrix *Matrix, double RHS[], double Spare[])
{
    int ret, i, *pExtOrder ;

    NG_IGNORE (Spare) ;

    if (Matrix->CKTkluMODE) {

        pExtOrder = &Matrix->SPmatrix->IntToExtRowMap [Matrix->CKTkluN] ;
        for (i = Matrix->CKTkluN - 1 ; i >= 0 ; i--)
            Matrix->CKTkluIntermediate [i] = RHS [*(pExtOrder--)] ;

        wph_note_rhs (Matrix) ; /* WP-H: capture internal-order RHS before the solve */

        ret = klu_solve (Matrix->CKTkluSymbolic, Matrix->CKTkluNumeric, Matrix->CKTkluN, 1, Matrix->CKTkluIntermediate, Matrix->CKTkluCommon) ;

        wph_flush (Matrix, ret) ; /* WP-H: capture the KLU solution; write the record */

        pExtOrder = &Matrix->SPmatrix->IntToExtColMap [Matrix->CKTkluN] ;
        for (i = Matrix->CKTkluN - 1 ; i >= 0 ; i--)
            RHS [*(pExtOrder--)] = Matrix->CKTkluIntermediate [i] ;
    } else {
        spSolve (Matrix->SPmatrix, RHS, RHS, NULL, NULL) ;
    }
}

/*
 * SMPmatSize()
 */
int
SMPmatSize (SMPmatrix *Matrix)
{
    return spGetSize (Matrix->SPmatrix, 1) ;
}

/*
 * SMPnewMatrix()
 */
int
SMPnewMatrix (SMPmatrix *Matrix, int size)
{
    int Error ;
    Matrix->SPmatrix = spCreate (size, 1, &Error) ;
    /* circuit matrices use the flat factor/solve replay of spflat.c
       (Sparse mode only; KLU has its own data structures) */
    if (Matrix->SPmatrix != NULL)
        spFlatEnable (Matrix->SPmatrix) ;
    return Error ;
}

/*
 * SMPdestroy()
 */

void
SMPdestroy (SMPmatrix *Matrix)
{
    spDestroy (Matrix->SPmatrix) ;

    if (Matrix->CKTkluMODE)
    {
        klu_free_numeric (&(Matrix->CKTkluNumeric), Matrix->CKTkluCommon) ;
        klu_free_symbolic (&(Matrix->CKTkluSymbolic), Matrix->CKTkluCommon) ;
        free (Matrix->CKTkluAp) ;
        free (Matrix->CKTkluAi) ;
        free (Matrix->CKTkluAx) ;
        free (Matrix->CKTkluIntermediate) ;
        free (Matrix->CKTbindStruct) ;
        free (Matrix->CKTdiag_CSC) ;
        free (Matrix->CKTkluAx_Complex) ;
        free (Matrix->CKTkluIntermediate_Complex) ;
        Matrix->CKTkluNumeric = NULL ;
        Matrix->CKTkluSymbolic = NULL ;
        Matrix->CKTkluAp = NULL ;
        Matrix->CKTkluAi = NULL ;
        Matrix->CKTkluAx = NULL ;
        Matrix->CKTkluIntermediate = NULL ;
        Matrix->CKTbindStruct = NULL ;
        Matrix->CKTdiag_CSC = NULL ;
        Matrix->CKTkluAx_Complex = NULL ;
        Matrix->CKTkluIntermediate_Complex = NULL ;
    }
}

/*
 * SMPpreOrder()
 */

int
SMPpreOrder (SMPmatrix *Matrix)
{
    if (Matrix->CKTkluMODE)
    {
        Matrix->CKTkluSymbolic = klu_analyze (Matrix->CKTkluN, Matrix->CKTkluAp, Matrix->CKTkluAi, Matrix->CKTkluCommon) ;

        if (Matrix->CKTkluSymbolic == NULL)
        {
            if (Matrix->CKTkluCommon->status == KLU_EMPTY_MATRIX)
            {
                return 0 ;
            }
            return 1 ;
        } else {
            return 0 ;
        }
    } else {
        spMNA_Preorder (Matrix->SPmatrix) ;
        return spError (Matrix->SPmatrix) ;
    }
}

/*
 * SMPprintRHS()
 */

void
SMPprintRHS (SMPmatrix *Matrix, char *Filename, RealVector RHS, RealVector iRHS)
{
    if (!Matrix->CKTkluMODE)
        spFileVector (Matrix->SPmatrix, Filename, RHS, iRHS) ;
}

/*
 * SMPprint()
 */

void
SMPprint (SMPmatrix *Matrix, char *Filename)
{
    if (Matrix->CKTkluMODE)
    {
        if (Matrix->CKTkluMatrixIsComplex)
        {
            klu_z_print (Matrix->CKTkluAp, Matrix->CKTkluAi, Matrix->CKTkluAx_Complex, Matrix->CKTkluN, Matrix->SPmatrix->IntToExtRowMap, Matrix->SPmatrix->IntToExtColMap) ;
        } else {
            klu_print (Matrix->CKTkluAp, Matrix->CKTkluAi, Matrix->CKTkluAx, Matrix->CKTkluN, Matrix->SPmatrix->IntToExtRowMap, Matrix->SPmatrix->IntToExtColMap) ;
        }
    } else {
        if (Filename)
            spFileMatrix (Matrix->SPmatrix, Filename, "Circuit Matrix", 0, 1, 1) ;
        else
            spPrint (Matrix->SPmatrix, 0, 1, 1) ;
    }
}

/*
 * SMPgetError()
 */
void
SMPgetError (SMPmatrix *Matrix, int *Col, int *Row)
{
    if (Matrix->CKTkluMODE)
    {
        *Row = Matrix->SPmatrix->IntToExtRowMap [Matrix->CKTkluCommon->singular_col + 1] ;
        *Col = Matrix->SPmatrix->IntToExtColMap [Matrix->CKTkluCommon->singular_col + 1] ;
    } else {
        spWhereSingular (Matrix->SPmatrix, Row, Col) ;
    }
}

#ifdef KLU
void
spDeterminant_KLU (SMPmatrix *Matrix, int *pExponent, RealNumber *pDeterminant, RealNumber *piDeterminant)
{
    int I, Size ;
    RealNumber Norm, nr, ni ;
    ComplexNumber Pivot, cDeterminant, Udiag ;

    int *P, *Q ;
    double *Rs, *Ux, *Uz ;
    unsigned int nSwap, nSwapP, nSwapQ ;

#define  NORM(a)     (nr = ABS((a).Real), ni = ABS((a).Imag), MAX (nr,ni))

    *pExponent = 0 ;

    if (Matrix->CKTkluCommon->status == KLU_SINGULAR)
    {
	*pDeterminant = 0.0 ;
        if (Matrix->CKTkluMatrixIsComplex == CKTkluMatrixComplex)
        {
            *piDeterminant = 0.0 ;
        }
        return ;
    }

    Size = Matrix->CKTkluN ;
    I = 0 ;

    P = (int *) malloc ((size_t)Matrix->CKTkluN * sizeof (int)) ;
    Q = (int *) malloc ((size_t)Matrix->CKTkluN * sizeof (int)) ;

    Ux = (double *) malloc ((size_t)Matrix->CKTkluN * sizeof (double)) ;

    Rs = (double *) malloc ((size_t)Matrix->CKTkluN * sizeof (double)) ;

    if (Matrix->CKTkluMatrixIsComplex == CKTkluMatrixComplex)        /* Complex Case. */
    {
	cDeterminant.Real = 1.0 ;
        cDeterminant.Imag = 0.0 ;

        Uz = (double *) malloc ((size_t)Matrix->CKTkluN * sizeof (double)) ;
/*
        int *Lp, *Li, *Up, *Ui, *Fp, *Fi, *P, *Q ;
        double *Lx, *Lz, *Ux, *Uz, *Fx, *Fz, *Rs ;
        Lp = (int *) malloc (((size_t)Matrix->CKTkluN + 1) * sizeof (int)) ;
        Li = (int *) malloc ((size_t)Matrix->CKTkluNumeric->lnz * sizeof (int)) ;
        Lx = (double *) malloc ((size_t)Matrix->CKTkluNumeric->lnz * sizeof (double)) ;
        Lz = (double *) malloc ((size_t)Matrix->CKTkluNumeric->lnz * sizeof (double)) ;
        Up = (int *) malloc (((size_t)Matrix->CKTkluN + 1) * sizeof (int)) ;
        Ui = (int *) malloc ((size_t)Matrix->CKTkluNumeric->unz * sizeof (int)) ;
        Ux = (double *) malloc ((size_t)Matrix->CKTkluNumeric->unz * sizeof (double)) ;
        Uz = (double *) malloc ((size_t)Matrix->CKTkluNumeric->unz * sizeof (double)) ;
        Fp = (int *) malloc (((size_t)Matrix->CKTkluN + 1) * sizeof (int)) ;
        Fi = (int *) malloc ((size_t)Matrix->CKTkluNumeric->Offp [Matrix->CKTkluN] * sizeof (int)) ;
        Fx = (double *) malloc ((size_t)Matrix->CKTkluNumeric->Offp [Matrix->CKTkluN] * sizeof (double)) ;
        Fz = (double *) malloc ((size_t)Matrix->CKTkluNumeric->Offp [Matrix->CKTkluN] * sizeof (double)) ;
        klu_z_extract (Matrix->CKTkluNumeric, Matrix->CKTkluSymbolic,
                       Lp, Li, Lx, Lz,
                       Up, Ui, Ux, Uz,
                       Fp, Fi, Fx, Fz,
                       P, Q, Rs, NULL,
                       Matrix->CKTkluCommon) ;
*/
        klu_z_extract_Udiag (Matrix->CKTkluNumeric, Matrix->CKTkluSymbolic, Ux, Uz, P, Q, Rs, Matrix->CKTkluCommon) ;
/*
        for (I = 0 ; I < Matrix->CKTkluNumeric->lnz ; I++)
        {
            printf ("L - Value: %-.9g\t%-.9g\n", Lx [I], Lz [I]) ;
        }
        for (I = 0 ; I < Matrix->CKTkluNumeric->unz ; I++)
        {
            printf ("U - Value: %-.9g\t%-.9g\n", Ux [I], Uz [I]) ;
        }
        for (I = 0 ; I < Matrix->CKTkluNumeric->Offp [Matrix->CKTkluN] ; I++)
        {
            printf ("F - Value: %-.9g\t%-.9g\n", Fx [I], Fz [I]) ;
        }

        for (I = 0 ; I < Matrix->CKTkluN ; I++)
        {
            printf ("U - Value: %-.9g\t%-.9g\n", Ux [I], Uz [I]) ;
        }
*/
        nSwapP = 0 ;
        for (I = 0 ; I < Matrix->CKTkluN ; I++)
        {
            if (P [I] != I)
            {
                nSwapP++ ;
            }
        }
        nSwapP /= 2 ;

        nSwapQ = 0 ;
        for (I = 0 ; I < Matrix->CKTkluN ; I++)
        {
            if (Q [I] != I)
            {
                nSwapQ++ ;
            }
        }
        nSwapQ /= 2 ;

        nSwap = nSwapP + nSwapQ ;
/*
        free (Lp) ;
        free (Li) ;
        free (Lx) ;
        free (Lz) ;
        free (Up) ;
        free (Ui) ;
        free (Fp) ;
        free (Fi) ;
        free (Fx) ;
        free (Fz) ;
*/
        I = 0 ;
        while (I < Size)
        {
            Udiag.Real = 1 / (Ux [I] * Rs [I]) ;
            Udiag.Imag = Uz [I] * Rs [I] ;

//            printf ("Udiag.Real: %-.9g\tUdiag.Imag %-.9g\n", Udiag.Real, Udiag.Imag) ;

            CMPLX_RECIPROCAL (Pivot, Udiag) ;
            CMPLX_MULT_ASSIGN (cDeterminant, Pivot) ;

//            printf ("cDeterminant.Real: %-.9g\tcDeterminant.Imag %-.9g\n", cDeterminant.Real, cDeterminant.Imag) ;

	    /* Scale Determinant. */
            Norm = NORM (cDeterminant) ;
            if (Norm != 0.0)
            {
		while (Norm >= 1.0e12)
                {
		    cDeterminant.Real *= 1.0e-12 ;
                    cDeterminant.Imag *= 1.0e-12 ;
                    *pExponent += 12 ;
                    Norm = NORM (cDeterminant) ;
                }
                while (Norm < 1.0e-12)
                {
		    cDeterminant.Real *= 1.0e12 ;
                    cDeterminant.Imag *= 1.0e12 ;
                    *pExponent -= 12 ;
                    Norm = NORM (cDeterminant) ;
                }
            }
            I++ ;
        }

	/* Scale Determinant again, this time to be between 1.0 <= x < 10.0. */
        Norm = NORM (cDeterminant) ;
        if (Norm != 0.0)
        {
	    while (Norm >= 10.0)
            {
		cDeterminant.Real *= 0.1 ;
                cDeterminant.Imag *= 0.1 ;
                (*pExponent)++ ;
                Norm = NORM (cDeterminant) ;
            }
            while (Norm < 1.0)
            {
		cDeterminant.Real *= 10.0 ;
                cDeterminant.Imag *= 10.0 ;
                (*pExponent)-- ;
                Norm = NORM (cDeterminant) ;
            }
        }
        if (nSwap % 2 != 0)
        {
            CMPLX_NEGATE (cDeterminant) ;
        }

        *pDeterminant = cDeterminant.Real ;
        *piDeterminant = cDeterminant.Imag ;

        free (Uz) ;
    }
    else
    {
	/* Real Case. */
        *pDeterminant = 1.0 ;

        klu_extract_Udiag (Matrix->CKTkluNumeric, Matrix->CKTkluSymbolic, Ux, P, Q, Rs, Matrix->CKTkluCommon) ;

        nSwapP = 0 ;
        for (I = 0 ; I < Matrix->CKTkluN ; I++)
        {
            if (P [I] != I)
            {
                nSwapP++ ;
            }
        }
        nSwapP /= 2 ;

        nSwapQ = 0 ;
        for (I = 0 ; I < Matrix->CKTkluN ; I++)
        {
            if (Q [I] != I)
            {
                nSwapQ++ ;
            }
        }
        nSwapQ /= 2 ;

        nSwap = nSwapP + nSwapQ ;

        while (I < Size)
        {
            *pDeterminant /= (Ux [I] * Rs [I]) ;

	    /* Scale Determinant. */
            if (*pDeterminant != 0.0)
            {
		while (ABS(*pDeterminant) >= 1.0e12)
                {
		    *pDeterminant *= 1.0e-12 ;
                    *pExponent += 12 ;
                }
                while (ABS(*pDeterminant) < 1.0e-12)
                {
		    *pDeterminant *= 1.0e12 ;
                    *pExponent -= 12 ;
                }
            }
            I++ ;
        }

	/* Scale Determinant again, this time to be between 1.0 <= x <
           10.0. */
        if (*pDeterminant != 0.0)
        {
	    while (ABS(*pDeterminant) >= 10.0)
            {
		*pDeterminant *= 0.1 ;
                (*pExponent)++ ;
            }
            while (ABS(*pDeterminant) < 1.0)
            {
		*pDeterminant *= 10.0 ;
                (*pExponent)-- ;
            }
        }
        if (nSwap % 2 != 0)
        {
            *pDeterminant = -*pDeterminant ;
        }
    }

    free (P) ;
    free (Q) ;
    free (Ux) ;
    free (Rs) ;
}
#endif

/*
 * SMPcProdDiag()
 *    note: obsolete for Spice3d2 and later
 */
int
SMPcProdDiag (SMPmatrix *Matrix, SPcomplex *pMantissa, int *pExponent)
{
    if (Matrix->CKTkluMODE)
    {
        spDeterminant_KLU (Matrix, pExponent, &(pMantissa->real), &(pMantissa->imag)) ;
    } else {
        spDeterminant (Matrix->SPmatrix, pExponent, &(pMantissa->real), &(pMantissa->imag)) ;
    }
    return spError (Matrix->SPmatrix) ;
}

/*
 * SMPcDProd()
 */
int
SMPcDProd (SMPmatrix *Matrix, SPcomplex *pMantissa, int *pExponent)
{
    double	re, im, x, y, z;
    int		p;

    if (Matrix->CKTkluMODE)
    {
        spDeterminant_KLU (Matrix, &p, &re, &im) ;
    } else {
        spDeterminant (Matrix->SPmatrix, &p, &re, &im) ;
    }

#ifndef M_LN2
#define M_LN2   0.69314718055994530942
#endif
#ifndef M_LN10
#define M_LN10  2.30258509299404568402
#endif

#ifdef debug_print
    printf ("Determinant 10: (%20g,%20g)^%d\n", re, im, p) ;
#endif

    /* Convert base 10 numbers to base 2 numbers, for comparison */
    y = p * M_LN10 / M_LN2;
    x = (int) y;
    y -= x;

    /* ASSERT
     *	x = integral part of exponent, y = fraction part of exponent
     */

    /* Fold in the fractional part */
#ifdef debug_print
    printf (" ** base10 -> base2 int =  %g, frac = %20g\n", x, y) ;
#endif
    z = pow (2.0, y) ;
    re *= z ;
    im *= z ;
#ifdef debug_print
    printf (" ** multiplier = %20g\n", z) ;
#endif

    /* Re-normalize (re or im may be > 2.0 or both < 1.0 */
    if (re != 0.0)
    {
	y = logb (re) ;
	if (im != 0.0)
	    z = logb (im) ;
	else
	    z = 0 ;
    } else if (im != 0.0) {
	z = logb (im) ;
	y = 0 ;
    } else {
	/* Singular */
	/*printf("10 -> singular\n");*/
	y = 0 ;
	z = 0 ;
    }

#ifdef debug_print
    printf (" ** renormalize changes = %g,%g\n", y, z) ;
#endif
    if (y < z)
	y = z ;

    *pExponent = (int)(x + y) ;
    x = scalbn (re, (int) -y) ;
    z = scalbn (im, (int) -y) ;
#ifdef debug_print
    printf (" ** values are: re %g, im %g, y %g, re' %g, im' %g\n", re, im, y, x, z) ;
#endif
    pMantissa->real = scalbn (re, (int) -y) ;
    pMantissa->imag = scalbn (im, (int) -y) ;

#ifdef debug_print
    printf ("Determinant 10->2: (%20g,%20g)^%d\n", pMantissa->real, pMantissa->imag, *pExponent) ;
#endif

    if (Matrix->CKTkluMODE)
    {
        return 0 ;
    } else {
        return spError (Matrix->SPmatrix) ;
    }
}



/*
 *  The following routines need internal knowledge of the Sparse data
 *  structures.
 */

/*
 *  LOAD GMIN
 *
 *  This routine adds Gmin to each diagonal element.  Because Gmin is
 *  added to the current diagonal, which may bear little relation to
 *  what the outside world thinks is a diagonal, and because the
 *  elements that are diagonals may change after calling spOrderAndFactor,
 *  use of this routine is not recommended.  It is included here simply
 *  for compatibility with Spice3.
 */


static void
LoadGmin_CSC (double **diag, int n, double Gmin)
{
    int i ;

    if (Gmin != 0.0)
        for (i = 0 ; i < n ; i++)
            if (diag [i] != NULL)
                *(diag [i]) += Gmin ;
}

static void
LoadGmin (SMPmatrix *eMatrix, double Gmin)
{
    MatrixPtr Matrix = eMatrix->SPmatrix ;
    int I ;
    ArrayOfElementPtrs Diag ;
    ElementPtr diag ;

    /* Begin `LoadGmin'. */
    assert (IS_SPARSE (Matrix)) ;

    if (Gmin != 0.0) {
	Diag = Matrix->Diag ;
	for (I = Matrix->Size ; I > 0 ; I--)
        {
	    if ((diag = Diag [I]) != NULL)
		diag->V->Real += Gmin ;
	}
    }
    return ;
}




/*
 *  FIND ELEMENT
 *
 *  This routine finds an element in the matrix by row and column number.
 *  If the element exists, a pointer to it is returned.  If not, then NULL
 *  is returned unless the CreateIfMissing flag is TRUE, in which case a
 *  pointer to the new element is returned.
 */

SMPelement *
SMPfindElt (SMPmatrix *eMatrix, int Row, int Col, int CreateIfMissing)
{

#ifdef KLU
    if (eMatrix->CKTkluMODE) {
        int *Ai, *Ap, i ;
        double *Ax ;

        Ai = eMatrix->CKTkluAi ;
        Ap = eMatrix->CKTkluAp ;
        Ax = eMatrix->CKTkluAx ;

        Row = eMatrix->SPmatrix->ExtToIntRowMap [Row] ;
        Col = eMatrix->SPmatrix->ExtToIntColMap [Col] ;

        if ((Row > 0) && (Col > 0)) {
            for (i = Ap [Col - 1] ; i < Ap [Col] ; i++) {
                if (Ai [i] == Row - 1) {
                    return (SMPelement *)&(Ax [i]) ;
                }
            }
        }
        return NULL ;
    } else {
        MatrixPtr Matrix = eMatrix->SPmatrix ;
        ElementPtr Element ;

        /* Begin `SMPfindElt'. */
        assert (IS_SPARSE (Matrix)) ;
        Row = Matrix->ExtToIntRowMap [Row] ;
        Col = Matrix->ExtToIntColMap [Col] ;
        Element = Matrix->FirstInCol [Col] ;
        Element = spcFindElementInCol (Matrix, &Element, Row, Col, CreateIfMissing) ;
        /* the callers want a pointer to the value (value pool) */
        if (Element == NULL)
            return NULL ;
        return (SMPelement *) &Element->V->Real ;
    }
#else
    MatrixPtr Matrix = eMatrix->SPmatrix ;
    ElementPtr Element ;

    /* Begin `SMPfindElt'. */
    assert (IS_SPARSE (Matrix)) ;
    Row = Matrix->ExtToIntRowMap [Row] ;
    Col = Matrix->ExtToIntColMap [Col] ;
    Element = Matrix->FirstInCol [Col] ;
    Element = spcFindElementInCol (Matrix, &Element, Row, Col, CreateIfMissing) ;
    /* the callers want a pointer to the value (value pool) */
    if (Element == NULL)
        return NULL ;
    return (SMPelement *) &Element->V->Real ;
#endif

}

/* XXX The following should probably be implemented in spUtils */

/*
 * SMPcZeroCol()
 */
int
SMPcZeroCol (SMPmatrix *eMatrix, int Col)
{
    MatrixPtr Matrix = eMatrix->SPmatrix ;
    ElementPtr	Element ;

    Col = Matrix->ExtToIntColMap [Col] ;

    if (eMatrix->CKTkluMODE)
    {
        int i ;
        for (i = eMatrix->CKTkluAp [Col - 1] ; i < eMatrix->CKTkluAp [Col] ; i++)
        {
            eMatrix->CKTkluAx_Complex [2 * i] = 0 ;
            eMatrix->CKTkluAx_Complex [2 * i + 1] = 0 ;
        }
        return 0 ;
    } else {
        for (Element = Matrix->FirstInCol [Col] ; Element != NULL ; Element = Element->NextInCol)
        {
            Element->V->Real = 0.0 ;
            Element->V->Imag = 0.0 ;
        }
        return spError (Matrix) ;
    }
}

/*
 * SMPcAddCol()
 */
int
SMPcAddCol (SMPmatrix *eMatrix, int Accum_Col, int Addend_Col)
{
    MatrixPtr Matrix = eMatrix->SPmatrix ;
    ElementPtr	Accum, Addend, *Prev ;

    Accum_Col = Matrix->ExtToIntColMap [Accum_Col] ;
    Addend_Col = Matrix->ExtToIntColMap [Addend_Col] ;

    Addend = Matrix->FirstInCol [Addend_Col] ;
    Prev = &Matrix->FirstInCol [Accum_Col] ;
    Accum = *Prev;

    while (Addend != NULL)
    {
	while (Accum && Accum->Row < Addend->Row)
        {
	    Prev = &Accum->NextInCol ;
	    Accum = *Prev ;
	}
	if (!Accum || Accum->Row > Addend->Row)
        {
	    Accum = spcCreateElement (Matrix, Addend->Row, Accum_Col, Prev, 0) ;
	}
	Accum->V->Real += Addend->V->Real ;
	Accum->V->Imag += Addend->V->Imag ;
	Addend = Addend->NextInCol ;
    }

    return spError (Matrix) ;
}

/*
 * SMPzeroRow()
 */
int
SMPzeroRow (SMPmatrix *eMatrix, int Row)
{
    MatrixPtr Matrix = eMatrix->SPmatrix ;
    ElementPtr	Element ;

    Row = Matrix->ExtToIntColMap [Row] ;

    if (Matrix->RowsLinked == NO)
	spcLinkRows (Matrix) ;

    if (Matrix->PreviousMatrixWasComplex || Matrix->Complex)
    {
	for (Element = Matrix->FirstInRow[Row] ; Element != NULL; Element = Element->NextInRow)
	{
	    Element->V->Real = 0.0 ;
	    Element->V->Imag = 0.0 ;
	}
    } else {
	for (Element = Matrix->FirstInRow [Row] ; Element != NULL ; Element = Element->NextInRow)
	{
	    Element->V->Real = 0.0 ;
	}
    }

    return spError (Matrix) ;
}

/*
 * SMPconstMult()
 */
void
SMPconstMult (SMPmatrix *Matrix, double constant)
{
    if (Matrix->CKTkluMODE)
    {
        if (Matrix->CKTkluMatrixIsComplex)
        {
            klu_z_constant_multiply (Matrix->CKTkluAp, Matrix->CKTkluAx_Complex, Matrix->CKTkluN, Matrix->CKTkluCommon, constant) ;
        } else {
            klu_constant_multiply (Matrix->CKTkluAp, Matrix->CKTkluAx, Matrix->CKTkluN, Matrix->CKTkluCommon, constant) ;
        }
    } else {
        spConstMult (Matrix->SPmatrix, constant) ;
    }
}

/*
 * SMPmultiply()
 */
void
SMPmultiply (SMPmatrix *Matrix, double *RHS, double *Solution, double *iRHS, double *iSolution)
{
    if (Matrix->CKTkluMODE)
    {
        int *Ap_CSR, *Ai_CSR ;
        double *Ax_CSR ;

        Ap_CSR = (int *) malloc ((size_t)(Matrix->CKTkluN + 1) * sizeof (int)) ;
        Ai_CSR = (int *) malloc ((size_t)Matrix->CKTklunz * sizeof (int)) ;

        if (Matrix->CKTkluMatrixIsComplex)
        {
            Ax_CSR = (double *) malloc ((size_t)(2 * Matrix->CKTklunz) * sizeof (double)) ;
            klu_z_convert_matrix_in_CSR (Matrix->CKTkluAp, Matrix->CKTkluAi, Matrix->CKTkluAx_Complex, Ap_CSR, Ai_CSR, Ax_CSR, Matrix->CKTkluN, Matrix->CKTklunz, Matrix->CKTkluCommon) ;
            klu_z_matrix_vector_multiply (Ap_CSR, Ai_CSR, Ax_CSR, RHS, Solution, iRHS, iSolution, Matrix->SPmatrix->IntToExtRowMap,
                                          Matrix->SPmatrix->IntToExtColMap, Matrix->CKTkluN, Matrix->CKTkluCommon) ;
        } else {
            Ax_CSR = (double *) malloc ((size_t)Matrix->CKTklunz * sizeof (double)) ;
            klu_convert_matrix_in_CSR (Matrix->CKTkluAp, Matrix->CKTkluAi, Matrix->CKTkluAx, Ap_CSR, Ai_CSR, Ax_CSR, Matrix->CKTkluN, Matrix->CKTklunz, Matrix->CKTkluCommon) ;
            klu_matrix_vector_multiply (Ap_CSR, Ai_CSR, Ax_CSR, RHS, Solution, Matrix->SPmatrix->IntToExtRowMap,
                                        Matrix->SPmatrix->IntToExtColMap, Matrix->CKTkluN, Matrix->CKTkluCommon) ;
            iSolution = iRHS ;
        }

        free (Ap_CSR) ;
        free (Ai_CSR) ;
        free (Ax_CSR) ;
    } else {
        spMultiply (Matrix->SPmatrix, RHS, Solution, iRHS, iSolution) ;
    }
}
