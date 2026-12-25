/*
 *  FLAT NUMERIC FACTORIZATION AND SOLVE FOR SPARSE 1.3
 *
 *  spFactor() and spSolve() walk the linked lists of matrix elements.  For
 *  the many small matrices of a transient analysis (one factorization and
 *  one solve per Newton iteration, always with the same structure and pivot
 *  order) most of their time goes into chasing pointers through element
 *  records that are scattered over memory.
 *
 *  Once the pivot order is fixed, the sequence of arithmetic operations of
 *  spFactor() and spSolve() is fixed too.  This file records that sequence
 *  ("the program") in a few index arrays, keeps the numerical values of the
 *  factors in one contiguous array, and then replays exactly the same
 *  operations, in exactly the same order, on that array:
 *
 *      spFlatFactor()   copy the values out of the element records,
 *                       factor, copy the factors back into the records
 *      spFlatSolve()    forward elimination and back substitution
 *      spFlatClear()    clear the element records without list traversal
 *
 *  Storage layout ("slots"), for every pivot k = 1 .. Size, contiguous:
 *
 *      diag(k)                          the pivot (its reciprocal once factored)
 *      column k below the diagonal      rows ascending     (L, as in spFactor)
 *      row k right of the diagonal      columns ascending  (U, as in spSolve)
 *
 *  so that the inner loops of the factorization (column k of L is the source
 *  of every update that uses pivot k), of the forward elimination (column of
 *  L) and of the back substitution (row of U) all run over contiguous
 *  values.
 *
 *  Exactness.  Every floating point operation of the real-number paths of
 *  spFactor() ("direct" and "indirect" addressing perform the same
 *  arithmetic) and spSolve() is executed with the same operands in the same
 *  order, so factors and solutions are identical bit for bit.  When a zero
 *  pivot is met, spFlatFactor() declines and leaves the element records
 *  untouched; spFactor() then runs its original code and reports the error
 *  exactly as before.  After a successful factorization the element records
 *  hold the factors as usual, so every other routine of the package keeps
 *  working unchanged.
 *
 *  The program is rebuilt whenever the structure of the matrix or the pivot
 *  order may have changed (spOrderAndFactor(), new elements, ...).
 *
 *  Only matrices for which spFlatEnable() has been called use this path.
 *  NGSPICE_SPFLAT=0 in the environment disables it, NGSPICE_SPFLAT=check
 *  runs the original routines side by side and aborts on any difference.
 */

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define spINSIDE_SPARSE
#include "spconfig.h"
#include "ngspice/spmatrix.h"
#include "spdefs.h"


struct spFlatStruct
{
    int  Size;
    int  nnz;                   /* number of slots = number of elements */

    RealNumber  **pElem;        /* pElem[s]: Real part of the element in slot s */
    RealNumber  *v;             /* v[s]: value of slot s (the factors) */

    int  *diag;                 /* diag[k]: slot of pivot k */
    int  *lstart, *lcnt;        /* column k below the diagonal */
    int  *ustart, *ucnt;        /* row k right of the diagonal */
    int  *idx;                  /* idx[s]: row of an L slot, column of a U slot */

    /* the factorization program: for every column Step, for every element
     * (r, Step) above the diagonal, rows ascending: one operation */
    int  *opfirst;              /* operations of column Step:
                                   opfirst[Step] .. opfirst[Step+1]-1 */
    int  *opU;                  /* slot of the element (r, Step) */
    int  *opR;                  /* r */
    int  *opDst;                /* first destination in dst[];
                                   there are lcnt[r] of them */
    int  *dst;                  /* destination slots */
    int  nops, ndst;
};

typedef struct spFlatStruct spFlat;


static int
flat_mode(void)
{
    static int mode = -1;

    if (mode < 0) {
        const char *s = getenv("NGSPICE_SPFLAT");
        if (!s || !*s)
            mode = 0;
        else if (!strcmp(s, "0") || !strcmp(s, "off"))
            mode = 0;
        else if (!strcmp(s, "check"))
            mode = 2;
        else
            mode = 1;
    }
    return mode;
}


static void
flat_free(spFlat *F)
{
    if (F == NULL)
        return;
    SP_FREE(F->pElem);
    SP_FREE(F->v);
    SP_FREE(F->diag);
    SP_FREE(F->lstart);
    SP_FREE(F->lcnt);
    SP_FREE(F->ustart);
    SP_FREE(F->ucnt);
    SP_FREE(F->idx);
    SP_FREE(F->opfirst);
    SP_FREE(F->opU);
    SP_FREE(F->opR);
    SP_FREE(F->opDst);
    SP_FREE(F->dst);
    SP_FREE(F);
}


/*
 *  Record the structure of the (ordered) matrix and the operation sequence
 *  of spFactor().  Returns NULL when the matrix is not in the expected
 *  shape; the caller then keeps using the original routines.
 */

static spFlat *
flat_build(MatrixPtr Matrix)
{
    spFlat  *F;
    ElementPtr  pElement, pColumn;
    int  Size = Matrix->Size;
    int  k, s, r, t, Step, nnz, nops, ndst, op, d;
    int  *ucur = NULL, *colslot = NULL, *mark = NULL;

    if (Size < 1 || !Matrix->RowsLinked)
        return NULL;

    /* count the elements, column by column */
    nnz = 0;
    for (k = 1; k <= Size; k++) {
        if (Matrix->Diag[k] == NULL)
            return NULL;
        for (pElement = Matrix->FirstInCol[k]; pElement != NULL;
             pElement = pElement->NextInCol)
            nnz++;
    }

    if ((F = SP_MALLOC(spFlat, 1)) == NULL)
        return NULL;
    memset(F, 0, sizeof(*F));

    F->Size = Size;
    F->nnz = nnz;
    F->pElem = SP_MALLOC(RealNumber *, nnz + 1);
    F->v = SP_MALLOC(RealNumber, nnz + 1);
    F->idx = SP_MALLOC(int, nnz + 1);
    F->diag = SP_MALLOC(int, Size + 2);
    F->lstart = SP_MALLOC(int, Size + 2);
    F->lcnt = SP_MALLOC(int, Size + 2);
    F->ustart = SP_MALLOC(int, Size + 2);
    F->ucnt = SP_MALLOC(int, Size + 2);
    F->opfirst = SP_MALLOC(int, Size + 3);
    ucur = SP_MALLOC(int, Size + 2);
    colslot = SP_MALLOC(int, Size + 2);
    mark = SP_MALLOC(int, Size + 2);

    if (!F->pElem || !F->v || !F->idx || !F->diag || !F->lstart || !F->lcnt ||
        !F->ustart || !F->ucnt || !F->opfirst || !ucur || !colslot || !mark)
        goto fail;

    /* assign the slots */
    s = 0;
    nops = 0;
    ndst = 0;
    for (k = 1; k <= Size; k++) {
        F->diag[k] = s;
        F->pElem[s] = &Matrix->Diag[k]->Real;
        F->idx[s] = k;
        if (Matrix->Diag[k]->Row != k || Matrix->Diag[k]->Col != k)
            goto fail;
        s++;

        F->lstart[k] = s;
        r = k;
        for (pElement = Matrix->Diag[k]->NextInCol; pElement != NULL;
             pElement = pElement->NextInCol) {
            if (s >= nnz || pElement->Row <= r || pElement->Col != k)
                goto fail;
            r = pElement->Row;
            F->pElem[s] = &pElement->Real;
            F->idx[s] = pElement->Row;
            s++;
        }
        F->lcnt[k] = s - F->lstart[k];

        F->ustart[k] = s;
        r = k;
        for (pElement = Matrix->Diag[k]->NextInRow; pElement != NULL;
             pElement = pElement->NextInRow) {
            if (s >= nnz || pElement->Col <= r || pElement->Row != k)
                goto fail;
            r = pElement->Col;
            F->pElem[s] = &pElement->Real;
            F->idx[s] = pElement->Col;
            s++;
        }
        F->ucnt[k] = s - F->ustart[k];
    }
    if (s != nnz)
        goto fail;      /* some element is not reachable from its pivot */

    /* count the operations of spFactor() */
    for (Step = 2; Step <= Size; Step++) {
        r = 0;
        for (pColumn = Matrix->FirstInCol[Step];
             pColumn != NULL && pColumn->Row < Step;
             pColumn = pColumn->NextInCol) {
            if (pColumn->Row <= r)
                goto fail;
            r = pColumn->Row;
            nops++;
            ndst += F->lcnt[r];
        }
        if (pColumn == NULL || pColumn != Matrix->Diag[Step])
            goto fail;
    }

    F->nops = nops;
    F->ndst = ndst;
    F->opU = SP_MALLOC(int, nops + 1);
    F->opR = SP_MALLOC(int, nops + 1);
    F->opDst = SP_MALLOC(int, nops + 1);
    F->dst = SP_MALLOC(int, ndst + 1);
    if (!F->opU || !F->opR || !F->opDst || !F->dst)
        goto fail;

    /* record them */
    for (k = 1; k <= Size; k++) {
        ucur[k] = F->ustart[k];
        mark[k] = 0;
    }

    op = 0;
    d = 0;
    F->opfirst[1] = 0;
    for (Step = 2; Step <= Size; Step++) {

        F->opfirst[Step] = op;

        /* where the elements of column Step live */
        colslot[Step] = F->diag[Step];
        mark[Step] = Step;
        for (s = F->lstart[Step]; s < F->lstart[Step] + F->lcnt[Step]; s++) {
            colslot[F->idx[s]] = s;
            mark[F->idx[s]] = Step;
        }
        for (pColumn = Matrix->FirstInCol[Step]; pColumn->Row < Step;
             pColumn = pColumn->NextInCol) {
            r = pColumn->Row;
            s = ucur[r];
            if (s >= F->ustart[r] + F->ucnt[r] || F->idx[s] != Step ||
                F->pElem[s] != &pColumn->Real)
                goto fail;
            ucur[r] = s + 1;
            colslot[r] = s;
            mark[r] = Step;
        }

        /* the operations, in the order of spFactor() */
        for (pColumn = Matrix->FirstInCol[Step]; pColumn->Row < Step;
             pColumn = pColumn->NextInCol) {
            r = pColumn->Row;
            F->opU[op] = colslot[r];
            F->opR[op] = r;
            F->opDst[op] = d;
            for (t = F->lstart[r]; t < F->lstart[r] + F->lcnt[r]; t++) {
                int row = F->idx[t];
                if (mark[row] != Step)
                    goto fail;  /* fill-in missing: not a closed structure */
                F->dst[d++] = colslot[row];
            }
            op++;
        }
    }
    F->opfirst[Size + 1] = op;
    if (op != nops || d != ndst)
        goto fail;

    SP_FREE(ucur);
    SP_FREE(colslot);
    SP_FREE(mark);

    if (getenv("NGSPICE_SPFLAT_INFO"))
        fprintf(stderr, "spflat: size %d, %d elements, %d column operations, "
                "%d inner updates\n", Size, nnz, nops, ndst);

    return F;

fail:
    SP_FREE(ucur);
    SP_FREE(colslot);
    SP_FREE(mark);
    flat_free(F);
    return NULL;
}


/*
 *  Public (package internal) interface
 */

void
spFlatEnable(MatrixPtr Matrix)
{
    assert( IS_SPARSE( Matrix ) );
    Matrix->FlatEnable = (flat_mode() != 0);
}


/* the structure or the pivot order may change: forget the program */
void
spcFlatInvalidate(MatrixPtr Matrix)
{
    if (Matrix->Flat != NULL) {
        flat_free(Matrix->Flat);
        Matrix->Flat = NULL;
    }
    Matrix->FlatFailed = NO;
    Matrix->FlatLU = NO;
}


/* is there a valid program (build it when needed) ? */
static spFlat *
flat_get(MatrixPtr Matrix)
{
    spFlat  *F = Matrix->Flat;

    if (F != NULL && F->nnz != Matrix->Originals + Matrix->Fillins) {
        /* should not happen: every structural change invalidates */
        spcFlatInvalidate(Matrix);
        F = NULL;
    }

    if (F == NULL && !Matrix->FlatFailed) {
        F = flat_build(Matrix);
        if (F != NULL && F->nnz != Matrix->Originals + Matrix->Fillins) {
            flat_free(F);
            F = NULL;
        }
        Matrix->Flat = F;
        if (F == NULL)
            Matrix->FlatFailed = YES;   /* do not try again and again */
    }

    return F;
}


/*
 *  Replay spFactor() for a real matrix that needs no ordering.
 *  Returns YES when the matrix has been factored (the element records then
 *  hold the factors), NO when the caller has to do it the old way (nothing
 *  has been changed in that case).
 */

int
spcFlatFactor(MatrixPtr Matrix)
{
    spFlat  *F;
    RealNumber  *v, **pElem;
    const int  *diag, *lstart, *lcnt, *opfirst, *opU, *opR, *opDst, *dst;
    int  Size, nnz, s, Step, op, opend;

    Matrix->FlatLU = NO;

    if (!Matrix->FlatEnable || Matrix->Complex || Matrix->NeedsOrdering)
        return NO;

    if ((F = flat_get(Matrix)) == NULL)
        return NO;

    Size = F->Size;
    nnz = F->nnz;
    v = F->v;
    pElem = F->pElem;
    diag = F->diag;
    lstart = F->lstart;
    lcnt = F->lcnt;
    opfirst = F->opfirst;
    opU = F->opU;
    opR = F->opR;
    opDst = F->opDst;
    dst = F->dst;

    /* fetch the matrix */
    for (s = 0; s < nnz; s++)
        v[s] = *pElem[s];

    /* factor, see spFactor() */
    if (v[diag[1]] == 0.0)
        return NO;
    v[diag[1]] = 1.0 / v[diag[1]];

    for (Step = 2; Step <= Size; Step++) {

        opend = opfirst[Step + 1];
        for (op = opfirst[Step]; op < opend; op++) {
            const int  r = opR[op];
            const RealNumber  Mult = (v[opU[op]] *= v[diag[r]]);
            const RealNumber  *src = &v[lstart[r]];
            const int  *d = &dst[opDst[op]];
            const int  n = lcnt[r];
            int  k;

            for (k = 0; k < n; k++)
                v[d[k]] -= Mult * src[k];
        }

        if (v[diag[Step]] == 0.0)
            return NO;          /* spFactor() reports the zero pivot */
        v[diag[Step]] = 1.0 / v[diag[Step]];
    }

    if (flat_mode() == 2) {
        /* self test: let the original code factor the element records and
         * compare every value */
        int  Error, bad = 0;

        Matrix->FlatEnable = NO;
        Error = spFactor(Matrix);
        Matrix->FlatEnable = YES;
        if (Error != spOKAY)
            bad = 1;
        for (s = 0; s < nnz && !bad; s++)
            if (memcmp(&v[s], pElem[s], sizeof(RealNumber)) != 0)
                bad = 1;
        if (bad) {
            fprintf(stderr, "\nspflat self test FAILED in factorization "
                    "(slot %d, error %d)\n", s, Error);
            abort();
        }
        Matrix->FlatLU = YES;
        return YES;
    }

    /* store the factors where everybody else expects them */
    for (s = 0; s < nnz; s++)
        *pElem[s] = v[s];

    Matrix->FlatLU = YES;
    Matrix->Factored = YES;
    Matrix->Error = spOKAY;

    return YES;
}


/*
 *  Replay spSolve() for a real matrix factored by spcFlatFactor().
 *  Returns NO when the caller has to do it the old way.
 */

int
spcFlatSolve(MatrixPtr Matrix, RealVector RHS, RealVector Solution)
{
    spFlat  *F = Matrix->Flat;
    RealVector  x;
    const RealNumber  *v;
    const int  *diag, *lstart, *lcnt, *ustart, *ucnt, *idx;
    int  I, Size, *pExtOrder;
    RealNumber  Temp;

    if (!Matrix->FlatLU || F == NULL || Matrix->Complex || !Matrix->Factored)
        return NO;

    Size = F->Size;
    v = F->v;
    diag = F->diag;
    lstart = F->lstart;
    lcnt = F->lcnt;
    ustart = F->ustart;
    ucnt = F->ucnt;
    idx = F->idx;
    x = Matrix->Intermediate;

    if (flat_mode() == 2) {
        /* self test: the original code first, on a copy */
        RealVector  ref = SP_MALLOC(RealNumber, Size + 2);
        RealVector  rhs = SP_MALLOC(RealNumber, Size + 2);
        int  bad = 0;

        memcpy(rhs, RHS, (size_t)(Size + 1) * sizeof(RealNumber));
        memset(ref, 0, (size_t)(Size + 2) * sizeof(RealNumber));
        Matrix->FlatLU = NO;
        spSolve(Matrix, rhs, ref, NULL, NULL);
        Matrix->FlatLU = YES;

        pExtOrder = &Matrix->IntToExtRowMap[Size];
        for (I = Size; I > 0; I--)
            x[I] = RHS[*(pExtOrder--)];
        for (I = 1; I <= Size; I++) {
            if ((Temp = x[I]) != 0.0) {
                const RealNumber  *l = &v[lstart[I]];
                const int  *row = &idx[lstart[I]];
                const int  n = lcnt[I];
                int  k;
                x[I] = (Temp *= v[diag[I]]);
                for (k = 0; k < n; k++)
                    x[row[k]] -= Temp * l[k];
            }
        }
        for (I = Size; I > 0; I--) {
            const RealNumber  *u = &v[ustart[I]];
            const int  *col = &idx[ustart[I]];
            const int  n = ucnt[I];
            int  k;
            Temp = x[I];
            for (k = 0; k < n; k++)
                Temp -= u[k] * x[col[k]];
            x[I] = Temp;
        }
        pExtOrder = &Matrix->IntToExtColMap[Size];
        for (I = Size; I > 0; I--) {
            Solution[*pExtOrder] = x[I];
            if (memcmp(&ref[*pExtOrder], &x[I], sizeof(RealNumber)) != 0)
                bad = 1;
            pExtOrder--;
        }
        SP_FREE(ref);
        SP_FREE(rhs);
        if (bad) {
            fprintf(stderr, "\nspflat self test FAILED in solve\n");
            abort();
        }
        return YES;
    }

    /* Initialize Intermediate vector. */
    pExtOrder = &Matrix->IntToExtRowMap[Size];
    for (I = Size; I > 0; I--)
        x[I] = RHS[*(pExtOrder--)];

    /* Forward elimination. Solves Lc = b. */
    for (I = 1; I <= Size; I++) {
        /* This step of the elimination is skipped if Temp equals zero. */
        if ((Temp = x[I]) != 0.0) {
            const RealNumber  *l = &v[lstart[I]];
            const int  *row = &idx[lstart[I]];
            const int  n = lcnt[I];
            int  k;

            x[I] = (Temp *= v[diag[I]]);
            for (k = 0; k < n; k++)
                x[row[k]] -= Temp * l[k];
        }
    }

    /* Backward Substitution. Solves Ux = c. */
    for (I = Size; I > 0; I--) {
        const RealNumber  *u = &v[ustart[I]];
        const int  *col = &idx[ustart[I]];
        const int  n = ucnt[I];
        int  k;

        Temp = x[I];
        for (k = 0; k < n; k++)
            Temp -= u[k] * x[col[k]];
        x[I] = Temp;
    }

    /* Unscramble Intermediate vector while placing data in to Solution vector. */
    pExtOrder = &Matrix->IntToExtColMap[Size];
    for (I = Size; I > 0; I--)
        Solution[*(pExtOrder--)] = x[I];

    return YES;
}


/*
 *  Clear the real parts of all elements without walking the lists.
 *  Returns NO when the caller has to do it the old way.
 */

int
spcFlatClear(MatrixPtr Matrix)
{
    spFlat  *F = Matrix->Flat;
    RealNumber  **pElem;
    int  s, nnz;

    Matrix->FlatLU = NO;

    if (F == NULL || !Matrix->FlatEnable ||
        F->nnz != Matrix->Originals + Matrix->Fillins)
        return NO;

    pElem = F->pElem;
    nnz = F->nnz;
    for (s = 0; s < nnz; s++)
        *pElem[s] = 0.0;

    return YES;
}
