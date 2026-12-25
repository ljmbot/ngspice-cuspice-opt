/*
 *  FLAT NUMERIC FACTORIZATION AND SOLVE FOR SPARSE 1.3
 *
 *  spFactor() and spSolve() walk the linked lists of matrix elements.  For
 *  the many small matrices of a transient analysis (one factorization and
 *  one solve per Newton iteration, always with the same structure and pivot
 *  order) most of their time goes into chasing pointers through the element
 *  records.
 *
 *  Once the pivot order is fixed, the sequence of arithmetic operations of
 *  spFactor() and spSolve() is fixed too.  This file records that sequence
 *  ("the program") as a stream of integers -- offsets of the values of the
 *  elements in the value pool of the matrix (spdefs.h), and counts -- and
 *  then replays exactly the same operations, in exactly the same order,
 *  directly on the value pool:
 *
 *      spcFlatFactor()   the real, non-reordering factorization of spFactor()
 *      spcFlatSolve()    forward elimination and back substitution of spSolve()
 *
 *  The factors end up where spFactor() leaves them, in the values of the
 *  elements, so every other routine of the package keeps working unchanged
 *  and the two implementations can be mixed freely.
 *
 *  The factorization program, for Step = 1 .. Size:
 *
 *      diag                  offset of the pivot (Step, Step)
 *      nops                  number of elements above the diagonal in column Step
 *      nops times, rows r ascending:
 *          u                 offset of the element (r, Step)
 *          dg                offset of the pivot (r, r)
 *          n                 number of elements below the diagonal in column r
 *          n times, rows i ascending:
 *              s             offset of the element (i, r)
 *              d             offset of the element (i, Step)
 *
 *  The forward elimination program, for I = 1 .. Size:
 *
 *      dg                    offset of the pivot (I, I)
 *      n                     number of elements below the diagonal in column I
 *      n times:  row, s      row number and offset of the element (row, I)
 *
 *  The back substitution program, for I = Size .. 1:
 *
 *      n                     number of elements right of the diagonal in row I
 *      n times:  col, s      column number and offset of the element (I, col)
 *
 *  Exactness.  Every floating point operation of the real-number paths of
 *  spFactor() ("direct" and "indirect" addressing perform the same
 *  arithmetic) and of spSolve() is executed with the same operands in the
 *  same order, so factors and solutions are identical bit for bit.  That
 *  includes the case of a zero pivot: the factorization stops at the same
 *  step and leaves the same values behind.
 *
 *  One operation is not always executed: the reciprocal of a pivot.  The
 *  pivot of every step and its reciprocal are remembered; when the pivot of
 *  the next factorization has the same bit pattern, the division would give
 *  the remembered result, and that is used instead.  In a transient
 *  analysis most pivots do not change from one Newton iteration to the
 *  next, and the divisions are the slowest operations of the factorization.
 *
 *  The program is rebuilt whenever the structure of the matrix or the pivot
 *  order may have changed (spOrderAndFactor(), new elements, ...).
 *
 *  Only matrices for which spFlatEnable() has been called use this path.
 *  NGSPICE_SPFLAT=0 in the environment disables it, NGSPICE_SPFLAT=check
 *  runs the original routines side by side and aborts on any difference,
 *  NGSPICE_SPFLAT_INFO=1 reports the size of the programs.
 */

#include <assert.h>
#include <limits.h>
#include <stdint.h>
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
    int  nnz;                   /* number of elements when the program was built */

    RealNumber  *base;          /* the offsets count RealNumbers from here */

    int  *fprog;                /* factorization */
    int  *sprog;                /* forward elimination */
    int  *bprog;                /* back substitution */
    int  nf, ns, nb;            /* their lengths */

    uint64_t    *pivBits;       /* [Step]: bit pattern of the last pivot */
    RealNumber  *pivRecip;      /* [Step]: its reciprocal */

    /* scratch space of the self test */
    RealNumber  *save, *result;
};

typedef struct spFlatStruct spFlat;

/* a growing array of int */
typedef struct {
    int  *p;
    int  n, a;
    int  failed;
} IntBuf;


static void
ib_put(IntBuf *b, int value)
{
    if (b->failed)
        return;
    if (b->n == b->a) {
        int  a = b->a ? 2 * b->a : 1024;
        int  *q = (int *) realloc(b->p, (size_t) a * sizeof(int));
        if (q == NULL) {
            b->failed = 1;
            return;
        }
        b->p = q;
        b->a = a;
    }
    b->p[b->n++] = value;
}


static int
flat_mode(void)
{
    static int mode = -1;

    if (mode < 0) {
        const char *s = getenv("NGSPICE_SPFLAT");
        if (!s || !*s)
            mode = 1;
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
    free(F->fprog);
    free(F->sprog);
    free(F->bprog);
    free(F->pivBits);
    free(F->pivRecip);
    free(F->save);
    free(F->result);
    free(F);
}


/* number of values in the pool */
static size_t
pool_count(MatrixPtr Matrix)
{
    struct ValueChunkStruct  *pChunk;
    size_t  n = 0;

    for (pChunk = Matrix->FirstValueChunk; pChunk != NULL; pChunk = pChunk->Next)
        n += (size_t) pChunk->Used;
    return n;
}


/* copy the real parts of all values out of / into the pool */
static void
pool_get(MatrixPtr Matrix, RealNumber *dst)
{
    struct ValueChunkStruct  *pChunk;
    int  i;

    for (pChunk = Matrix->FirstValueChunk; pChunk != NULL; pChunk = pChunk->Next)
        for (i = 0; i < pChunk->Used; i++)
            *dst++ = pChunk->Values[i].Real;
}


static void
pool_put(MatrixPtr Matrix, const RealNumber *src)
{
    struct ValueChunkStruct  *pChunk;
    int  i;

    for (pChunk = Matrix->FirstValueChunk; pChunk != NULL; pChunk = pChunk->Next)
        for (i = 0; i < pChunk->Used; i++)
            pChunk->Values[i].Real = *src++;
}


/* the offset of the value of an element; 0: cannot be expressed */
static int
offset_of(const spFlat *F, ElementPtr pElement, int *off)
{
    const intptr_t  diff = (intptr_t) ((uintptr_t) &pElement->V->Real -
                                       (uintptr_t) F->base);
    const intptr_t  size = (intptr_t) sizeof(RealNumber);

    if (diff % size != 0)
        return 0;
    if (diff / size > INT_MAX || diff / size < INT_MIN)
        return 0;

    *off = (int) (diff / size);
    return 1;
}


/*
 *  Record the structure of the (ordered) matrix and the operation sequences
 *  of spFactor() and spSolve().  Returns NULL when the matrix is not in the
 *  expected shape; the caller then keeps using the original routines.
 */

static spFlat *
flat_build(MatrixPtr Matrix)
{
    spFlat  *F;
    ElementPtr  pElement, pColumn;
    const int  Size = Matrix->Size;
    IntBuf  fb = { NULL, 0, 0, 0 }, sb = { NULL, 0, 0, 0 }, bb = { NULL, 0, 0, 0 };
    int  *coloff = NULL, *mark = NULL;
    int  Step, I, r, off, nnz, nupper, nright, nops, ninner;

    if (Size < 1 || !Matrix->RowsLinked || Matrix->FirstValueChunk == NULL)
        return NULL;

    if ((F = (spFlat *) calloc(1, sizeof(spFlat))) == NULL)
        return NULL;

    F->Size = Size;
    F->base = &Matrix->FirstValueChunk->Values[0].Real;

    coloff = (int *) malloc((size_t) (Size + 2) * sizeof(int));
    mark = (int *) calloc((size_t) (Size + 2), sizeof(int));
    F->pivBits = (uint64_t *) calloc((size_t) (Size + 2), sizeof(uint64_t));
    F->pivRecip = (RealNumber *) calloc((size_t) (Size + 2), sizeof(RealNumber));
    if (!coloff || !mark || !F->pivBits || !F->pivRecip)
        goto fail;

    nnz = 0;
    nupper = 0;
    nops = 0;
    ninner = 0;

    /* the factorization */
    for (Step = 1; Step <= Size; Step++) {

        int  nopsAt, count;

        /* where the elements of column Step live */
        r = 0;
        for (pElement = Matrix->FirstInCol[Step]; pElement != NULL;
             pElement = pElement->NextInCol) {
            if (pElement->Row <= r || pElement->Row > Size || pElement->Col != Step)
                goto fail;
            r = pElement->Row;
            if (!offset_of(F, pElement, &off))
                goto fail;
            coloff[r] = off;
            mark[r] = Step;
            nnz++;
        }

        pElement = Matrix->Diag[Step];
        if (pElement == NULL || pElement->Row != Step || pElement->Col != Step ||
            mark[Step] != Step)
            goto fail;

        ib_put(&fb, coloff[Step]);
        nopsAt = fb.n;
        ib_put(&fb, 0);

        /* the operations, in the order of spFactor() */
        count = 0;
        for (pColumn = Matrix->FirstInCol[Step]; pColumn->Row < Step;
             pColumn = pColumn->NextInCol) {

            int  nAt, n = 0;

            r = pColumn->Row;
            if (Matrix->Diag[r] == NULL || !offset_of(F, Matrix->Diag[r], &off))
                goto fail;

            ib_put(&fb, coloff[r]);
            ib_put(&fb, off);
            nAt = fb.n;
            ib_put(&fb, 0);

            for (pElement = Matrix->Diag[r]->NextInCol; pElement != NULL;
                 pElement = pElement->NextInCol) {
                const int  row = pElement->Row;
                if (row < 1 || row > Size || mark[row] != Step)
                    goto fail;  /* fill-in missing: not a closed structure */
                if (!offset_of(F, pElement, &off))
                    goto fail;
                ib_put(&fb, off);
                ib_put(&fb, coloff[row]);
                n++;
            }
            if (fb.failed)
                goto fail;
            fb.p[nAt] = n;
            ninner += n;
            count++;
        }
        if (pColumn != Matrix->Diag[Step] || fb.failed)
            goto fail;
        fb.p[nopsAt] = count;
        nops += count;
        nupper += count;
    }

    if (nnz != Matrix->Originals + Matrix->Fillins)
        goto fail;      /* elements that are not linked into a column */

    /* forward elimination */
    for (I = 1; I <= Size; I++) {
        int  nAt, n = 0;

        if (!offset_of(F, Matrix->Diag[I], &off))
            goto fail;
        ib_put(&sb, off);
        nAt = sb.n;
        ib_put(&sb, 0);

        for (pElement = Matrix->Diag[I]->NextInCol; pElement != NULL;
             pElement = pElement->NextInCol) {
            if (!offset_of(F, pElement, &off))
                goto fail;
            ib_put(&sb, pElement->Row);
            ib_put(&sb, off);
            n++;
        }
        if (sb.failed)
            goto fail;
        sb.p[nAt] = n;
    }

    /* back substitution */
    nright = 0;
    for (I = Size; I > 0; I--) {
        int  nAt, n = 0;

        nAt = bb.n;
        ib_put(&bb, 0);

        r = I;
        for (pElement = Matrix->Diag[I]->NextInRow; pElement != NULL;
             pElement = pElement->NextInRow) {
            if (pElement->Row != I || pElement->Col <= r || pElement->Col > Size)
                goto fail;
            r = pElement->Col;
            if (!offset_of(F, pElement, &off))
                goto fail;
            ib_put(&bb, pElement->Col);
            ib_put(&bb, off);
            n++;
        }
        if (bb.failed)
            goto fail;
        bb.p[nAt] = n;
        nright += n;
    }

    /* the row lists and the column lists describe the same matrix */
    if (nright != nupper)
        goto fail;

    F->nnz = nnz;
    F->fprog = fb.p;
    F->nf = fb.n;
    F->sprog = sb.p;
    F->ns = sb.n;
    F->bprog = bb.p;
    F->nb = bb.n;

    free(coloff);
    free(mark);

    if (getenv("NGSPICE_SPFLAT_INFO"))
        fprintf(stderr, "spflat: size %d, %d elements, %d column operations, "
                "%d inner updates; programs: %d + %d + %d integers\n",
                Size, nnz, nops, ninner, F->nf, F->ns, F->nb);

    return F;

fail:
    free(coloff);
    free(mark);
    free(fb.p);
    free(sb.p);
    free(bb.p);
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
}


/* is there a valid program (build it when needed) ? */
static spFlat *
flat_get(MatrixPtr Matrix)
{
    spFlat  *F = Matrix->Flat;

    if (F != NULL && (F->nnz != Matrix->Originals + Matrix->Fillins ||
                      F->Size != Matrix->Size)) {
        /* should not happen: every structural change invalidates */
        spcFlatInvalidate(Matrix);
        F = NULL;
    }

    if (F == NULL && !Matrix->FlatFailed) {
        F = flat_build(Matrix);
        Matrix->Flat = F;
        if (F == NULL)
            Matrix->FlatFailed = YES;   /* do not try again and again */
    }

    return F;
}


/* the factorization proper; returns 0, or the step with the zero pivot */
static int
flat_factor(MatrixPtr Matrix, spFlat *F)
{
    RealNumber * const  v = F->base;
    uint64_t * const  pivBits = F->pivBits;
    RealNumber * const  pivRecip = F->pivRecip;
    const int  *pc = F->fprog;
    const int  Size = F->Size;
    int  Step;

    for (Step = 1; Step <= Size; Step++) {

        const int  dgs = pc[0];
        int  nops = pc[1];
        const RealNumber  d0 = v[dgs];
        RealNumber  Pivot;
        uint64_t  bits;

        pc += 2;

        for (; nops > 0; nops--) {
            const RealNumber  Mult = (v[pc[0]] *= v[pc[1]]);
            int  n = pc[2];

            pc += 3;
            for (; n > 0; n--, pc += 2)
                v[pc[1]] -= Mult * v[pc[0]];
        }

        Pivot = v[dgs];

        if (Pivot == 0.0) {
            /* spFactor() stops here.  With direct addressing it has not
             * stored the diagonal of this column yet. */
            if (Step > 1 && Matrix->DoRealDirect[Step])
                v[dgs] = d0;
            return Step;
        }

        /* v[dgs] = 1.0 / Pivot, remembered from the last time if the pivot
         * is the same number (never zero here, and the memory starts out
         * as zero, so there are no false hits) */
        memcpy(&bits, &Pivot, sizeof(bits));
        if (bits == pivBits[Step]) {
            v[dgs] = pivRecip[Step];
        } else {
            const RealNumber  Recip = 1.0 / Pivot;
            pivBits[Step] = bits;
            pivRecip[Step] = Recip;
            v[dgs] = Recip;
        }
    }

    return 0;
}


/*
 *  Replay spFactor() for a real matrix that needs no ordering.
 *
 *  Returns
 *      0                   the matrix has been factored
 *      Step > 0            zero pivot at Step, the matrix is in the state in
 *                          which spFactor() leaves it in that case
 *      spFLAT_DONE         (self test) spFactor() has done everything,
 *                          including the error status
 *      spFLAT_NOT_HANDLED  the caller has to do it the old way, nothing has
 *                          been changed
 */

int
spcFlatFactor(MatrixPtr Matrix)
{
    spFlat  *F;
    int  Step;

    if (!Matrix->FlatEnable || Matrix->Complex || Matrix->NeedsOrdering)
        return spFLAT_NOT_HANDLED;

    if ((F = flat_get(Matrix)) == NULL)
        return spFLAT_NOT_HANDLED;

    if (flat_mode() == 2) {
        /* self test: factor, then let the original code factor the same
         * matrix, and compare every value */
        const size_t  count = pool_count(Matrix);
        size_t  k;
        int  Error, bad = 0;

        if (F->save == NULL) {
            F->save = (RealNumber *) malloc((count + 1) * sizeof(RealNumber));
            F->result = (RealNumber *) malloc((count + 1) * sizeof(RealNumber));
            if (!F->save || !F->result) {
                fprintf(stderr, "spflat self test: out of memory\n");
                abort();
            }
        }

        pool_get(Matrix, F->save);
        Step = flat_factor(Matrix, F);
        pool_get(Matrix, F->result);
        pool_put(Matrix, F->save);

        Matrix->FlatEnable = NO;
        Error = spFactor(Matrix);
        Matrix->FlatEnable = YES;

        pool_get(Matrix, F->save);

        if (Step == 0) {
            if (Error != spOKAY)
                bad = 1;
        } else {
            if (Error != spZERO_DIAG ||
                Matrix->SingularRow != Matrix->IntToExtRowMap[Step] ||
                Matrix->SingularCol != Matrix->IntToExtColMap[Step])
                bad = 1;
        }
        for (k = 0; k < count && !bad; k++)
            if (memcmp(&F->save[k], &F->result[k], sizeof(RealNumber)) != 0)
                bad = 2;

        if (bad) {
            fprintf(stderr, "\nspflat self test FAILED in factorization "
                    "(%s; step %d, error %d, value %lu)\n",
                    bad == 1 ? "status" : "values", Step, Error,
                    (unsigned long) k);
            abort();
        }

        return spFLAT_DONE;
    }

    return flat_factor(Matrix, F);
}


/* forward elimination and back substitution proper */
static void
flat_solve(MatrixPtr Matrix, const spFlat *F, RealVector RHS, RealVector Solution)
{
    const RealNumber * const  v = F->base;
    RealVector  x = Matrix->Intermediate;
    const int  Size = F->Size;
    const int  *pc;
    int  I, *pExtOrder;
    RealNumber  Temp;

    /* Initialize Intermediate vector. */
    pExtOrder = &Matrix->IntToExtRowMap[Size];
    for (I = Size; I > 0; I--)
        x[I] = RHS[*(pExtOrder--)];

    /* Forward elimination. Solves Lc = b. */
    pc = F->sprog;
    for (I = 1; I <= Size; I++) {
        int  n = pc[1];

        /* This step of the elimination is skipped if Temp equals zero. */
        if ((Temp = x[I]) != 0.0) {
            x[I] = (Temp *= v[pc[0]]);
            pc += 2;
            for (; n > 0; n--, pc += 2)
                x[pc[0]] -= Temp * v[pc[1]];
        } else {
            pc += 2 + 2 * n;
        }
    }

    /* Backward Substitution. Solves Ux = c. */
    pc = F->bprog;
    for (I = Size; I > 0; I--) {
        int  n = *pc++;

        Temp = x[I];
        for (; n > 0; n--, pc += 2)
            Temp -= v[pc[1]] * x[pc[0]];
        x[I] = Temp;
    }

    /* Unscramble Intermediate vector while placing data in to Solution vector. */
    pExtOrder = &Matrix->IntToExtColMap[Size];
    for (I = Size; I > 0; I--)
        Solution[*(pExtOrder--)] = x[I];
}


/*
 *  Replay spSolve() for a real, factored matrix.
 *  Returns NO when the caller has to do it the old way.
 */

int
spcFlatSolve(MatrixPtr Matrix, RealVector RHS, RealVector Solution)
{
    spFlat  *F;

    if (!Matrix->FlatEnable || Matrix->Complex || !Matrix->Factored ||
        Matrix->NeedsOrdering)
        return NO;

    if ((F = flat_get(Matrix)) == NULL)
        return NO;

    if (flat_mode() == 2) {
        /* self test: the original code first, on copies (RHS and Solution
         * may be the same vector) */
        const int  Size = F->Size;
        const int  Ext = MAX( Matrix->ExtSize, Size );
        RealVector  ref = (RealVector) calloc((size_t) (Ext + 2), sizeof(RealNumber));
        RealVector  rhs = (RealVector) calloc((size_t) (Ext + 2), sizeof(RealNumber));
        int  I, bad = 0;

        if (!ref || !rhs) {
            fprintf(stderr, "spflat self test: out of memory\n");
            abort();
        }

        for (I = 1; I <= Size; I++)
            rhs[Matrix->IntToExtRowMap[I]] = RHS[Matrix->IntToExtRowMap[I]];
        Matrix->FlatEnable = NO;
        spSolve(Matrix, rhs, ref, NULL, NULL);
        Matrix->FlatEnable = YES;

        flat_solve(Matrix, F, RHS, Solution);

        for (I = 1; I <= Size; I++) {
            const int  e = Matrix->IntToExtColMap[I];
            if (memcmp(&ref[e], &Solution[e], sizeof(RealNumber)) != 0)
                bad = 1;
        }

        free(ref);
        free(rhs);

        if (bad) {
            fprintf(stderr, "\nspflat self test FAILED in solve\n");
            abort();
        }
        return YES;
    }

    flat_solve(Matrix, F, RHS, Solution);

    return YES;
}
