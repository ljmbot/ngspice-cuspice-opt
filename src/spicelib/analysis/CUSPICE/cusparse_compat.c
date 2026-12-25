/*
 * cusparse_compat.c -- re-implementation of the legacy cusparseDcsrmv()
 *
 * CUDA 12/13 removed the legacy cuSPARSE level-2 routines (cusparseDcsrmv
 * and friends).  CUSPICE still calls cusparseDcsrmv() from cktload.c; this
 * file restores the one routine it uses on top of the generic
 * cusparseSpMV() API:
 *
 *     y = alpha * op(A) * x + beta * y
 *
 * with A in CSR format, double precision, 32-bit zero-based indices.
 * Only the call signature used by cktload.c is supported.
 *
 * PERFORMANCE NOTE (v2): the first version of this shim created three
 * descriptors, queried the buffer size, malloc'ed a HOST workspace and ran
 * cudaDeviceSynchronize() on every call (twice per CKTload).  CUSPICE calls
 * it with the same device pointers for the whole run, so the descriptors and
 * a DEVICE workspace are now created once per distinct (matrix, x, y)
 * triple and cached.  The workspace passed to cusparseSpMV() must live in
 * device memory and must stay valid while the (asynchronous) kernel runs;
 * the cached workspace satisfies both, so no synchronisation is needed here.
 *
 * Call cusparseCompatRelease() at teardown to free the cache (optional).
 */

#include "cusparse.h"
#include <cuda_runtime.h>
#include <stdlib.h>

#define COMPAT_CACHE_SIZE 8

typedef struct {
    int used;
    int m, n, nnz;
    cusparseOperation_t op;
    const double *val;
    const int *rowPtr, *colInd;
    const double *x;
    double *y;
    cusparseConstSpMatDescr_t matA;
    cusparseConstDnVecDescr_t vecX;
    cusparseDnVecDescr_t vecY;
    void *buffer;               /* device memory */
} CompatEntry;

static CompatEntry cache [COMPAT_CACHE_SIZE];

static void
release_entry (CompatEntry *e)
{
    if (e->vecY)   cusparseDestroyDnVec (e->vecY);
    if (e->vecX)   cusparseDestroyDnVec (e->vecX);
    if (e->matA)   cusparseDestroySpMat (e->matA);
    if (e->buffer) cudaFree (e->buffer);
    e->used = 0;
    e->vecY = NULL;
    e->vecX = NULL;
    e->matA = NULL;
    e->buffer = NULL;
}

void
cusparseCompatRelease (void)
{
    int i;
    for (i = 0; i < COMPAT_CACHE_SIZE; i++)
        if (cache [i].used)
            release_entry (&cache [i]);
}

cusparseStatus_t cusparseDcsrmv(
    cusparseHandle_t     handle,
    cusparseOperation_t  transA,
    int                  m,
    int                  n,
    int                  nnz,
    const double        *alpha,
    cusparseMatDescr_t   descrA,
    const double        *csrValA,
    const int           *csrRowPtrA,
    const int           *csrColIndA,
    const double        *x,
    const double        *beta,
    double              *y)
{
    cusparseStatus_t status;
    CompatEntry *e = NULL;
    size_t bufferSize = 0;
    int i, freeSlot = -1;

    /* The generic API carries the matrix type inside its own descriptor;
     * the legacy cusparseMatDescr_t is accepted for call compatibility
     * and ignored. */
    (void)descrA;

    /* Look the call up in the cache.  The device pointers identify it. */
    for (i = 0; i < COMPAT_CACHE_SIZE; i++) {
        if (!cache [i].used) {
            if (freeSlot < 0)
                freeSlot = i;
            continue;
        }
        if (cache [i].val == csrValA && cache [i].rowPtr == csrRowPtrA &&
            cache [i].colInd == csrColIndA && cache [i].x == x &&
            cache [i].y == y && cache [i].m == m && cache [i].n == n &&
            cache [i].nnz == nnz && cache [i].op == transA) {
            e = &cache [i];
            break;
        }
    }

    if (e == NULL) {
        if (freeSlot < 0) {
            /* Cache full (should not happen for CUSPICE): recycle slot 0 */
            release_entry (&cache [0]);
            freeSlot = 0;
        }
        e = &cache [freeSlot];

        e->m = m; e->n = n; e->nnz = nnz; e->op = transA;
        e->val = csrValA; e->rowPtr = csrRowPtrA; e->colInd = csrColIndA;
        e->x = x; e->y = y;

        status = cusparseCreateConstCsr (&e->matA,
                                         (int64_t)m, (int64_t)n, (int64_t)nnz,
                                         csrRowPtrA, csrColIndA, csrValA,
                                         CUSPARSE_INDEX_32I, CUSPARSE_INDEX_32I,
                                         CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F);
        if (status != CUSPARSE_STATUS_SUCCESS) { release_entry (e); return status; }

        status = cusparseCreateConstDnVec (&e->vecX, (int64_t)n, x, CUDA_R_64F);
        if (status != CUSPARSE_STATUS_SUCCESS) { release_entry (e); return status; }

        status = cusparseCreateDnVec (&e->vecY, (int64_t)m, y, CUDA_R_64F);
        if (status != CUSPARSE_STATUS_SUCCESS) { release_entry (e); return status; }

        status = cusparseSpMV_bufferSize (handle, transA, alpha, e->matA, e->vecX,
                                          beta, e->vecY, CUDA_R_64F,
                                          CUSPARSE_SPMV_CSR_ALG1, &bufferSize);
        if (status != CUSPARSE_STATUS_SUCCESS) { release_entry (e); return status; }

        /* Workspace must be device memory (cudaMalloc, not malloc) */
        if (cudaMalloc (&e->buffer, bufferSize > 0 ? bufferSize : 1) != cudaSuccess) {
            e->buffer = NULL;
            release_entry (e);
            return CUSPARSE_STATUS_ALLOC_FAILED;
        }

        e->used = 1;
    }

    return cusparseSpMV (handle, transA, alpha, e->matA, e->vecX, beta, e->vecY,
                         CUDA_R_64F, CUSPARSE_SPMV_CSR_ALG1, e->buffer);
}
