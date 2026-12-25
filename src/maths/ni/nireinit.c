/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
**********/

    /* NIreinit(ckt)
     *  Perform reinitialization necessary for the numerical iteration
     *  package - the matrix has now been fully accessed once, so we know
     *  how big it is, so allocate RHS vector
     */

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "ngspice/smpdefs.h"
#include "ngspice/sperror.h"
#ifdef USE_CUSPICE
/* maths/ni is not on the CUDA include path, so the two runtime calls needed
   for the pinned-memory optimization (perf idea #1) are declared by hand.
   cudaError_t and the register-flag enum are int-sized, so these are
   ABI-compatible with cuda_runtime_api.h; libcudart is already linked into
   the final binary by the CUSPICE device libraries. */
extern int cudaHostRegister(void *ptr, size_t size, unsigned int flags);
extern int cudaHostUnregister(void *ptr);
#define cudaHostRegisterDefault 0x00
#endif


#define CKALLOC(ptr,size,type) if(( ckt->ptr =\
    TMALLOC(type, size)) == NULL) return(E_NOMEM);

int
NIreinit( CKTcircuit *ckt)
{
    int size;
#ifdef PREDICTOR
    int i;
#endif    

    size = SMPmatSize(ckt->CKTmatrix);
#ifdef USE_CUSPICE
    /* Perf idea #1: if NIreinit runs again after a matrix resize, release the
       old page-locked registrations before the pointers are overwritten. */
    if (ckt->CKTrhs)
        cudaHostUnregister((void *)ckt->CKTrhs);
    if (ckt->CKTrhsOld)
        cudaHostUnregister((void *)ckt->CKTrhsOld);
#endif
    CKALLOC(CKTrhs,size+1,double);
    CKALLOC(CKTrhsOld,size+1,double);
#ifdef USE_CUSPICE
    /* Perf idea #1: page-lock the RHS vectors. CKTrhsOld is copied HtoD on
       every CKTload and CKTrhs is copied DtoH back, so pinned host memory
       lets the driver DMA straight from these buffers. Best-effort: a failed
       registration only costs performance, never correctness. */
    if (ckt->CKTrhs)
        cudaHostRegister((void *)ckt->CKTrhs, (size + 1) * sizeof(double),
                         cudaHostRegisterDefault);
    if (ckt->CKTrhsOld)
        cudaHostRegister((void *)ckt->CKTrhsOld, (size + 1) * sizeof(double),
                         cudaHostRegisterDefault);
#endif
    CKALLOC(CKTrhsSpare,size+1,double);
    CKALLOC(CKTirhs,size+1,double);
    CKALLOC(CKTirhsOld,size+1,double);
    CKALLOC(CKTirhsSpare,size+1,double);
#ifdef PREDICTOR
    CKALLOC(CKTpred,size+1,double);
    for( i=0;i<8;i++) {
        CKALLOC(CKTsols[i],size+1,double);
    }
#endif /* PREDICTOR */
    ckt->CKTniState = NISHOULDREORDER | NIACSHOULDREORDER | NIPZSHOULDREORDER;
    return(0);
}
