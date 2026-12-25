/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
**********/
/*
 */

    /* NIdestroy(ckt)
     * delete the data structures allocated for numeric integration.
     */

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#ifdef USE_CUSPICE
#include "ngspice/smpdefs.h"
/* maths/ni is not on the CUDA include path; the two runtime calls for the
   pinned-memory optimization (perf idea #1) are declared by hand -- see
   nireinit.c for the ABI note. */
extern int cudaHostRegister(void *ptr, size_t size, unsigned int flags);
extern int cudaHostUnregister(void *ptr);
#define cudaHostRegisterDefault 0x00
#endif


void
NIdestroy(CKTcircuit *ckt)
{
#ifdef USE_CUSPICE
    /* Perf idea #1: release the page-locked registrations before the memory
       is freed. CKTkluAx must be unpinned before SMPdestroy releases it. */
    if (ckt->CKTmatrix && ckt->CKTmatrix->CKTkluAx)
        cudaHostUnregister((void *)ckt->CKTmatrix->CKTkluAx);
    if (ckt->CKTrhs)
        cudaHostUnregister((void *)ckt->CKTrhs);
    if (ckt->CKTrhsOld)
        cudaHostUnregister((void *)ckt->CKTrhsOld);
#endif
    if (ckt->CKTmatrix)
	SMPdestroy(ckt->CKTmatrix);
    ckt->CKTmatrix = NULL;
    if(ckt->CKTrhs)         FREE(ckt->CKTrhs);
    if(ckt->CKTrhsOld)      FREE(ckt->CKTrhsOld);
    if(ckt->CKTrhsSpare)    FREE(ckt->CKTrhsSpare);
    if(ckt->CKTirhs)        FREE(ckt->CKTirhs);
    if(ckt->CKTirhsOld)     FREE(ckt->CKTirhsOld);
    if(ckt->CKTirhsSpare)   FREE(ckt->CKTirhsSpare);
#ifdef WANT_SENSE2
    if(ckt->CKTsenInfo){
        if(ckt->CKTrhsOp) FREE(ckt->CKTrhsOp);
        if(ckt->CKTsenRhs) FREE(ckt->CKTsenRhs);
        if(ckt->CKTseniRhs) FREE(ckt->CKTseniRhs);
        SENdestroy(ckt->CKTsenInfo);
    }
#endif
}
