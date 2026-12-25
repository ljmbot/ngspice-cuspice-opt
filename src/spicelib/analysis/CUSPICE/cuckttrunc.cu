/**********
Copyright 2014 - NGSPICE Software
Author: 2014 Francesco Lannutti
**********/

#include "ngspice/config.h"
#include "ngspice/cktdefs.h"
#include "cuda_runtime_api.h"
#include "ngspice/macros.h"
#include <float.h>

/* cudaMemcpy MACRO to check it for errors --> CUDAMEMCPYCHECK(name of pointer, dimension, type, status) */
#define CUDAMEMCPYCHECK(a, b, c, d) \
    if (d != cudaSuccess) \
    { \
        fprintf (stderr, "cuCKTtrunc routine...\n") ; \
        fprintf (stderr, "Error: cudaMemcpy failed on %s size of %d bytes\n", #a, (int)(b * sizeof(c))) ; \
        fprintf (stderr, "Error: %s = %d, %s\n", #d, d, cudaGetErrorString (d)) ; \
        return (E_NOMEM) ; \
    }

extern "C"
__global__ void cuCKTtrunc_kernel
(
double *, double *, int
) ;

extern "C"
int
cuCKTtrunc
(
CKTcircuit *ckt, double timetemp, double *timeStep
)
{
    /* total_n_timeSteps == 0 means no CUDA device reserved a candidate
       timestep slot (e.g. a circuit mixing host-DEVtrunc devices such as
       BJT with CUDA-only devices): the reduction below would then read
       uninitialized device memory and return a garbage "minimum". Fall
       back to the plain rule instead. */
    if ((ckt->total_n_Ptr > 0 || ckt->total_n_PtrRHS > 0)
        && ckt->total_n_timeSteps > 0) {
        long unsigned int size ;
        double timetempGPU ;
        int thread_x, thread_y, block_x ;

        cudaError_t status ;

        /* Determining how many blocks should exist in the kernel */
        thread_x = 1 ;
        thread_y = 256 ;
        if (ckt->total_n_timeSteps % thread_y != 0)
            block_x = (int)((ckt->total_n_timeSteps + thread_y - 1) / thread_y) ;
        else
            block_x = ckt->total_n_timeSteps / thread_y ;

        dim3 thread (thread_x, thread_y) ;

        /* Kernel launch */
        status = cudaGetLastError () ; // clear error status

        cuCKTtrunc_kernel <<< block_x, thread, thread_y * sizeof(double) >>> (ckt->d_CKTtimeSteps, ckt->d_CKTtimeStepsOut, ckt->total_n_timeSteps) ;

        cudaDeviceSynchronize () ;

        status = cudaGetLastError () ; // check for launch error
        if (status != cudaSuccess)
        {
            fprintf (stderr, "Kernel 1 launch failure in cuCKTtrunc\n\n") ;
            return (E_NOMEM) ;
        }

        cuCKTtrunc_kernel <<< 1, thread, thread_y * sizeof(double) >>> (ckt->d_CKTtimeStepsOut, ckt->d_CKTtimeSteps, block_x) ;

        cudaDeviceSynchronize () ;

        status = cudaGetLastError () ; // check for launch error
        if (status != cudaSuccess)
        {
            fprintf (stderr, "Kernel 2 launch failure in cuCKTtrunc\n\n") ;
            return (E_NOMEM) ;
        }

        /* Copy back the reduction result */
        size = (long unsigned int)(1) ;
        status = cudaMemcpy (&timetempGPU, ckt->d_CKTtimeSteps, size * sizeof(double), cudaMemcpyDeviceToHost) ;
        CUDAMEMCPYCHECK (&timetempGPU, size, double, status)

        /* Final Comparison */
        if (timetempGPU < timetemp)
        {
            timetemp = timetempGPU ;
        }
        if (2 * *timeStep < timetemp)
        {
            *timeStep = 2 * *timeStep ;
        } else {
            *timeStep = timetemp ;
        }
    } else {
        *timeStep = MIN (2 * *timeStep, timetemp) ;
    }

    return 0 ;
}

extern "C"
__global__
void
cuCKTtrunc_kernel
(
double *g_idata, double *g_odata, int n
)
{
    extern __shared__ double sdata [] ;
    unsigned int i, tid, stride ;

    tid = threadIdx.y ;
    i = blockIdx.x * blockDim.y + tid ;

    /* Pad with +DBL_MAX so that partially filled blocks (n not a multiple of
       blockDim.y, or n < 33) reduce correctly.  The previous version skipped
       the whole warp stage when fewer than 33 elements were valid and
       returned element 0 instead of the minimum. */
    sdata [tid] = (i < n) ? g_idata [i] : DBL_MAX ;
    __syncthreads () ;

    for (stride = blockDim.y / 2 ; stride > 0 ; stride >>= 1)
    {
        if (tid < stride)
        {
            sdata [tid] = MIN (sdata [tid], sdata [tid + stride]) ;
        }
        __syncthreads () ;
    }

    if (tid == 0)
    {
        g_odata [blockIdx.x] = sdata [0] ;
    }
}
