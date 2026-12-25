/*
 * ptcomp.h -- compiled evaluation of parse trees (B sources and friends)
 *
 * See src/spicelib/parser/ptcomp.c (compiler, virtual machine) and
 * src/spicelib/parser/ptcjit.c (native code) for the description.
 */

#ifndef ngspice_PTCOMP_H
#define ngspice_PTCOMP_H

#include <stdio.h>
#include "ngspice/ifsim.h"
#include "ngspice/inpptree.h"

/* returned by PTCeval() when the compiled program met a condition that the
 * tree walking interpreter treats as an error (a result equal to HUGE).
 * Nothing has been written to the outputs in that case; the caller must
 * run the interpreter, which reproduces the original behaviour exactly. */
#define PTC_FALLBACK  (-1)

/* evaluation modes, selected with the environment variable NGSPICE_PTCOMP
 *   "0" / "off"    always use the tree walking interpreter
 *   "1" / "vm"     compiled programs run by the built-in virtual machine
 *   "2" / "check"  run interpreter, virtual machine and native code side by
 *                  side, abort on any bitwise difference (self test)
 *   unset / "jit"  like "vm", plus native code when a C compiler is available
 */
#define PTC_MODE_OFF    0
#define PTC_MODE_VM     1
#define PTC_MODE_CHECK  2
#define PTC_MODE_JIT    3

typedef struct PTCprog PTCprog;

int      PTCmode(void);
PTCprog *PTCcompile(INPparseTree *pt);
void     PTCfree(PTCprog *prog);
int      PTCeval(PTCprog *prog, double gmin, double *result,
                 double *vals, double *derivs);
int      PTCevalVM(PTCprog *prog, double gmin, double *result,
                   double *vals, double *derivs);
int      PTCevalNative(PTCprog *prog, double gmin, double *result,
                       double *vals, double *derivs);
int      PTChasNative(const PTCprog *prog);
void     PTCdump(FILE *fp, const PTCprog *prog);

/* compile the trees of a parse tree on first use; returns the program or
 * NULL when the tree has to be interpreted */
PTCprog *PTCprepare(INPparseTree *pt);


/* ---- native code ------------------------------------------------------
 *
 * A compiled program can be translated to machine code (through the C
 * compiler of the system, see ptcjit.c).  The native function of a program
 * is called as
 *
 *      rc = nat.fn(vals, nat.k, nat.x, gmin * 1.0e-20, &result, derivs);
 *
 * and returns 0, or PTC_FALLBACK with nothing written to result and derivs.
 */

typedef struct PTCext {
    void (*fn)(void);
    void *data;
} PTCext;

typedef int (*PTCnativeFn)(const double *vals, const double *k,
                           const PTCext *x, double fudge,
                           double *result, double *derivs);

typedef struct PTCnative {
    PTCnativeFn fn;
    const double *k;
    const PTCext *x;
    int pure;           /* result and derivatives depend on nothing but vals
                         * and fudge (no time, temperature or frequency):
                         * a caller may keep them for identical arguments */
} PTCnative;

/* Generate native code for a set of parse trees in one go (one compiler
 * run, or none at all when the code is found in the cache). */
void PTCnativePrepare(IFparseTree **trees, int n);

/* Fetch the native function of a tree for direct calls.  Returns 0 when
 * there is none, or when direct calls are not wanted (self test mode);
 * the caller then goes through tree->IFeval() as usual. */
int PTCnativeGet(IFparseTree *tree, PTCnative *nat);

#endif
