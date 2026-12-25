/*
 * ptcomp.h -- compiled evaluation of parse trees (B sources and friends)
 *
 * See src/spicelib/parser/ptcomp.c for the description.
 */

#ifndef ngspice_PTCOMP_H
#define ngspice_PTCOMP_H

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
 *   "2" / "check"  run both, abort on any bitwise difference (self test)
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
void     PTCdump(FILE *fp, const PTCprog *prog);

#endif
