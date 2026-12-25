/*
 * ptcpriv.h -- internals shared by ptcomp.c (compiler, virtual machine) and
 *              ptcjit.c (native code back end)
 */

#ifndef ngspice_PTCPRIV_H
#define ngspice_PTCPRIV_H

#include "ngspice/ptcomp.h"

/* ------------------------------------------------------------------ */
/* the instruction set                                                 */
/* ------------------------------------------------------------------ */

enum {
    PTC_END = 0,

    /* results are tested against HUGE, like the interpreter does for
     * operators and functions */
    PTC_ADD, PTC_SUB, PTC_MUL, PTC_DIV,
    PTC_MIN, PTC_MAX,
    PTC_NEG, PTC_ABS, PTC_SGN, PTC_USTEP, PTC_URAMP, PTC_USTEP2,
    PTC_EQ0, PTC_NE0, PTC_GT0, PTC_LT0, PTC_GE0, PTC_LE0,
    PTC_SQRT,
    PTC_CALL1,          /* fn(a)          */
    PTC_CALL1P,         /* fn(a, data)    */
    PTC_CALL2,          /* fn(a, b)       */

    /* results are not tested (the interpreter does not either) */
    PTC_TIME, PTC_TEMP, PTC_FREQ,
    PTC_MOV,            /* dst = a                       */
    PTC_SEL,            /* dst = (a != 0) ? b : c        */
    PTC_JZ,             /* if (a == 0) goto b            */
    PTC_JMP,            /* goto b                        */

    /* pseudo operation, value numbering only: a lazily evaluated ternary */
    PTC_TERN
};

#define PTC_CHECKED(op)   ((op) >= PTC_ADD && (op) <= PTC_CALL2)

/* instructions which need an entry in the table of externals (function
 * pointers, private data, addresses of circuit variables) when executed
 * as native code */
#define PTC_NEEDS_EXT(op) \
    ((op) == PTC_CALL1 || (op) == PTC_CALL1P || (op) == PTC_CALL2 || \
     (op) == PTC_TIME || (op) == PTC_TEMP || (op) == PTC_FREQ)

typedef struct PTCinsn {
    int op;
    int dst;
    int a;
    int b;
    int c;
    void (*fn)(void);
    void *data;
} PTCinsn;

struct PTCprog {
    int numVars;
    int ninsn;
    PTCinsn *code;
    int nreg;
    double *reg;        /* register file; [0, numVars) are the variables,
                           constants are stored once at compile time */
    char *isconst;
    int resReg;
    int *derivReg;

    /* native code (ptcjit.c) */
    PTCnative nat;      /* nat.fn == NULL: not available */
    PTCext *ext;        /* table of externals of this program */
    int natState;       /* 0: not tried, 1: available, -1: do not try */
};

/* the virtual machine */
int PTCexec(const PTCinsn *code, double *r, double fudge);

#endif
