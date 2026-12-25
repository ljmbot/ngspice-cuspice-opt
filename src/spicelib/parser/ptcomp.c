/**********
 * ptcomp.c -- compiled evaluation of parse trees
 *
 * The arbitrary source (B device) evaluates its expression and one
 * derivative expression per controlling variable at every Newton iteration.
 * IFeval() used to do this by walking the parse trees recursively, calling a
 * tiny function through a pointer for every node; shared sub-expressions
 * (and the derivative trees are full of them) were re-evaluated every time
 * they occurred.  On a behavioural, B-source heavy circuit this interpreter
 * was the single largest cost of a transient analysis.
 *
 * Here the value tree and all derivative trees of one INPparseTree are
 * translated, once, into a single straight-line program in SSA form over a
 * small register file:
 *
 *   - every distinct operation is computed once (value numbering over the
 *     value tree and all derivative trees together),
 *   - operations on constants are folded at compile time,
 *   - cheap operations are executed inline instead of through a function
 *     pointer,
 *   - the lazy evaluation of the ternary operator is preserved with
 *     conditional jumps; value numbering is scoped accordingly, so a value
 *     is only reused where it has been computed on every path.
 *
 * The program is executed by a small virtual machine (ptc_exec).
 *
 * Exactness.  The compiled program is required to return bit for bit what
 * the interpreter returns:
 *
 *   - every operation is either the very same PTxxx() function, called
 *     through the pointer stored in the parse tree, or an inline copy of its
 *     C expression; no algebraic rewriting is done (x+0, x*1, commuted
 *     operands ... could differ in a signed zero, a NaN or the last bit);
 *   - the interpreter fails with E_PARMVAL when the result of an operator or
 *     function equals HUGE.  The virtual machine performs the same test on
 *     the same operations; when it triggers, PTCeval() returns PTC_FALLBACK
 *     without having written anything, and IFeval() runs the interpreter,
 *     which then prints the same message and returns the same error.  The
 *     program never evaluates an operation the interpreter would not have
 *     evaluated, so the test cannot trigger spuriously either.
 *
 * NGSPICE_PTCOMP=check in the environment runs interpreter and compiled
 * program side by side on every evaluation and aborts on any difference.
 **********/

#include "ngspice/ngspice.h"
#include <stdio.h>
#include <string.h>
#include "ngspice/ifsim.h"
#include "ngspice/iferrmsg.h"
#include "ngspice/inpdefs.h"
#include "ngspice/inpptree.h"
#include "ngspice/ptcomp.h"
#include "ngspice/cktdefs.h"
#include "inpxx.h"


extern double PTfudge_factor;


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
};


/* ------------------------------------------------------------------ */
/* the virtual machine                                                 */
/* ------------------------------------------------------------------ */

static int
ptc_exec(const PTCinsn *code, double *r, double fudge)
{
    const PTCinsn *pc = code;

    for (;;) {

        const double x = r[pc->a];
        double v;

        switch (pc->op) {

        case PTC_END:
            return OK;

        case PTC_ADD:                           /* PTplus */
            v = x + r[pc->b];
            break;

        case PTC_SUB:                           /* PTminus */
            v = x - r[pc->b];
            break;

        case PTC_MUL:                           /* PTtimes */
            v = x * r[pc->b];
            break;

        case PTC_DIV: {                         /* PTdivide */
            double d = r[pc->b];
            if (d >= 0.0)
                d += fudge;
            else
                d -= fudge;
            if (d == 0.0)
                return PTC_FALLBACK;            /* PTdivide returns HUGE */
            v = x / d;
            break;
        }

        case PTC_MIN: {                         /* PTmin */
            const double y = r[pc->b];
            v = x > y ? y : x;
            break;
        }

        case PTC_MAX: {                         /* PTmax */
            const double y = r[pc->b];
            v = x > y ? x : y;
            break;
        }

        case PTC_NEG:                           /* PTuminus */
            v = - x;
            break;

        case PTC_ABS:                           /* PTabs */
            v = fabs(x);
            break;

        case PTC_SGN:                           /* PTsgn */
            v = x > 0.0 ? 1.0 : x < 0.0 ? -1.0 : 0.0;
            break;

        case PTC_USTEP:                         /* PTustep */
            if (x < 0.0)
                v = 0.0;
            else if (x > 0.0)
                v = 1.0;
            else
                v = 0.5;
            break;

        case PTC_URAMP:                         /* PTuramp */
            if (x < 0.0)
                v = 0.0;
            else
                v = x;
            break;

        case PTC_USTEP2:                        /* PTustep2 */
            if (x <= 0.0)
                v = 0.0;
            else if (x <= 1.0)
                v = x;
            else
                v = 1.0;
            break;

        case PTC_EQ0:                           /* PTeq0 */
            v = (x == 0.0) ? 1.0 : 0.0;
            break;

        case PTC_NE0:                           /* PTne0 */
            v = (x != 0.0) ? 1.0 : 0.0;
            break;

        case PTC_GT0:                           /* PTgt0 */
            v = (x > 0.0) ? 1.0 : 0.0;
            break;

        case PTC_LT0:                           /* PTlt0 */
            v = (x < 0.0) ? 1.0 : 0.0;
            break;

        case PTC_GE0:                           /* PTge0 */
            v = (x >= 0.0) ? 1.0 : 0.0;
            break;

        case PTC_LE0:                           /* PTle0 */
            v = (x <= 0.0) ? 1.0 : 0.0;
            break;

        case PTC_SQRT:                          /* PTsqrt */
            if (x < 0.0)
                return PTC_FALLBACK;            /* PTsqrt returns HUGE */
            v = sqrt(x);
            break;

        case PTC_CALL1:
            v = PTunary(pc->fn) (x);
            break;

        case PTC_CALL1P:
            v = PTunary_with_private(pc->fn) (x, pc->data);
            break;

        case PTC_CALL2:
            v = PTbinary(pc->fn) (x, r[pc->b]);
            break;

        /* --- not tested against HUGE --- */

        case PTC_TIME:
            r[pc->dst] = ((CKTcircuit *) pc->data)->CKTtime;
            pc++;
            continue;

        case PTC_TEMP:
            r[pc->dst] = ((CKTcircuit *) pc->data)->CKTtemp - CONSTCtoK;
            pc++;
            continue;

        case PTC_FREQ:
            r[pc->dst] = (((CKTcircuit *) pc->data)->CKTomega) / 2. / M_PI;
            pc++;
            continue;

        case PTC_MOV:
            r[pc->dst] = x;
            pc++;
            continue;

        case PTC_SEL:
            r[pc->dst] = (x != 0.0) ? r[pc->b] : r[pc->c];
            pc++;
            continue;

        case PTC_JZ:
            if (x == 0.0)
                pc = code + pc->b;
            else
                pc++;
            continue;

        case PTC_JMP:
            pc = code + pc->b;
            continue;

        default:
            return PTC_FALLBACK;
        }

        if (v == HUGE)
            return PTC_FALLBACK;

        r[pc->dst] = v;
        pc++;
    }
}


/* ------------------------------------------------------------------ */
/* the compiler                                                        */
/* ------------------------------------------------------------------ */

typedef struct VNent {
    int op;
    int a, b, c;
    void (*fn)(void);
    void *data;
    INPparseNode *n2, *n3;      /* PTC_TERN: the two arms */
    int reg;
} VNent;

typedef struct PTCctx {
    int numVars;

    PTCinsn *code;
    int ninsn, acode;

    double *reg;
    char *isconst;
    int nreg, areg;

    VNent *vn;
    int nvn, avn;

    int probe;          /* > 0: look up only, do not emit anything */
    int fail;
} PTCctx;


static int
new_reg(PTCctx *c, double value, int isconst)
{
    if (c->nreg == c->areg) {
        c->areg = c->areg ? 2 * c->areg : 32;
        c->reg = TREALLOC(double, c->reg, c->areg);
        c->isconst = TREALLOC(char, c->isconst, c->areg);
    }
    c->reg[c->nreg] = value;
    c->isconst[c->nreg] = (char) isconst;
    return c->nreg++;
}


static int
const_reg(PTCctx *c, double value)
{
    int i;

    /* compare bit patterns: +0.0 / -0.0 and NaN payloads are kept apart */
    for (i = c->numVars; i < c->nreg; i++)
        if (c->isconst[i] && memcmp(&c->reg[i], &value, sizeof(double)) == 0)
            return i;

    return new_reg(c, value, 1);
}


static int
add_insn(PTCctx *c, int op, int dst, int a, int b, int cc,
         void (*fn)(void), void *data)
{
    PTCinsn *p;

    if (c->ninsn == c->acode) {
        c->acode = c->acode ? 2 * c->acode : 32;
        c->code = TREALLOC(PTCinsn, c->code, c->acode);
    }
    p = &c->code[c->ninsn];
    p->op = op;
    p->dst = dst;
    p->a = a;
    p->b = b;
    p->c = cc;
    p->fn = fn;
    p->data = data;
    return c->ninsn++;
}


static void
add_vn(PTCctx *c, int op, int a, int b, int cc, void (*fn)(void), void *data,
       INPparseNode *n2, INPparseNode *n3, int reg)
{
    VNent *e;

    if (c->nvn == c->avn) {
        c->avn = c->avn ? 2 * c->avn : 32;
        c->vn = TREALLOC(VNent, c->vn, c->avn);
    }
    e = &c->vn[c->nvn++];
    e->op = op;
    e->a = a;
    e->b = b;
    e->c = cc;
    e->fn = fn;
    e->data = data;
    e->n2 = n2;
    e->n3 = n3;
    e->reg = reg;
}


/* structural equality of two parse (sub)trees */
static int
tree_equal(const INPparseNode *a, const INPparseNode *b)
{
    if (a == b)
        return 1;
    if (!a || !b || a->type != b->type)
        return 0;

    switch (a->type) {

    case PT_CONSTANT:
        return memcmp(&a->constant, &b->constant, sizeof(double)) == 0;

    case PT_VAR:
        return a->valueIndex == b->valueIndex;

    case PT_TIME:
    case PT_TEMPERATURE:
    case PT_FREQUENCY:
        return a->data == b->data;

    case PT_FUNCTION:
        return a->funcnum == b->funcnum && a->function == b->function &&
            a->data == b->data && tree_equal(a->left, b->left);

    case PT_PLUS:
    case PT_MINUS:
    case PT_TIMES:
    case PT_DIVIDE:
    case PT_POWER:
        return a->function == b->function &&
            tree_equal(a->left, b->left) && tree_equal(a->right, b->right);

    case PT_COMMA:
    case PT_TERN:
        return tree_equal(a->left, b->left) && tree_equal(a->right, b->right);

    default:
        return 0;
    }
}


#define FN(f)  ((void (*)(void)) (f))

static int
binary_opcode(void (*fn)(void))
{
    if (fn == FN(PTplus))    return PTC_ADD;
    if (fn == FN(PTminus))   return PTC_SUB;
    if (fn == FN(PTtimes))   return PTC_MUL;
    if (fn == FN(PTdivide))  return PTC_DIV;
    if (fn == FN(PTmin))     return PTC_MIN;
    if (fn == FN(PTmax))     return PTC_MAX;
    return PTC_CALL2;                   /* PTpower, PTpwr */
}


static int
unary_opcode(void (*fn)(void), void *data)
{
    if (data)                           /* like the interpreter: private   */
        return PTC_CALL1P;              /* data selects the calling form   */
    if (fn == FN(PTuminus))  return PTC_NEG;
    if (fn == FN(PTabs))     return PTC_ABS;
    if (fn == FN(PTsgn))     return PTC_SGN;
    if (fn == FN(PTustep))   return PTC_USTEP;
    if (fn == FN(PTuramp))   return PTC_URAMP;
    if (fn == FN(PTustep2))  return PTC_USTEP2;
    if (fn == FN(PTeq0))     return PTC_EQ0;
    if (fn == FN(PTne0))     return PTC_NE0;
    if (fn == FN(PTgt0))     return PTC_GT0;
    if (fn == FN(PTlt0))     return PTC_LT0;
    if (fn == FN(PTge0))     return PTC_GE0;
    if (fn == FN(PTle0))     return PTC_LE0;
    if (fn == FN(PTsqrt))    return PTC_SQRT;
    return PTC_CALL1;                   /* exp, log, sin, cos, ... */
}


/* emit `dst = op(a, b)' unless the same value is already available */
static int
emit(PTCctx *c, int op, int a, int b, int cc, void (*fn)(void), void *data)
{
    int i, dst;

    for (i = c->nvn - 1; i >= 0; i--) {
        const VNent *e = &c->vn[i];
        if (e->op == op && e->a == a && e->b == b && e->c == cc &&
            e->fn == fn && e->data == data)
            return e->reg;
    }

    /* Fold operations on constants by executing them now, with the very
     * same code that would execute them at run time.  Not for the division
     * (it depends on gmin through the fudge factor), and not when the
     * result is HUGE: then the operation is kept, so that the error
     * surfaces at run time exactly as before. */
    if (PTC_CHECKED(op) && op != PTC_DIV && c->isconst[a] &&
        (!(op == PTC_ADD || op == PTC_SUB || op == PTC_MUL ||
           op == PTC_MIN || op == PTC_MAX || op == PTC_CALL2) || c->isconst[b]))
    {
        PTCinsn mini[2];
        double r[3];

        r[0] = c->reg[a];
        r[1] = c->reg[b];
        r[2] = 0.0;
        mini[0].op = op;
        mini[0].dst = 2;
        mini[0].a = 0;
        mini[0].b = 1;
        mini[0].c = 0;
        mini[0].fn = fn;
        mini[0].data = data;
        memset(&mini[1], 0, sizeof(mini[1]));
        mini[1].op = PTC_END;

        if (ptc_exec(mini, r, 0.0) == OK)
            return const_reg(c, r[2]);
    }

    if (c->probe)
        return -1;

    dst = new_reg(c, 0.0, 0);
    add_insn(c, op, dst, a, b, cc, fn, data);
    add_vn(c, op, a, b, cc, fn, data, NULL, NULL, dst);

    return dst;
}


/* generate code for a (sub)tree, return the register holding its value;
 * -1: not available (probe mode) or cannot be compiled (c->fail) */
static int
gen(PTCctx *c, INPparseNode *n)
{
    int ra, rb;

    if (c->fail)
        return -1;

    if (!n) {
        c->fail = 1;
        return -1;
    }

    switch (n->type) {

    case PT_CONSTANT:
        return const_reg(c, n->constant);

    case PT_VAR:
        if (n->valueIndex < 0 || n->valueIndex >= c->numVars) {
            c->fail = 1;
            return -1;
        }
        return n->valueIndex;

    case PT_TIME:
        return emit(c, PTC_TIME, 0, 0, 0, NULL, n->data);

    case PT_TEMPERATURE:
        return emit(c, PTC_TEMP, 0, 0, 0, NULL, n->data);

    case PT_FREQUENCY:
        return emit(c, PTC_FREQ, 0, 0, 0, NULL, n->data);

    case PT_PLUS:
    case PT_MINUS:
    case PT_TIMES:
    case PT_DIVIDE:
    case PT_POWER:
        if (!n->function) {
            c->fail = 1;
            return -1;
        }
        ra = gen(c, n->left);
        if (ra < 0)
            return -1;
        rb = gen(c, n->right);
        if (rb < 0)
            return -1;
        return emit(c, binary_opcode(n->function), ra, rb, 0, n->function, NULL);

    case PT_FUNCTION:
        if (!n->function) {
            c->fail = 1;
            return -1;
        }
        switch (n->funcnum) {

        case PTF_POW:
        case PTF_PWR:
        case PTF_MIN:
        case PTF_MAX:
            if (!n->left) {
                c->fail = 1;
                return -1;
            }
            ra = gen(c, n->left->left);
            if (ra < 0)
                return -1;
            rb = gen(c, n->left->right);
            if (rb < 0)
                return -1;
            return emit(c, binary_opcode(n->function), ra, rb, 0, n->function, NULL);

        default:
            ra = gen(c, n->left);
            if (ra < 0)
                return -1;
            return emit(c, unary_opcode(n->function, n->data), ra, 0, 0,
                        n->function, n->data);
        }

    case PT_TERN: {
        INPparseNode *arg1 = n->left;
        INPparseNode *arg2, *arg3;
        int rc, dst, jz, jmp, mark, i;

        if (!n->right) {
            c->fail = 1;
            return -1;
        }
        arg2 = n->right->left;
        arg3 = n->right->right;

        rc = gen(c, arg1);
        if (rc < 0)
            return -1;

        /* constant condition: only one arm can ever be evaluated */
        if (c->isconst[rc])
            return gen(c, (c->reg[rc] != 0.0) ? arg2 : arg3);

        /* the same ternary, already evaluated on this path ? */
        for (i = c->nvn - 1; i >= 0; i--)
            if (c->vn[i].op == PTC_TERN && c->vn[i].a == rc &&
                tree_equal(c->vn[i].n2, arg2) && tree_equal(c->vn[i].n3, arg3))
                return c->vn[i].reg;

        /* Both arms available without evaluating anything (constants,
         * variables, values computed before on this path): a plain select
         * does not evaluate more than the interpreter would. */
        c->probe++;
        ra = gen(c, arg2);
        rb = (ra >= 0) ? gen(c, arg3) : -1;
        c->probe--;
        if (c->fail)
            return -1;
        if (ra >= 0 && rb >= 0) {
            if (ra == rb)
                return ra;
            return emit(c, PTC_SEL, rc, ra, rb, NULL, NULL);
        }

        if (c->probe)
            return -1;

        /* lazy evaluation: only the selected arm is executed.  Values first
         * computed inside an arm are forgotten when the arm is left. */
        dst = new_reg(c, 0.0, 0);
        jz = add_insn(c, PTC_JZ, 0, rc, 0, 0, NULL, NULL);
        mark = c->nvn;

        ra = gen(c, arg2);
        if (ra < 0)
            return -1;
        add_insn(c, PTC_MOV, dst, ra, 0, 0, NULL, NULL);
        jmp = add_insn(c, PTC_JMP, 0, 0, 0, 0, NULL, NULL);
        c->nvn = mark;

        c->code[jz].b = c->ninsn;
        rb = gen(c, arg3);
        if (rb < 0)
            return -1;
        add_insn(c, PTC_MOV, dst, rb, 0, 0, NULL, NULL);
        c->nvn = mark;

        c->code[jmp].b = c->ninsn;

        add_vn(c, PTC_TERN, rc, 0, 0, NULL, NULL, arg2, arg3, dst);
        return dst;
    }

    default:
        /* PT_COMMA, PT_PLACEHOLDER, unknown: leave it to the interpreter */
        c->fail = 1;
        return -1;
    }
}


PTCprog *
PTCcompile(INPparseTree *pt)
{
    PTCctx c;
    PTCprog *prog;
    int i, res;
    int *dreg = NULL;

    if (!pt || !pt->tree || pt->p.numVars < 0)
        return NULL;

    memset(&c, 0, sizeof(c));
    c.numVars = pt->p.numVars;

    /* registers [0, numVars) hold the variables */
    for (i = 0; i < c.numVars; i++)
        new_reg(&c, 0.0, 0);
    /* there is always a register 0, so that `a' operands of instructions
     * without operands can be read harmlessly */
    if (c.nreg == 0)
        new_reg(&c, 0.0, 0);

    res = gen(&c, pt->tree);

    if (c.numVars > 0) {
        dreg = TMALLOC(int, c.numVars);
        for (i = 0; i < c.numVars && !c.fail; i++)
            dreg[i] = gen(&c, pt->derivs ? pt->derivs[i] : NULL);
    }

    if (c.fail || res < 0) {
        txfree(c.code);
        txfree(c.reg);
        txfree(c.isconst);
        txfree(c.vn);
        txfree(dreg);
        return NULL;
    }

    add_insn(&c, PTC_END, 0, 0, 0, 0, NULL, NULL);

    prog = TMALLOC(PTCprog, 1);
    prog->numVars = c.numVars;
    prog->ninsn = c.ninsn;
    prog->code = c.code;
    prog->nreg = c.nreg;
    prog->reg = c.reg;
    prog->isconst = c.isconst;
    prog->resReg = res;
    prog->derivReg = dreg;

    txfree(c.vn);

    return prog;
}


void
PTCfree(PTCprog *prog)
{
    if (!prog)
        return;
    txfree(prog->code);
    txfree(prog->reg);
    txfree(prog->isconst);
    txfree(prog->derivReg);
    txfree(prog);
}


int
PTCeval(PTCprog *prog, double gmin, double *result, double *vals, double *derivs)
{
    double * const r = prog->reg;
    const int n = prog->numVars;
    const double fudge = gmin * 1.0e-20;
    int i;

    for (i = 0; i < n; i++)
        r[i] = vals[i];

    /* leave the global in the state the interpreter would leave it in */
    PTfudge_factor = fudge;

    if (ptc_exec(prog->code, r, fudge) != OK)
        return PTC_FALLBACK;

    *result = r[prog->resReg];
    for (i = 0; i < n; i++)
        derivs[i] = r[prog->derivReg[i]];

    return OK;
}


int
PTCmode(void)
{
    static int mode = -1;

    if (mode < 0) {
        const char *s = getenv("NGSPICE_PTCOMP");
        if (!s || !*s)
            mode = PTC_MODE_JIT;
        else if (!strcmp(s, "0") || !strcmp(s, "off"))
            mode = PTC_MODE_OFF;
        else if (!strcmp(s, "1") || !strcmp(s, "vm"))
            mode = PTC_MODE_VM;
        else if (!strcmp(s, "2") || !strcmp(s, "check"))
            mode = PTC_MODE_CHECK;
        else
            mode = PTC_MODE_JIT;
    }

    return mode;
}


/* ------------------------------------------------------------------ */
/* listing                                                             */
/* ------------------------------------------------------------------ */

static const char *
opname(int op)
{
    static const char *names[] = {
        "end", "add", "sub", "mul", "div", "min", "max", "neg", "abs", "sgn",
        "ustep", "uramp", "ustep2", "eq0", "ne0", "gt0", "lt0", "ge0", "le0",
        "sqrt", "call1", "call1p", "call2", "time", "temp", "freq", "mov",
        "sel", "jz", "jmp", "tern"
    };
    if (op < 0 || op >= (int) NUMELEMS(names))
        return "?";
    return names[op];
}


static void
print_reg(FILE *fp, const PTCprog *p, int r)
{
    if (r < p->numVars && p->numVars > 0)
        fprintf(fp, "v%d", r);
    else if (p->isconst[r])
        fprintf(fp, "%.17g", p->reg[r]);
    else
        fprintf(fp, "r%d", r);
}


void
PTCdump(FILE *fp, const PTCprog *p)
{
    int i;

    fprintf(fp, "  ptcomp: %d variables, %d registers, %d instructions\n",
            p->numVars, p->nreg, p->ninsn);
    for (i = 0; i < p->ninsn; i++) {
        const PTCinsn *q = &p->code[i];
        fprintf(fp, "   %3d: ", i);
        switch (q->op) {
        case PTC_END:
            fprintf(fp, "end");
            break;
        case PTC_JMP:
            fprintf(fp, "jmp   -> %d", q->b);
            break;
        case PTC_JZ:
            fprintf(fp, "jz    ");
            print_reg(fp, p, q->a);
            fprintf(fp, " -> %d", q->b);
            break;
        case PTC_TIME:
        case PTC_TEMP:
        case PTC_FREQ:
            fprintf(fp, "r%d = %s", q->dst, opname(q->op));
            break;
        case PTC_SEL:
            fprintf(fp, "r%d = sel ", q->dst);
            print_reg(fp, p, q->a);
            fprintf(fp, " ? ");
            print_reg(fp, p, q->b);
            fprintf(fp, " : ");
            print_reg(fp, p, q->c);
            break;
        case PTC_ADD: case PTC_SUB: case PTC_MUL: case PTC_DIV:
        case PTC_MIN: case PTC_MAX: case PTC_CALL2:
            fprintf(fp, "r%d = %s ", q->dst, opname(q->op));
            print_reg(fp, p, q->a);
            fprintf(fp, ", ");
            print_reg(fp, p, q->b);
            break;
        default:
            fprintf(fp, "r%d = %s ", q->dst, opname(q->op));
            print_reg(fp, p, q->a);
            break;
        }
        fprintf(fp, "\n");
    }
    fprintf(fp, "   result: ");
    print_reg(fp, p, p->resReg);
    for (i = 0; i < p->numVars; i++) {
        fprintf(fp, "  d/dv%d: ", i);
        print_reg(fp, p, p->derivReg[i]);
    }
    fprintf(fp, "\n");
}
