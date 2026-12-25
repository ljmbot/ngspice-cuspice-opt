/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1987 Kanwar Jit Singh
**********/

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "asrcdefs.h"
#include "ngspice/sperror.h"
#include "ngspice/suffix.h"
#include <stdint.h>
#include <string.h>
#include <stdlib.h>


int    asrc_nvals = 0;
double *asrc_vals = NULL;
double *asrc_derivs = NULL;

unsigned ASRCgeneration = 1;


/* The expressions of all sources of the circuit are handed to the parse
 * tree compiler in one go, which generates native code for them when it can
 * (ptcjit.c).  Each instance then keeps what is needed to call the code of
 * its expression directly, without going through IFeval().
 */

static void
ASRCnativeSetup(ASRCmodel *model)
{
    ASRCmodel *m;
    ASRCinstance *here;
    IFparseTree **trees;
    int n = 0;

    for (m = model; m; m = ASRCnextModel(m))
        for (here = ASRCinstances(m); here; here = ASRCnextInstance(here))
            n++;

    trees = TMALLOC(IFparseTree *, n + 1);

    n = 0;
    for (m = model; m; m = ASRCnextModel(m))
        for (here = ASRCinstances(m); here; here = ASRCnextInstance(here))
            trees[n++] = here->ASRCtree;

    PTCnativePrepare(trees, n);

    for (m = model; m; m = ASRCnextModel(m))
        for (here = ASRCinstances(m); here; here = ASRCnextInstance(here)) {
            here->ASRCnatState = 1;
            if (!PTCnativeGet(here->ASRCtree, &here->ASRCnat))
                here->ASRCnat.fn = NULL;
        }

    txfree(trees);
}


/* ------------------------------------------------------------------------
 *  THE RECORDS
 *
 *  ASRCload() is called once per Newton iteration, and the sources of a
 *  behavioural model are many and small: walking the instances, their
 *  parse trees, index and pointer arrays costs more than the arithmetic.
 *  ASRCloadRecords() therefore works on one block of memory which holds,
 *  for every instance in the order of the instance list, a record with
 *  all it needs, laid out in the order of use:
 *
 *      ASRCrec         the head
 *      in[n + 1]       the arguments of the last evaluation, then the
 *                      fudge factor of the division (follows gmin)
 *      g[n]            derivative times temperature factor: the stamps
 *      ptrs[np]        where to stamp (a copy of ASRCposPtr)
 *      vars[n]         where the arguments come from (a copy of ASRCvars)
 *      ASRCcold        what an evaluation needs
 *      derivs[n]       the derivatives
 *
 *  Remembering the last evaluation.  In a transient analysis a large part
 *  of a circuit does not move at all from one Newton iteration to the
 *  next: the controlling voltages and currents of a source then come out
 *  of the solver with exactly the same bits as the last time.  The value
 *  and the derivatives of the expression are a function of these arguments
 *  alone (when the compiler says so: PTCnative.pure), hence the same as
 *  the last time too, and so is everything that is stamped into the matrix
 *  and the right hand side.  When all the arguments and the fudge factor
 *  are found again in the record, bit for bit, the expression is not
 *  evaluated and the stamps of the record are used as they are.  Nothing
 *  else changes: the same numbers are added to the same places in the same
 *  order as ASRCloadPlain() does it.
 *
 *  The records are a copy.  They are built again whenever ASRCgeneration
 *  has moved since: every function of this device which changes what they
 *  are made of says so (ASRCchanged() in asrcdefs.h).
 *
 *  The environment variable NGSPICE_ASRC_FLAT selects
 *      "0", "off"    ASRCloadPlain() only, as if this did not exist
 *      "nomemo"      the records, but every expression is evaluated
 *      "check"       self test: every result that is reused is computed
 *                    again and compared, a difference ends the run
 *      (default)     the records, with reuse
 * ------------------------------------------------------------------------ */

typedef struct ASRCrec {
    int n;              /* number of arguments */
    int np;             /* number of matrix pointers */
    int type;           /* ASRC_VOLTAGE or ASRC_CURRENT */
    int valid;          /* the record remembers an evaluation */
    int rhs1, rhs2;     /* branch row, or positive and negative node */
    int size;           /* size of the record in units of sizeof(double) */
    int coldoff;        /* where ASRCcold starts, same unit */
    double r;           /* the right hand side term */
} ASRCrec;

typedef struct ASRCcold {
    ASRCinstance *here;
    PTCnativeFn fn;     /* NULL: IFeval() */
    const double *k;
    const PTCext *x;
    double factor;      /* temperature factor */
    int memo;           /* the result may be reused */
    int pad;
} ASRCcold;

typedef struct ASRCflat {
    struct ASRCflat *next;
    GENmodel *head;         /* the list of models these records belong to */
    unsigned generation;    /* ASRCgeneration when they were built */
    int count;
    int forget;             /* a load went around the records */
    double *buf;
} ASRCflat;

static ASRCflat *flats;

#define FLAT_OFF     0
#define FLAT_NOMEMO  1
#define FLAT_CHECK   2
#define FLAT_ON      3

#define WORDS(bytes)  (((bytes) + sizeof(double) - 1) / sizeof(double))

static int
flat_mode(void)
{
    static int mode = -1;

    if (mode < 0) {
        const char *s = getenv("NGSPICE_ASRC_FLAT");
        if (!s || !*s)
            mode = FLAT_ON;
        else if (!strcmp(s, "0") || !strcmp(s, "off"))
            mode = FLAT_OFF;
        else if (!strcmp(s, "nomemo"))
            mode = FLAT_NOMEMO;
        else if (!strcmp(s, "check"))
            mode = FLAT_CHECK;
        else
            mode = FLAT_ON;
    }
    return mode;
}


void
ASRCflatDestroy(void)
{
    while (flats) {
        ASRCflat *f = flats;
        flats = f->next;
        txfree(f->buf);
        txfree(f);
    }
    ASRCchanged();
}


static ASRCflat *
flat_find(GENmodel *head)
{
    ASRCflat *f;

    for (f = flats; f; f = f->next)
        if (f->head == head)
            return f;
    return NULL;
}


static ASRCflat *
flat_build(ASRCflat *f, ASRCmodel *head)
{
    ASRCmodel *m;
    ASRCinstance *here;
    size_t total = 0;
    double *p;
    int count = 0;

    /* native code for everything, and a fresh look at every instance */
    ASRCnativeSetup(head);

    for (m = head; m; m = ASRCnextModel(m))
        for (here = ASRCinstances(m); here; here = ASRCnextInstance(here)) {
            const size_t n = (size_t) here->ASRCtree->numVars;
            const size_t np = (here->ASRCtype == ASRC_VOLTAGE) ? n + 4 : 2 * n;
            total += WORDS(sizeof(ASRCrec)) + (n + 1) + n + np
                + WORDS(n * sizeof(int)) + WORDS(sizeof(ASRCcold)) + n;
            count++;
        }

    if (!f) {
        f = TMALLOC(ASRCflat, 1);
        f->next = flats;
        flats = f;
        f->head = (GENmodel *) head;
        f->buf = NULL;
    }
    txfree(f->buf);
    f->buf = TMALLOC(double, total + 1);
    f->count = count;
    f->forget = 0;
    f->generation = ASRCgeneration;

    p = f->buf;
    for (m = head; m; m = ASRCnextModel(m))
        for (here = ASRCinstances(m); here; here = ASRCnextInstance(here)) {
            const int n = here->ASRCtree->numVars;
            const int np = (here->ASRCtype == ASRC_VOLTAGE) ? n + 4 : 2 * n;
            ASRCrec *rec = (ASRCrec *) p;
            double *in = p + WORDS(sizeof(ASRCrec));
            double *g = in + n + 1;
            double **ptrs = (double **) (g + n);
            int *vars = (int *) (ptrs + np);
            ASRCcold *cold = (ASRCcold *) ((double *) vars + WORDS((size_t) n * sizeof(int)));
            double *derivs = (double *) cold + WORDS(sizeof(ASRCcold));
            double difference, factor;
            int i;

            rec->n = n;
            rec->np = np;
            rec->type = here->ASRCtype;
            rec->valid = 0;
            if (here->ASRCtype == ASRC_VOLTAGE) {
                rec->rhs1 = here->ASRCbranch;
                rec->rhs2 = 0;
            } else {
                rec->rhs1 = here->ASRCposNode;
                rec->rhs2 = here->ASRCnegNode;
            }
            rec->coldoff = (int) ((double *) cold - p);
            rec->size = (int) ((derivs + n) - p);
            rec->r = 0.0;

            for (i = 0; i <= n; i++)
                in[i] = 0.0;
            for (i = 0; i < n; i++) {
                g[i] = 0.0;
                derivs[i] = 0.0;
                vars[i] = here->ASRCvars[i];
            }
            for (i = 0; i < np; i++)
                ptrs[i] = here->ASRCposPtr[i];

            /* the temperature factor, as ASRCloadPlain() computes it */
            difference = (here->ASRCtemp + here->ASRCdtemp) - 300.15;
            factor = 1.0
                + here->ASRCtc1 * difference
                + here->ASRCtc2 * difference * difference;

            if (here->ASRCreciproctc == 1)
                factor = 1 / factor;

            cold->here = here;
            cold->fn = here->ASRCnat.fn;
            cold->k = here->ASRCnat.k;
            cold->x = here->ASRCnat.x;
            cold->factor = factor;
            cold->memo = (here->ASRCnat.fn && here->ASRCnat.pure &&
                          flat_mode() != FLAT_NOMEMO);
            cold->pad = 0;

            p += rec->size;
        }

    return f;
}


/* a record whose arguments are not the ones of its last evaluation */
static int
flat_eval(ASRCrec *rec, CKTcircuit *ckt, double fudge)
{
    const int n = rec->n;
    double *in = (double *) rec + WORDS(sizeof(ASRCrec));
    double *g = in + n + 1;
    ASRCcold *cold = (ASRCcold *) ((double *) rec + rec->coldoff);
    double *derivs = (double *) cold + WORDS(sizeof(ASRCcold));
    ASRCinstance *here = cold->here;
    const double factor = cold->factor;
    double rhs;
    int native = 1;
    int i;

    rec->valid = 0;

    /* Native code first.  When there is none, or when it backs off
     * (it has not stored anything then), IFeval() does the job and
     * reports errors as it always did. */
    if (!cold->fn ||
        cold->fn(in, cold->k, cold->x, fudge, &rhs, derivs) != 0)
    {
        native = 0;
        if (here->ASRCtree->IFeval(here->ASRCtree, ckt->CKTgmin, &rhs, in, derivs) != OK)
            return(E_BADPARM);
    }

    /* The convergence test */
    here->ASRCprev_value = rhs;

    for (i = 0; i < n; i++) {
        rhs -= (in[i] * derivs[i]);
        g[i] = derivs[i] * factor;
    }
    rec->r = factor * rhs;

    rec->valid = (native && cold->memo);

    return(OK);
}


/* self test: a record that is about to be reused */
static void
flat_check(ASRCrec *rec, double fudge)
{
    const int n = rec->n;
    double *in = (double *) rec + WORDS(sizeof(ASRCrec));
    double *g = in + n + 1;
    ASRCcold *cold = (ASRCcold *) ((double *) rec + rec->coldoff);
    double *derivs = (double *) cold + WORDS(sizeof(ASRCcold));
    const double factor = cold->factor;
    const char *what = NULL;
    double rhs, r;
    int i;

    if (asrc_nvals < n) {
        asrc_nvals = n;
        asrc_vals = TREALLOC(double, asrc_vals, n);
        asrc_derivs = TREALLOC(double, asrc_derivs, n);
    }

    if (cold->fn(in, cold->k, cold->x, fudge, &rhs, asrc_derivs) != 0)
        what = "the outcome";
    else if (memcmp(&rhs, &cold->here->ASRCprev_value, sizeof(double)) != 0)
        what = "the value";
    else if (n && memcmp(asrc_derivs, derivs, (size_t) n * sizeof(double)) != 0)
        what = "a derivative";
    else {
        for (i = 0; i < n; i++) {
            const double gi = asrc_derivs[i] * factor;
            rhs -= (in[i] * asrc_derivs[i]);
            if (memcmp(&gi, &g[i], sizeof(double)) != 0)
                what = "a stamp";
        }
        r = factor * rhs;
        if (memcmp(&r, &rec->r, sizeof(double)) != 0)
            what = "the right hand side";
    }

    if (what) {
        fprintf(stderr, "\nASRC self test: %s differs for %s\n",
                what, cold->here->ASRCname);
        controlled_exit(EXIT_FAILURE);
    }
}


static int
ASRCloadRecords(ASRCflat *f, CKTcircuit *ckt)
{
    const double * const rhsOld = ckt->CKTrhsOld;
    double * const rhsNew = ckt->CKTrhs;
    const int check = (flat_mode() == FLAT_CHECK);

    /* the fudge factor of PTdivide(), as IFeval() computes it from gmin */
    const double fudge = ckt->CKTgmin * 1.0e-20;

    double *p = f->buf;
    uint64_t fudgeBits;
    int count;

    memcpy(&fudgeBits, &fudge, sizeof(fudgeBits));

    for (count = f->count; count > 0; count--) {

        ASRCrec * const rec = (ASRCrec *) p;
        const int n = rec->n;
        double * const in = p + WORDS(sizeof(ASRCrec));
        const double * const g = in + n + 1;
        double ** const ptrs = (double **) (g + n);
        const int * const vars = (const int *) (ptrs + rec->np);
        uint64_t differ, was;
        double r;
        int i;

        p += rec->size;

        /*
         * Fill the vector of values from the previous solution, and see
         * whether it is the one of the last evaluation
         */
        memcpy(&was, &in[n], sizeof(was));
        differ = was ^ fudgeBits;
        in[n] = fudge;

        for (i = 0; i < n; i++) {
            const double v = rhsOld[vars[i]];
            uint64_t now;
            memcpy(&now, &v, sizeof(now));
            memcpy(&was, &in[i], sizeof(was));
            differ |= now ^ was;
            in[i] = v;
        }

        if (differ != 0 || !rec->valid) {
            const int error = flat_eval(rec, ckt, fudge);
            if (error)
                return(error);
        } else if (check) {
            flat_check(rec, fudge);
        }

        r = rec->r;

        if (rec->type == ASRC_VOLTAGE) {

            *(ptrs[0]) += 1.0;
            *(ptrs[1]) -= 1.0;
            *(ptrs[2]) -= 1.0;
            *(ptrs[3]) += 1.0;

            for (i = 0; i < n; i++)
                *(ptrs[4 + i]) -= g[i];

            rhsNew[rec->rhs1] += r;

        } else {

            for (i = 0; i < n; i++) {
                *(ptrs[2 * i]) += g[i];
                *(ptrs[2 * i + 1]) -= g[i];
            }

            rhsNew[rec->rhs1] -= r;
            rhsNew[rec->rhs2] += r;
        }
    }

    return(OK);
}


static int ASRCloadPlain(GENmodel *inModel, CKTcircuit *ckt);


/* actually load the current voltage value into the
 * sparse matrix previously provided
 */

int
ASRCload(GENmodel *inModel, CKTcircuit *ckt)
{
    ASRCflat *f;

    if (!inModel)
        return(OK);

    f = flats;
    if (!f || f->head != inModel)
        f = flat_find(inModel);

    /* The records do not cover the storage for the small signal analysis;
     * what they remember is not worth anything after a load that went
     * around them (ASRCprev_value is not theirs any more). */
    if (flat_mode() == FLAT_OFF || (ckt->CKTmode & MODEINITSMSIG)) {
        if (f)
            f->forget = 1;
        return ASRCloadPlain(inModel, ckt);
    }

    if (!f || f->generation != ASRCgeneration)
        f = flat_build(f, (ASRCmodel *) inModel);

    if (f->forget) {
        double *p = f->buf;
        int count;
        for (count = f->count; count > 0; count--) {
            ASRCrec *rec = (ASRCrec *) p;
            rec->valid = 0;
            p += rec->size;
        }
        f->forget = 0;
    }

    return ASRCloadRecords(f, ckt);
}


static int
ASRCloadPlain(GENmodel *inModel, CKTcircuit *ckt)
{
    ASRCmodel *model = (ASRCmodel*) inModel;
    ASRCinstance *here;
    int i, j;
    double rhs;
    double difference;
    double factor;

    /* the fudge factor of PTdivide(), as IFeval() computes it from gmin */
    const double fudge = ckt->CKTgmin * 1.0e-20;

    for (; model; model = ASRCnextModel(model)) {
        for (here = ASRCinstances(model); here; here=ASRCnextInstance(here)) {

            if (here->ASRCnatState == 0)
                ASRCnativeSetup((ASRCmodel *) inModel);

            difference = (here->ASRCtemp + here->ASRCdtemp) - 300.15;
            factor = 1.0
                + here->ASRCtc1 * difference
                + here->ASRCtc2 * difference * difference;

            if (here->ASRCreciproctc == 1)
                factor = 1 / factor;

            /*
             * Get the function and its derivatives evaluated
             */
            i = here->ASRCtree->numVars;
            if (asrc_nvals < i) {
                asrc_nvals = i;
                asrc_vals = TREALLOC(double, asrc_vals, i);
                asrc_derivs = TREALLOC(double, asrc_derivs, i);
            }

            j = 0;

            /*
             * Fill the vector of values from the previous solution
             */
            for (i = 0; i < here->ASRCtree->numVars; i++)
                asrc_vals[i] = ckt->CKTrhsOld[here->ASRCvars[i]];

            /* Native code first.  When there is none, or when it backs off
             * (it has not stored anything then), IFeval() does the job and
             * reports errors as it always did. */
            if (!here->ASRCnat.fn ||
                here->ASRCnat.fn(asrc_vals, here->ASRCnat.k, here->ASRCnat.x,
                                 fudge, &rhs, asrc_derivs) != 0)
            {
                if (here->ASRCtree->IFeval(here->ASRCtree, ckt->CKTgmin, &rhs, asrc_vals, asrc_derivs) != OK)
                    return(E_BADPARM);
            }

            /* The convergence test */
            here->ASRCprev_value = rhs;

            /* The ac load precomputation and storage */
            if (ckt->CKTmode & MODEINITSMSIG)
                for (i = 0; i < here->ASRCtree->numVars; i++)
                    here->ASRCacValues[i] = asrc_derivs[i];

            if (here->ASRCtype == ASRC_VOLTAGE) {

                *(here->ASRCposPtr[j++]) += 1.0;
                *(here->ASRCposPtr[j++]) -= 1.0;
                *(here->ASRCposPtr[j++]) -= 1.0;
                *(here->ASRCposPtr[j++]) += 1.0;

                for (i = 0; i < here->ASRCtree->numVars; i++) {
                    rhs -= (asrc_vals[i] * asrc_derivs[i]);

                    *(here->ASRCposPtr[j++]) -= asrc_derivs[i] * factor;
                }

                ckt->CKTrhs[here->ASRCbranch] += factor * rhs;

            } else {

                for (i = 0; i < here->ASRCtree->numVars; i++) {
                    rhs -= (asrc_vals[i] * asrc_derivs[i]);

                    *(here->ASRCposPtr[j++]) += asrc_derivs[i] * factor;
                    *(here->ASRCposPtr[j++]) -= asrc_derivs[i] * factor;
                }

                ckt->CKTrhs[here->ASRCposNode] -= factor * rhs;
                ckt->CKTrhs[here->ASRCnegNode] += factor * rhs;
            }

            /* Store the rhs for small signal analysis */
            if (ckt->CKTmode & MODEINITSMSIG)
                here->ASRCacValues[here->ASRCtree->numVars] = factor * rhs;
        }
    }

    return(OK);
}
