/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
**********/

#include "ngspice/ngspice.h"
#include <stdio.h>
#include "ngspice/ifsim.h"
#include "ngspice/inpmacs.h"
#include "ngspice/fteext.h"
#include "ngspice/iferrmsg.h"
#include "ngspice/inpptree.h"
#include "ngspice/ptcomp.h"
#include "inpxx.h"
#include "ngspice/cktdefs.h"

/* Uncomment to allow tracing */
/*#define TRACE*/


extern double PTfudge_factor;

static int PTeval(INPparseNode * tree, double gmin, double *res,
		  double *vals);

static int IFevalInterp(IFparseTree * tree, double gmin, double *result,
                        double *vals, double *derivs);

static int IFevalCheck(INPparseTree * myTree, double gmin, double *result,
                       double *vals, double *derivs);


/* Evaluate the parse tree and its derivatives.
 *
 * The trees are compiled on first use (ptcomp.c) and the compiled program is
 * run instead of the tree walking interpreter.  The program delivers bit for
 * bit the interpreter's results.  Whenever it meets a condition which the
 * interpreter reports as an error it backs off without touching the outputs,
 * and the interpreter is run to produce the original messages and return
 * codes.
 */

int
IFeval(IFparseTree * tree, double gmin, double *result, double *vals,
       double *derivs)
{
    INPparseTree *myTree = (INPparseTree *) tree;

    if (myTree->progState == 0)
        PTCprepare(myTree);     /* first evaluation */

    if (myTree->progState > 0) {
        if (PTCmode() == PTC_MODE_CHECK)
            return IFevalCheck(myTree, gmin, result, vals, derivs);
        if (PTCeval(myTree->prog, gmin, result, vals, derivs) == OK)
            return (OK);
    }

    return IFevalInterp(tree, gmin, result, vals, derivs);
}


/* self test (NGSPICE_PTCOMP=check): run the compiled program -- on the
 * virtual machine and, when there is some, as native code -- and the
 * interpreter side by side and insist on bitwise identical results */

static unsigned long nchecked = 0, nfallback = 0, nnative = 0;

static void
IFevalCheckReport(void)
{
    fprintf(stderr, "\nptcomp self test: %lu evaluations identical (%lu of them also as native code), %lu error fallbacks\n",
            nchecked, nnative, nfallback);
}

static int
IFevalCheck(INPparseTree * myTree, double gmin, double *result, double *vals,
            double *derivs)
{
    static int registered = 0;
    const double mark = -12345.678;
    int n = myTree->p.numVars;
    double cres = 0.0, nres = mark;
    double *cderivs = TMALLOC(double, n + 1);
    double *nderivs = TMALLOC(double, n + 1);
    double *cvals = TMALLOC(double, n + 1);
    int i, cerr, nerr = OK, err, bad = 0;
    const int native = PTChasNative(myTree->prog);

    for (i = 0; i < n; i++) {
        cvals[i] = vals[i];
        nderivs[i] = mark;
    }

    cerr = PTCevalVM(myTree->prog, gmin, &cres, cvals, cderivs);

    if (native) {
        nerr = PTCevalNative(myTree->prog, gmin, &nres, cvals, nderivs);
        nnative++;
    }

    err = IFevalInterp(&myTree->p, gmin, result, vals, derivs);

    if (cerr == OK) {
        if (err != OK)
            bad = 1;
        else if (memcmp(&cres, result, sizeof(double)) != 0)
            bad = 1;
        else
            for (i = 0; i < n; i++)
                if (memcmp(&cderivs[i], &derivs[i], sizeof(double)) != 0)
                    bad = 1;
        nchecked++;
    } else {
        /* the compiled program backed off: the interpreter must have
         * reported an error (the program never evaluates anything the
         * interpreter does not) */
        if (err == OK)
            bad = 1;
        nfallback++;
    }

    if (native && !bad) {
        if (nerr != cerr) {
            bad = 2;
        } else if (nerr == OK) {
            if (memcmp(&nres, result, sizeof(double)) != 0)
                bad = 2;
            for (i = 0; i < n; i++)
                if (memcmp(&nderivs[i], &derivs[i], sizeof(double)) != 0)
                    bad = 2;
        } else {
            /* backed off: nothing may have been stored */
            if (memcmp(&nres, &mark, sizeof(double)) != 0)
                bad = 2;
            for (i = 0; i < n; i++)
                if (memcmp(&nderivs[i], &mark, sizeof(double)) != 0)
                    bad = 2;
        }
    }

    if (bad) {
        fprintf(stderr, "\nptcomp self test FAILED (%s; virtual machine rc %d, native code rc %d, interpreter rc %d)\n",
                bad == 2 ? "native code" : "virtual machine", cerr, native ? nerr : 0, err);
        INPptPrint("tree = ", &myTree->p);
        PTCdump(stderr, myTree->prog);
        for (i = 0; i < n; i++)
            fprintf(stderr, "  var%d = %.17g\n", i, vals[i]);
        fprintf(stderr, "  value: virtual machine %.17g native code %.17g interpreter %.17g\n",
                cres, nres, *result);
        for (i = 0; i < n; i++)
            fprintf(stderr, "  d/dvar%d: virtual machine %.17g native code %.17g interpreter %.17g\n",
                    i, cderivs[i], nderivs[i], derivs[i]);
        controlled_exit(EXIT_BAD);
    }

    if (!registered) {
        registered = 1;
        atexit(IFevalCheckReport);
    }

    txfree(cderivs);
    txfree(nderivs);
    txfree(cvals);

    return err;
}


/* the original tree walking interpreter */

static int
IFevalInterp(IFparseTree * tree, double gmin, double *result, double *vals,
             double *derivs)
{
    int i, err;
    INPparseTree *myTree = (INPparseTree *) tree;

#ifdef TRACE
    INPptPrint("calling PTeval, tree = ", tree);
    printf("values:");
    for (i = 0; i < myTree->p.numVars; i++)
	printf("\tvar%d = %lg\n", i, vals[i]);
#endif

    if ((err = PTeval(myTree->tree, gmin, result, vals)) != OK) {
        if (ft_ngdebug) {
            INPptPrint("calling PTeval, tree = ", tree);
            printf("values:");
            for (i = 0; i < myTree->p.numVars; i++)
	        printf("\tvar%d = %lg\n", i, vals[i]);
        }
        if (ft_stricterror)
            controlled_exit(EXIT_BAD);
        return err;
    }

    for (i = 0; i < myTree->p.numVars; i++)
        if ((err = PTeval(myTree->derivs[i], gmin, &derivs[i], vals)) != OK) {
            if (ft_ngdebug) {
                INPptPrint("calling PTeval, tree = ", tree);
                printf("results: function = %lg\n", *result);
                for (i = 0; i < myTree->p.numVars; i++)
	                printf("\td / d var%d = %lg\n", i, derivs[i]);
            }
            if (ft_stricterror)
                controlled_exit(EXIT_BAD);
            return err;
        }

#ifdef TRACE
    printf("results: function = %lg\n", *result);
    for (i = 0; i < myTree->p.numVars; i++)
	printf("\td / d var%d = %lg\n", i, derivs[i]);
#endif

    return (OK);
}

static int
PTeval(INPparseNode * tree, double gmin, double *res, double *vals)
{
    double r1, r2;
    int err;

    PTfudge_factor = gmin * 1.0e-20; /* defaults to 1e-32, should be small enough */
    switch (tree->type) {
    case PT_CONSTANT:
	*res = tree->constant;
	break;

    case PT_VAR:
	*res = vals[tree->valueIndex];
	break;

    case PT_FUNCTION:
        switch(tree->funcnum) {
       
        case PTF_POW:
        case PTF_PWR:
        case PTF_MIN:
        case PTF_MAX:
            err = PTeval(tree->left->left, gmin, &r1, vals);
            if (err != OK)
                return (err);
            err = PTeval(tree->left->right, gmin, &r2, vals);
            if (err != OK)
                return (err);
            *res = PTbinary(tree -> function) (r1, r2);
            if (*res == HUGE) {
                fprintf(stderr, "Error: %g, %g out of range for %s\n",
                r1, r2, tree->funcname);
                return (E_PARMVAL);
            }
        break;
        /* fcns with single argument */
        default:
            err = PTeval(tree->left, gmin, &r1, vals);
            if (err != OK)
                return (err);
            if(tree->data == NULL)
                *res = PTunary(tree -> function) (r1);
            else
                *res = PTunary_with_private(tree -> function) (r1, tree->data);
            if (*res == HUGE) {
                fprintf(stderr, "Error: %g out of range for %s\n",
                r1, tree->funcname);
                return (E_PARMVAL);
            }
        break;
        }
	break;

    case PT_TERN:
      {
        INPparseNode *arg1 = tree->left;
        INPparseNode *arg2 = tree->right->left;
        INPparseNode *arg3 = tree->right->right;

        err = PTeval(arg1, gmin, &r1, vals);
        if (err != OK)
          return (err);

        /*FIXME > 0.0, >= 0.5, != 0.0 or what ? */
        err = PTeval((r1 != 0.0) ? arg2 : arg3, gmin, &r2, vals);
        if (err != OK)
           return (err);

        *res = r2;
        break;
      }

    case PT_PLUS:
    case PT_MINUS:
    case PT_TIMES:
    case PT_DIVIDE:
    case PT_POWER:
	err = PTeval(tree->left, gmin, &r1, vals);
	if (err != OK)
	    return (err);
	err = PTeval(tree->right, gmin, &r2, vals);
	if (err != OK)
	    return (err);
	*res = PTbinary(tree -> function) (r1, r2);
	if (*res == HUGE) {
	    fprintf(stderr, "Error: %g, %g out of range for %s\n",
		    r1, r2, tree->funcname);
	    return (E_PARMVAL);
	}
	break;

    case PT_TIME:
        *res = ((CKTcircuit*) tree->data) -> CKTtime;
	break;

    case PT_TEMPERATURE:
        *res = ((CKTcircuit*) tree->data) -> CKTtemp - CONSTCtoK;
	break;
	
    case PT_FREQUENCY:
        *res = (((CKTcircuit*) tree->data) -> CKTomega)/2./M_PI;
	break;
	
    default:
	fprintf(stderr, "Internal Error: bad node type %d\n", tree->type);
	return (E_PANIC);
    }

    return (OK);
}
