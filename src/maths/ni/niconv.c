/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
**********/

/*
 * NIconvTest(ckt)
 *  perform the convergence test - returns 1 if any of the 
 *  values in the old and new arrays have changed by more 
 *  than absTol + relTol*(max(old,new)), otherwise returns 0
 */

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "ngspice/smpdefs.h"

extern bool ft_ngdebug;


/* The test below needs the type of the node behind every equation, and
 * walking the list of nodes for it on every call costs more than the test
 * itself.  The types are therefore kept in a table, in the order of the
 * list, for as long as nothing has touched a node list (CKTnodeGeneration)
 * and the caller comes back with the same circuit and the same size. */

static struct {
    CKTcircuit *ckt;
    unsigned generation;
    int size;
    int alloc;
    int *type;          /* [1 .. size] */
} nodeTypes;

static const int *
node_types(CKTcircuit *ckt, int size)
{
    CKTnode *node;
    int i;

    if (nodeTypes.ckt == ckt && nodeTypes.generation == CKTnodeGeneration &&
        nodeTypes.size == size)
        return nodeTypes.type;

    if (nodeTypes.alloc < size + 1) {
        nodeTypes.type = TREALLOC(int, nodeTypes.type, size + 1);
        nodeTypes.alloc = size + 1;
    }

    node = ckt->CKTnodes;
    nodeTypes.type[0] = node->type;
    for (i = 1; i <= size; i++) {
        node = node->next;
        nodeTypes.type[i] = node->type;
    }

    nodeTypes.ckt = ckt;
    nodeTypes.generation = CKTnodeGeneration;
    nodeTypes.size = size;

    return nodeTypes.type;
}


int
NIconvTest(CKTcircuit *ckt)
{
    int i; /* generic loop variable */
    int size;  /* size of the matrix */
    const int *type; /* types of the nodes, in the order of the list */
    double old;
    double new;
    double tol;

    size = SMPmatSize(ckt->CKTmatrix);
    type = node_types(ckt, size);
#ifdef STEPDEBUG
    for (i=1;i<=size;i++) {
        new =  ckt->CKTrhs [i] ;
        old =  ckt->CKTrhsOld [i] ;
	printf("chk for convergence:   %s    new: %g    old: %g\n",CKTnodName(ckt,i),new,old);
    }
#endif /* STEPDEBUG */
    for (i=1;i<=size;i++) {
        new =  ckt->CKTrhs [i] ;
        old =  ckt->CKTrhsOld [i] ;
        if (isnan(new)) {
            if (ft_ngdebug)
                fprintf(stderr, "Warning: non-convergence, node %s is nan\n", CKTnodName(ckt, i));
            return 1;
        }
        if(type[i] == SP_VOLTAGE) {
            tol =  ckt->CKTreltol * (MAX(fabs(old),fabs(new))) +
                    ckt->CKTvoltTol;
            if (fabs(new-old) >tol ) {
#ifdef STEPDEBUG
                printf(" non-convergence at node (type=3) %s (fabs(new-old)>tol --> fabs(%g-%g)>%g)\n",CKTnodName(ckt,i),new,old,tol);
		printf("    reltol: %g    voltTol: %g   (tol=reltol*(MAX(fabs(old),fabs(new))) + voltTol)\n",ckt->CKTreltol,ckt->CKTvoltTol);
#endif /* STEPDEBUG */
		ckt->CKTtroubleNode = i;
		ckt->CKTtroubleElt = NULL;
                return(1);
            }
        } else {
            tol =  ckt->CKTreltol * (MAX(fabs(old),fabs(new))) +
                    ckt->CKTabstol;
            if (fabs(new-old) >tol ) {
#ifdef STEPDEBUG
                printf(" non-convergence at node (type=%d) %s (fabs(new-old)>tol --> fabs(%g-%g)>%g)\n",type[i],CKTnodName(ckt,i),new,old,tol);
		printf("    reltol: %g    abstol: %g   (tol=reltol*(MAX(fabs(old),fabs(new))) + abstol)\n",ckt->CKTreltol,ckt->CKTabstol);
#endif /* STEPDEBUG */
		ckt->CKTtroubleNode = i;
		ckt->CKTtroubleElt = NULL;
                return(1);
            }
        }
    }

#ifdef NEWCONV
    i = CKTconvTest(ckt);
    if (i)
	ckt->CKTtroubleNode = 0;
    return(i);
#else /* NEWCONV */
    return(0);
#endif /* NEWCONV */
}
