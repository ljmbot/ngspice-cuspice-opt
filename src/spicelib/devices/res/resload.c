/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
Modified: Apr 2000 - Paolo Nenzi
**********/

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "resdefs.h"
#include "ngspice/sperror.h"
#include <string.h>
#include <stdlib.h>


/* ------------------------------------------------------------------------
 *  THE RECORDS
 *
 *  RESload() is called once per Newton iteration.  What it does per
 *  resistor is tiny, and most of its time used to go into fetching the
 *  instance from memory.  It therefore works on an array with one record
 *  per instance, in the order of the instance list, which holds copies of
 *  all it needs: the conductance, the two node numbers and the four matrix
 *  pointers.  The arithmetic and its order are those of RESloadPlain().
 *
 *  The current of the resistor (REScurrent, only read by the noise
 *  analysis) is left in the record; RESsyncCurrents() carries it over to
 *  the instances before somebody looks at it, and before the records are
 *  given up.
 *
 *  The records are a copy.  They are built again whenever RESgeneration
 *  has moved since: every function which changes what they are made of
 *  says so with RESchanged().
 *
 *  The environment variable NGSPICE_RES_FLAT selects
 *      "0", "off"    RESloadPlain() only, as if this did not exist
 *      "check"       self test: before every load the records are compared
 *                    with the instances, a difference ends the run
 *      (default)     the records
 * ------------------------------------------------------------------------ */

typedef struct RESrec {
    double g;                   /* RESconduct */
    double *pp, *nn, *pn, *np;  /* the matrix pointers */
    int pos, neg;               /* the nodes */
    double current;             /* REScurrent of the last load */
    RESinstance *here;
} RESrec;

typedef struct RESflat {
    struct RESflat *next;
    GENmodel *head;         /* the list of models these records belong to */
    unsigned generation;    /* RESgeneration when they were built */
    int count;
    int pending;            /* the currents have not been carried over */
    RESrec *rec;
} RESflat;

static RESflat *flats;

unsigned RESgeneration = 1;

#define FLAT_OFF    0
#define FLAT_CHECK  1
#define FLAT_ON     2

static int
flat_mode(void)
{
    static int mode = -1;

    if (mode < 0) {
        const char *s = getenv("NGSPICE_RES_FLAT");
        if (!s || !*s)
            mode = FLAT_ON;
        else if (!strcmp(s, "0") || !strcmp(s, "off"))
            mode = FLAT_OFF;
        else if (!strcmp(s, "check"))
            mode = FLAT_CHECK;
        else
            mode = FLAT_ON;
    }
    return mode;
}


/* REScurrent of every instance is what the last load made it */
void
RESsyncCurrents(void)
{
    RESflat *f;

    for (f = flats; f; f = f->next)
        if (f->pending) {
            RESrec *rec = f->rec;
            int i;
            for (i = f->count; i > 0; i--, rec++)
                rec->here->REScurrent = rec->current;
            f->pending = 0;
        }
}


/* something the records are made of is about to change, or has changed */
void
RESchanged(void)
{
    RESsyncCurrents();
    RESgeneration++;
}


/* an instance goes away: give up all records, they point to instances */
int
RESdelete(GENinstance *inst)
{
    NG_IGNORE(inst);

    RESsyncCurrents();

    while (flats) {
        RESflat *f = flats;
        flats = f->next;
        txfree(f->rec);
        txfree(f);
    }
    RESgeneration++;

    return OK;
}


static RESflat *
flat_build(RESflat *f, RESmodel *head)
{
    RESmodel *model;
    RESinstance *here;
    RESrec *rec;
    int count = 0;

    RESsyncCurrents();

    for (model = head; model != NULL; model = RESnextModel(model))
        for (here = RESinstances(model); here != NULL; here = RESnextInstance(here))
            count++;

    if (!f) {
        f = TMALLOC(RESflat, 1);
        f->next = flats;
        flats = f;
        f->head = (GENmodel *) head;
        f->rec = NULL;
    }
    txfree(f->rec);
    f->rec = TMALLOC(RESrec, count + 1);
    f->count = count;
    f->pending = 0;
    f->generation = RESgeneration;

    rec = f->rec;
    for (model = head; model != NULL; model = RESnextModel(model))
        for (here = RESinstances(model); here != NULL; here = RESnextInstance(here)) {
            rec->g = here->RESconduct;
            rec->pp = here->RESposPosPtr;
            rec->nn = here->RESnegNegPtr;
            rec->pn = here->RESposNegPtr;
            rec->np = here->RESnegPosPtr;
            rec->pos = here->RESposNode;
            rec->neg = here->RESnegNode;
            rec->current = here->REScurrent;
            rec->here = here;
            rec++;
        }

    return f;
}


/* self test: the records are still a copy of the instances */
static void
flat_check(const RESflat *f, RESmodel *head)
{
    RESmodel *model;
    RESinstance *here;
    const RESrec *rec = f->rec;
    int count = 0;

    for (model = head; model != NULL; model = RESnextModel(model))
        for (here = RESinstances(model); here != NULL; here = RESnextInstance(here)) {
            if (count >= f->count ||
                rec->here != here ||
                memcmp(&rec->g, &here->RESconduct, sizeof(double)) != 0 ||
                rec->pp != here->RESposPosPtr || rec->nn != here->RESnegNegPtr ||
                rec->pn != here->RESposNegPtr || rec->np != here->RESnegPosPtr ||
                rec->pos != here->RESposNode || rec->neg != here->RESnegNode)
            {
                fprintf(stderr, "\nRES self test: the record of %s is out of date\n",
                        here->RESname);
                controlled_exit(EXIT_FAILURE);
            }
            rec++;
            count++;
        }

    if (count != f->count) {
        fprintf(stderr, "\nRES self test: %d records for %d instances\n",
                f->count, count);
        controlled_exit(EXIT_FAILURE);
    }
}


static int RESloadPlain(GENmodel *inModel, CKTcircuit *ckt);


/* actually load the current resistance value into the sparse matrix
 * previously provided */
int
RESload(GENmodel *inModel, CKTcircuit *ckt)
{
    const double *rhsOld = ckt->CKTrhsOld;
    RESflat *f;
    RESrec *rec;
    int i;

    if (!inModel)
        return(OK);

    if (flat_mode() == FLAT_OFF) {
        /* REScurrent of the instances is the newer one from now on */
        RESsyncCurrents();
        return RESloadPlain(inModel, ckt);
    }

    f = flats;
    if (!f || f->head != inModel)
        for (f = flats; f; f = f->next)
            if (f->head == inModel)
                break;

    if (!f || f->generation != RESgeneration)
        f = flat_build(f, (RESmodel *) inModel);

    if (flat_mode() == FLAT_CHECK)
        flat_check(f, (RESmodel *) inModel);

    f->pending = 1;

    rec = f->rec;
    for (i = f->count; i > 0; i--, rec++) {
        const double g = rec->g;

        rec->current = (rhsOld[rec->pos] - rhsOld[rec->neg]) * g;

        *(rec->pp) += g;
        *(rec->nn) += g;
        *(rec->pn) -= g;
        *(rec->np) -= g;
    }

    return(OK);
}


/* the original loop over the instances */
static int
RESloadPlain(GENmodel *inModel, CKTcircuit *ckt)
{
    RESmodel *model = (RESmodel *)inModel;

    /*  loop through all the resistor models */
    for( ; model != NULL; model = RESnextModel(model)) {
        RESinstance *here;

        /* loop through all the instances of the model */
        for (here = RESinstances(model); here != NULL ;
                here = RESnextInstance(here)) {

            here->REScurrent = (*(ckt->CKTrhsOld+here->RESposNode) -
                                *(ckt->CKTrhsOld+here->RESnegNode)) * here->RESconduct;

            *(here->RESposPosPtr) += here->RESconduct;
            *(here->RESnegNegPtr) += here->RESconduct;
            *(here->RESposNegPtr) -= here->RESconduct;
            *(here->RESnegPosPtr) -= here->RESconduct;
        }
    }
    return(OK);
}


/* actually load the current resistance value into the sparse matrix
 * previously provided */
int
RESacload(GENmodel *inModel, CKTcircuit *ckt)
{
    RESmodel *model = (RESmodel *)inModel;
    double g;

    NG_IGNORE(ckt);

    /*  loop through all the resistor models */
    for( ; model != NULL; model = RESnextModel(model)) {
        RESinstance *here;

        /* loop through all the instances of the model */
        for (here = RESinstances(model); here != NULL ;
             here = RESnextInstance(here)) {

            if (here->RESacresGiven)
                g = here->RESacConduct;
            else
                g = here->RESconduct;

            *(here->RESposPosPtr) += g;
            *(here->RESnegNegPtr) += g;
            *(here->RESposNegPtr) -= g;
            *(here->RESnegPosPtr) -= g;
        }
    }
    return(OK);
}
