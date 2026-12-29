/* rawcmp: compare two ngspice binary rawfiles (real, doubles).
 *   rawcmp a.raw b.raw
 * Compares the binary BODY only (the text header carries a Date: line).
 * Exit 0 = bit-identical bodies and same shape; 1 = differ; 2 = error.
 * On a difference it reports the first differing point and, over the common
 * prefix of identical time grid, the largest absolute difference per variable.
 */
#define _FILE_OFFSET_BITS 64
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef struct { FILE *f; long nvars, npts; long body; char **names; char path[1024]; } Raw;

static int openraw(Raw *r, const char *p) {
    char line[4096];
    snprintf(r->path, sizeof r->path, "%s", p);
    r->f = fopen(p, "rb"); if (!r->f) { perror(p); return -1; }
    r->nvars = r->npts = -1; r->names = NULL;
    while (fgets(line, sizeof line, r->f)) {
        if (!strncmp(line, "No. Variables:", 14)) r->nvars = atol(line + 14);
        else if (!strncmp(line, "No. Points:", 11)) r->npts = atol(line + 11);
        else if (!strncmp(line, "Variables:", 10)) {
            r->names = calloc((size_t)r->nvars, sizeof(char *));
            for (long i = 0; i < r->nvars; i++) {
                char nm[512]; int idx;
                if (!fgets(line, sizeof line, r->f)) return -1;
                if (sscanf(line, "%d %511s", &idx, nm) != 2) return -1;
                r->names[i] = strdup(nm);
            }
        } else if (!strncmp(line, "Binary:", 7)) { r->body = ftell(r->f); return 0; }
    }
    fprintf(stderr, "%s: no Binary: marker\n", p); return -1;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: rawcmp a.raw b.raw\n"); return 2; }
    Raw a, b;
    if (openraw(&a, argv[1]) || openraw(&b, argv[2])) return 2;
    printf("A: %s  vars=%ld points=%ld\nB: %s  vars=%ld points=%ld\n", a.path, a.nvars, a.npts, b.path, b.nvars, b.npts);
    if (a.nvars != b.nvars) { printf("RESULT: DIFFERENT (variable count)\n"); return 1; }
    for (long i = 0; i < a.nvars; i++) if (strcmp(a.names[i], b.names[i])) { printf("RESULT: DIFFERENT (variable %ld: %s vs %s)\n", i, a.names[i], b.names[i]); return 1; }
    long nv = a.nvars, np = a.npts < b.npts ? a.npts : b.npts;
    size_t rec = (size_t)nv * sizeof(double);
    enum { CH = 4096 };
    double *ba = malloc(rec * CH), *bb = malloc(rec * CH), *mx = calloc((size_t)nv, sizeof(double)), *mxa = calloc((size_t)nv, sizeof(double));
    long first = -1, firstvar = -1, samegrid = 0; int gridok = 1;
    for (long p = 0; p < np; p += CH) {
        long n = np - p < CH ? np - p : CH;
        if (fread(ba, rec, (size_t)n, a.f) != (size_t)n || fread(bb, rec, (size_t)n, b.f) != (size_t)n) { fprintf(stderr, "short read\n"); return 2; }
        if (first < 0 && !memcmp(ba, bb, rec * (size_t)n)) { samegrid = p + n; continue; }
        for (long i = 0; i < n; i++) {
            double *ra = ba + i * nv, *rb = bb + i * nv;
            if (first < 0 && memcmp(ra, rb, rec)) {
                first = p + i;
                for (long v = 0; v < nv; v++) if (memcmp(ra + v, rb + v, 8)) { firstvar = v; break; }
                printf("first difference at point %ld (t_A=%.17g t_B=%.17g), variable %ld %s: A=%.17g B=%.17g\n",
                       first, ra[0], rb[0], firstvar, a.names[firstvar], ra[firstvar], rb[firstvar]);
            }
            if (gridok && memcmp(ra, rb, 8)) gridok = 0;      /* time grids diverged */
            if (gridok) {
                samegrid = p + i + 1;
                for (long v = 1; v < nv; v++) {
                    double d = fabs(ra[v] - rb[v]);
                    if (d > mx[v]) mx[v] = d;
                    double m = fabs(ra[v]); if (m > mxa[v]) mxa[v] = m;
                }
            }
        }
    }
    if (first < 0 && a.npts == b.npts) { printf("RESULT: IDENTICAL (%ld points x %ld variables, bit-for-bit)\n", np, nv); return 0; }
    if (first < 0) { printf("RESULT: DIFFERENT (point count; common prefix of %ld points is bit-identical)\n", np); return 1; }
    printf("time grids identical for the first %ld points\n", samegrid);
    printf("largest |A-B| per variable while the time grids agree:\n");
    for (long v = 1; v < nv; v++) if (mx[v] > 0) printf("  %-18s %.3e  (max |A| %.3e)\n", a.names[v], mx[v], mxa[v]);
    printf("RESULT: DIFFERENT\n");
    return 1;
}
