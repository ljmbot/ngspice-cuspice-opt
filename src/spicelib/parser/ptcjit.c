/**********
 * ptcjit.c -- native code for compiled parse trees
 *
 * ptcomp.c translates the parse trees of a B source into a straight-line
 * program for a small virtual machine.  The virtual machine still spends
 * most of its time on instruction dispatch.  Here the programs are
 * translated once more, into C, compiled by the C compiler of the system
 * into a shared object and loaded into the running process:
 *
 *   - every program becomes a function
 *
 *        int f(const double *v, const double *k, const ptc_ext *x,
 *              double fudge, double *res, double *der)
 *
 *     v[]   the values of the variables,
 *     k[]   the register file of the program; only the constants are read,
 *           the code does not depend on their values,
 *     x[]   the externals of the program: the addresses of the PTxxx()
 *           functions which are not expanded inline, their private data,
 *           the addresses of the circuit variables time, temp and omega,
 *     res, der   outputs: value and derivatives.
 *
 *     Programs which only differ in constants and externals share a
 *     function, and nothing in the generated source depends on addresses or
 *     structure layouts.  The shared object is therefore kept in a cache
 *     directory (~/.cache/ngspice/ptcomp or $NGSPICE_PTCOMP_CACHE), named
 *     after a hash of its source; the complete source is stored next to it
 *     and compared before the object is used.  A circuit is compiled once,
 *     also when its parameters change from run to run.
 *
 *   - all trees of a circuit are handed over at once (PTCnativePrepare,
 *     called by the B source load function), so there is at most one run of
 *     the compiler per circuit.
 *
 * Exactness.  The generated statements are the C expressions of the virtual
 * machine, in the same order, with the same tests against HUGE and the same
 * calls of the same PTxxx() functions.  The code is compiled without any
 * option that licenses value changing transformations, and with
 * -ffp-contract=off.  As a guard against a broken compiler or a damaged
 * cache every program is run on a set of test vectors after loading, and
 * the native code is only used when it reproduces the results of the
 * virtual machine bit for bit.  NGSPICE_PTCOMP=check compares interpreter,
 * virtual machine and native code on every evaluation of a simulation.
 *
 * Whenever anything goes wrong (no compiler, no writable directory, ...)
 * the programs simply continue to run on the virtual machine.
 *
 * Environment:
 *   NGSPICE_PTCOMP        off | vm | check | jit (default), see ptcomp.h
 *   NGSPICE_PTCOMP_CC     the compiler to run (default: cc)
 *   NGSPICE_PTCOMP_CACHE  the cache directory
 *   NGSPICE_PTCOMP_INFO   report what has been done on stderr
 **********/

#include "ngspice/ngspice.h"
#include <stdio.h>
#include <string.h>
#include <stdarg.h>
#include "ngspice/ifsim.h"
#include "ngspice/iferrmsg.h"
#include "ngspice/inpdefs.h"
#include "ngspice/inpptree.h"
#include "ngspice/ptcomp.h"
#include "ngspice/cktdefs.h"
#include "ngspice/hottimer.h"
#include "inpxx.h"
#include "ptcpriv.h"

#if defined(__unix__) && defined(HAVE_DLFCN_H) && defined(HAVE_UNISTD_H) && \
    defined(HAVE_SYS_WAIT_H) && defined(HAVE_SYS_STAT_H) && \
    (defined(__x86_64__) || defined(__aarch64__)) && !defined(PTC_NO_NATIVE)
#define PTC_HAVE_NATIVE 1
#endif


#ifdef PTC_HAVE_NATIVE

#include <dlfcn.h>
#include <unistd.h>
#include <fcntl.h>
#include <errno.h>
#include <signal.h>
#include <spawn.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <sys/wait.h>

extern char **environ;

#define PTC_NATIVE_FORMAT  1

/* the options are part of the hashed text, see make_source() */
#define PTC_CC_OPTIONS  "-O2", "-fPIC", "-shared", "-ffp-contract=off"
#define PTC_CC_OPTIONS_TEXT  "-O2 -fPIC -shared -ffp-contract=off"


/* ------------------------------------------------------------------ */
/* a string buffer                                                     */
/* ------------------------------------------------------------------ */

typedef struct SB {
    char *s;
    size_t n, a;
} SB;


static void
sb_reserve(SB *b, size_t more)
{
    if (b->n + more + 1 > b->a) {
        size_t a = b->a ? b->a : 1024;
        while (b->n + more + 1 > a)
            a *= 2;
        b->s = TREALLOC(char, b->s, a);
        b->a = a;
    }
}


static void
sb_printf(SB *b, const char *fmt, ...)
{
    va_list ap;
    int len;

    sb_reserve(b, 256);

    va_start(ap, fmt);
    len = vsnprintf(b->s + b->n, b->a - b->n, fmt, ap);
    va_end(ap);

    if (len < 0)
        return;

    if ((size_t) len >= b->a - b->n) {
        sb_reserve(b, (size_t) len + 1);
        va_start(ap, fmt);
        len = vsnprintf(b->s + b->n, b->a - b->n, fmt, ap);
        va_end(ap);
        if (len < 0)
            return;
    }

    b->n += (size_t) len;
}


static void
sb_free(SB *b)
{
    txfree(b->s);
    b->s = NULL;
    b->n = b->a = 0;
}


/* ------------------------------------------------------------------ */
/* program -> C                                                        */
/* ------------------------------------------------------------------ */

/* the text of an operand */
static void
opnd(SB *b, const PTCprog *p, int r)
{
    if (r < p->numVars)
        sb_printf(b, "v[%d]", r);
    else if (p->isconst[r])
        sb_printf(b, "k[%d]", r);
    else
        sb_printf(b, "t%d", r);
}


/* `if (tN == HV) return FB;' -- the test the interpreter applies to the
 * results of operators and functions */
static void
check(SB *b, int dst)
{
    sb_printf(b, " if (t%d == HV) return FB;", dst);
}


/* Emit the body of the function of a program, `{' to `}'.
 *
 * Every statement is the C expression which the virtual machine
 * (PTCexec() in ptcomp.c) executes for the instruction.  The test against
 * HUGE is left out where the result is one of a few constants or bounded by
 * one: the comparisons, sgn, ustep and ustep2. */
static void
gen_body(SB *b, const PTCprog *p)
{
    const int n = p->ninsn;
    char *target = TMALLOC(char, n + 1);
    char *declared = TMALLOC(char, p->nreg + 1);
    int i, xi = 0;

    for (i = 0; i < n; i++) {
        const PTCinsn *q = &p->code[i];
        if ((q->op == PTC_JZ || q->op == PTC_JMP) && q->b >= 0 && q->b <= n)
            target[q->b] = 1;
    }

    sb_printf(b, "{\n");

    for (i = 0; i < n; i++) {
        const PTCinsn *q = &p->code[i];
        if (q->op == PTC_END || q->op == PTC_JZ || q->op == PTC_JMP)
            continue;
        if (!declared[q->dst]) {
            declared[q->dst] = 1;
            sb_printf(b, "  double t%d;\n", q->dst);
        }
    }

    for (i = 0; i < n; i++) {

        const PTCinsn *q = &p->code[i];
        const int d = q->dst;
        const int x = PTC_NEEDS_EXT(q->op) ? xi++ : -1;

        if (target[i])
            sb_printf(b, " L%d: ;\n", i);

        if (q->op == PTC_END)
            break;

        sb_printf(b, "  ");

        switch (q->op) {

        case PTC_ADD:
            sb_printf(b, "t%d = ", d); opnd(b, p, q->a);
            sb_printf(b, " + "); opnd(b, p, q->b); sb_printf(b, ";");
            check(b, d);
            break;

        case PTC_SUB:
            sb_printf(b, "t%d = ", d); opnd(b, p, q->a);
            sb_printf(b, " - "); opnd(b, p, q->b); sb_printf(b, ";");
            check(b, d);
            break;

        case PTC_MUL:
            sb_printf(b, "t%d = ", d); opnd(b, p, q->a);
            sb_printf(b, " * "); opnd(b, p, q->b); sb_printf(b, ";");
            check(b, d);
            break;

        case PTC_DIV:
            sb_printf(b, "{ double d = "); opnd(b, p, q->b);
            sb_printf(b, "; if (d >= 0.0) d += fudge; else d -= fudge;"
                         " if (d == 0.0) return FB; t%d = ", d);
            opnd(b, p, q->a);
            sb_printf(b, " / d; }");
            check(b, d);
            break;

        case PTC_MIN:
            sb_printf(b, "t%d = ", d); opnd(b, p, q->a);
            sb_printf(b, " > "); opnd(b, p, q->b);
            sb_printf(b, " ? "); opnd(b, p, q->b);
            sb_printf(b, " : "); opnd(b, p, q->a); sb_printf(b, ";");
            check(b, d);
            break;

        case PTC_MAX:
            sb_printf(b, "t%d = ", d); opnd(b, p, q->a);
            sb_printf(b, " > "); opnd(b, p, q->b);
            sb_printf(b, " ? "); opnd(b, p, q->a);
            sb_printf(b, " : "); opnd(b, p, q->b); sb_printf(b, ";");
            check(b, d);
            break;

        case PTC_NEG:
            sb_printf(b, "t%d = - ", d); opnd(b, p, q->a); sb_printf(b, ";");
            check(b, d);
            break;

        case PTC_ABS:
            sb_printf(b, "t%d = fabs(", d); opnd(b, p, q->a); sb_printf(b, ");");
            check(b, d);
            break;

        case PTC_SGN:
            sb_printf(b, "t%d = ", d); opnd(b, p, q->a);
            sb_printf(b, " > 0.0 ? 1.0 : "); opnd(b, p, q->a);
            sb_printf(b, " < 0.0 ? -1.0 : 0.0;");
            break;

        case PTC_USTEP:
            sb_printf(b, "if ("); opnd(b, p, q->a);
            sb_printf(b, " < 0.0) t%d = 0.0; else if (", d); opnd(b, p, q->a);
            sb_printf(b, " > 0.0) t%d = 1.0; else t%d = 0.5;", d, d);
            break;

        case PTC_URAMP:
            sb_printf(b, "if ("); opnd(b, p, q->a);
            sb_printf(b, " < 0.0) t%d = 0.0; else t%d = ", d, d);
            opnd(b, p, q->a); sb_printf(b, ";");
            check(b, d);
            break;

        case PTC_USTEP2:
            sb_printf(b, "if ("); opnd(b, p, q->a);
            sb_printf(b, " <= 0.0) t%d = 0.0; else if (", d); opnd(b, p, q->a);
            sb_printf(b, " <= 1.0) t%d = ", d); opnd(b, p, q->a);
            sb_printf(b, "; else t%d = 1.0;", d);
            break;

        case PTC_EQ0:
        case PTC_NE0:
        case PTC_GT0:
        case PTC_LT0:
        case PTC_GE0:
        case PTC_LE0:
            sb_printf(b, "t%d = (", d); opnd(b, p, q->a);
            sb_printf(b, " %s 0.0) ? 1.0 : 0.0;",
                      q->op == PTC_EQ0 ? "==" :
                      q->op == PTC_NE0 ? "!=" :
                      q->op == PTC_GT0 ? ">"  :
                      q->op == PTC_LT0 ? "<"  :
                      q->op == PTC_GE0 ? ">=" : "<=");
            break;

        case PTC_SQRT:
            sb_printf(b, "if ("); opnd(b, p, q->a);
            sb_printf(b, " < 0.0) return FB; t%d = sqrt(", d);
            opnd(b, p, q->a); sb_printf(b, ");");
            check(b, d);
            break;

        case PTC_CALL1:
            sb_printf(b, "t%d = ((double (*)(double)) x[%d].fn)(", d, x);
            opnd(b, p, q->a); sb_printf(b, ");");
            check(b, d);
            break;

        case PTC_CALL1P:
            sb_printf(b, "t%d = ((double (*)(double, void *)) x[%d].fn)(", d, x);
            opnd(b, p, q->a); sb_printf(b, ", x[%d].data);", x);
            check(b, d);
            break;

        case PTC_CALL2:
            sb_printf(b, "t%d = ((double (*)(double, double)) x[%d].fn)(", d, x);
            opnd(b, p, q->a); sb_printf(b, ", "); opnd(b, p, q->b);
            sb_printf(b, ");");
            check(b, d);
            break;

        case PTC_TIME:                  /* ckt->CKTtime */
            sb_printf(b, "t%d = *(const double *) x[%d].data;", d, x);
            break;

        case PTC_TEMP:                  /* ckt->CKTtemp - CONSTCtoK */
            sb_printf(b, "t%d = *(const double *) x[%d].data - %a;", d, x,
                      (double) CONSTCtoK);
            break;

        case PTC_FREQ:                  /* ckt->CKTomega / 2. / M_PI */
            sb_printf(b, "t%d = (*(const double *) x[%d].data) / 2. / %a;", d, x,
                      (double) M_PI);
            break;

        case PTC_MOV:
            sb_printf(b, "t%d = ", d); opnd(b, p, q->a); sb_printf(b, ";");
            break;

        case PTC_SEL:
            sb_printf(b, "t%d = (", d); opnd(b, p, q->a);
            sb_printf(b, " != 0.0) ? "); opnd(b, p, q->b);
            sb_printf(b, " : "); opnd(b, p, q->c); sb_printf(b, ";");
            break;

        case PTC_JZ:
            sb_printf(b, "if ("); opnd(b, p, q->a);
            sb_printf(b, " == 0.0) goto L%d;", q->b);
            break;

        case PTC_JMP:
            sb_printf(b, "goto L%d;", q->b);
            break;

        default:
            /* cannot happen; make the compiler reject the source */
            sb_printf(b, "#error unknown instruction %d", q->op);
            break;
        }

        sb_printf(b, "\n");
    }

    /* the outputs: fetch everything before the first store, the caller's
     * arrays may overlap */
    sb_printf(b, "  {\n    const double o = "); opnd(b, p, p->resReg);
    sb_printf(b, ";\n");
    for (i = 0; i < p->numVars; i++) {
        sb_printf(b, "    const double d%d = ", i); opnd(b, p, p->derivReg[i]);
        sb_printf(b, ";\n");
    }
    sb_printf(b, "    *res = o;\n");
    for (i = 0; i < p->numVars; i++)
        sb_printf(b, "    der[%d] = d%d;\n", i, i);
    sb_printf(b, "  }\n  return 0;\n}\n");

    txfree(target);
    txfree(declared);
}


/* Does the program compute a function of its variables (and of the fudge
 * factor of the division) alone?  Time, temperature and frequency are read
 * from the circuit behind the back of the caller; of the functions with
 * private data only the table lookups are known to be free of state. */
static int
is_pure(const PTCprog *p)
{
    int i;

    for (i = 0; i < p->ninsn; i++) {
        const PTCinsn *q = &p->code[i];
        switch (q->op) {
        case PTC_TIME:
        case PTC_TEMP:
        case PTC_FREQ:
            return 0;
        case PTC_CALL1P:
            if (q->fn != (void (*)(void)) PTpwl &&
                q->fn != (void (*)(void)) PTpwl_derivative)
                return 0;
            break;
        default:
            break;
        }
    }
    return 1;
}


/* the table of externals of a program; the entries are numbered in the
 * order of the instructions, like gen_body() does */
static PTCext *
build_ext(const PTCprog *p)
{
    int i, nx = 0;
    PTCext *ext;

    for (i = 0; i < p->ninsn; i++)
        if (PTC_NEEDS_EXT(p->code[i].op))
            nx++;

    ext = TMALLOC(PTCext, nx + 1);

    nx = 0;
    for (i = 0; i < p->ninsn; i++) {
        const PTCinsn *q = &p->code[i];
        if (!PTC_NEEDS_EXT(q->op))
            continue;
        switch (q->op) {
        case PTC_TIME:
            ext[nx].fn = NULL;
            ext[nx].data = &((CKTcircuit *) q->data)->CKTtime;
            break;
        case PTC_TEMP:
            ext[nx].fn = NULL;
            ext[nx].data = &((CKTcircuit *) q->data)->CKTtemp;
            break;
        case PTC_FREQ:
            ext[nx].fn = NULL;
            ext[nx].data = &((CKTcircuit *) q->data)->CKTomega;
            break;
        default:
            ext[nx].fn = q->fn;
            ext[nx].data = q->data;
            break;
        }
        nx++;
    }
    ext[nx].fn = NULL;
    ext[nx].data = NULL;

    return ext;
}


/* ------------------------------------------------------------------ */
/* the shared object: cache, compiler, loader                          */
/* ------------------------------------------------------------------ */

static int
info(void)
{
    static int flag = -1;
    if (flag < 0) {
        const char *s = getenv("NGSPICE_PTCOMP_INFO");
        flag = (s && *s && strcmp(s, "0")) ? 1 : 0;
    }
    return flag;
}


static const char *
compiler(void)
{
    const char *s = getenv("NGSPICE_PTCOMP_CC");
    return (s && *s) ? s : "cc";
}


static unsigned long long
fnv1a(const char *s, size_t n, unsigned long long h)
{
    size_t i;
    for (i = 0; i < n; i++) {
        h ^= (unsigned char) s[i];
        h *= 1099511628211ULL;
    }
    return h;
}


/* a directory of our own: exists, belongs to us, nobody else may write */
static int
dir_ok(const char *path)
{
    struct stat st;

    if (stat(path, &st) != 0)
        return 0;
    if (!S_ISDIR(st.st_mode))
        return 0;
    if (st.st_uid != geteuid())
        return 0;
    if (st.st_mode & (S_IWGRP | S_IWOTH))
        return 0;
    if (access(path, R_OK | W_OK | X_OK) != 0)
        return 0;
    return 1;
}


static void
mkdir_p(char *path)
{
    char *q;

    for (q = path + 1; *q; q++)
        if (*q == '/') {
            *q = '\0';
            (void) mkdir(path, 0700);
            *q = '/';
        }
    (void) mkdir(path, 0700);
}


/* the cache directory, or NULL; the result is allocated */
static char *
cache_dir(void)
{
    const char *s;
    SB b = { NULL, 0, 0 };

    s = getenv("NGSPICE_PTCOMP_CACHE");
    if (s && *s) {
        sb_printf(&b, "%s", s);
    } else {
        s = getenv("XDG_CACHE_HOME");
        if (s && *s == '/') {
            sb_printf(&b, "%s/ngspice/ptcomp", s);
        } else {
            s = getenv("HOME");
            if (!s || *s != '/')
                return NULL;
            sb_printf(&b, "%s/.cache/ngspice/ptcomp", s);
        }
    }

    mkdir_p(b.s);

    if (!dir_ok(b.s)) {
        sb_free(&b);
        return NULL;
    }

    return b.s;
}


/* is `path' a file holding exactly `text' ? */
static int
file_equals(const char *path, const char *text, size_t n)
{
    FILE *fp = fopen(path, "rb");
    char buf[4096];
    size_t pos = 0, got;
    int same = 1;

    if (!fp)
        return 0;

    while ((got = fread(buf, 1, sizeof(buf), fp)) > 0) {
        if (pos + got > n || memcmp(buf, text + pos, got) != 0) {
            same = 0;
            break;
        }
        pos += got;
    }
    if (ferror(fp) || pos != n)
        same = 0;

    fclose(fp);
    return same;
}


/* size and hash of a file; 0: cannot be read */
static int
file_sum(const char *path, unsigned long long *size, unsigned long long *hash)
{
    FILE *fp = fopen(path, "rb");
    char buf[4096];
    size_t got;
    unsigned long long n = 0, h = 14695981039346656037ULL;
    int ok;

    if (!fp)
        return 0;

    while ((got = fread(buf, 1, sizeof(buf), fp)) > 0) {
        h = fnv1a(buf, got, h);
        n += got;
    }
    ok = !ferror(fp);
    fclose(fp);

    *size = n;
    *hash = h;
    return ok;
}


static int
write_file(const char *path, const char *text, size_t n)
{
    FILE *fp = fopen(path, "wb");
    int ok;

    if (!fp)
        return 0;
    ok = (fwrite(text, 1, n, fp) == n);
    if (fclose(fp) != 0)
        ok = 0;
    return ok;
}


/* run the compiler: src -> out; its messages go to `log' */
static int
run_cc(const char *src, const char *out, const char *log)
{
    const char *cc = compiler();
    const char *argv[] = { NULL, PTC_CC_OPTIONS, "-o", NULL, NULL, NULL };
    const int nargv = (int) NUMELEMS(argv);
    posix_spawn_file_actions_t fa;
    struct sigaction dfl, old;
    pid_t pid, w;
    int status = -1, rc;

    argv[0] = cc;
    argv[nargv - 3] = out;
    argv[nargv - 2] = src;

    if (posix_spawn_file_actions_init(&fa) != 0)
        return 0;
    posix_spawn_file_actions_addopen(&fa, 0, "/dev/null", O_RDONLY, 0);
    posix_spawn_file_actions_addopen(&fa, 1, log, O_WRONLY | O_CREAT | O_TRUNC, 0600);
    posix_spawn_file_actions_adddup2(&fa, 1, 2);

    /* The frontend may have a handler for SIGCHLD which counts its own
     * asynchronous jobs (aspice), or the signal may be ignored, in which
     * case there would be nothing to wait for.  Take the default action
     * while the compiler runs. */
    memset(&dfl, 0, sizeof(dfl));
    dfl.sa_handler = SIG_DFL;
    sigemptyset(&dfl.sa_mask);
    sigaction(SIGCHLD, &dfl, &old);

    rc = posix_spawnp(&pid, cc, &fa, NULL, (char * const *) argv, environ);

    if (rc == 0) {
        do
            w = waitpid(pid, &status, 0);
        while (w < 0 && errno == EINTR);
        if (w != pid)
            status = -1;
    }

    sigaction(SIGCHLD, &old, NULL);
    posix_spawn_file_actions_destroy(&fa);

    return rc == 0 && status != -1 && WIFEXITED(status) && WEXITSTATUS(status) == 0;
}


typedef struct PTCmodule {
    void *handle;
    int nfn;
    PTCnativeFn const *table;
} PTCmodule;


static int
load_module(const char *path, int nfn, PTCmodule *m)
{
    const int *fmt, *cnt;

    m->handle = dlopen(path, RTLD_NOW | RTLD_LOCAL);
    if (!m->handle) {
        if (info())
            fprintf(stderr, "ptcomp: dlopen: %s\n", dlerror());
        return 0;
    }

    fmt = (const int *) dlsym(m->handle, "ptc_format");
    cnt = (const int *) dlsym(m->handle, "ptc_nfn");
    m->table = (PTCnativeFn const *) dlsym(m->handle, "ptc_table");

    if (!fmt || !cnt || !m->table || *fmt != PTC_NATIVE_FORMAT || *cnt != nfn) {
        dlclose(m->handle);
        m->handle = NULL;
        return 0;
    }

    m->nfn = nfn;
    return 1;
}


/* Turn the source text into a loaded module.  Returns 1 on success.
 * `how' tells where the object came from: "cache" or "compiled". */
static int
obtain_module(const char *text, size_t len, int nfn, PTCmodule *m, const char **how)
{
    char *dir = cache_dir();
    unsigned long long h1, h2;
    SB so = { NULL, 0, 0 }, c = { NULL, 0, 0 };
    SB tso = { NULL, 0, 0 }, tc = { NULL, 0, 0 }, tlog = { NULL, 0, 0 };
    SB sum = { NULL, 0, 0 }, tsum = { NULL, 0, 0 };
    char tmpl[] = "/tmp/ngspice-ptcomp-XXXXXX";
    int ok = 0, private_dir = 0;

    *how = "none";

    h1 = fnv1a(text, len, 14695981039346656037ULL);
    h2 = fnv1a(text, len, 0x9E3779B97F4A7C15ULL);

    if (dir) {
        unsigned long long size, hash;
        char line[64];

        sb_printf(&so,  "%s/%016llx%08llx.so",  dir, h1, h2 & 0xffffffffULL);
        sb_printf(&c,   "%s/%016llx%08llx.c",   dir, h1, h2 & 0xffffffffULL);
        sb_printf(&sum, "%s/%016llx%08llx.sum", dir, h1, h2 & 0xffffffffULL);

        /* In the cache already ?  The stored source must be ours, letter
         * for letter, and the object must be the file that the compiler
         * wrote (the loader does not survive a truncated object). */
        if (file_equals(c.s, text, len) && file_sum(so.s, &size, &hash)) {
            snprintf(line, sizeof(line), "%llu %016llx\n", size, hash);
            if (file_equals(sum.s, line, strlen(line)) &&
                load_module(so.s, nfn, m))
            {
                *how = "cache";
                ok = 1;
                goto done;
            }
        }
    } else {
        /* no cache: a scratch directory, removed again below */
        if (!mkdtemp(tmpl))
            goto done;
        private_dir = 1;
        dir = TMALLOC(char, strlen(tmpl) + 1);
        strcpy(dir, tmpl);
        sb_printf(&so, "%s/ptc.so", dir);
        sb_printf(&c,  "%s/ptc.c", dir);
    }

    /* compile under temporary names, then move into place */
    sb_printf(&tc,   "%s/tmp-%ld-%016llx.c",   dir, (long) getpid(), h1);
    sb_printf(&tso,  "%s/tmp-%ld-%016llx.so",  dir, (long) getpid(), h1);
    sb_printf(&tlog, "%s/tmp-%ld-%016llx.log", dir, (long) getpid(), h1);
    sb_printf(&tsum, "%s/tmp-%ld-%016llx.sum", dir, (long) getpid(), h1);

    if (write_file(tc.s, text, len) && run_cc(tc.s, tso.s, tlog.s)) {
        unsigned long long size, hash;
        char line[64];
        int moved;

        /* the source last: whoever finds it finds the object and its
         * check sum too */
        moved = (rename(tso.s, so.s) == 0);
        if (moved && !private_dir) {
            moved = 0;
            if (file_sum(so.s, &size, &hash)) {
                snprintf(line, sizeof(line), "%llu %016llx\n", size, hash);
                moved = write_file(tsum.s, line, strlen(line)) &&
                        rename(tsum.s, sum.s) == 0;
            }
        }
        if (moved && rename(tc.s, c.s) == 0 && load_module(so.s, nfn, m)) {
            *how = "compiled";
            ok = 1;
        }
    } else if (info()) {
        fprintf(stderr, "ptcomp: could not compile %s with %s (messages in %s)\n",
                tc.s, compiler(), tlog.s);
    }

    if (ok || !info())
        (void) unlink(tlog.s);
    (void) unlink(tc.s);
    (void) unlink(tso.s);
    (void) unlink(tsum.s);

    if (private_dir) {
        /* the object stays mapped */
        (void) unlink(so.s);
        (void) unlink(c.s);
        (void) unlink(tlog.s);
        (void) rmdir(dir);
    }

done:
    sb_free(&so);
    sb_free(&c);
    sb_free(&tso);
    sb_free(&tc);
    sb_free(&tlog);
    sb_free(&sum);
    sb_free(&tsum);
    txfree(dir);

    return ok;
}


/* ------------------------------------------------------------------ */
/* test of a freshly loaded function                                   */
/* ------------------------------------------------------------------ */

static unsigned long long
rnd(unsigned long long *state)
{
    unsigned long long x = *state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    return x;
}


static double
test_value(unsigned long long *state)
{
    static const double special[] = {
        0.0, -0.0, 1.0, -1.0, 0.5, -0.5, 2.0, -2.0, 1e-3, -1e-3, 12.0, 400.0
    };
    static const double scale[] = { 1e-6, 1e-3, 1.0, 1.0, 10.0, 1e3 };
    const unsigned long long r = rnd(state);
    const unsigned sel = (unsigned) (r & 7);
    double u;

    if (sel == 0)
        return special[(r >> 8) % NUMELEMS(special)];

    /* uniform in (-1, 1), scaled */
    u = (double) ((r >> 11) & ((1ULL << 52) - 1)) / (double) (1ULL << 52);
    u = 2.0 * u - 1.0;

    return u * scale[(r >> 3) % NUMELEMS(scale)];
}


#define PTC_NTEST  48

/* Run virtual machine and native code on test vectors; 1: identical in
 * every bit.  All PTxxx() functions are free of side effects. */
static int
test_native(PTCprog *p, PTCnativeFn fn, const PTCext *ext)
{
    const int n = p->numVars;
    double *vals = TMALLOC(double, n + 1);
    double *nder = TMALLOC(double, n + 1);
    unsigned long long state = 0x2545F4914F6CDD1DULL;
    int t, i, ok = 1;

    for (t = 0; t < PTC_NTEST && ok; t++) {

        const double fudge = (t % 8 == 7) ? 0.0 : 1.0e-32;
        const double mark = -12345.678;
        double nres = mark;
        int vrc, nrc;

        for (i = 0; i < n; i++) {
            vals[i] = test_value(&state);
            p->reg[i] = vals[i];
            nder[i] = mark;
        }

        vrc = PTCexec(p->code, p->reg, fudge);
        nrc = fn(vals, p->reg, ext, fudge, &nres, nder);

        if (vrc != OK) {
            /* backed off: so must the native code, without a store */
            if (nrc == 0 || memcmp(&nres, &mark, sizeof(double)) != 0)
                ok = 0;
            for (i = 0; i < n; i++)
                if (memcmp(&nder[i], &mark, sizeof(double)) != 0)
                    ok = 0;
        } else {
            if (nrc != 0 ||
                memcmp(&nres, &p->reg[p->resReg], sizeof(double)) != 0)
                ok = 0;
            for (i = 0; i < n && ok; i++)
                if (memcmp(&nder[i], &p->reg[p->derivReg[i]], sizeof(double)) != 0)
                    ok = 0;
        }
    }

    txfree(vals);
    txfree(nder);

    return ok;
}


/* ------------------------------------------------------------------ */
/* the batch                                                           */
/* ------------------------------------------------------------------ */

static void
native_batch(PTCprog **progs, int nprog)
{
    SB *body = TMALLOC(SB, nprog);      /* function bodies, distinct ones */
    int *fnof = TMALLOC(int, nprog);    /* program -> function */
    int nfn = 0;
    SB src = { NULL, 0, 0 };
    PTCmodule mod = { NULL, 0, NULL };
    const char *how = "none";
    const double t0 = NGhotSeconds();
    int i, j, nok = 0, nbad = 0;

    for (i = 0; i < nprog; i++) {
        SB b = { NULL, 0, 0 };
        gen_body(&b, progs[i]);
        for (j = 0; j < nfn; j++)
            if (body[j].n == b.n && memcmp(body[j].s, b.s, b.n) == 0)
                break;
        if (j < nfn) {
            sb_free(&b);
        } else {
            body[nfn++] = b;
        }
        fnof[i] = j;
    }

    /* The source.  Everything the object depends on is in this text: the
     * calling convention (format), the compiler and its options. */
    sb_printf(&src,
              "/* ngspice: native code for B source expressions\n"
              " * format %d, compiled with: %s %s\n"
              " * generated file, see src/spicelib/parser/ptcjit.c */\n"
              "#include <math.h>\n"
              "typedef struct { void (*fn)(void); void *data; } ptc_ext;\n"
              "typedef int (*ptc_fn)(const double *, const double *, const ptc_ext *,\n"
              "                      double, double *, double *);\n"
              "#define HV HUGE_VAL\n"
              "#define FB (-1)\n\n",
              PTC_NATIVE_FORMAT, compiler(), PTC_CC_OPTIONS_TEXT);

    for (j = 0; j < nfn; j++) {
        sb_printf(&src,
                  "static int f%d(const double *v, const double *k, const ptc_ext *x,\n"
                  "              double fudge, double *res, double *der)\n", j);
        sb_reserve(&src, body[j].n);
        memcpy(src.s + src.n, body[j].s, body[j].n);
        src.n += body[j].n;
        src.s[src.n] = '\0';
        sb_printf(&src, "\n");
    }

    sb_printf(&src, "const int ptc_format = %d;\nconst int ptc_nfn = %d;\n"
                    "const ptc_fn ptc_table[] = {\n", PTC_NATIVE_FORMAT, nfn);
    for (j = 0; j < nfn; j++)
        sb_printf(&src, "    f%d,\n", j);
    sb_printf(&src, "};\n");

    if (obtain_module(src.s, src.n, nfn, &mod, &how)) {
        for (i = 0; i < nprog; i++) {
            PTCprog *p = progs[i];
            PTCnativeFn fn = mod.table[fnof[i]];
            PTCext *ext = build_ext(p);

            if (fn && test_native(p, fn, ext)) {
                p->ext = ext;
                p->nat.k = p->reg;
                p->nat.x = ext;
                p->nat.fn = fn;
                p->nat.pure = is_pure(p);
                p->natState = 1;
                nok++;
            } else {
                txfree(ext);
                nbad++;
            }
        }
        if (nbad)
            fprintf(stderr,
                    "Warning: ptcomp: the native code of %d of %d expressions failed "
                    "its test and is not used\n", nbad, nprog);
    }

    if (info())
        fprintf(stderr,
                "ptcomp: native code for %d expressions in %d functions: %s, "
                "%d in use, %.3f s\n",
                nprog, nfn, how, nok, NGhotSeconds() - t0);

    for (j = 0; j < nfn; j++)
        sb_free(&body[j]);
    txfree(body);
    txfree(fnof);
    sb_free(&src);
}

#endif /* PTC_HAVE_NATIVE */


/* ------------------------------------------------------------------ */
/* interface                                                           */
/* ------------------------------------------------------------------ */

void
PTCnativePrepare(IFparseTree **trees, int n)
{
    const int mode = PTCmode();
    PTCprog **progs;
    int i, nprog = 0;

    if (mode == PTC_MODE_OFF || n <= 0)
        return;

    progs = TMALLOC(PTCprog *, n);

    for (i = 0; i < n; i++) {
        PTCprog *p = trees[i] ? PTCprepare((INPparseTree *) trees[i]) : NULL;
        if (p && p->natState == 0) {
            p->natState = -1;   /* tried; set to 1 on success */
            progs[nprog++] = p;
        }
    }

#ifdef PTC_HAVE_NATIVE
    if (nprog > 0 && (mode == PTC_MODE_JIT || mode == PTC_MODE_CHECK))
        native_batch(progs, nprog);
#endif

    txfree(progs);
}


int
PTCnativeGet(IFparseTree *tree, PTCnative *nat)
{
    INPparseTree *pt = (INPparseTree *) tree;

    if (PTCmode() != PTC_MODE_JIT)
        return 0;

    if (!pt || pt->progState <= 0 || !pt->prog || !pt->prog->nat.fn)
        return 0;

    *nat = pt->prog->nat;
    return 1;
}
