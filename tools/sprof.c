/* sprof: tiny LD_PRELOAD sampling profiler (SIGPROF on CPU time).
 * perf is unavailable on this box (perf_event_paranoid=4, no root), so this
 * records the interrupted RIP plus up to NCAND stack words that point into the
 * main executable's text (a cheap "which ngspice function called into
 * libc/libm" attribution), and dumps them at exit.
 *   SPROF_OUT   output file (default sprof.out)
 *   SPROF_HZ    sampling rate (default 1000)
 */
#define _GNU_SOURCE
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <sys/time.h>
#include <sys/mman.h>
#include <ucontext.h>
#include <unistd.h>

#define NCAND 3
#define REC (1 + NCAND)
static uint64_t *buf; static size_t cap, n;
static uint64_t text_lo, text_hi, exe_base;
static char outname[512];

static void handler(int sig, siginfo_t *si, void *uc_) {
    (void)sig; (void)si;
    ucontext_t *uc = (ucontext_t *)uc_;
    if (n + REC > cap) return;
    uint64_t rip = (uint64_t)uc->uc_mcontext.gregs[REG_RIP];
    uint64_t rsp = (uint64_t)uc->uc_mcontext.gregs[REG_RSP];
    buf[n] = rip;
    int k = 0;
    const uint64_t *sp = (const uint64_t *)rsp;
    for (int i = 0; i < 96 && k < NCAND; i++) {
        uint64_t v = sp[i];
        if (v >= text_lo && v < text_hi) buf[n + 1 + k++] = v;
    }
    for (; k < NCAND; k++) buf[n + 1 + k] = 0;
    n += REC;
}

static void dump(void) {
    struct itimerval z; memset(&z, 0, sizeof z); setitimer(ITIMER_PROF, &z, NULL);
    FILE *f = fopen(outname, "wb"); if (!f) return;
    uint64_t hdr[4] = {0x53505246, REC, exe_base, n / REC};
    fwrite(hdr, sizeof hdr, 1, f);
    fwrite(buf, sizeof(uint64_t), n, f);
    fclose(f);
}

__attribute__((constructor)) static void init(void) {
    const char *o = getenv("SPROF_OUT");
    if (!o) return;                       /* inert unless requested */
    snprintf(outname, sizeof outname, "%s", o);
    /* only profile the process whose exe name matches SPROF_EXE (if set) */
    char exe[512]; ssize_t l = readlink("/proc/self/exe", exe, sizeof exe - 1);
    if (l <= 0) return; exe[l] = 0;
    const char *want = getenv("SPROF_EXE");
    if (want && !strstr(exe, want)) return;
    FILE *m = fopen("/proc/self/maps", "r"); if (!m) return;
    char line[1024]; int first = 1;
    while (fgets(line, sizeof line, m)) {
        unsigned long a, b; char perm[8], path[768]; path[0] = 0;
        if (sscanf(line, "%lx-%lx %7s %*s %*s %*s %767s", &a, &b, perm, path) < 3) continue;
        if (strcmp(path, exe)) continue;
        if (first) { exe_base = a; first = 0; }
        if (perm[2] == 'x') { text_lo = a; text_hi = b; }
    }
    fclose(m);
    int hz = getenv("SPROF_HZ") ? atoi(getenv("SPROF_HZ")) : 1000;
    cap = (size_t)REC * 4000000;          /* 4M samples */
    buf = mmap(NULL, cap * sizeof(uint64_t), PROT_READ | PROT_WRITE,
               MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE, -1, 0);
    if (buf == MAP_FAILED) return;
    struct sigaction sa; memset(&sa, 0, sizeof sa);
    sa.sa_sigaction = handler; sa.sa_flags = SA_SIGINFO | SA_RESTART;
    sigaction(SIGPROF, &sa, NULL);
    struct itimerval it; it.it_interval.tv_sec = 0; it.it_interval.tv_usec = 1000000 / hz;
    it.it_value = it.it_interval; setitimer(ITIMER_PROF, &it, NULL);
    atexit(dump);
}
