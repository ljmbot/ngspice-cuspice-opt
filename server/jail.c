/* jail: run one simulation job confined to its own directory.
 *
 *   jail <dir> <cpu seconds> <max file MB> <max memory MB> <program> [args...]
 *
 * A netlist can run shell commands, so a job is treated as untrusted code.
 * The program (and everything it starts) can read the system directories,
 * read and write <dir>, and nothing else: no other files, no network, no
 * signals to processes outside. Uses Landlock and seccomp; needs no root.
 * Refuses to run if the kernel cannot do it.
 * The parent stays outside, and kills whatever is left when the program ends
 * or when it receives SIGTERM itself. */
#define _GNU_SOURCE
#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
#include <linux/audit.h>
#include <linux/filter.h>
#include <linux/seccomp.h>
#include <signal.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/prctl.h>
#include <sys/resource.h>
#include <sys/syscall.h>
#include <sys/wait.h>
#include <unistd.h>

#ifndef __NR_landlock_create_ruleset
#define __NR_landlock_create_ruleset 444
#define __NR_landlock_add_rule 445
#define __NR_landlock_restrict_self 446
#endif
struct ruleset { uint64_t fs, net, scoped; };
struct __attribute__((packed)) pathrule { uint64_t access; int32_t fd; };

#define FS_EXEC 1ULL
#define FS_WRITE 2ULL
#define FS_READ (4ULL | 8ULL)

static volatile sig_atomic_t stop;
static void on_term(int s) { (void) s; stop = 1; }
static void die(const char *m) { fprintf(stderr, "jail: %s: %s\n", m, strerror(errno)); _exit(125); }

static void allow(int rs, const char *path, uint64_t access)
{
    struct pathrule r = { access, open(path, O_PATH | O_CLOEXEC) };
    if (r.fd < 0) return;                       /* not on this system */
    if (syscall(__NR_landlock_add_rule, rs, 1, &r, 0)) die(path);
    close(r.fd);
}

static void confine(const char *dir, const char *prog)
{
    long abi = syscall(__NR_landlock_create_ruleset, NULL, 0, 1);
    if (abi < 1) { errno = ENOSYS; die("this kernel has no Landlock, refusing to run"); }
    uint64_t all = (1ULL << 13) - 1;
    if (abi >= 2) all |= 1ULL << 13;
    if (abi >= 3) all |= 1ULL << 14;
    if (abi >= 5) all |= 1ULL << 15;
    struct ruleset a = { all, abi >= 4 ? 3 : 0, abi >= 6 ? 3 : 0 };
    size_t size = abi >= 6 ? 24 : abi >= 4 ? 16 : 8;
    int rs = (int) syscall(__NR_landlock_create_ruleset, &a, size, 0);
    if (rs < 0) die("ruleset");
    static const char *sys[] = { "/usr", "/bin", "/lib", "/lib64" };
    for (unsigned i = 0; i < 4; i++) allow(rs, sys[i], FS_READ | FS_EXEC);
    allow(rs, "/etc/alternatives", FS_READ);
    allow(rs, "/etc/ld.so.cache", 4);
    allow(rs, "/dev/null", 4 | FS_WRITE);
    allow(rs, "/dev/urandom", 4);
    allow(rs, "/proc/meminfo", 4);
    allow(rs, prog, 4 | FS_EXEC);
    if (getenv("LD_PRELOAD")) allow(rs, getenv("LD_PRELOAD"), 4 | FS_EXEC);
    allow(rs, dir, all & ~((1ULL << 6) | (1ULL << 11) | (1ULL << 15)));  /* no device nodes */
    if (prctl(PR_SET_NO_NEW_PRIVS, 1, 0, 0, 0)) die("no_new_privs");
    if (syscall(__NR_landlock_restrict_self, rs, 0)) die("restrict");
    close(rs);

    struct sock_filter f[64];
    int n = 0;
#define ST(...) f[n++] = (struct sock_filter) __VA_ARGS__
#define DENY(nr) do { ST(BPF_JUMP(BPF_JMP | BPF_JEQ | BPF_K, nr, 0, 1)); \
                      ST(BPF_STMT(BPF_RET | BPF_K, SECCOMP_RET_ERRNO | EPERM)); } while (0)
    ST(BPF_STMT(BPF_LD | BPF_W | BPF_ABS, offsetof(struct seccomp_data, arch)));
    ST(BPF_JUMP(BPF_JMP | BPF_JEQ | BPF_K, AUDIT_ARCH_X86_64, 1, 0));
    ST(BPF_STMT(BPF_RET | BPF_K, SECCOMP_RET_KILL_PROCESS));
    ST(BPF_STMT(BPF_LD | BPF_W | BPF_ABS, offsetof(struct seccomp_data, nr)));
    ST(BPF_JUMP(BPF_JMP | BPF_JGE | BPF_K, 0x40000000, 0, 1));          /* x32 */
    ST(BPF_STMT(BPF_RET | BPF_K, SECCOMP_RET_KILL_PROCESS));
    DENY(__NR_socket); DENY(__NR_ptrace); DENY(__NR_bpf); DENY(__NR_io_uring_setup);
    DENY(__NR_userfaultfd); DENY(__NR_perf_event_open); DENY(__NR_keyctl);
    DENY(__NR_add_key); DENY(__NR_request_key); DENY(__NR_unshare); DENY(__NR_setns);
    DENY(__NR_mount); DENY(__NR_kill); DENY(__NR_tkill); DENY(__NR_setpriority);
    DENY(__NR_sched_setaffinity); DENY(__NR_shmget); DENY(__NR_msgget); DENY(__NR_semget);
    if (abi < 6) DENY(__NR_tgkill);
    /* prlimit64 only on itself */
    ST(BPF_JUMP(BPF_JMP | BPF_JEQ | BPF_K, __NR_prlimit64, 0, 3));
    ST(BPF_STMT(BPF_LD | BPF_W | BPF_ABS, offsetof(struct seccomp_data, args[0])));
    ST(BPF_JUMP(BPF_JMP | BPF_JEQ | BPF_K, 0, 1, 0));
    ST(BPF_STMT(BPF_RET | BPF_K, SECCOMP_RET_ERRNO | EPERM));
    ST(BPF_STMT(BPF_RET | BPF_K, SECCOMP_RET_ALLOW));
    struct sock_fprog p = { (unsigned short) n, f };
    if (prctl(PR_SET_SECCOMP, SECCOMP_MODE_FILTER, &p)) die("seccomp");
}

static void lim(int what, rlim_t v) { struct rlimit r = { v, v }; if (setrlimit(what, &r)) die("setrlimit"); }

/* kill all children, again and again: orphans are handed to us (subreaper) */
static void reap_all(void)
{
    for (;;) {
        DIR *d = opendir("/proc");
        struct dirent *e;
        while (d && (e = readdir(d))) {
            int pid = atoi(e->d_name), pp;
            char fn[64], b[512], *q;
            if (pid <= 0) continue;
            snprintf(fn, sizeof fn, "/proc/%d/stat", pid);
            int fd = open(fn, O_RDONLY | O_CLOEXEC);
            if (fd < 0) continue;
            ssize_t k = read(fd, b, sizeof b - 1);
            close(fd);
            if (k <= 0) continue;
            b[k] = 0;
            q = strrchr(b, ')');
            if (q && sscanf(q + 1, " %*c %d", &pp) == 1 && pp == getpid()) kill(pid, SIGKILL);
        }
        if (d) closedir(d);
        if (waitpid(-1, NULL, 0) < 0 && errno == ECHILD) return;
    }
}

int main(int argc, char **argv)
{
    if (argc < 6) { fprintf(stderr, "usage: jail dir cpu_s file_mb mem_mb program args...\n"); return 125; }
    struct sigaction sa = { .sa_handler = on_term };
    sigaction(SIGTERM, &sa, NULL);
    sigaction(SIGINT, &sa, NULL);
    prctl(PR_SET_CHILD_SUBREAPER, 1);
    prctl(PR_SET_PDEATHSIG, SIGTERM);
    sigset_t block, old;
    sigemptyset(&block); sigaddset(&block, SIGTERM); sigaddset(&block, SIGINT); sigaddset(&block, SIGCHLD);
    sigprocmask(SIG_BLOCK, &block, &old);
    pid_t pid = fork();
    if (pid < 0) die("fork");
    if (pid == 0) {
        sigprocmask(SIG_SETMASK, &old, NULL);
        signal(SIGTERM, SIG_DFL); signal(SIGINT, SIG_DFL);
        prctl(PR_SET_PDEATHSIG, SIGKILL);
        syscall(__NR_close_range, 3, ~0U, 0);
        if (chdir(argv[1])) die(argv[1]);
        lim(RLIMIT_CPU, (rlim_t) atoll(argv[2]));
        lim(RLIMIT_FSIZE, (rlim_t) atoll(argv[3]) << 20);
        lim(RLIMIT_AS, (rlim_t) atoll(argv[4]) << 20);
        lim(RLIMIT_CORE, 0);
        lim(RLIMIT_NOFILE, 256);
        confine(argv[1], argv[5]);
        execv(argv[5], argv + 5);
        die(argv[5]);
    }
    int status = 0;
    struct timespec tick = { 1, 0 };
    sigset_t chld; sigemptyset(&chld); sigaddset(&chld, SIGCHLD); sigaddset(&chld, SIGTERM); sigaddset(&chld, SIGINT);
    for (;;) {
        pid_t r = waitpid(-1, &status, WNOHANG);
        if (r == pid) break;
        if (r > 0) continue;
        int s = sigtimedwait(&chld, NULL, &tick);
        if (s == SIGTERM || s == SIGINT || stop) { status = SIGTERM; break; }
    }
    reap_all();
    return WIFEXITED(status) ? WEXITSTATUS(status) : 128 + WTERMSIG(status);
}
