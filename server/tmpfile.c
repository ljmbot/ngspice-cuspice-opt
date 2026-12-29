/* Preloaded into the simulator: tmpfile() in memory. The C library insists on
 * /tmp, which jobs cannot write to (jail.c). */
#define _GNU_SOURCE
#include <stdio.h>
#include <sys/mman.h>
FILE *tmpfile(void)
{
    int fd = memfd_create("tmpfile", MFD_CLOEXEC);
    return fd < 0 ? NULL : fdopen(fd, "w+");
}
FILE *tmpfile64(void) { return tmpfile(); }
