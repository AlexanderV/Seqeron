/* LD_PRELOAD shim: time() returns $FAKE_EPOCH (seconds since 1970, UTC) so that tools printing the run date can be run at chosen dates.
   gettimeofday() (the seed of ajRandomSeed of the EMBOSS library: tv_usec % 9999 + 1) returns $FAKE_EPOCH seconds and $FAKE_USEC microseconds when FAKE_USEC is set; without it the real clock. */
#define _GNU_SOURCE
#include <stdlib.h>
#include <time.h>
#include <sys/time.h>
#include <dlfcn.h>
#include <unistd.h>
/* getpid() returns $FAKE_PID when it is set (emma names its temporary files by the process id); without it the real process id. */
pid_t getpid(void)
{
    const char *p = getenv("FAKE_PID");
    if (p) return (pid_t) atol(p);
    pid_t (*real)(void) = (pid_t (*)(void)) dlsym(RTLD_NEXT, "getpid");
    return real();
}
time_t time(time_t *t)
{
    const char *e = getenv("FAKE_EPOCH");
    time_t v = e ? (time_t) atoll(e) : 0;
    if (t) *t = v;
    return v;
}
int gettimeofday(struct timeval *tv, void *tz)
{
    const char *u = getenv("FAKE_USEC");
    if (u)
    {
        const char *e = getenv("FAKE_EPOCH");
        if (tv) { tv->tv_sec = e ? (time_t) atoll(e) : 0; tv->tv_usec = atol(u); }
        return 0;
    }
    int (*real)(struct timeval *, void *) = (int (*)(struct timeval *, void *)) dlsym(RTLD_NEXT, "gettimeofday");
    return real(tv, tz);
}

/* ajStrAssignSubC (the copy of a piece of a C string, ajstr.c): when $STRBEYOND_LOG names a file, a call whose piece ends behind the terminating NUL of the text (it copies bytes that are not part of the string:
   the heap behind it) appends a line "beyond" to the file; the real function runs in every case. Used by the oracle of splitsource: such a run has no defined result and is refused by the port. */
#include <string.h>
#include <stdio.h>
int ajStrAssignSubC(void *Pstr, const char *txt, long pos1, long pos2)
{
    const char *log = getenv("STRBEYOND_LOG");
    if (log && txt)
    {
        size_t len = strlen(txt);
        size_t ibegin = (size_t) pos1, iend = (size_t) pos2;
        if (pos1 < 0) ibegin = len + (size_t) pos1;
        if (pos2 < 0) iend = len + (size_t) pos2;
        if (iend >= ibegin && iend > len)
        {
            FILE *f = fopen(log, "a");
            if (f) { fputs("beyond\n", f); fclose(f); }
        }
    }
    int (*real)(void *, const char *, long, long) = (int (*)(void *, const char *, long, long)) dlsym(RTLD_NEXT, "ajStrAssignSubC");
    return real(Pstr, txt, pos1, pos2);
}
