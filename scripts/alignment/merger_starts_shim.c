/* B09 WP110e (R15-9e, F435): LD_PRELOAD shim of the proof that EMBOSS 6.6.0 `merger` never reaches embAlignReportGlobal with start1 > start2 > 0 (or start2 > start1 > 0).
   It interposes embAlignReportGlobal (libnucleus), appends "start1 start2" of every call to the file $STARTS_FILE and calls the real function (the same x86-64 argument layout: the pointers are void*).
   Built and used by probe_merger_starts.py:   gcc -shared -fPIC -o shim.so merger_starts_shim.c -ldl */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <stdio.h>
#include <stdlib.h>

typedef void (*report_fn)(void *, void *, void *, void *, void *, int, int, float, float, float, void *, int, int);

void embAlignReportGlobal(void *align, void *seqa, void *seqb, void *m, void *n, int start1, int start2, float gapopen, float gapextend, float score, void *matrix, int offset1, int offset2)
{
    static report_fn real = 0;
    if (!real)
        real = (report_fn)dlsym(RTLD_NEXT, "embAlignReportGlobal");
    const char *path = getenv("STARTS_FILE");
    if (path)
    {
        FILE *f = fopen(path, "a");
        if (f)
        {
            fprintf(f, "%d %d\n", start1, start2);
            fclose(f);
        }
    }

    real(align, seqa, seqb, m, n, start1, start2, gapopen, gapextend, score, matrix, offset1, offset2);
}
