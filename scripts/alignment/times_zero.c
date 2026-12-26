/* LD_PRELOAD shim for the oracle runs of ssearch36 (B09 WP114o): the CPU times the program prints ("Scan time", "Display time") are made zero, so
   that a run is a function of its input and the seed alone. Own code, no third-party material. */
#include <string.h>
#include <sys/times.h>

clock_t times(struct tms *buf)
{
    if (buf != NULL)
        memset(buf, 0, sizeof *buf);
    return 0;
}
