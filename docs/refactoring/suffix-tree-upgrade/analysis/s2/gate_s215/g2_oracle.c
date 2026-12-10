/* S2.15 gate row G2.7 (PROGRESS-S2.md, "S2.15 pre-registered gate rows"): the two oracles for the 1,500 queries. Neither uses any code of the product.
     a  <text> <queries.tsv> <answers>   ORACLE A: the suffix array of the text by libsais (serial, int32) and a binary search of every pattern on the TEXT through that array; count = hi - lo,
                                         hash = the sum over SA[lo..hi) of mix64(position) modulo 2^64 (a multiset hash: it does not depend on the order of the occurrences).
     b  <text> <queries.tsv> <answers>   ORACLE B: a streaming scan of the text with memmem (no suffix array at all), the same count and the same hash (4 threads: queries are independent).
   The query file has one line per query: <index> TAB <class> TAB <pattern>. The answer file has: <index> TAB <count> TAB <hash as 16 hex digits>.
   mix64 is the finalizer of SplitMix64 applied to (position + 0x9E3779B97F4A7C15).
   Build:  gcc -O3 -I <libsais>/include g2_oracle.c <libsais>/build/liblibsais.a -fopenmp -o g2_oracle
   Run:    g2_oracle a <text> <queries.tsv> <answers.a.tsv>      g2_oracle b <text> <queries.tsv> <answers.b.tsv> */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <time.h>
#include "libsais.h"

static uint64_t mix64(uint64_t x) { uint64_t z = x + 0x9E3779B97F4A7C15ULL; z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + t.tv_nsec * 1e-9; }
typedef struct { long idx; char *pat; size_t len; int64_t count; uint64_t hash; } Q;

static const uint8_t *map_file(const char *path, size_t *len) {
  int fd = open(path, O_RDONLY); if (fd < 0) { perror(path); exit(2); }
  struct stat st; fstat(fd, &st); *len = (size_t)st.st_size;
  void *p = mmap(NULL, *len, PROT_READ, MAP_SHARED, fd, 0); if (p == MAP_FAILED) { perror("mmap"); exit(2); }
  close(fd); return (const uint8_t *)p;
}
static Q *read_queries(const char *path, long *nq) {
  FILE *f = fopen(path, "r"); if (!f) { perror(path); exit(2); }
  size_t cap = 4096, cnt = 0; Q *q = malloc(cap * sizeof(Q)); char *line = NULL; size_t lc = 0; ssize_t r;
  while ((r = getline(&line, &lc, f)) > 0) {
    if (line[r - 1] == '\n') line[--r] = 0;
    char *t1 = strchr(line, '\t'); if (!t1) continue; char *t2 = strchr(t1 + 1, '\t'); if (!t2) continue;
    if (cnt == cap) { cap *= 2; q = realloc(q, cap * sizeof(Q)); }
    q[cnt].idx = atol(line); q[cnt].pat = strdup(t2 + 1); q[cnt].len = strlen(t2 + 1); q[cnt].count = 0; q[cnt].hash = 0; cnt++;
  }
  fclose(f); *nq = (long)cnt; return q;
}
static void write_answers(const char *path, Q *q, long nq) {
  FILE *o = fopen(path, "w"); if (!o) { perror(path); exit(2); }
  for (long i = 0; i < nq; i++) fprintf(o, "%ld\t%lld\t%016llx\n", q[i].idx, (long long)q[i].count, (unsigned long long)q[i].hash);
  fclose(o);
}
/* compare the pattern with the suffix at pos: <0 the suffix is smaller than the pattern (or a proper prefix of it), 0 the pattern is a prefix of the suffix, >0 the suffix is larger */
static int cmp_suffix(const uint8_t *T, int64_t n, int64_t pos, const char *p, size_t L) {
  size_t avail = (size_t)(n - pos), m = avail < L ? avail : L; int c = memcmp(T + pos, p, m);
  if (c) return c; return avail < L ? -1 : 0;
}
int main(int argc, char **argv) {
  if (argc < 5 || (argv[1][0] != 'a' && argv[1][0] != 'b')) { fprintf(stderr, "usage: g2_oracle a|b <text> <queries.tsv> <answers>\n"); return 2; }
  size_t tn; const uint8_t *T = map_file(argv[2], &tn); int64_t n = (int64_t)tn; long nq; Q *q = read_queries(argv[3], &nq);
  double t0 = now();
  if (argv[1][0] == 'a') {
    int32_t *SA = malloc((size_t)n * 4); if (!SA) { puts("OUT_OF_MEMORY"); return 4; }
    if (libsais(T, SA, (int32_t)n, 0, NULL) != 0) { puts("libsais failed"); return 4; }
    printf("oracle a: libsais SA of %lld symbols in %.1f s\n", (long long)n, now() - t0);
    for (long k = 0; k < nq; k++) {
      int64_t lo = 0, hi = n; /* first rank whose suffix is >= pattern */
      while (lo < hi) { int64_t mid = (lo + hi) / 2; if (cmp_suffix(T, n, SA[mid], q[k].pat, q[k].len) < 0) lo = mid + 1; else hi = mid; }
      int64_t start = lo; hi = n; /* first rank whose suffix does not start with the pattern */
      while (lo < hi) { int64_t mid = (lo + hi) / 2; if (cmp_suffix(T, n, SA[mid], q[k].pat, q[k].len) <= 0) lo = mid + 1; else hi = mid; }
      q[k].count = lo - start; uint64_t h = 0; for (int64_t r = start; r < lo; r++) h += mix64((uint64_t)SA[r]); q[k].hash = h;
    }
  } else {
    #pragma omp parallel for schedule(dynamic, 1) num_threads(4)
    for (long k = 0; k < nq; k++) {
      const uint8_t *cur = T; const uint8_t *end = T + n; int64_t c = 0; uint64_t h = 0;
      while (cur < end) { const uint8_t *hit = memmem(cur, (size_t)(end - cur), q[k].pat, q[k].len); if (!hit) break; c++; h += mix64((uint64_t)(hit - T)); cur = hit + 1; }
      q[k].count = c; q[k].hash = h;
    }
  }
  printf("oracle %c: %ld queries in %.1f s\n", argv[1][0], nq, now() - t0);
  write_answers(argv[4], q, nq);
  return 0;
}
