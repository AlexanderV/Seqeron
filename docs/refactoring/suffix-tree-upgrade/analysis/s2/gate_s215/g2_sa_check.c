/* S2.15 gate rows G2.4 and G2.5 (docs/refactoring/suffix-tree-upgrade/PROGRESS-S2.md, "S2.15 pre-registered gate rows").
   What it measures: the suffix array and the LCP array of a SESA container against libsais, compared IN FULL (every entry, no sampling):
     G2.4  SA[1..n] of the container (little-endian int32, the section of kind 3 without its first entry SA[0] = n) against libsais() (int32, serial) of the same text file;
     G2.5  LCP[1..n] of the container (the section of kind 4, one byte per entry, the overflow section of kind 5 must be absent) against libsais_plcp() + libsais_lcp() of the same text and SA.
   Both arrays are written to a SHA-256 stream in the SAME layout (little-endian int32, n entries) and both hashes are printed, with the number of differing entries and the first difference (index, both values).
   The container is read through mmap; nothing of the product's code is used. The reference is libsais 2.9.1 (commit 1aae6344b8a58f00626f001b1fe33bdbecd5e469) built from the clone in /tmp/stbench/libsais_src (build/liblibsais.a).
   Memory: the text (mapped) + 3 arrays of 4 n bytes (6 GB at n = 5x10^8). Exit code 0 = no difference at all, 1 = a difference, 3 = a layout that this checker does not read.
   Build:  gcc -O3 -Wno-deprecated-declarations -I <libsais>/include g2_sa_check.c <libsais>/build/liblibsais.a -fopenmp -lcrypto -o g2_sa_check
   Run:    g2_sa_check <text file> <container> */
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
#include <openssl/sha.h>
#include "libsais.h"

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + t.tv_nsec * 1e-9; }
static const uint8_t *map_file(const char *path, size_t *len) {
  int fd = open(path, O_RDONLY); if (fd < 0) { perror(path); exit(2); }
  struct stat st; fstat(fd, &st); *len = (size_t)st.st_size;
  void *p = mmap(NULL, *len, PROT_READ, MAP_SHARED, fd, 0); if (p == MAP_FAILED) { perror("mmap"); exit(2); }
  madvise(p, *len, MADV_SEQUENTIAL); close(fd); return (const uint8_t *)p;
}
static void hex(const unsigned char *d, char *out) { for (int i = 0; i < 32; i++) sprintf(out + 2 * i, "%02x", d[i]); }

int main(int argc, char **argv) {
  if (argc < 3) { fprintf(stderr, "usage: g2_sa_check <text file> <container>\n"); return 2; }
  size_t tn, cn; const uint8_t *T = map_file(argv[1], &tn); const uint8_t *C = map_file(argv[2], &cn);
  if (memcmp(C, "\x89SESA\r\n\x1a", 8) != 0) { fprintf(stderr, "not a SESA container\n"); return 3; }
  int64_t n = *(const int64_t *)(C + 16), toff = *(const int64_t *)(C + 40); int32_t count = *(const int32_t *)(C + 48);
  printf("text_bytes %zu container_bytes %zu header_n %lld sections %d\n", tn, cn, (long long)n, count);
  if ((int64_t)tn != n) { printf("TEXT_LENGTH_MISMATCH text %zu header %lld\n", tn, (long long)n); return 1; }
  int64_t sa_off = -1, lcp_off = -1, lcp_len = 0, ovf_len = 0; int32_t lcp_elem = 0, lcp_codec = -1;
  for (int i = 0; i < count; i++) {
    const uint8_t *e = C + toff + 64 * (int64_t)i; int32_t kind = *(const int32_t *)e; int64_t off = *(const int64_t *)(e + 8), len = *(const int64_t *)(e + 16);
    if (kind == 3) sa_off = off;
    if (kind == 4) { lcp_off = off; lcp_len = len; lcp_elem = *(const int32_t *)(e + 32); lcp_codec = *(const int32_t *)(e + 36); }
    if (kind == 5) ovf_len = len;
  }
  if (sa_off < 0 || lcp_off < 0) { printf("SECTION_MISSING sa %lld lcp %lld\n", (long long)sa_off, (long long)lcp_off); return 3; }
  printf("sa_offset %lld lcp_offset %lld lcp_length %lld lcp_elem %d lcp_codec %d overflow_section_bytes %lld\n", (long long)sa_off, (long long)lcp_off, (long long)lcp_len, lcp_elem, lcp_codec, (long long)ovf_len);
  if (lcp_len != n + 1 || ovf_len != 0) { printf("LCP_LAYOUT_NOT_READ (n+1 one-byte entries and no overflow section expected)\n"); return 3; }
  const int32_t *saC = (const int32_t *)(C + sa_off); /* saC[0] = n, saC[1..n] = the suffix positions */
  const uint8_t *lcpC = C + lcp_off;
  int exitc = 0;
  /* ---- G2.4 ---- */
  int32_t *SA = (int32_t *)malloc((size_t)n * 4); if (!SA) { puts("OUT_OF_MEMORY"); return 4; }
  double t0 = now(); int32_t rc = libsais(T, SA, (int32_t)n, 0, NULL); double t1 = now();
  if (rc != 0) { printf("libsais rc %d\n", rc); return 4; }
  printf("libsais_sa n %lld seconds %.3f\n", (long long)n, t1 - t0);
  printf("container_SA[0] %d (expected n %lld)\n", saC[0], (long long)n);
  if ((int64_t)saC[0] != n) { exitc = 1; puts("SA0_DIFFERS"); }
  int64_t diff = 0, first = -1; int32_t fa = 0, fb = 0;
  for (int64_t i = 0; i < n; i++) if (SA[i] != saC[i + 1]) { if (first < 0) { first = i; fa = saC[i + 1]; fb = SA[i]; } diff++; }
  unsigned char d1[32], d2[32]; char h1[65], h2[65];
  SHA256((const unsigned char *)(saC + 1), (size_t)n * 4, d1); SHA256((const unsigned char *)SA, (size_t)n * 4, d2); hex(d1, h1); hex(d2, h2);
  printf("G2.4 sa_entries %lld differing %lld first_difference_index %lld container %d libsais %d\n", (long long)n, (long long)diff, (long long)first, fa, fb);
  printf("G2.4 container_sa_sha256 %s\nG2.4 libsais_sa_sha256   %s\nG2.4 sa_hashes_equal %d\n", h1, h2, strcmp(h1, h2) == 0);
  if (diff) exitc = 1;
  /* ---- G2.5 ---- */
  int32_t *PLCP = (int32_t *)malloc((size_t)n * 4), *LCP = (int32_t *)malloc((size_t)n * 4); if (!PLCP || !LCP) { puts("OUT_OF_MEMORY"); return 4; }
  t0 = now(); rc = libsais_plcp(T, SA, PLCP, (int32_t)n); if (rc == 0) rc = libsais_lcp(PLCP, SA, LCP, (int32_t)n); t1 = now();
  if (rc != 0) { printf("libsais_lcp rc %d\n", rc); return 4; }
  printf("libsais_lcp seconds %.3f (libsais LCP[0] = %d)\n", t1 - t0, LCP[0]);
  int64_t ldiff = 0, lfirst = -1; int32_t la = 0, lb = 0; int32_t maxl = 0;
  SHA256_CTX ctx; SHA256_Init(&ctx);
  enum { B = 1 << 20 }; int32_t *buf = (int32_t *)malloc(B * 4);
  for (int64_t base = 0; base < n; base += B) {
    int64_t m = n - base < B ? n - base : B;
    for (int64_t j = 0; j < m; j++) { int32_t v = lcpC[1 + base + j]; buf[j] = v; if (v != LCP[base + j]) { if (lfirst < 0) { lfirst = base + j; la = v; lb = LCP[base + j]; } ldiff++; } if (LCP[base + j] > maxl) maxl = LCP[base + j]; }
    SHA256_Update(&ctx, buf, (size_t)m * 4);
  }
  SHA256_Final(d1, &ctx); SHA256((const unsigned char *)LCP, (size_t)n * 4, d2); hex(d1, h1); hex(d2, h2);
  printf("G2.5 lcp_entries %lld differing %lld first_difference_index %lld container %d libsais %d max_lcp %d (a value of 255 or more would need the overflow section)\n", (long long)n, (long long)ldiff, (long long)lfirst, la, lb, maxl);
  printf("G2.5 container_lcp_sha256 %s\nG2.5 libsais_lcp_sha256   %s\nG2.5 lcp_hashes_equal %d\ncontainer_LCP[0] %d\n", h1, h2, strcmp(h1, h2) == 0, lcpC[0]);
  if (ldiff) exitc = 1;
  printf("RESULT %s\n", exitc == 0 ? "NO DIFFERENCE" : "DIFFERENCE");
  return exitc;
}
