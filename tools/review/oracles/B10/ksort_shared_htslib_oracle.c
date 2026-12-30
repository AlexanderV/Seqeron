/* Oracle for BwaKsort (ks_introsort / ks_combsort) with the distro htslib ksort.h (apt libhts-dev).
 * stdin: cases "n key0 ... key(n-1)"; stdout per case: "<calls> <FNV-1a of the (id,id) comparator sequence> <ids in output order>".
 * Build: gcc -O1 -o ksort_oracle ksort_shared_htslib_oracle.c -lhts */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <htslib/ksort.h>

typedef struct { int key, id; } item_t;
static uint64_t h, calls;
static void mix(int v) { h = (h ^ (uint64_t)(uint32_t)v) * 1099511628211ULL; }
static int lt_log(item_t a, item_t b) { ++calls; mix(a.id); mix(b.id); return a.key < b.key; }
KSORT_INIT(item, item_t, lt_log)

int main(void)
{
    int n;
    while (scanf("%d", &n) == 1) {
        item_t *a = malloc((n ? n : 1) * sizeof *a);
        for (int i = 0; i < n; ++i) { if (scanf("%d", &a[i].key) != 1) return 1; a[i].id = i; }
        h = 14695981039346656037ULL; calls = 0;
        if (n > 0) ks_introsort(item, n, a);
        printf("%llu %llu", (unsigned long long)calls, (unsigned long long)h);
        for (int i = 0; i < n; ++i) printf(" %d", a[i].id);
        printf("\n");
        free(a);
    }
    return 0;
}
