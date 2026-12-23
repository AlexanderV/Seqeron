/*
 * Line-protocol driver of an installed libparasail (dlopen), used by generate_parasail_cross_oracle.py to record the NEON and AltiVec functions under qemu-user.
 * Input, one case per line: function matrix match mismatch open gap s1 s2   (matrix: a built-in name, or m:LETTERS for parasail_matrix_create)
 * Output, one result per line: key=value fields (the spaces of the traceback comparison line are written as '_'), or NULL.
 */
#include <dlfcn.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef void *(*fn_t)(const char *, int, const char *, int, int, int, const void *);
typedef struct { uint32_t *seq; int len; int beg_query; int beg_ref; } cigar_t;
typedef struct { char *query; char *comp; char *ref; } tb_t;
static void *lib;
static void *sym(const char *n) { void *p = dlsym(lib, n); if (!p) { fprintf(stderr, "no %s\n", n); exit(3); } return p; }
int main(int argc, char **argv)
{
    static char line[1 << 16];
    lib = dlopen(argv[1], RTLD_NOW);
    if (!lib) { fprintf(stderr, "%s\n", dlerror()); return 2; }
    void *(*mcreate)(const char *, int, int) = sym("parasail_matrix_create");
    void *(*mlookup)(const char *) = sym("parasail_matrix_lookup");
    int (*score)(void *) = sym("parasail_result_get_score"), (*eq)(void *) = sym("parasail_result_get_end_query"), (*er)(void *) = sym("parasail_result_get_end_ref");
    int (*sat)(void *) = sym("parasail_result_is_saturated"), (*is_stats)(void *) = sym("parasail_result_is_stats"), (*is_trace)(void *) = sym("parasail_result_is_trace");
    int (*is_table)(void *) = sym("parasail_result_is_table"), (*is_stable)(void *) = sym("parasail_result_is_stats_table");
    int (*is_rc)(void *) = sym("parasail_result_is_rowcol"), (*is_src)(void *) = sym("parasail_result_is_stats_rowcol");
    int (*mat)(void *) = sym("parasail_result_get_matches"), (*sim)(void *) = sym("parasail_result_get_similar"), (*len)(void *) = sym("parasail_result_get_length");
    int *(*table)(void *) = sym("parasail_result_get_score_table"), *(*row)(void *) = sym("parasail_result_get_score_row"), *(*col)(void *) = sym("parasail_result_get_score_col");
    int *(*ltable)(void *) = sym("parasail_result_get_length_table"), *(*lrow)(void *) = sym("parasail_result_get_length_row"), *(*lcol)(void *) = sym("parasail_result_get_length_col");
    cigar_t *(*cigar)(void *, const char *, int, const char *, int, const void *) = sym("parasail_result_get_cigar");
    tb_t *(*tb)(void *, const char *, int, const char *, int, const void *, char, char, char) = sym("parasail_result_get_traceback");
    while (fgets(line, sizeof line, stdin)) {
        /* name matrix match mismatch open gap s1 s2 */
        static char name[128], mx[64], s1[30000], s2[30000];
        int ma, mi, o, g;
        if (sscanf(line, "%127s %63s %d %d %d %d %29999s %29999s", name, mx, &ma, &mi, &o, &g, s1, s2) != 8) return 4;
        void *m = strchr(mx, ':') ? mcreate(strchr(mx, ':') + 1, ma, mi) : mlookup(mx);
        static char full[160];
        snprintf(full, sizeof full, "parasail_%s", name);
        fn_t f = (fn_t)sym(full);
        int n1 = strlen(s1), n2 = strlen(s2);
        void *r = f(s1, n1, s2, n2, o, g, m);
        if (!r) { puts("NULL"); fflush(stdout); continue; }
        int stats = is_stats(r);
        printf("score=%d eq=%d er=%d sat=%d", score(r), eq(r), er(r), !!sat(r));
        if (stats) printf(" m=%d s=%d l=%d", mat(r), sim(r), len(r));
        if (is_table(r) || is_stable(r)) {
            int *t = table(r);
            printf(" table="); for (int k = 0; k < n1 * n2; k++) printf("%d,", t[k]);
            if (stats) { t = ltable(r); printf(" lt="); for (int k = 0; k < n1 * n2; k++) printf("%d,", t[k]); }
        }
        if (is_rc(r) || is_src(r)) {
            int *t = row(r);
            printf(" row="); for (int k = 0; k < n2; k++) printf("%d,", t[k]);
            t = col(r);
            printf(" col="); for (int k = 0; k < n1; k++) printf("%d,", t[k]);
            if (stats) { t = lrow(r); printf(" lr="); for (int k = 0; k < n2; k++) printf("%d,", t[k]); t = lcol(r); printf(" lc="); for (int k = 0; k < n1; k++) printf("%d,", t[k]); }
        }
        if (is_trace(r)) {
            cigar_t *c = cigar(r, s1, n1, s2, n2, m);
            if (c) { printf(" cigar="); for (int k = 0; k < c->len; k++) printf("%u%c", c->seq[k] >> 4, "MIDNSHP=XB"[c->seq[k] & 15]); printf(" bq=%d br=%d", c->beg_query, c->beg_ref); }
            else printf(" cigar=NULL");
            if (eq(r) >= 0 && er(r) >= 0) {
                tb_t *t = tb(r, s1, n1, s2, n2, m, '|', ':', '.');
                if (t) { for (char *p = t->comp; *p; p++) if (*p == ' ') *p = '_'; printf(" tb=%s/%s/%s", t->query, t->comp, t->ref); }
            }
        }
        putchar('\n');
        fflush(stdout);
    }
    return 0;
}
