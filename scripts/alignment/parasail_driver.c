/*
 * Line-protocol driver of an installed libparasail (dlopen), used by generate_parasail_cross_oracle.py to record the NEON and AltiVec functions under qemu-user and by generate_parasail_ssw_oracle.py
 * for the SSW-emulation functions (natively and under qemu-user with older x86 processors, whose instruction set the library's dispatcher then takes).
 * Input, one case per line: function matrix match mismatch open gap s1 s2   (matrix: a built-in name, m:LETTERS for parasail_matrix_create, or p:LETTERS:v,v,... for parasail_matrix_pssm_create,
 * one value per letter and query position; function: ssw for parasail_ssw, ssw_0 / ssw_1 / ssw_2 for parasail_ssw_init with that score_size and parasail_ssw_profile). The query of an ssw case is
 * handed over as a NUL-terminated string between 4096 bytes SSW_FILL (environment; default '#') on both sides: a result that depends on them comes from a read outside the query.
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
typedef struct { uint16_t score1; int32_t ref_begin1, ref_end1, read_begin1, read_end1; uint32_t *cigar; int32_t cigarLen; } ssw_t;
static void *lib;
static void *sym(const char *n) { void *p = dlsym(lib, n); if (!p) { fprintf(stderr, "no %s\n", n); exit(3); } return p; }
static void *matrix(char *spec, int match, int mismatch)
{
    void *(*mcreate)(const char *, int, int) = sym("parasail_matrix_create");
    void *(*mlookup)(const char *) = sym("parasail_matrix_lookup");
    if (spec[0] == 'm' && spec[1] == ':') return mcreate(spec + 2, match, mismatch);
    if (spec[0] == 'p' && spec[1] == ':') {
        void *(*pssm)(const char *, const int *, int) = sym("parasail_matrix_pssm_create");
        static int values[1 << 16];
        char *alphabet = spec + 2, *p = strchr(alphabet, ':');
        int n = 0, size;
        *p++ = 0;
        size = strlen(alphabet);
        while (*p) { values[n++] = (int)strtol(p, &p, 10); if (*p == ',') p++; }
        return pssm(alphabet, values, n / size);
    }
    return mlookup(spec);
}
static void ssw(const char *name, const char *s1, const char *s2, int open, int gap, const void *m)
{
    ssw_t *(*one)(const char *, int, const char *, int, int, int, const void *) = sym("parasail_ssw");
    void *(*init)(const char *, int, const void *, int8_t) = sym("parasail_ssw_init");
    ssw_t *(*profile)(const void *, const char *, int, int, int) = sym("parasail_ssw_profile");
    ssw_t *r;
    static char padded[4096 + 30000 + 4096];
    const char *fill = getenv("SSW_FILL");
    size_t n1 = strlen(s1);
    memset(padded, fill ? fill[0] : '#', sizeof padded);
    memcpy(padded + 4096, s1, n1 + 1);
    s1 = padded + 4096;
    if (name[3] == '_') r = profile(init(s1, strlen(s1), m, (int8_t)(name[4] - '0')), s2, strlen(s2), open, gap);
    else r = one(s1, strlen(s1), s2, strlen(s2), open, gap, m);
    if (!r) { puts("NULL"); fflush(stdout); return; }
    printf("score=%u rb=%d re=%d qb=%d qe=%d cigar=", r->score1, r->ref_begin1, r->ref_end1, r->read_begin1, r->read_end1);
    for (int k = 0; k < r->cigarLen; k++) printf("%u,", r->cigar[k]);
    putchar('\n');
    fflush(stdout);
}
int main(int argc, char **argv)
{
    static char line[1 << 20];
    lib = dlopen(argv[1], RTLD_NOW);
    if (!lib) { fprintf(stderr, "%s\n", dlerror()); return 2; }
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
        static char name[128], mx[1 << 19], s1[30000], s2[30000];
        int ma, mi, o, g;
        if (sscanf(line, "%127s %524287s %d %d %d %d %29999s %29999s", name, mx, &ma, &mi, &o, &g, s1, s2) != 8) return 4;
        void *m = matrix(mx, ma, mi);
        if (strncmp(name, "ssw", 3) == 0) { ssw(name, s1, s2, o, g, m); continue; }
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
