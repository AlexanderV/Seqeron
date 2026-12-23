import gzip, sys
# usage: python3 combine9.py in.txt out.txt oracle.tsv.gz
src = open(sys.argv[1]).read().split("\n"); res = open(sys.argv[2]).read().split("\n")
hdr = ["# Arriba v2.5.1 record-level filter oracle (review 2026-09, B23 WP9 / A1-34): the real filter_duplicates.cpp, filter_uninteresting_contigs.cpp,",
       "# filter_inconsistently_clipped.cpp, filter_homopolymer.cpp, filter_small_insert_size.cpp, filter_long_gap.cpp, filter_same_gene.cpp, filter_hairpin.cpp, filter_mismatches.cpp,",
       "# filter_multimappers.cpp and annotation.cpp (make_annotation_index, is_breakpoint_spliced) of suhrig/arriba v2.5.1 (02bfd7d), g++ -O1, htslib sam.h stubbed (harness9.cpp), run on gen9.py cases.",
       "# CASE hp max_overhang mismatch_p pvalue_cutoff nomm; CONTIG id seq; INTERESTING/VIRAL bit masks; GENE id contig start end strand coding; EXON gene start end has_prev has_next coding_start coding_end;",
       "# FRAG name multimapper duplicate; ALN contig start end forward cigar seq n_genes genes...; FUS g1 g2 c1 c2 bp1 bp2 dir1(1=UPSTREAM) dir2 split1 split2 discordant n1 n2 nd fragment-indices...",
       "# STAGE name remaining / FS = Arriba filter_t id of every fragment in map order after that stage (0 = kept) / SPL gene upstream+downstream is_breakpoint_spliced on a grid / FU event filter split1 split2 discordant."]
def cases(lines):
    cur = None
    for l in lines:
        if l.startswith("CASE"):
            if cur is not None: yield cur
            cur = [l]
        elif l == "ENDCASE":
            yield cur; cur = None
        elif cur is not None and l: cur.append(l)
    if cur: yield cur
ci = list(cases(src)); co = list(cases(res))
assert len(ci) == len(co), (len(ci), len(co))
out = list(hdr)
for a, b in zip(ci, co):
    out += a + b[1:] + ["ENDCASE"]
txt = "\n".join(out) + "\n"
gzip.open(sys.argv[3], "wb", 9).write(txt.encode())
print(len(txt))
