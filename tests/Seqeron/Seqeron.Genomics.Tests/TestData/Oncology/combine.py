import json, sys, gzip
parts = [("s", "data/s_ctx.json", "data/s_out.txt"), ("b", "data/b_ctx.json", "data/b_out.txt"), ("c", "data/c_ctx.json", "data/c_out.txt")]
lines = ["# Arriba candidate-level filter oracle (review 2026-09, B23 WP8, A1-9/A1-11): real filter_homologs.cpp, select_best.cpp, merge_adjacent_fusions.cpp,",
         "# filter_relative_support.cpp (estimate_expected_fusions + filter), filter_non_coding_neighbors.cpp, filter_intragenic_both_exonic.cpp, filter_min_support.cpp,",
         "# filter_both_intronic.cpp, filter_short_anchor.cpp, recover_many_spliced.cpp, recover_isoforms.cpp of suhrig/arriba v2.5.1 (02bfd7d), compiled with g++ -O1 and run on random",
         "# gene sets (planted homologous copies, adjacent-breakpoint clusters, ITDs). CASE = mapped_reads padding max_identity evalue_cutoff exonic_fraction min_support min_spliced_events min_anchor max_itd.",
         "# GENE id contig start end forward coding dummy exonic_length; GSEQ id sequence(gene + 400 bp flank); FUS = g1 g2 c1 c2 bp1 bp2 dir1 dir2 split1 split2 discordant spliced1 spliced2 exonic1 exonic2 anchor1 anchor2 n_split_list1 n_split_list2 has_exonic_read (dir 1 = UPSTREAM).",
         "# ORDER = input indices in the iteration order of Arriba's fusions_t (unordered_map); SD = get_spliced_distance; H = is_homolog(a,b); STAGE/S = state after each stage (S idx filter split1 split2 evalue)."]
for _, ctxf, outf in parts:
    ctx = json.load(open(ctxf)); out = open(outf).read().split("\n")
    cases = []; cur = None
    for l in out:
        if l.startswith("CASE"): cur = []
        elif l.startswith("ENDCASE"): cases.append(cur); cur = None
        elif cur is not None and l: cur.append(l)
    assert len(cases) == len(ctx), (len(cases), len(ctx))
    for c, o in zip(ctx, cases):
        lines.append("CASE\t" + c[0][5:].replace(" ", "\t"))
        for l in c[1:]: lines.append(l.replace(" ", "\t"))
        for l in o: lines.append(l.replace(" ", "\t"))
        lines.append("ENDCASE")
txt = "\n".join(lines) + "\n"
open("data/oracle.tsv", "w").write(txt)
gzip.open("data/oracle.tsv.gz", "wb", 9).write(txt.encode())
print(len(txt))
