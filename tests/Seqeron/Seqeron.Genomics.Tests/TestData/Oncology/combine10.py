import gzip, sys
# usage: combine10.py <in.txt> <out.txt> <oracle.tsv.gz>
inp = open(sys.argv[1]).read().split('\n'); out = open(sys.argv[2]).read().split('\n')
cases_in = []; cur = None
for l in inp:
    if l.startswith('CASE'): cur = [l]; cases_in.append(cur)
    elif l and cur is not None: cur.append(l)
cases_out = []; cur = None
for l in out:
    if l.startswith('CASE'): cur = []
    elif l.startswith('ENDCASE'): cases_out.append(cur); cur = None
    elif cur is not None and l: cur.append(l)
assert len(cases_in) == len(cases_out), (len(cases_in), len(cases_out))
hdr = ["# Arriba coverage-dependent stage oracle (review 2026-09, B23 WP10, A1-35/A1-36): real read_stats.cpp (coverage_t::add_fragment, fragment_starts_here, fragment_ends_here, get_coverage),",
       "# filter_no_coverage.cpp, recover_internal_tandem_duplication.cpp, recover_known_fusions.cpp, filter_blacklisted_ranges.cpp (parse_blacklist_item, matches_blacklist_item, bins),",
       "# filter_viral_contigs.cpp, filter_top_expressed_viral_contigs.cpp, filter_low_coverage_viral_contigs.cpp of suhrig/arriba v2.5.1 (02bfd7d), g++ -O1, htslib sam.h stubbed (bam_cigar_type macro as in htslib).",
       "# CASE kind (COV | EV | VI); CONTIG id name length; GENE id contig start end forward coding dummy name; EXON gene start end has_prev has_next coding_start coding_end;",
       "# READ contig1 pos1 flag1 cigar1 contig2 pos2 flag2 cigar2 is_chimeric (contig2 = -1: single end); FUS id g1 g2 c1 c2 bp1 bp2 dir1 dir2 split1 split2 disc spliced1 spliced2 exonic1 exonic2 anchor1 anchor2 filter",
       "# tstart_gene1 tstart_ambiguous pstrand1_fwd pstrand2_fwd pstrands_ambiguous evalue closest1 closest2 L1 .. L2 ..; BL / KF = blacklist / known-fusion list line verbatim (tab separated); FRAG name filter duplicate;",
       "# VFRAG name filter n (contig ngenes gene..)*n; VSEQ viral contig sequence; VIRAL / INTERESTING contig ids; VREADS mapped viral reads per contig; Q kind contig a b (S/E/C, C: b = 1 upstream);",
       "# output: ORDER = event ids in the iteration order of Arriba's fusions_t (unordered_map) before the stage; W contig window starts ends coverage (non-zero windows), QR query = value, STAGE name remaining, S id filter split1 split2, F name filter."]
lines = hdr[:]
for ci, co in zip(cases_in, cases_out):
    lines += ci + co + ["ENDCASE"]
txt = "\n".join(lines) + "\n"
gzip.open(sys.argv[3], 'wb', 9).write(txt.encode())
print(len(txt))
