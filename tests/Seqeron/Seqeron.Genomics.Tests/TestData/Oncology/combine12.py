import gzip, sys
# usage: combine12.py <in.txt> <out.txt> <oracle.tsv.gz>
def split(path, end):
    cases = []; cur = None
    for l in open(path, newline='\n').read().split('\n'):
        if l.startswith('CASE'): cur = []; cases.append(cur); cur.append(l)
        elif l.startswith('ENDCASE'): cur = None
        elif l and cur is not None: cur.append(l)
    return cases
ci = split(sys.argv[1], False); co = split(sys.argv[2], True)
assert len(ci) == len(co), (len(ci), len(co))
hdr = ["# Arriba genomic-support / confidence / mismappers oracle (review 2026-09, B23 WP12, A1-35): real filter_genomic_support.cpp (plus one line that prints every parsed adjacency, instr12.py) and",
       "# unmodified filter_mismappers.cpp of suhrig/arriba v2.5.1 (02bfd7d), g++ -O1, htslib sam.h stubbed; generator gen12.py, harness harness12.cpp. Input lines of a case, then its output lines.",
       "# CASE GS: BP = line of the breakpoint file (verbatim, <CR> = carriage return); CV contig window_from window_to coverage; FUS id g1 g2 c1 c2 bp1 bp2 dir1 dir2 (1 = upstream) split1 split2 disc spliced1 spliced2 exonic1 exonic2",
       "# filter evalue closest1 closest2 list1 list2 listd (sizes) L1 .. L2 .. LD ..; output: PARSED contig1 pos1 dir1 contig2 pos2 dir2 [INV], BAD line, G id closest1 closest2, C id confidence, S id filter.",
       "# CASE MM: SEQ contig sequence; EXON gene start end has_prev has_next coding_start coding_end; FRAG name filter n (contig start end forward cigar sequence ngenes gene..)*n; KQ contig kmer;",
       "# output: ORDER = event ids in the iteration order of fusions_t, KR contig kmer = positions, M id filter split1 split2 disc, F name filter."]
lines = hdr[:]
for a, b in zip(ci, co): lines += a + b[1:] + ["ENDCASE"]
gz = gzip.GzipFile(sys.argv[3], 'wb', 9, mtime=0); gz.write(("\n".join(lines) + "\n").encode()); gz.close()
print(len(ci), "cases")
