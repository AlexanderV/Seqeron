# hand-derived cases of OncologyAnalyzer_ArribaGenomicSupportMismappers_Tests, printed in the harness format so that the real code confirms them
def dna(n, seed):
    r = []; x = seed
    for _ in range(n): x = (x * 1103515245 + 12345) & 0x7fffffff; r.append("ACGT"[(x >> 16) & 3])
    return "".join(r)
out = []
def gs(genes, fus, lines, cov=(), maxdist=100000, maxitd=100, contigs=(("1", 5000000), ("2", 5000000))):
    out.append("CASE GS")
    for i, (n, l) in enumerate(contigs): out.append(f"CONTIG {i} {n} {l}")
    out.append(f"PAR maxdist {maxdist}"); out.append(f"PAR maxitd {maxitd}")
    out.extend("GENE " + g for g in genes); out.extend("CV " + c for c in cov); out.extend(f"FUS {i} {f}" for i, f in enumerate(fus)); out.extend("BP " + l for l in lines)
# 0: parser examples (documentation/04-Input-files.md and VCF 4.2 section 5.4)
gs(["0 0 10 100 1 1 0"], [], ["1:54420491\t6:9248349\t+\t-", "20:46703288\t20:46734546\t-\t+", "17:61499820\t20:45133874\t+\t+", "3:190967119\t7:77868317\t-\t-",
    "2\t321681\tbnd_W\tG\tG]17:198982]\t6\tPASS\tSVTYPE=BND", "2\t321682\tbnd_V\tT\t]13:123456]T\t6\tPASS\tSVTYPE=BND", "13\t123456\tbnd_U\tC\tC[2:321682[\t6\tPASS\tSVTYPE=BND",
    "13\t123457\tbnd_X\tA\t[17:198983[A\t6\tPASS\tSVTYPE=BND", "17\t198982\tbnd_Y\tA\tA]2:321681]\t6\tPASS\tSVTYPE=BND", "17\t198983\tbnd_Z\tC\t[13:123457[C\t6\tPASS\tSVTYPE=BND",
    "2\t2827694\trs1\tC\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2827762", "2\t100\t.\tN\t<INV>\t.\tPASS\tSVTYPE=INV;END=200", "2\t100\t.\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=200", "2\t100\t.\tN\t<DEL>\t.\t.\tSVTYPE=DEL;END=200",
    "2\t321681\t.\tG\tG.\t6\tPASS\tSVTYPE=BND", "2\t100\t.\tN\t<INS>\t.\tPASS\tSVTYPE=INS;END=100"], contigs=[(str(i), 40) for i in range(1, 21)])
G = ["0 0 1000 5000 1 1 0", "1 1 1000 5000 1 1 0"]
def f(d1, d2, b1=3000, b2=3000, s=(5, 5, 5), sp=(1, 1), ex=(1, 1), flt="-", ev=0.0, cl=(-1, -1), g=(0, 1), c=(0, 1), n=(0, 0, 0)):
    return f"{g[0]} {g[1]} {c[0]} {c[1]} {b1} {b2} {d1} {d2} {s[0]} {s[1]} {s[2]} {sp[0]} {sp[1]} {ex[0]} {ex[1]} {flt} {ev} {cl[0]} {cl[1]} {n[0]} {n[1]} {n[2]}"
# 1..4: tolerance of breakpoint 1 and 2 (upstream 4 / 5, downstream 5 / 5): genomic 0-based position = 1-based - 1
for off in (4, 5): gs(G, [f(1, 0)], [f"1:{3000 + off + 1}\t2:3101\t-\t+"])
for off in (5, 6): gs(G, [f(1, 0)], [f"1:2901\t2:{3000 - off + 1}\t-\t+"])
for off in (5, 6): gs(G, [f(0, 0)], [f"1:{3000 - off + 1}\t2:3101\t+\t+"])
# downstream breakpoint 1: only the nearest genomic position is examined; upstream: all
gs(G, [f(0, 0), f(1, 0)], ["1:3101\t2:900000\t+\t+", "1:3201\t2:3101\t+\t+", "1:2901\t2:900000\t-\t+", "1:2801\t2:3101\t-\t+"])
# limits: gene end + max distance
gs(G, [f(0, 1)], ["1:6001\t2:3001\t+\t-"], maxdist=1000); gs(G, [f(0, 1)], ["1:6002\t2:3001\t+\t-"], maxdist=1000)
# same-contig consistency checks at their limits: ITD (distance < max_itd_length), deletion, inversions
S = ["0 0 1000 5000 1 1 0"]
def same(d1, d2, b1, b2): return [f(d1, d2, b1, b2, g=(0, 0), c=(0, 0))]
for off in (99, 100): gs(S, same(1, 0, 3000, 3050), [f"1:{3000 - off + 1}\t1:3061\t-\t+"]); gs(S, same(1, 0, 3000, 3050), [f"1:2991\t1:{3050 + off + 1}\t-\t+"])
for g1 in (3999, 4000): gs(S, same(0, 1, 3000, 4000), [f"1:{g1 + 1}\t1:4003\t+\t-"])
for g2 in (3000, 3001): gs(S, same(0, 1, 3000, 4000), [f"1:2996\t1:{g2 + 1}\t+\t-"])
for g2 in (3000, 3001): gs(S, same(1, 1, 3000, 4000), [f"1:2996\t1:{g2 + 1}\t-\t-"])
for g1 in (3999, 4000): gs(S, same(0, 0, 3000, 4000), [f"1:{g1 + 1}\t1:4003\t+\t+"])
# confidence ladder (genes with disjoint coordinates: breakpoint_overlaps_both_genes ignores the contigs), and the same event with overlapping coordinates
H = ["0 0 1000 5000 1 1 0", "1 1 11000 15000 1 1 0"]
cov = ["0 149 151 100", "1 599 601 100"]
def h(i, **k): return f(0, 1, 3000 + 10 * i, 12000, **{**dict(sp=(1, 0), n=(5, 5, 5)), **k})
gs(H, [h(0), h(1, sp=(0, 0)), h(2, sp=(0, 0), cl=(2900, 12100)), h(3, ev=0.31), h(4, s=(1, 0, 0), n=(1, 0, 0)), h(5, s=(5, 0, 0), n=(5, 0, 0)), h(6, s=(1, 1, 41), n=(1, 1, 41)), h(7, s=(1, 1, 40), n=(1, 1, 40)),
       h(8, ev=0.21), h(9, flt="blacklist"), h(10, s=(1, 1, 0), n=(0, 0, 0))], [], ["0 145 160 100", "1 599 601 100"])
gs(G, [f(0, 1, 3000, 3000, sp=(1, 0), n=(5, 5, 5))], [], ["0 149 151 100", "1 149 151 100"])
# read-through: 10 supporting reads of two kinds and more than 7 % of the coverage
R = ["0 0 1000 5000 1 1 0", "1 0 11000 15000 1 1 0", "2 0 21000 25000 1 1 0"]
def rt(i, **k): return f(0, 1, 3000 + 10 * i, 12000, **{**dict(sp=(1, 1), c=(0, 0)), **k})
gs(R, [rt(0, s=(5, 5, 0), n=(5, 5, 0)), rt(1, s=(5, 4, 1), n=(5, 4, 1)), rt(2, s=(5, 4, 0), n=(5, 4, 0))], [], ["0 145 160 100"])
gs(R, [rt(0, s=(5, 4, 0), n=(5, 4, 0)), rt(1, s=(1, 1, 0), n=(1, 1, 0), g=(0, 2)).replace(" 12000 ", " 22000 ")], [], ["0 145 160 100"])
# thresholds of the supporting fraction of the coverage: 0.07 (read-through), 0.15 (internal tandem duplication), 0.01 (single precision: 10/1000 < 0.01)
for v in (142, 143): gs(R, [rt(0, s=(5, 5, 0), n=(5, 5, 0))], [], [f"0 145 160 {v}"])
for v in (66, 67): gs(S, [f(1, 0, 3000, 3050, s=(5, 5, 0), sp=(0, 0), ex=(1, 1), g=(0, 0), c=(0, 0), n=(5, 5, 0))], [], [f"0 145 160 {v}"])
for v in (999, 1000): gs(H, [h(0, s=(5, 5, 0), n=(5, 5, 0))], [], [f"0 145 160 {v}"])
# excellent support: more than 20 + 20 split reads and more than 60 reads, not spliced
gs(H, [h(0, s=(21, 21, 19), sp=(0, 0), n=(21, 21, 19)), h(1, s=(21, 21, 18), sp=(0, 0), n=(21, 21, 18)), h(2, s=(20, 21, 40), sp=(0, 0), n=(20, 21, 40))], [])
# filter and recovery
gs(G, [f(0, 1, 3000 + i, 3000, s=(1, 0, 0), flt=x, cl=(c, c)) for i, (x, c) in enumerate([("-", -1), ("-", 900000), ("end_to_end", 3000), ("end_to_end", -1), ("min_support", 3000), ("mismappers", 3000)])], [])
# mismappers
A, B = dna(1000, 1), dna(1000, 2)
def sub(s, at): return s[:at] + ("A" if s[at] != "A" else "C") + s[at + 1:]
def mm(clips, frac=0.8):
    out.append("CASE MM"); out.append("CONTIG 0 a 1000"); out.append("CONTIG 1 b 1000"); out.append("SEQ 0 " + A); out.append("SEQ 1 " + B)
    for k, v in dict(k=8, gap=0, frac=frac, padding=200).items(): out.append(f"PAR {k} {v}")
    out.append("GENE 0 0 100 900 1 1 0"); out.append("GENE 1 1 100 900 1 1 0"); out.append("EXON 0 100 900 0 0 100 900"); out.append("EXON 1 100 900 0 0 100 900")
    for i, cl in enumerate(clips):
        n = len(cl); out.append(f"FRAG r{i} - 3 0 560 609 0 50M {A[560:610]} 1 0 0 500 549 1 {n}S50M {cl + A[500:550]} 1 0 1 300 {300 + n - 1} 1 {n}M50H * 1 1")
    out.append(f"FUS 0 0 1 0 1 500 300 1 0 {len(clips)} 0 0 0 0 1 1 - 0 -1 -1 0 0 0 L1 " + " ".join(f"r{i}" for i in range(len(clips))) + " L2 LD")
true = B[300:330]; own = A[700:730]; own2 = sub(sub(own, 10), 20); own4 = sub(sub(sub(sub(own, 6), 12), 18), 24)
for clips in ([true], [own], [own2], [own4], [B[300:301]], [true, own], [true, true, own], [true, own, own], [A[470:500]], [true, own, own, own], [true, true, own, own, own], [true, own, own, own, own]): mm(clips)
# a run of 3 mismatches is crossed (score 100 - 2*2 - 2*3 = 90 >= 80), a run of 4 ends the extension although 88 would suffice (two isolated mismatches before it keep the jump and the other seeds from helping)
def run(n):
    q = A[600:700]
    for i in [20, 40] + list(range(60, 60 + n)): q = sub(q, i)
    return q
mm([run(3)]); mm([run(4)])
# window end = gene end 900 + read length 72 = 972: 22 bases need 18 matches, the last seed (read position 10) starts at 971 (inside) or 972 (outside)
mm([A[961:983]]); mm([A[962:984]])
# k-mer index: position + k < min(gene end + padding, contig length - 1)
def kq(end, padding, positions):
    mm([true]); i = len(out) - 1
    while not out[i].startswith("CASE"): i -= 1
    for j in range(i, len(out)):
        if out[j].startswith("GENE 0 "): out[j] = f"GENE 0 0 100 {end} 1 1 0"
        elif out[j].startswith("EXON 0 "): out[j] = f"EXON 0 100 {end} 0 0 100 {end}"
        elif out[j].startswith("PAR padding"): out[j] = f"PAR padding {padding}"
    out.extend(f"KQ 0 {A[p:p + 8]}" for p in positions)
kq(800, 0, (99, 100, 791, 792)); kq(800, 50, (49, 50, 841, 842)); kq(900, 200, (0, 990, 991, 992))
print("\n".join(out))
