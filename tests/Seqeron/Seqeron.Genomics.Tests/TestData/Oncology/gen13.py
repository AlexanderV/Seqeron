"""Random gene models + fusion breakpoints for the Arriba v2.5.1 / AGFusion 1.5.0 oracles of ONCO-FUSION-003 (A1-14, A1-31).
usage: gen13.py <seed> <cases> <outdir>
Writes genome.fa, genes.gtf (contigs c<k>: all isoforms; contigs c<k>i<j>: the same bases with isoform j only, as a gene of its own, used for
the per-isoform oracle), domains.gff3, cases.tsv (0-based positions), transcripts.fa + agf.gtf (AGFusion / pyensembl)."""
import random, sys, os
seed, ncase, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
NG = int(sys.argv[4]) if len(sys.argv) > 4 else 10
rng = random.Random(seed); os.makedirs(out, exist_ok=True)
COMP = str.maketrans("ACGT", "TGCA"); rc = lambda s: s.translate(COMP)[::-1]
NT = os.environ.get("NT", "ACGT")                 # alphabet of non-coding bases (ACG: no stop codon outside the CDS)
rnd = lambda n: "".join(rng.choice(NT) for _ in range(n))
STOPS = ("TAA", "TAG", "TGA")
CODONS = [a+b+c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a+b+c not in STOPS]
genes = []; fa = []; gtf = []; agf = []; tfa = []
def spliced(g, exons): return "".join(g[a:b+1] for a, b in exons)
for gi in range(NG):
    plus = gi % 2 == 0
    cds = "ATG" + "".join(rng.choice(CODONS) for _ in range(rng.randint(30, 90))) + rng.choice(STOPS)
    u5, u3 = rng.randint(15, 60), rng.randint(20, 80)
    mrna = rnd(u5) + cds + rnd(u3); L = len(mrna); nex = rng.randint(3, 7)
    while True:
        cuts = sorted(rng.sample(range(8, L - 8), nex - 1))
        if all(b - a >= 8 for a, b in zip([0] + cuts, cuts + [L])): break
    # everything is generated on the sense strand and reverse-complemented for '-' genes
    g = rnd(rng.randint(100, 200)); base = []
    for i, (a, b) in enumerate(zip([0] + cuts, cuts + [L])):
        base.append((len(g), len(g) + b - a - 1)); g += mrna[a:b]
        if i < nex - 1: g += rnd(rng.randint(20, 120))
    g += rnd(rng.randint(100, 200))
    s0 = next(p for p in (q for a, b in base for q in range(a, b + 1)) if spliced(g, base)[u5:u5+3] == "ATG" and True)
    pos = [q for a, b in base for q in range(a, b + 1)]; atg = pos[u5]
    iso = [list(base)]
    for _ in range(rng.randint(1, 3)):
        e = list(base); kind = rng.randrange(5)
        if kind == 0 and len(e) > 3: del e[rng.randrange(1, len(e) - 1)]
        elif kind == 1: e = e[rng.randrange(1, len(e) - 1):]
        elif kind == 2: e = e[:rng.randrange(2, len(e) + 1)]
        elif kind == 3:
            k = rng.randrange(len(e)); a, b = e[k]; d = rng.randint(1, 6)
            e[k] = (a + d, b) if rng.random() < .5 and k > 0 else (a, b - d)
            if e[k][1] - e[k][0] < 2: e[k] = (a, b)
        else:
            k = rng.randrange(len(e) - 1); e[k:k+2] = [(e[k][0], e[k+1][1])]      # retained intron
        if e not in iso: iso.append(e)
    trs = []
    for e in iso:
        m = spliced(g, e); p = [q for a, b in e for q in range(a, b + 1)]
        t = dict(ex=e, cds=None, start=None, stop=None, phase=0)
        if atg in p and m[p.index(atg):p.index(atg)+3] == "ATG" and rng.random() < .93:
            s = p.index(atg); k = s
            while k + 3 <= len(m) and m[k:k+3] not in STOPS: k += 3
            if k > s:
                t["start"] = p[s:s+3]
                if k + 3 <= len(m): t["cds"], t["stop"] = p[s:k], p[k:k+3]
                else: t["cds"] = p[s:len(m)]
        elif rng.random() < .4:                                                   # 5'-incomplete CDS without start codon
            t["phase"] = rng.randrange(3); t["cds"] = p[:max(6, 2 * len(p) // 3)]
        trs.append(t)
    G = len(g)
    if not plus:
        g = rc(g); f = lambda q: G - 1 - q
        for t in trs:
            t["ex"] = [(f(b), f(a)) for a, b in t["ex"]]
            for k in ("cds", "start", "stop"):
                if t[k]: t[k] = [f(q) for q in t[k]]
    sgn = "+" if plus else "-"
    def runs(ps):
        r = []; 
        for q in sorted(ps):
            if r and q == r[-1][1] + 1: r[-1][1] = q
            else: r.append([q, q])
        return r if plus else r[::-1]
    def rows(contig, gid, gname, tid, t, dst):
        att = f'gene_id "{gid}"; transcript_id "{tid}"; gene_name "{gname}"; gene_biotype "protein_coding"; transcript_biotype "protein_coding"; protein_id "P{tid}";'
        lo, hi = min(a for a, _ in t["ex"]), max(b for _, b in t["ex"])
        dst.append(f"{contig}\tsrc\ttranscript\t{lo+1}\t{hi+1}\t.\t{sgn}\t.\t{att}")
        for n, (a, b) in enumerate(t["ex"], 1):
            dst.append(f'{contig}\tsrc\texon\t{a+1}\t{b+1}\t.\t{sgn}\t.\t{att} exon_number "{n}"; exon_id "E{tid}_{n}";')
        exn = lambda q: next(n for n, (a, b) in enumerate(t["ex"], 1) if a <= q <= b)
        for feat in ("cds", "start", "stop"):
            if not t[feat]: continue
            done = 0
            for a, b in [r for n, (x, y) in enumerate(t["ex"], 1) for r in runs([q for q in t[feat] if x <= q <= y])]:
                ph = (t["phase"] - done) % 3 if feat == "cds" else 0; done += b - a + 1
                dst.append(f'{contig}\tsrc\t{dict(cds="CDS",start="start_codon",stop="stop_codon")[feat]}\t{a+1}\t{b+1}\t.\t{sgn}\t{ph}\t{att} exon_number "{exn(a)}";')
    gid, gname, contig = f"ENSG{gi:05d}.{rng.randint(1,9)}", f"G{gi}", f"chr{gi}"
    lo, hi = min(a for t in trs for a, _ in t["ex"]), max(b for t in trs for _, b in t["ex"])
    gtf.append(f'{contig}\tsrc\tgene\t{lo+1}\t{hi+1}\t.\t{sgn}\t.\tgene_id "{gid}"; gene_name "{gname}";')
    agf.append(f'{gi+1}\tsrc\tgene\t{lo+1}\t{hi+1}\t.\t{sgn}\t.\tgene_id "{gname}"; gene_name "{gname}"; gene_biotype "protein_coding";')
    order = list(range(len(trs))); rng.shuffle(order)
    for j in order:
        tid = f"T{gi}x{j}"; rows(contig, gid, gname, tid, trs[j], gtf); rows(str(gi+1), gname, gname, tid, trs[j], agf)
        ss = spliced(g, sorted(trs[j]["ex"])); tfa.append(f">{tid}\n{ss if plus else rc(ss)}")
        rows(f"{contig}i{j}", f"I{tid}", f"I{tid}", tid + "i", trs[j], gtf); fa.append(f">{contig}i{j}\n{g}")
    # overlapping non-coding neighbour: splits Arriba's exon index
    if rng.random() < .7:
        a = rng.randint(10, G // 2); b = rng.randint(a + 30, G - 10); m1 = rng.randint(a + 5, b - 20)
        s2 = rng.choice("+-"); att = f'gene_id "ENSG9{gi:04d}"; transcript_id "N{gi}"; gene_name "NC{gi}"; gene_biotype "lncRNA";'
        ex2 = [(a, m1), (m1 + 10, b)]
        for x, y in ex2: gtf.append(f"{contig}\tsrc\texon\t{x+1}\t{y+1}\t.\t{s2}\t.\t{att}")
        genes.append(dict(name=f"NC{gi}", plus=s2 == "+", iso=[ex2], G=G, lo=a, hi=b, nc=True, contig=contig))
    genes.append(dict(name=gname, plus=plus, iso=[sorted(t["ex"]) for t in trs], G=G, lo=lo, hi=hi, nc=False, contig=contig, gid=gid, trs=trs))
    fa.append(f">{contig}\n{g}")
open(f"{out}/genome.fa", "w").write("\n".join(fa) + "\n"); open(f"{out}/genes.gtf", "w").write("\n".join(gtf) + "\n")
open(f"{out}/agf.gtf", "w").write("\n".join(agf) + "\n"); open(f"{out}/transcripts.fa", "w").write("\n".join(tfa) + "\n")
# domains
NAMES = ["Protein kinase domain", "WD domain%2C G-beta repeat", "SH2 domain", "a|b", "100%25 odd%", "%C3%A9 dom", "Zinc finger%2C C2H2 type", "zf", "B%7CC", "tab%09x", "SH3 domain"]
dom = ["##gff-version 3"]
coding = [g for g in genes if not g["nc"]]
for g in coding:
    for _ in range(rng.randint(2, 9)):
        nm = rng.choice(NAMES); hid = rng.random(); gid = g["gid"].split(".")[0]
        if hid < .15: gid += ".77"
        elif hid < .25: gid = "ENSGUNKNOWN"
        gn = g["name"] if hid > .05 else "NOSUCHGENE"
        for _ in range(rng.randint(1, 4)):
            a = rng.randint(max(1, g["lo"] - 15), g["hi"]); b = min(g["G"] - 1, a + rng.choice([0, 2, 10, 30, 80, 200]))
            c = g["contig"] if rng.random() < .5 else g["contig"][3:]
            if rng.random() < .03: c = "chrUn"
            attrs = [f"Name={nm}", "color=#0000FF", f"gene_id={gid}", f"gene_name={gn}", "protein_domain_id=PF00069"]
            if rng.random() < .04: del attrs[rng.choice([0, 2, 3])]
            dom.append(f"{c}\tpfam\tprotein_domain\t{a+1}\t{b+1}\t0\t{'+' if g['plus'] else '-'}\t.\t{';'.join(attrs)}")
open(f"{out}/domains.gff3", "w").write("\n".join(dom) + "\n")
# cases
STRANDS = os.environ.get("STRANDS") == "1"
LANDMARKS = os.environ.get("LANDMARKS") == "1"    # junctions on the first / last base of CDS and UTRs and in introns
def landmark(g):
    t = rng.choice([t for t in g["trs"] if t["cds"] and t["stop"]] or g["trs"]); ps = [q for a, b in sorted(t["ex"]) for q in range(a, b + 1)]
    if not g["plus"]: ps.reverse()
    if not t["cds"] or not t["stop"]: return rng.choice(ps)
    i, j = ps.index(t["cds"][0]), ps.index(t["stop"][-1]); introns = [q for q in range(min(ps), max(ps)) if q not in set(ps)]
    return rng.choice([ps[i], ps[max(i - 1, 0)], ps[j], ps[min(j + 1, len(ps) - 1)], ps[rng.randint(0, i)], ps[rng.randint(i, j)], ps[rng.randint(j, len(ps) - 1)], rng.choice(introns or ps)])
def pick(g):
    if LANDMARKS and not g["nc"]: return landmark(g)
    ex = rng.choice(g["iso"]); r = rng.random()
    if r < .3: q = rng.choice(rng.choice(ex)) + rng.choice([0, 0, 0, 0, 1, -1, 2, -2, 3, -3])
    elif r < .8: a, b = rng.choice(ex); q = rng.randint(a, b)
    elif r < .93: q = rng.randint(g["lo"], g["hi"])
    else: q = rng.randint(g["lo"] - 9, g["hi"] + 9)
    return min(max(q, 5), g["G"] - 6)
def segments(g, q, down):
    """read-covered blocks: walk along a random isoform (or intron-retaining) away from the breakpoint"""
    if rng.random() < .3: return "."
    ex = rng.choice(g["iso"]); n = rng.randint(1, 120); ps = [q]; 
    allp = [p for a, b in ex for p in range(a, b + 1)]
    if q in allp: side = [p for p in allp if (p <= q if down else p >= q)]
    else: side = [p for p in range(g["G"]) if (p <= q if down else p >= q)]
    side = sorted(side, reverse=down)[:n]
    r = []
    for p in sorted(side):
        if r and p == r[-1][1] + 1: r[-1][1] = p
        else: r.append([p, p])
    return ",".join(f"{a}-{b}" for a, b in r) or "."
cases = []
for ci in range(ncase):
    a, b = rng.sample(genes, 2)
    if a["nc"] and rng.random() < .8: a = rng.choice([g for g in coding if g is not b])
    if b["nc"] and rng.random() < .8: b = rng.choice([g for g in coding if g is not a])
    p5, p3 = pick(a), pick(b); s5 = int(rng.random() > .04); s3 = int(rng.random() > .04)
    d5 = (a["plus"] == bool(s5)); d3 = (b["plus"] != bool(s3))   # downstream = lower coordinates retained
    strands = []
    if STRANDS:                                                  # any directions and predicted strands; as in predict_fusion_strands the second strand follows from the first
        d5, d3 = rng.random() < .5, rng.random() < .5; x5 = rng.choice("+-+-."); strands = [x5, x5 if x5 == "." or d5 != d3 else "-" if x5 == "+" else "+"]
    nt = "" if rng.random() < .8 else rnd(rng.randint(1, 7))
    cases.append("\t".join(map(str, [ci, a["name"], b["name"], p5, p3, int(d5), int(d3), segments(a, p5, d5), segments(b, p3, d3), nt or "."] + strands)))
open(f"{out}/cases.tsv", "w").write("\n".join(cases) + "\n")
