import random, sys
seed = int(sys.argv[1]); n_gs = int(sys.argv[2]); n_mm = int(sys.argv[3])
rng = random.Random(seed)
out = []
def rnd(n): return "".join(rng.choice("ACGT") for _ in range(n))
def ri(a, b): return rng.randint(a, max(a, b))
RC = str.maketrans("ACGT", "TGCA")
def rc(s): return s.translate(RC)[::-1]
def mutate(s, m): return "".join(rng.choice([b for b in "ACGT" if b != c]) if rng.random() < m else c for c in s)

# ---------------------------------------------------------------- genomic support
GSCONTIGS = [("1", 3000000), ("2", 900000), ("HLA:1", 60000), ("MT", 20000), ("X", 300000), ("NC_1", 40000)]
FIL = ["-"] * 9 + ["end_to_end", "intronic", "mismappers", "no_coverage", "in_vitro", "relative_support", "min_support", "blacklist", "homologs"]
MALFORMED = ["garbage", "1:100\t2:200\t+", "1:100\t2:200\tup\tdown", "1:100\t99:200\t+\t-", "1:x\t2:200\t+\t-", "1:100x\t2:5\t+\t+", ":5\t1:7\t+\t+", "1:\t2:5\t+\t-", "1: 5\t2:5\t+\t-", "1\t2\t+\t-",
    "1\t500\t.\tN\t<DEL>\t.\tPASS\tEND=900", "1\t500\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL", "1\t500\t.\tN\t<INS>\t.\tPASS\tSVTYPE=INS;END=501", "1\t500\t.\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP:TANDEM;END=900",
    "1\t500\t.\tN\tN[2:900\t.\tPASS\tSVTYPE=BND", "1\t500\t.\tN\tN\t.\tPASS\tSVTYPE=BND", "1\t500\t.\tN\t\t.\tPASS\tSVTYPE=BND", "1\t500\t.\tN\tN[2:900]\t.\tPASS\tSVTYPE=BND", "1\t500\t.\tN\tN[99:900[\t.\tPASS\tSVTYPE=BND",
    "99\t500\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=700", "1\tx\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=700", "1\t500\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=", "1\t500\t.\tN\t<DEL>\t.\tPASS\tXSVTYPE=DEL;END=7",
    "1\t500\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;CIEND=700", "1\t500\t.\tN\t<DEL>\t.\tLowQual\tSVTYPE=DEL;END=x", "1\t500\t.\tN\t<DEL>\t.", "\t", "1:9223372036854775807\t2:5\t+\t-"]
IGNORED = ["#CHROM\tPOS", "", "1\t500\t.\tN\tN.\t.\tPASS\tSVTYPE=BND", "1\t500\t.\tN\t.N\t.\tPASS\tSVTYPE=BND", "1\t500\t.\tN\t.\t.\tPASS\tSVTYPE=BND", "1\t500\t.\tN\t.[2:900\t.\tPASS\tSVTYPE=BND",
    "1\t500\t.\tN\t<DEL>\t.\t.\tSVTYPE=DEL;END=900", "1\t500\t.\tN\t<DEL>\t.\tLowQual\tSVTYPE=DEL;END=900", "1\t500\t.\tN\tN[2:900[\t.\tpass\tSVTYPE=BND"]
ODD = ["chr1:4294967296\t2:5\t+\t-", "chrM:7\tM:9\t+\t-", "MT:7\tchrMT:9\t-\t+", "1:0\t2:0\t-\t-", "1:-5\t2:5\t+\t+", "1:+5\t2:5\tdownstream\tupstream\textra\tcolumns", "HLA:1:100\tchrHLA:1:50\t+\t+",
    "1\t500\t.\tN\t<DEL>\t.\tPASS\tEND=600;SVTYPE=DEL;END=900", "1\t900\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=500", "1\t900\t.\tN\t<INV>\t.\tPASS\tSVTYPE=INV;END=500", "1\t500\t.\tN\t<INV>\t.\tPASS\tSVTYPE=INV;END=500",
    "chr2\t5\t.\tN\tN]chr1:77]\t.\tPASS\tSVTYPE=BND;END=3", "2\t5\t.\tN\t[1:77[NACG\t.\tPASS\tFOO;SVTYPE=BND", "HLA:1\t5\t.\tN\tNA[HLA:1:99[\t.\tPASS\tSVTYPE=BND\tGT\t0/1", "1\t5\t.\tN\t]chrM:99]NA\t.\tPASS\tSVTYPE=BND",
    "1\t5\t.\tN\tN[2:7]8[\t.\tPASS\tSVTYPE=BND", "1:100\t2:200\t+\t-<CR>", "1\t500\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=900<CR>"]
def dirsym(d): return rng.choice(["upstream", "-"] if d else ["downstream", "+"])
def gs_line(c1, p1, d1, c2, p2, d2):     # 0-based positions -> a line in a random format
    n = lambda c: rng.choice(["", "chr"]) + GSCONTIGS[c][0]
    if rng.random() < 0.5: (c1, p1, d1), (c2, p2, d2) = (c2, p2, d2), (c1, p1, d1)
    k = rng.random(); flt = rng.choice(["PASS"] * 12 + [".", "LowQual"])
    if k < 0.4: return f"{n(c1)}:{p1 + 1}\t{n(c2)}:{p2 + 1}\t{dirsym(d1)}\t{dirsym(d2)}"
    if c1 == c2 and k < 0.75:
        lo, hi, dl, dh = (p1, p2, d1, d2) if p1 <= p2 else (p2, p1, d2, d1)
        t = {(0, 1): "DEL", (1, 0): "DUP"}.get((dl, dh), "INV")
        info = rng.choice([f"SVTYPE={t};END={hi + 1}", f"END={hi + 1};SVTYPE={t};SVLEN=5", f"IMPRECISE;SVTYPE={t};CIPOS=-5,5;END={hi + 1};X=1"])
        return f"{n(c1)}\t{lo + 1}\tsv1\tN\t<{t}>\t.\t{flt}\t{info}"
    b = "[" if d2 else "]"; m = f"{b}{n(c2)}:{p2 + 1}{b}"
    alt = m + rng.choice(["N", "NACG"]) if d1 else rng.choice(["N", "NTT"]) + m
    return f"{n(c1)}\t{p1 + 1}\tbnd\tN\t{alt}\t60\t{flt}\t" + rng.choice(["SVTYPE=BND", "SVTYPE=BND;MATEID=x", "MATEID=y;SVTYPE=BND"])

def gs_case(mode):
    out.append("CASE GS")
    for i, (n, l) in enumerate(GSCONTIGS): out.append(f"CONTIG {i} {n} {l if mode != 'nocov' or i != 1 else 0}")
    maxdist = rng.choice([0, 100, 1000, 10000, 100000, 100000]); maxitd = rng.choice([100, 100, 30, 300])
    out.append(f"PAR maxdist {maxdist}"); out.append(f"PAR maxitd {maxitd}")
    if rng.random() < 0.7: out.append("VIRAL 5")
    genes = []
    for gid in range(rng.randint(4, 7)):
        c = rng.choice([0, 0, 0, 0, 1, 1, 2, 4, 5]); L = GSCONTIGS[c][1]; ln = rng.choice([300, 3000, 20000]); s = rng.randint(200, L - ln - 200)
        if rng.random() < 0.35 and genes and genes[-1]["c"] == c and genes[-1]["e"] + ln + 60000 < L: s = genes[-1]["e"] + rng.choice([-200, 50, 5000, 50000])
        genes.append(dict(id=gid, c=c, s=s, e=s + ln, dummy=int(rng.random() < 0.15)))
        out.append(f"GENE {gid} {c} {s} {s + ln} {rng.randint(0, 1)} 1 {genes[-1]['dummy']}")
    pairs = [(rng.choice(genes), rng.choice(genes)) for _ in range(rng.randint(3, 6))]
    used = set(); evs = []
    for _ in range(rng.randint(30, 45)):
        g1, g2 = rng.choice(pairs); itd = rng.random() < 0.15
        if itd: g2 = g1
        def pick(g):
            r = rng.random()
            if r < 0.6: return rng.randint(g["s"], g["e"])
            return max(60, rng.choice([g["s"], g["e"]]) + rng.randint(-60, 60))
        b1 = pick(g1); b2 = b1 + rng.choice([5, 29, 30, 60, 99, 100, 101, 250]) if itd else pick(g2)
        if rng.random() < 0.3 and evs and not itd:                      # neighbour of an existing event of the same pair (isoforms, +-2 / +-3 bases)
            e = rng.choice(evs); g1, g2 = e["g1"], e["g2"]; b1 = e["b1"] + rng.choice([0, 0, 2, -2, 3, -3, 50]); b2 = e["b2"] + rng.choice([0, 0, 2, -2, 3, -3, 50])
        d1, d2 = (1, 0) if itd else rng.choice([(0, 1), (0, 1), (1, 0), (0, 0), (1, 1)])
        if (g2["c"], b2) < (g1["c"], b1): g1, g2, b1, b2 = g2, g1, b2, b1
        if b1 < 40 or b2 < 40 or b1 > GSCONTIGS[g1["c"]][1] - 60 or b2 > GSCONTIGS[g2["c"]][1] - 60: continue
        key = (g1["id"], g2["id"], b1, b2, d1, d2)
        if key in used: continue
        used.add(key)
        strong = rng.random()
        s1, s2, di = [rng.choice(v) for v in (([0, 0, 1, 2, 4], [0, 0, 1, 2, 4], [0, 1, 2, 5]) if strong < 0.45 else ([0, 1, 4, 5, 9], [0, 1, 4, 5, 6], [0, 1, 20, 41, 99, 101, 121]) if strong < 0.75 else ([20, 21, 30], [20, 21, 30], [0, 10, 18, 19, 40, 900]))]
        ev = rng.choice([0.0, 0.0, 0.0, 0.01, 0.19, 0.2, 0.21, 0.29, 0.3, 0.31, 2.0])
        sp = rng.random(); ex = rng.random()
        n1, n2, nd = s1 + rng.choice([0, 0, 1, 7]), s2 + rng.choice([0, 0, 3]), di + rng.choice([0, 0, 2])
        evs.append(dict(g1=g1, g2=g2, b1=b1, b2=b2, d1=d1, d2=d2))
        cl1, cl2 = -1, -1
        if mode == "preset" and rng.random() < 0.6: cl1, cl2 = max(0, b1 + rng.choice([0, 5, -9999, 10000, 9999, 30000])), max(0, b2 + rng.choice([0, 5, 10000, -10000, 9999, 60000]))
        out.append(f"FUS {len(evs) - 1} {g1['id']} {g2['id']} {g1['c']} {g2['c']} {b1} {b2} {d1} {d2} {s1} {s2} {di} {int(sp < 0.45)} {int(0.25 < sp < 0.65)} {int(ex < 0.6)} {int(0.35 < ex < 0.8 or itd)} {rng.choice(FIL)} {ev} {cl1} {cl2} {n1} {n2} {nd}")
        total = n1 + n2 + nd                                             # coverage that puts the supporting fraction near 0.01 / 0.07 / 0.15
        for c, b in ((g1["c"], b1), (g2["c"], b2)):
            if rng.random() < 0.8 and not (mode == 'nocov' and c == 1):
                v = rng.choice([0, 1, total, int(total / 0.15), int(total / 0.15) + 1, int(total / 0.07), int(total / 0.07) + 1, total * 100, total * 100 + 1, 5 * total])
                w = b // 20; out.append(f"CV {c} {max(0, w - 1)} {w + 1} {min(65535, v)}")
    lines = []
    if mode != "preset":
        for e in evs:
            for _ in range(rng.choice([0, 0, 1, 1, 2, 4])):
                def near(b, d, g):
                    s = -1 if d else 1
                    end = (b if g["dummy"] else (g["s"] if d else g["e"])) + s * maxdist
                    r = rng.random()
                    if r < 0.45: return b + rng.choice([0, 1, -1, 3, -3, 4, -4, 5, -5, 6, -6])
                    if r < 0.7: return b + s * rng.randint(0, 3000)
                    if r < 0.9: return end + rng.choice([-1, 0, 1])
                    return b + s * rng.choice([10000, 29, 30, 99, 100])
                p1, p2 = max(0, near(e["b1"], e["d1"], e["g1"])), max(0, near(e["b2"], e["d2"], e["g2"]))
                d1, d2 = (e["d1"], e["d2"]) if rng.random() < 0.85 else (rng.randint(0, 1), rng.randint(0, 1))
                lines.append(gs_line(e["g1"]["c"], p1, d1, e["g2"]["c"], p2, d2))
                if rng.random() < 0.25:                                    # equal distance ties and same position1 / different position2
                    lines.append(gs_line(e["g1"]["c"], max(0, 2 * e["b1"] - p1) if rng.random() < 0.5 else p1, d1, e["g2"]["c"], max(0, 2 * e["b2"] - p2), d2))
        rng.shuffle(lines)
        extra = MALFORMED + IGNORED + ODD
        for l in (extra if mode == "allbad" else rng.sample(extra, 8)): lines.insert(rng.randint(0, len(lines)), l)
    for l in lines: out.append("BP " + l)

# ---------------------------------------------------------------- mismappers
def mm_case(big):
    out.append("CASE MM")
    nc = 3; seqs = []
    for i in range(nc):
        L = rng.randint(1500, 3500); s = list(rnd(L))
        if rng.random() < 0.5:                                             # tandem repeat / low complexity
            u = rnd(rng.choice([1, 2, 3, 9])); a = rng.randint(100, L - 300); rep = (u * 200)[:rng.randint(30, 120)]; s[a:a + len(rep)] = rep
        if rng.random() < 0.4: a = rng.randint(100, L - 300); n = rng.randint(1, 60); s[a:a + n] = "N" * n
        seqs.append("".join(s))
    if rng.random() < 0.6:                                                 # homologous copy between contigs
        a = rng.randint(0, len(seqs[0]) - 400); b = rng.randint(0, len(seqs[1]) - 400); cp = mutate(seqs[0][a:a + 300], 0.06); seqs[1] = seqs[1][:b] + cp + seqs[1][b + 300:]
    for i, s in enumerate(seqs): out.append(f"CONTIG {i} c{i} {len(s)}"); out.append(f"SEQ {i} {s}")
    k = rng.choice([8, 8, 8, 8, 5, 10, 12]); gap = rng.choice([0, 0, 50, 150, 300]); frac = rng.choice([0.8, 0.8, 0.8, 0.8, 0.5, 0.3, 0.0, 1.0])
    padding = rng.choice([gap + 200, gap + 200, gap + 200, 0, -5, 40])
    out.append(f"PAR k {k}"); out.append(f"PAR gap {gap}"); out.append(f"PAR frac {frac}"); out.append(f"PAR padding {padding}")
    genes = []
    for gid in range(rng.randint(4, 6)):
        c = rng.choice([0, 0, 1, 1, 2]) if gid else 0
        L = len(seqs[c]); ln = rng.randint(250, 900); s = rng.choice([0, 20, L - ln - 1, L - ln - 30]) if rng.random() < 0.3 else rng.randint(0, L - ln - 1)
        e = s + ln; nex = rng.randint(1, 4); cuts = sorted(rng.sample(range(s, e), 2 * nex)); ex = [(cuts[2 * i], cuts[2 * i + 1]) for i in range(nex)]
        genes.append(dict(id=gid, c=c, s=s, e=e, ex=ex)); out.append(f"GENE {gid} {c} {s} {e} {rng.randint(0, 1)} 1 0")
        for i, (a, b) in enumerate(ex): out.append(f"EXON {gid} {a} {b} {int(i > 0)} {int(i < nex - 1)} {a} {b}")
    def genes_at(c, s, e): return [g["id"] for g in genes if g["c"] == c and g["s"] <= e and s <= g["e"]]
    ERR = [0, 0, 0.02, 0.05, 0.08, 0.1, 0.12, 0.15, 0.2, 0.3]
    def piece(g, n):                                                       # n bases that resemble gene g: contiguous, spliced, with a deletion or an insertion, mutated
        s = seqs[g["c"]]; a = ri(max(0, g["s"] - 60), max(0, min(len(s) - n - 1, g["e"] + 60 - n))); t = rng.random(); q = s[a:a + n]
        if t < 0.3 and len(g["ex"]) > 1:
            i = rng.randrange(len(g["ex"]) - 1); don, acc = g["ex"][i][1], g["ex"][rng.randrange(i + 1, len(g["ex"]))][0]; left = rng.randint(1, max(1, n - 1)); q = s[max(0, don - left + 1):don + 1] + s[acc:acc + n]
        elif t < 0.45: cut = rng.randint(1, max(1, n - 1)); q = s[a:a + cut] + s[a + cut + rng.choice([1, 3, 20, 150]):][:n]
        elif t < 0.55: cut = rng.randint(1, max(1, n - 1)); q = s[a:a + cut] + rnd(rng.choice([1, 2, 5])) + s[a + cut:a + n]
        q = (q + rnd(n))[:n]; q = mutate(q, rng.choice(ERR))
        if rng.random() < 0.1 and n > 3: j = rng.randrange(n); q = q[:j] + "N" + q[j + 1:]
        if rng.random() < 0.2 and n > 12: j = rng.randint(1, 8); q = rnd(j) + q[j:]   # leading garbage (local alignment)
        return rc(q) if rng.random() < 0.4 else q
    def aln(c, s, e, fwd, cig, seq, gs): return f"{c} {s} {e} {fwd} {cig} {seq or '*'} {len(gs)}" + "".join(f" {g}" for g in gs)
    frags = []
    def pairgenes():
        a = rng.choice(genes); b = rng.choice([g for g in genes if g["id"] != a["id"]]); return a, b
    def split(name, flt, A, B):
        c = A["c"]; s = seqs[c]; L = rng.choice([50, 75, 100, 100, 150, 299, 300, 310] if rng.random() < 0.15 else [50, 75, 100, 100]); clip = rng.choice([1, 2, 3, 8, 9, 10, 12, 20, 30, 40, 45]); clip = min(clip, L - 1); m = L - clip; fwd = rng.randint(0, 1)
        if fwd: st = rng.choice([0, 1, clip - 1, clip]) if A["s"] < 60 and rng.random() < 0.5 else rng.randint(A["s"], A["e"]); st = min(st, len(s) - m - 1); en = st + m - 1
        else:
            en = rng.randint(A["s"], A["e"]); en = max(en, m); 
            if A["e"] > len(s) - 40 and rng.random() < 0.6: en = rng.choice([len(s) - 2, len(s) - 3, len(s) - 2 - clip, len(s) - 1 - clip])
            if en >= len(s) - 1: en = len(s) - 2                           # end == size - 1 reads beyond the reference string (undefined behaviour in C++): not generated
            st = en - m + 1
        body = mutate(s[st:st + m], 0.01); body = (body + rnd(m))[:m]
        src = rng.random()
        if src < 0.35: cl = piece(B, clip)                                 # true chimeric read
        elif src < 0.7: cl = piece(A, clip)                                # clipped segment stems from the gene of origin
        elif src < 0.9: cl = mutate((s[max(0, st - clip):st] if fwd else s[en + 1:en + 1 + clip]), rng.choice([0.1, 0.2, 0.3, 0.35, 0.4])); cl = (rnd(clip) + cl)[-clip:] if fwd else (cl + rnd(clip))[:clip]   # premature clipping
        else: cl = rnd(clip)
        sq = cl + body if fwd else body + cl
        cig = f"{clip}S{m}M" if fwd else f"{m}M{clip}S"
        sb = ri(max(0, B["s"]), max(1, min(B["e"], len(seqs[B["c"]]) - clip - 1)))
        L1 = rng.choice([40, 75, 100, 300] if rng.random() < 0.1 else [50, 75, 100]); mc = rng.choice([0, 0, 0, 5, 20])
        mq = piece(B if rng.random() < 0.45 else A, L1); ms = ri(max(0, A["s"] - 100), max(1, min(A["e"], len(s) - L1 - 1)))
        mcig = f"{L1}M" if not mc else (f"{mc}S{L1 - mc}M" if rng.random() < 0.7 else f"{L1 - mc}M{mc}S")
        ga = genes_at(c, st, en) if rng.random() < 0.8 else [A["id"]]; gb = genes_at(B["c"], sb, sb + clip) if rng.random() < 0.8 else [B["id"]]
        if rng.random() < 0.04: ga = []
        out.append(f"FRAG {name} {flt} 3 " + aln(c, ms, ms + L1 - mc - 1, 1 - fwd, mcig, mq, ga) + " " + aln(c, st, en, fwd, cig, sq, ga) + " " + aln(B["c"], sb, sb + clip - 1, rng.randint(0, 1), f"{clip}M{m}H", None, gb))
    def disc(name, flt, A, B):
        als = []
        for own, other in ((A, B), (B, A)):
            n = rng.choice([299, 300, 45] if rng.random() < 0.08 else [50, 75, 100]); q = piece(other if rng.random() < 0.3 else own, n); s = seqs[own["c"]]; st = ri(max(0, own["s"] - 40), max(1, min(own["e"], len(s) - n - 1)))
            a, b = rng.choice([(0, 0), (0, 0), (10, 0), (0, 25), (30, 10)]); cig = (f"{a}S" if a else "") + f"{n - a - b}M" + (f"{b}S" if b else "")
            gs = genes_at(own["c"], st, st + n) if rng.random() < 0.8 else [own["id"]]
            als.append(aln(own["c"], st, st + n - a - b - 1, rng.randint(0, 1), cig, q, gs))
        out.append(f"FRAG {name} {flt} 2 " + " ".join(als))
    evs = []; used = set()
    for eid in range(rng.randint(8, 14) if big else rng.randint(4, 8)):
        A, B = pairgenes() if rng.random() < 0.92 else (genes[0], genes[0])
        if (B["c"], B["s"]) < (A["c"], A["s"]): A, B = B, A
        b1, b2 = rng.randint(A["s"], A["e"]), rng.randint(B["s"], B["e"]); d1, d2 = rng.randint(0, 1), rng.randint(0, 1)
        if (A["id"], B["id"], b1, b2, d1, d2) in used: continue
        used.add((A["id"], B["id"], b1, b2, d1, d2))
        ls = []
        for li in range(3):
            l = []
            for j in range(rng.choice([0, 1, 1, 2, 3, 5])):
                nm = f"r{eid}_{li}_{j}"; flt = rng.choice(["-"] * 9 + ["duplicates", "mismappers"])
                if li == 0: split(nm, flt, A, B)
                elif li == 1: split(nm, flt, B, A)
                else: disc(nm, flt, A, B)
                l.append(nm)
            if evs and rng.random() < 0.25:                                # shared fragments
                l += [x for x in rng.choice(evs)["l"][li] if x not in l][:2]
            ls.append(l)
        evs.append(dict(A=A, B=B, l=ls))
        cnt = [max(0, len(x) - rng.choice([0, 0, 1])) for x in ls]
        out.append(f"FUS {len(evs) - 1} {A['id']} {B['id']} {A['c']} {B['c']} {b1} {b2} {d1} {d2} {cnt[0]} {cnt[1]} {cnt[2]} 0 0 1 1 {rng.choice(['-'] * 9 + ['min_support'])} 0.0 -1 -1 0 0 0 L1 {' '.join(ls[0])} L2 {' '.join(ls[1])} LD {' '.join(ls[2])}")
    for _ in range(12):
        c = rng.randrange(nc); p = rng.randint(0, len(seqs[c]) - k); out.append(f"KQ {c} {seqs[c][p:p + k]}")
    out.append(f"KQ 0 {'A' * k}")
modes = ["normal", "normal", "preset", "normal", "allbad", "preset", "nocov"]
for i in range(n_gs): gs_case(modes[i % len(modes)])
for i in range(n_mm): mm_case(i % 3 == 0)
print("\n".join(out))
