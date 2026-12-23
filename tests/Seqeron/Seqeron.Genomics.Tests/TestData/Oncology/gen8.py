import random, sys
seed = int(sys.argv[1]); ncase = int(sys.argv[2]); big = int(sys.argv[3]) if len(sys.argv) > 3 else 0
rng = random.Random(seed)
COMP = str.maketrans("ACGTN", "TGCAN")
def rc(s): return s.translate(COMP)[::-1]
def rnd(n): return "".join(rng.choice("ACGT") for _ in range(n))
def mutate(s, m):
    out = []
    for ch in s:
        if rng.random() < m: out.append(rng.choice([c for c in "ACGT" if c != ch]))
        else: out.append(ch)
    return "".join(out)
out_in = []     # harness input
out_ctx = []    # context lines kept in the merged vector file (per case)
for case in range(ncase):
    ncontig = 4 if big else 3
    ngene = 14 if big else rng.randint(5, 9)
    nfus = (rng.randint(600, 700) if big == 2 else rng.randint(250, 330)) if big else rng.randint(10, 30)
    mapped = rng.choice([0, 5e6, 2e7, 8e7, 3e8])
    ident = rng.choice([0.3, 0.3, 0.3, 0.2, 0.5, 0.15])
    evcut = rng.choice([0.3, 3.0, 100.0, 1e4, 1e4])
    exfrac = rng.choice([0.33, 0.33, 0.1, 0.8])
    minsup = rng.choice([2, 2, 3, 1])
    minspl = rng.choice([4, 4, 2])
    minanchor = rng.choice([23, 23, 10, 40])
    maxitd = rng.choice([100, 100, 30])
    head = f"CASE {int(mapped)} 200 {ident} {evcut} {exfrac} {minsup} {minspl} {minanchor} {maxitd}"
    # place genes
    genes = []   # dict
    cursor = [1000] * ncontig
    for gid in range(ngene):
        c = rng.randrange(ncontig)
        gap = rng.choice([50, 800, 3000, 30000, 30000, 600000])
        start = cursor[c] + gap
        glen = rng.randint(120, 500)
        if rng.random() < 0.08 and genes:  # overlap an earlier gene on this contig
            same = [g for g in genes if g["c"] == c]
            if same:
                o = rng.choice(same); start = o["s"] + rng.randint(0, 80)
        end = start + glen
        cursor[c] = max(cursor[c], end + 100)
        nex = rng.randint(1, 3)
        # exons inside gene, sorted, non overlapping
        cuts = sorted(rng.sample(range(start + 5, end - 5), 2 * nex)) if nex else []
        ex = [(cuts[2*i], cuts[2*i+1]) for i in range(nex)]
        exlen = sum(e - s + 1 for s, e in ex)
        genes.append(dict(id=gid, c=c, s=start, e=end, strand=rng.choice([0, 1]), coding=int(rng.random() < 0.6), dummy=0, exlen=exlen, ex=ex))
    clen = [max([g["e"] for g in genes if g["c"] == c] + [2000]) + 2000 for c in range(ncontig)]
    seqs = [bytearray(b"N" * clen[c]) for c in range(ncontig)]
    def fill(g):
        c = g["c"]; a = max(0, g["s"] - 300); b = min(clen[c], g["e"] + 400)
        for i in range(a, b):
            if seqs[c][i] == ord("N"): seqs[c][i] = ord(rng.choice("ACGT"))
    for g in genes: fill(g)
    # homolog families: pick pairs (small, big) and plant a mutated copy of small in big
    order = list(range(ngene)); rng.shuffle(order)
    fams = []
    for k in range(0, min(ngene - 1, rng.choice([2, 4, 4, 6])), 2):
        a, b = genes[order[k]], genes[order[k+1]]
        if a["c"] == b["c"] and not (a["e"] < b["s"] - 600 or b["e"] < a["s"] - 600): continue
        small, bigg = (a, b) if a["e"] - a["s"] <= b["e"] - b["s"] else (b, a)
        sseq = bytes(seqs[small["c"]][small["s"]:small["e"]]).decode()
        frac = rng.choice([0.4, 0.7, 1.0, 1.0])
        piece = sseq[:max(40, int(len(sseq) * frac))]
        if small["strand"] != bigg["strand"]: piece = rc(piece)
        if rng.random() < 0.15: piece = rc(piece)   # wrong orientation on purpose
        piece = mutate(piece, rng.choice([0.0, 0.01, 0.02, 0.04, 0.06, 0.1]))
        if rng.random() < 0.3:
            pl = list(piece)
            for _ in range(rng.randint(1, 3)):
                p = rng.randrange(len(pl)); pl[p] = "N"
            piece = "".join(pl)
        fams.append((small, bigg))
        glen = bigg["e"] - bigg["s"]
        pos = bigg["s"] + rng.randint(0, max(0, glen - len(piece)))
        seqs[bigg["c"]][pos:pos + len(piece)] = piece.encode()[:len(seqs[bigg["c"]]) - pos]
    # fusions
    used = set(); fus = []
    def mk(g1, g2, bp1, bp2, d1, d2):
        key = (g1["id"], g2["id"], g1["c"], g2["c"], bp1, bp2, d1, d2)
        if key in used or bp1 < 0 or bp2 < 0: return None
        used.add(key)
        s1 = rng.choice([0, 0, 1, 1, 2, 3, 5, 9]) if big != 2 else rng.choice([1, 2, 3, 5]); s2 = rng.choice([0, 0, 1, 2, 4, 7]); dm = rng.choice([0, 0, 1, 2, 3, 6])
        if s1 + s2 + dm == 0: dm = 1
        psp = 0.8 if big == 2 else 0.3
        sp1 = int(rng.random() < psp); sp2 = int(rng.random() < psp)
        ex1 = int(rng.random() < 0.5); ex2 = int(rng.random() < 0.5)
        a1 = bp1 + rng.choice([-1, 1]) * rng.choice([0, 5, 15, 22, 23, 24, 30, 50, 100, 300, 300, 300]); a2 = bp2 + rng.choice([-1, 1]) * rng.choice([0, 5, 15, 22, 23, 24, 30, 50, 100, 300, 300, 300])
        n1 = s1 + rng.choice([0, 0, 0, 1, 2]); n2 = s2 + rng.choice([0, 0, 0, 1])
        exr = int(rng.random() < 0.85)
        f = (g1["id"], g2["id"], g1["c"], g2["c"], bp1, bp2, d1, d2, s1, s2, dm, sp1, sp2, ex1, ex2, a1, a2, n1, n2, exr)
        fus.append(f); return f
    def pt(g, near_edge=False):
        r = rng.random()
        if r < 0.7: return rng.randint(g["s"], g["e"])
        if r < 0.85: return max(0, g["s"] - rng.randint(0, 3000))
        return g["e"] + rng.randint(0, 3000)
    tries = 0
    while len(fus) < nfus and tries < nfus * 20:
        tries += 1
        kind = rng.random()
        g1 = rng.choice(genes)
        if kind < 0.45 and len(fus):   # partner sharing a gene (homolog situations)
            prev = rng.choice(fus); gs = {g["id"]: g for g in genes}
            g1 = gs[prev[0]] if rng.random() < 0.5 else gs[prev[1]]
        g2 = rng.choice(genes)
        if kind > (0.3 if big == 2 else 0.93): g2 = g1
        if g1["id"] == g2["id"]:
            d1, d2 = rng.choice([(1, 0), (1, 0), (0, 1), (0, 0), (1, 1)])
            b1 = pt(g1); b2 = b1 + rng.choice([rng.randint(1, 90), rng.randint(1, 400)]) if d1 == 1 and d2 == 0 else pt(g1)
            if b1 > b2: b1, b2 = b2, b1
            mk(g1, g1, b1, b2, d1, d2)
        else:
            d1, d2 = rng.randint(0, 1), rng.randint(0, 1)
            b1, b2 = pt(g1), pt(g2)
            f = mk(g1, g2, b1, b2, d1, d2)
            if f and rng.random() < 0.35:   # cluster of adjacent breakpoints
                for delta in rng.sample([-4, -3, -2, -1, 1, 2, 3, 4, 5, 6], rng.randint(1, 3)):
                    sgn = (-1 if d1 == d2 else 1)
                    mk(g1, g2, b1 + delta, b2 + delta * sgn, d1, d2)
            if f and rng.random() < 0.25:   # second breakpoint pair for the same genes
                mk(g1, g2, pt(g1), pt(g2), d1, d2)
    for (sm, bg) in fams:
        x = rng.choice([g for g in genes if g["id"] not in (sm["id"], bg["id"])] or genes)
        for _ in range(rng.randint(1, 3)):
            d1, d2 = rng.randint(0, 1), rng.randint(0, 1)
            if rng.random() < 0.5:
                mk(x, sm, pt(x), pt(sm), d1, d2); mk(x, bg, pt(x), pt(bg), d1, d2)
            else:
                mk(sm, x, pt(sm), pt(x), d1, d2); mk(bg, x, pt(bg), pt(x), d1, d2)
            if rng.random() < 0.3: mk(sm, bg, pt(sm), pt(bg), d1, d2)
    # ITD clusters
    for _ in range(rng.randint(0, 2) if not big else 3):
        g = rng.choice(genes); b1 = rng.randint(g["s"], g["e"] - 10); L = rng.randint(5, 80)
        mk(g, g, b1, b1 + L, 1, 0)
        for delta in rng.sample([-3, -2, -1, 1, 2, 3], 2): mk(g, g, b1 + delta, b1 + L + rng.randint(-3, 3), 1, 0)
    # emit
    inl = [head]
    ctx = [head]
    for c in range(ncontig):
        inl.append(f"CONTIG {c} {clen[c]}")
    for c in range(ncontig):
        # chunks: gene +-300/400 region
        rs = sorted(set((max(0, g["s"] - 300), min(clen[c], g["e"] + 400)) for g in genes if g["c"] == c))
        merged = []
        for a, b in rs:
            if merged and a <= merged[-1][1]: merged[-1][1] = max(merged[-1][1], b)
            else: merged.append([a, b])
        for a, b in merged:
            inl.append(f"CHUNK {c} {a} {seqs[c][a:b].decode()}")
    for g in genes:
        l = f"GENE {g['id']} {g['c']} {g['s']} {g['e']} {g['strand']} {g['coding']} {g['dummy']} {g['exlen']}"
        inl.append(l); ctx.append(l)
        for s, e in g["ex"]: inl.append(f"EXON {g['id']} {s} {e}")
        ctx.append(f"GSEQ {g['id']} {seqs[g['c']][g['s']:min(clen[g['c']], g['e'] + 400)].decode()}")
    for f in fus:
        l = "FUS " + " ".join(map(str, f)); inl.append(l); ctx.append(l)
    out_in += inl; out_ctx.append(ctx)
open(sys.argv[4], "w").write("\n".join(out_in) + "\n")
import json; json.dump(out_ctx, open(sys.argv[5], "w"))
