#!/usr/bin/env python3
"""ASSEMBLY-COMPARE-001 (R4-WP11a, A21-40) oracle: the `.report` text layout of MUMmer 4 dnadiff.

Independent Python transcription of the printf statements of `MakeReport` in mummer4/mummer scripts/dnadiff.pl (read as text):
section headings, '%-15s %20d %20d', '%-15s %20s %20s' with sprintf '%10d(%.4f%%)', '%20.4f', the AlignedSeqs query-percentage
guard on $rnSeqs, and the SNP/indel row loops (Perl's undefined `keys %hash` order is replaced by the literal order of the hash
initialiser: '.', A, C, G, T).  Python's '%' formatting is C-compatible (exact binary value, round-half-even).
Usage: python3 dnadiff_report_format_oracle.py <seed> <n> <out.jsonl>
"""
import json, random, sys

SYM = [".", "A", "C", "G", "T"]


def make_report(f):
    o = []
    w = o.append
    w("%s %s\n" % (f["refName"], f["qryName"]))
    w("NUCMER\n\n")
    w("%-15s %20s %20s\n" % ("", "[REF]", "[QRY]"))
    w("[Sequences]\n")
    rn, qn = f["refSeqs"], f["qrySeqs"]
    ra, qa = f["refASeqs"], f["qryASeqs"]
    w("%-15s %20d %20d\n" % ("TotalSeqs", rn, qn))
    w("%-15s %20s %20s\n" % ("AlignedSeqs", "%10d(%.4f%%)" % (ra, (ra / rn * 100.0) if rn else 0),
                             "%10d(%.4f%%)" % (qa, (qa / qn * 100.0) if rn else 0)))
    w("%-15s %20s %20s\n" % ("UnalignedSeqs", "%10d(%.4f%%)" % (rn - ra, ((rn - ra) / rn * 100.0) if rn else 0),
                             "%10d(%.4f%%)" % (qn - qa, ((qn - qa) / qn * 100.0) if qn else 0)))
    w("\n[Bases]\n")
    rb, qb, rab, qab = f["refBases"], f["qryBases"], f["refABases"], f["qryABases"]
    w("%-15s %20d %20d\n" % ("TotalBases", rb, qb))
    w("%-15s %20s %20s\n" % ("AlignedBases", "%10d(%.4f%%)" % (rab, (rab / rb * 100.0) if rb else 0),
                             "%10d(%.4f%%)" % (qab, (qab / qb * 100.0) if qb else 0)))
    w("%-15s %20s %20s\n" % ("UnalignedBases", "%10d(%.4f%%)" % (rb - rab, ((rb - rab) / rb * 100.0) if rb else 0),
                             "%10d(%.4f%%)" % (qb - qab, ((qb - qab) / qb * 100.0) if qb else 0)))
    w("\n[Alignments]\n")
    for i, (lab, a) in enumerate((("1-to-1", f["one"]), ("M-to-M", f["many"]))):
        if i:
            w("\n")
        n, rs, qs, sidy, slen = a["n"], a["rSum"], a["qSum"], a["idySum"], a["lenSum"]
        w("%-15s %20d %20d\n" % (lab, n, n))
        w("%-15s %20d %20d\n" % ("TotalLength", rs, qs))
        w("%-15s %20.4f %20.4f\n" % ("AvgLength", (rs / n) if n else 0, (qs / n) if n else 0))
        idy = (sidy / slen * 100.0) if slen else 0
        w("%-15s %20.4f %20.4f\n" % ("AvgIdentity", idy, idy))
    w("\n[Feature Estimates]\n")
    R, Q = f["ref"], f["qry"]
    for lab, key in (("Breakpoints", "brk"), ("Relocations", "rel"), ("Translocations", "trn"), ("Inversions", "inv")):
        w("%-15s %20d %20d\n" % (lab, R[key], Q[key]))
    w("\n")
    w("%-15s %20d %20d\n" % ("Insertions", R["ins"], Q["ins"]))
    w("%-15s %20d %20d\n" % ("InsertionSum", R["insSum"], Q["insSum"]))
    w("%-15s %20.4f %20.4f\n" % ("InsertionAvg", (R["insSum"] / R["ins"]) if R["ins"] else 0, (Q["insSum"] / Q["ins"]) if Q["ins"] else 0))
    w("\n")
    w("%-15s %20d %20d\n" % ("TandemIns", R["tins"], Q["tins"]))
    w("%-15s %20d %20d\n" % ("TandemInsSum", R["tinsSum"], Q["tinsSum"]))
    w("%-15s %20.4f %20.4f\n" % ("TandemInsAvg", (R["tinsSum"] / R["tins"]) if R["tins"] else 0, (Q["tinsSum"] / Q["tins"]) if Q["tins"] else 0))
    w("\n[SNPs]\n")

    def h(cnt):
        return lambda r, q: cnt.get(r + q, 0)

    def block(lab, total, cnt, kind):
        g = h(cnt)
        w("%-15s %20d %20d\n" % (lab, total, total))

        def row(r, q):
            pc = lambda v: (v / total * 100.0) if total else 0
            w("%-15s %20s %20s\n" % (r + q, "%10d(%.4f%%)" % (g(r, q), pc(g(r, q))), "%10d(%.4f%%)" % (g(q, r), pc(g(q, r)))))
        if kind == "snp":
            for r in SYM:
                for q in SYM:
                    if r != q and r != "." and q != ".":
                        row(r, q)
        else:
            for r in SYM:
                for q in SYM:
                    if r != q and q == ".":
                        row(r, q)
            for r in SYM:
                for q in SYM:
                    if r != q and r == ".":
                        row(r, q)
    block("TotalSNPs", f["snps"], f["vc"], "snp")
    w("\n")
    block("TotalGSNPs", f["gsnps"], f["gvc"], "snp")
    w("\n")
    block("TotalIndels", f["indels"], f["vc"], "indel")
    w("\n")
    block("TotalGIndels", f["gindels"], f["gvc"], "indel")
    return "".join(o)


def rnd_counts(rng, density):
    c = {}
    for r in SYM:
        for q in SYM:
            if r != q and rng.random() < density:
                c[r + q] = rng.randint(0, 5000)
    return c


def gen(rng, idx):
    big = rng.random() < .5
    sc = (10 ** rng.randint(0, 7)) if big else rng.randint(1, 50)
    rn = rng.randint(1, 40)
    qn = rng.randint(1, 40)
    rb = rng.randint(rn, rn * sc + rn)
    qb = rng.randint(qn, qn * sc + qn)
    if idx % 7 == 3:
        rn = qn = rb = qb = 1
    n1, nm = rng.randint(0, 30), rng.randint(0, 40)

    def al(n):
        rs = rng.randint(0, 10 ** 6) if n else 0
        qs = rng.randint(0, 10 ** 6) if n else 0
        ln = (rs + qs) if n else 0
        return dict(n=n, rSum=rs, qSum=qs, lenSum=ln, idySum=(rng.uniform(.5, 1.0) * ln) if ln else 0.0)

    def side():
        ins = rng.randint(0, 20)
        tins = rng.randint(0, 5)
        return dict(brk=rng.randint(0, 50), rel=rng.randint(0, 9), trn=rng.randint(0, 9), inv=rng.randint(0, 9), ins=ins,
                    insSum=rng.randint(0, 10 ** 5) if ins else 0, tins=tins, tinsSum=rng.randint(0, 10 ** 4) if tins else 0)
    vc = rnd_counts(rng, 1.0 if idx % 3 else .3)
    gvc = {k: (v // 2) for k, v in vc.items() if rng.random() < .8}
    snps = sum(v for k, v in vc.items() if "." not in k)
    indels = sum(v for k, v in vc.items() if "." in k)
    gsnps = sum(v for k, v in gvc.items() if "." not in k)
    gindels = sum(v for k, v in gvc.items() if "." in k)
    if idx % 11 == 5:
        vc, gvc, snps, indels, gsnps, gindels = {}, {}, 0, 0, 0, 0
    return dict(refName=rng.choice(["ref.fa", "/data/R.fasta", "r"]), qryName=rng.choice(["qry.fa", "/data/Q.fasta", "q"]),
                refSeqs=rn, qrySeqs=qn, refASeqs=rng.randint(0, rn), qryASeqs=rng.randint(0, qn),
                refBases=rb, qryBases=qb, refABases=rng.randint(0, rb), qryABases=rng.randint(0, qb),
                one=al(n1), many=al(nm), ref=side(), qry=side(), snps=snps, indels=indels, gsnps=gsnps, gindels=gindels, vc=vc, gvc=gvc)


def main():
    seed, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    with open(out, "w") as fo:
        for i in range(n):
            f = gen(rng, i)
            fo.write(json.dumps({"fields": f, "text": make_report(f)}) + "\n")


if __name__ == "__main__":
    main()
