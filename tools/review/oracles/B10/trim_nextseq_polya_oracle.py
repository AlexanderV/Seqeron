"""R1-WP7 A8-3 oracle: cutadapt 5.2 nextseq_trim_index / poly_a_trim_index (pure functions) over random reads, and the
cutadapt modifier pipeline (nextseq -> quality -> poly-A, as cli.py orders them) used by SequenceAssembler.TrimReads.
Writes a TSV corpus (read, qual, nextseq, front, back, base, minlen, polyA, polyT -> expected seq, qual) consumed by
tests/.../Data/cutadapt_trim_pipeline.tsv.  Run: python3 -I trim_nextseq_polya_oracle.py [out.tsv]  (pip cutadapt==5.2)"""
import random, sys
from types import SimpleNamespace
from cutadapt.qualtrim import nextseq_trim_index, poly_a_trim_index, quality_trim_index

def pipeline(seq, qual, nextseq, front, back, base, minlen, pa, pt):
    if nextseq is not None:
        stop = nextseq_trim_index(SimpleNamespace(sequence=seq, qualities=qual), nextseq, base)
        seq, qual = seq[:stop], qual[:stop]
    s, e = quality_trim_index(qual, front, back, base)
    seq, qual = seq[s:e], qual[s:e]
    if pa:
        i = poly_a_trim_index(seq); seq, qual = seq[:i], qual[:i]
    if pt:
        i = poly_a_trim_index(seq, True); seq, qual = seq[i:], qual[i:]
    return (seq, qual) if len(seq) >= minlen else None

def make_read(r, base):
    n = r.randint(0, 70)
    mode = r.random()
    bases = []
    for _ in range(n):
        bases.append(r.choice("ACGTN" if mode < .5 else "AAAGGGT" if mode < .8 else "TTTAGC"))
    if r.random() < .5: bases += ["A"] * r.randint(0, 12)
    if r.random() < .3: bases += ["G"] * r.randint(0, 12)
    if r.random() < .3: bases = ["T"] * r.randint(0, 8) + bases
    seq = ''.join(bases)
    lo = r.randint(0, 35); hi = min(62, lo + r.randint(0, 30))
    qual = ''.join(chr(base + r.randint(lo, hi)) for _ in seq)
    return seq, qual

if __name__ == "__main__":
    r = random.Random(2027); bad = 0; N = 20000; rows = []
    for k in range(N):
        base = r.choice([33, 64])
        seq, qual = make_read(r, base)
        # pure-function checks vs an independent re-implementation
        for rc in (False, True):
            idx = poly_a_trim_index(seq, rc)
            n = len(seq); best = 0; sc = 0; er = 0; bi = 0 if rc else n
            rng = range(n) if rc else range(n - 1, -1, -1)
            for i in rng:
                ok = seq[i] == ('T' if rc else 'A')
                sc += 1 if ok else -2; er += 0 if ok else 1
                L = i + 1 if rc else n - i
                if sc > best and er * 5 <= L: best = sc; bi = i + 1 if rc else i
            if rc and bi < 3: bi = 0
            if not rc and bi > n - 3: bi = n
            if bi != idx: bad += 1
        c = r.randint(-2, 40)
        ref_stop = len(seq); s = 0; m = 0
        for i in range(len(seq) - 1, -1, -1):
            q = ord(qual[i]) - base
            if seq[i] == 'G': q = c - 1
            s += c - q
            if s < 0: break
            if s > m: m = s; ref_stop = i
        if ref_stop != nextseq_trim_index(SimpleNamespace(sequence=seq, qualities=qual), c, base): bad += 1
        if k < 600:
            ns = r.choice([None, c]); f = r.choice([0, 0, r.randint(0, 30)]); b = r.randint(-1, 35)
            ml = r.randint(0, 8); pa = r.random() < .5; pt = r.random() < .3
            res = pipeline(seq, qual, ns, f, b, base, ml, pa, pt)
            rows.append("\t".join([seq, qual, "" if ns is None else str(ns), str(f), str(b), str(base), str(ml),
                                   str(int(pa)), str(int(pt)), "DROP" if res is None else res[0], "" if res is None else res[1]]))
    print("independent-reimplementation mismatches vs cutadapt:", bad, "of", N * 3)
    if len(sys.argv) > 1:
        open(sys.argv[1], "w").write("\n".join(rows) + "\n"); print("wrote", len(rows), "rows")
