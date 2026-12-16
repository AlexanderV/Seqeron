"""Independent numpy oracle for the U12-vs-U2 typing model (B11 F63).

Re-implements counting, EM, scoring, 5-fold CV and threshold selection WITHOUT importing u12_model.py/u12_train.py
and compares with (a) Data/u12_typing_model.txt + u12_cv_report.json and (b) the C# bit values
(console driver output, one line per case).

usage:
  python3 -I u12_oracle.py make-cases U12.fasta U2_sample.fasta cases.tsv        # planted + real + random cases
  python3 -I u12_oracle.py check U12.fasta U2_sample.fasta MODEL.txt REPORT.json [csharp_out.tsv]
"""
import sys, json, numpy as np

CODE = np.full(256, -1, np.int8)
for i, ch in enumerate("ACGT"): CODE[ord(ch)] = i; CODE[ord(ch.lower())] = i
CODE[ord("U")] = CODE[ord("u")] = 3

def read_fasta(p):
    seqs, cur = [], []
    for l in open(p):
        l = l.strip()
        if l.startswith(">"):
            if cur: seqs.append("".join(cur))
            cur = []
        elif l: cur.append(l.upper().replace("U", "T"))
    if cur: seqs.append("".join(cur))
    return seqs

def enc(s): return CODE[np.frombuffer(s.encode(), np.uint8)]

def freq(counts, a=0.5): return (counts + a) / (counts + a).sum(1, keepdims=True)

def col_counts(E, width):                      # E: list of int arrays (same prefix) -> [width,4]
    c = np.zeros((width, 4))
    for e in E:
        for k in range(width):
            if e[k] >= 0: c[k, e[k]] += 1
    return c

def donor_freqs(u12, u2):
    return freq(col_counts([enc(s[:12]) for s in u12], 12)), freq(col_counts([enc(s[:12]) for s in u2], 12))

OFFS = -(np.arange(8, 22) + 7)                  # motif start relative to last index

def branch_windows(s):                          # -> [14,9] int (or -1 for invalid / off-sequence rows)
    e = enc(s); L = len(e) - 1; out = np.full((14, 9), -1, np.int8)
    for r, o in enumerate(OFFS):
        if L + o >= 0: out[r] = e[L + o: L + o + 9]
    return out

def background(u2):
    c = np.zeros(4)
    for s in u2:
        e = enc(s); L = len(e) - 1
        seg = e[L + OFFS.min(): L + OFFS.max() + 9]
        c += np.bincount(seg[seg >= 0], minlength=4)
    return (c + 0.5) / (c.sum() + 2.0)

def em(u12, bg, iters=100):
    W = [branch_windows(s) for s in u12]
    pwm = np.full((9, 4), 0.4 / 3)
    for k, ch in enumerate("TTCCTTAAC"): pwm[k, "ACGT".index(ch)] = 0.6
    for _ in range(iters):
        cnt = np.zeros((9, 4))
        for w in W:
            ok = (w >= 0).all(1)
            if not ok.any(): continue
            ww = w[ok].astype(int)
            lik = np.prod(pwm[np.arange(9), ww] / bg[ww], axis=1)
            r = lik / lik.sum()
            for k in range(9): np.add.at(cnt[k], ww[:, k], r)
        pwm = freq(cnt)
    return pwm

def donor_bits(f12, f2, s):
    e = enc(s[:12]); return float(np.log2(f12[np.arange(12), e] / f2[np.arange(12), e]).sum()) if (e >= 0).all() and len(e) == 12 else None

def branch_bits(pwm, bg, s):
    w = branch_windows(s); best = None
    for r in range(14):
        if (w[r] < 0).any(): continue
        t = float(np.log2(pwm[np.arange(9), w[r].astype(int)] / bg[w[r].astype(int)]).sum())
        if best is None or t > best: best = t
    return best

def folds(n, k, seed):
    import random
    idx = list(range(n)); random.Random(seed).shuffle(idx); return [idx[i::k] for i in range(k)]

def parse_model(p):
    sec, cur, th = {}, None, {}
    for l in open(p):
        l = l.rstrip("\n")
        if not l or l[0] == "#": continue
        if l[0] == "@": cur = l[1:].split()[0]; sec[cur] = []; continue
        if cur == "thresholds": k, v = l.split("\t"); th[k] = float(v)
        else: sec[cur].append([float(x) for x in l.split("\t")])
    return {k: np.array(v) for k, v in sec.items()}, th

def make_cases(u12, u2, out):
    import random
    rng = random.Random(12345); rows = []
    # real introns up to 1,500 nt (the C# driver also runs the O(sites^2) PredictIntrons pairing on each)
    s12 = [i for i, s in enumerate(u12) if len(s) <= 1500]; s2 = [i for i, s in enumerate(u2) if len(s) <= 1500]
    for i in rng.sample(s12, 150): rows.append(("u12real", u12[i]))
    for i in rng.sample(s2, 150): rows.append(("u2real", u2[i]))
    def rand(n): return "".join(rng.choice("ACGT") for _ in range(n))
    cons_d = "GTATCCTTTTGA"; cons_b = "TTCCTTAAC"
    for t in range(300):          # planted: consensus donor +/- mutations, planted branch at random distance
        d = list(("AT" if t % 3 == 0 else "GT") + cons_d[2:])
        for _ in range(rng.randint(0, 3)): d[rng.randrange(2, 12)] = rng.choice("ACGT")
        b = list(cons_b)
        for _ in range(rng.randint(0, 3)): b[rng.randrange(9)] = rng.choice("ACGT")
        dist = rng.randint(8, 21)
        # branch A (motif index 7) at L - dist: the motif ends at L - dist + 1, followed by dist - 3 filler nt and the AC/AG terminus
        seq = "".join(d) + rand(rng.randint(40, 200)) + "".join(b) + rand(dist - 3) + ("AC" if d[0] == "A" else "AG")
        rows.append(("planted", seq))
    for _ in range(100): rows.append(("random", rand(rng.randint(40, 300))))
    with open(out, "w") as f:
        for k, s in rows: f.write(k + "\t" + s + "\n")
    print("cases", len(rows))

def check(u12p, u2p, modelp, repp, csout):
    u12, u2 = read_fasta(u12p), read_fasta(u2p)
    sec, th = parse_model(modelp); rep = json.load(open(repp))
    f12, f2 = donor_freqs(u12, u2); bg = background(u2); pwm = em(u12, bg)
    errs = {"donor_u12": abs(f12 - sec["donor_u12"]).max(), "donor_u2": abs(f2 - sec["donor_u2"]).max(),
            "branch_u12": abs(pwm - sec["branch_u12"]).max(), "branch_bg": abs(bg - sec["branch_bg"][0]).max()}
    print("final-model max|diff|", errs); assert max(errs.values()) < 1e-9
    # CV
    K = 5; SEED = rep["seed"]; F12 = folds(len(u12), K, SEED); F2 = folds(len(u2), K, SEED + 1)
    P = np.zeros((len(u12), 2)); N = np.zeros((len(u2), 2))
    for k in range(K):
        a12 = set(F12[k]); a2 = set(F2[k])
        t12 = [s for i, s in enumerate(u12) if i not in a12]; t2 = [s for i, s in enumerate(u2) if i not in a2]
        g12, g2 = donor_freqs(t12, t2); b = background(t2); w = em(t12, b)
        for arr, idx, src in ((P, F12[k], u12), (N, F2[k], u2)):
            for i in idx: arr[i] = (donor_bits(g12, g2, src[i]), branch_bits(w, b, src[i]))
    def auc(p, n):
        from scipy.stats import rankdata
        r = rankdata(np.concatenate([p, n])); return (r[:len(p)].sum() - len(p) * (len(p) + 1) / 2) / (len(p) * len(n))
    for nm, j in (("donor", 0), ("branch", 1)):
        a = auc(P[:, j], N[:, j]); print("AUC", nm, a, rep["auc"][nm]); assert abs(a - rep["auc"][nm]) < 1e-9
    a = auc(P.sum(1), N.sum(1)); assert abs(a - rep["auc"]["sum"]) < 1e-9
    tp = ((P[:, 0] > th["donor_bits"]) & (P[:, 1] > th["branch_bits"])).sum(); fp = ((N[:, 0] > th["donor_bits"]) & (N[:, 1] > th["branch_bits"])).sum()
    print("rule tp/fp", tp, fp, rep["rule"]["tp"], rep["rule"]["fp"]); assert (tp, fp) == (rep["rule"]["tp"], rep["rule"]["fp"])
    # exhaustive threshold search (independent): no grid pair with <=3 FP has more TP
    best = max((int(((P[:, 0] > td) & (P[:, 1] > tb)).sum()) for td in np.arange(0, 15.01, .25) for tb in np.arange(-5, 12.01, .25)
                if ((N[:, 0] > td) & (N[:, 1] > tb)).sum() <= rep["max_fp"]))
    assert best == tp, (best, tp)
    if csout:                                   # compare with the C# bits
        n = 0; worst = 0.0; calls = 0
        for line in open(csout):
            kind, s, cd, cb, cu12 = line.rstrip("\n").split("\t")
            d = donor_bits(f12, f2, s); b = branch_bits(pwm, bg, s)
            worst = max(worst, abs(d - float(cd)), abs(b - float(cb)))
            ends = s[:2], s[-2:]
            call = d > th["donor_bits"] and b > th["branch_bits"] and ((ends == ("AT", "AC")) or (ends == ("GT", "AG")))
            assert call == (cu12 == "1"), (kind, d, b, cu12)
            calls += call; n += 1
        print("C# cases", n, "max|bits diff|", worst, "U12 calls", calls); assert worst < 1e-9
    print("ORACLE OK")

if __name__ == "__main__":
    if sys.argv[1] == "make-cases": make_cases(read_fasta(sys.argv[2]), read_fasta(sys.argv[3]), sys.argv[4])
    else: check(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6] if len(sys.argv) > 6 else None)
