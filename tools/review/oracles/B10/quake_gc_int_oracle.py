#!/usr/bin/env python3
"""ASSEMBLY-CORRECT-001 (R4-WP11a, A21-38) oracle: Quake `--int` and `--gc`.

Independent transcription (Python) of github.com/davek44/Quake, read as text only (nothing compiled or run):
  src/count-kmers.cpp           CountMers          -> count_kmers_int   (integer weight 1, canonical key f<r, non-ACGT skipped)
  bin/cov_model.py              model_cutoff       -> int_hist           (kmers.hist: only non-empty bins "cov\tcount")
  bin/cov_model.r               est.cov/model/cutoffs -> est_cov_rows / fit_int (row-index est.cov, Pareto error, histogram-weighted
                                                         likelihood, optim BFGS maxit 5000, cutoff = min((1:40)[ratio < goal]))
  bin/cov_model.py              model_q_gc_cutoffs -> gc_cutoffs         (AT bins 1..k-1, bin cutoffs duplicated at the extremes,
                                                         cat() prints 7 significant digits)
  src/bithash.cpp tab_file_load(vector) -> trusted by cutoffs[at]    (count >= cutoffs[count_at(kmer)])
The shared pieces (R's BFGS `vmmin`, dzeta, the q-mer model, the correction engine) are imported from quake_oracle.py (validated in F190).
Usage:  python3 quake_gc_int_oracle.py gen <seed> <outdir>
Writes quake_int_counts.jsonl, quake_int_model.jsonl, quake_gc_model.jsonl, quake_gc_correct.jsonl, quake_int_correct.jsonl
"""
import json, math, random, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy import special
import quake_oracle as Q


def count_kmers_int(reads, k):
    t = {}
    for s in reads:
        n = len(s)
        if n < k:
            continue
        nb = 0
        for i in range(k - 1):
            nb = k if s[i] not in "ACGT" else (nb - 1 if nb > 0 else nb)
        for i in range(k - 1, n):
            nb = k if s[i] not in "ACGT" else (nb - 1 if nb > 0 else nb)
            if nb == 0:
                key = Q.canon(s[i - k + 1:i + 1])
                t[key] = t.get(key, 0) + 1
    return t


def int_hist(counts):
    h = {}
    for c in counts:
        h[c] = h.get(c, 0) + 1
    return sorted(h.items())            # non-empty bins only


def est_cov_rows(hc):
    """cov_model.r est.cov on the histogram rows (R 1-based row index; NA -> error)."""
    n = len(hc)
    valley, i = hc[0], 1                  # 0-based
    while True:
        if i >= n:
            raise RuntimeError("NA in est.cov")
        if not (hc[i] < valley):
            break
        valley = hc[i]
        i += 1
    mh, mc = hc[i], i + 1
    while i < n:
        if hc[i] > mh:
            mh, mc = hc[i], i + 1
        i += 1
    return mc


def fit_int(counts, ratio=200):
    rows = int_hist(counts)
    ce = est_cov_rows([n for _, n in rows])
    rows = [(c, n) for c, n in rows if c < 1.25 * Q.MAXCOPY * ce]
    if not rows:
        raise RuntimeError("empty")
    cov = np.array([c for c, _ in rows], float)
    num = np.array([n for _, n in rows], float)
    maxcov = int(cov.max())
    copies = np.arange(1, Q.MAXCOPY + 1)

    def derr_of(sh):
        q = np.arange(1, maxcov + 2, dtype=float)
        pp = 1.0 - (1.0 / q) ** sh
        return pp[1:] - pp[:-1]           # derr[c-1] for c=1..maxcov

    def obj(x):
        zp, pe, sh, uv, vv = x
        if zp <= 0 or sh <= 0 or vv <= 0:
            return -math.inf
        dc = Q.dzeta(zp)
        de = derr_of(sh)
        z = cov[:, None] - copies[None, :] * uv
        var = copies[None, :] * vv
        dn = np.exp(-z * z / (2 * var)) / np.sqrt(2 * np.pi * var)
        row = pe * de[cov.astype(int) - 1] + (dc[None, :] * (1 - pe) * dn).sum(axis=1)
        with np.errstate(all="ignore"):
            lp = np.log(row) * num
        return -float(lp.sum())

    p, fmin = Q.vmmin(obj, [3, .9, 3, ce, 5 * ce], maxit=5000)
    zp, pe, sh, uv, vv = p
    dc = Q.dzeta(zp)
    de = derr_of(sh)
    cut = None
    for c in range(1, 41):
        if c > maxcov:
            raise RuntimeError("NA ratio")
        err = pe * de[c - 1]
        ne = float((dc * (1 - pe) * np.exp(-(c - copies * uv) ** 2 / (2 * copies * vv)) / np.sqrt(2 * np.pi * copies * vv)).sum())
        r = err / ne if ne != 0 else math.inf
        if math.isnan(r):
            raise RuntimeError("NaN ratio")
        if cut is None and r < ratio:
            cut = c
    if cut is None:
        raise RuntimeError("Inf cutoff")
    return list(p), fmin, cut


def g7(x):
    return float("%.7g" % x)


def gc_cutoffs(counts, k, ratio=200, sample=15000):
    bins = [[] for _ in range(k + 1)]
    for km in sorted(counts):
        bins[sum(ch in "AT" for ch in km)].append(counts[km])
    out = []
    for at in range(1, k):
        if not bins[at]:
            raise RuntimeError("empty bin")
        d = bins[at]
        if len(d) > sample:
            d = [d[i * len(d) // sample] for i in range(sample)]   # deterministic subsample, as the C# port
        _, _, cut = Q.fit_model(d, ratio)
        out.append(g7(cut))
        if at in (1, k - 1):
            out.append(g7(cut))
    return out


def trusted_ctx(counts, k, cutoffs, scalar=None):
    trusted, at, gc = set(), 0, 0
    for km, c in counts.items():
        thr = scalar if cutoffs is None else cutoffs[sum(ch in "AT" for ch in km)]
        if c >= thr:
            trusted.add(km); trusted.add(Q.revcomp(km))
            a = sum(ch in "AT" for ch in km)
            at += a; gc += k - a
    p0 = (at / (at + gc) / 2.0) if at + gc else 0.25
    return Q.Ctx(k, trusted, [p0, .5 - p0, .5 - p0, p0]), sum(1 for x in trusted if x <= Q.revcomp(x))


def correct_all(reads, quals, ctx, learn_model, keep, minlen=30):
    if learn_model:
        Q.learn(ctx, reads, quals)
    out = []
    for idx, (nt, qs) in enumerate(zip(reads, quals)):
        cs, _ = Q.correct_read(ctx, nt, qs, False)
        if len(cs) >= minlen:
            q = list(qs)
            for i in range(len(cs)):
                if cs[i] != nt[i]:
                    q[i] = chr(ctx.scale + 2)
            out.append([idx, cs, "".join(q[:len(cs)])])
        elif keep:
            out.append([idx, nt, qs])
    return out


def synth_hist(rng):
    """integer counts drawn from the generative model of cov_model.r (error Pareto, zeta copy number, Normal true)."""
    n = rng.choice([4000, 8000, 15000])
    uv = rng.choice([12, 20, 30, 45])
    pe = rng.choice([.3, .5, .7])
    sh = rng.choice([1.5, 2.5, 3.5])
    out = []
    for _ in range(n):
        if rng.random() < pe:
            out.append(max(1, int(math.ceil(rng.random() ** (-1.0 / sh)))) )
        else:
            copy = 1 if rng.random() < .85 else rng.randint(2, 4)
            out.append(max(1, int(round(rng.gauss(copy * uv, math.sqrt(copy * uv * 1.5))))))
    return out


def main():
    seed, outdir = int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    files = {n: open(os.path.join(outdir, n), "w") for n in
             ["quake_int_counts.jsonl", "quake_int_model.jsonl", "quake_gc_model.jsonl", "quake_gc_correct.jsonl", "quake_int_correct.jsonl"]}
    # 1. integer counting (24 cases)
    for _ in range(24):
        k = rng.choice([3, 4, 5, 8])
        reads = []
        for _ in range(rng.randint(1, 6)):
            L = rng.randint(2, 30)
            reads.append("".join(rng.choice("ACGTACGTN") for _ in range(L)))
        c = count_kmers_int(reads, k)
        files["quake_int_counts.jsonl"].write(json.dumps({"k": k, "reads": reads, "counts": sorted(c.items())}) + "\n")
    # 2. integer coverage model (40 cases, failures recorded)
    ok = 0
    n_int = 0
    while n_int < 40:
        counts = synth_hist(rng)
        hist = int_hist(counts)
        try:
            p, fmin, cut = fit_int(counts)
            row = {"hist": hist, "params": p, "nll": fmin, "cutoff": cut, "error": None}
            ok += 1
        except RuntimeError as e:
            row = {"hist": hist, "error": str(e)}
        files["quake_int_model.jsonl"].write(json.dumps(row) + "\n")
        n_int += 1
    print("int model ok", ok, "of", n_int)
    # 3. per-AT model: synthetic k=7 canonical counts, AT-dependent coverage (14 cases)
    k = 7
    allk = sorted({Q.canon("".join(t)) for t in __import__("itertools").product("ACGT", repeat=k)})
    ng = 0
    while ng < 14:
        base = rng.choice([14, 22, 35])
        counts = {}
        for km in allk:
            at = sum(ch in "AT" for ch in km)
            mu = base * (0.55 + 0.15 * at) if rng.random() < .8 else base * (0.55 + 0.15 * at) * 2
            if rng.random() < .35:
                c = float(rng.choice([1, 1, 1, 2, 2, 3]))
            else:
                c = max(1.0, round(rng.gauss(mu, math.sqrt(mu * 1.6)), 1))
            counts[km] = c
        try:
            cuts = gc_cutoffs(counts, k)
            row = {"k": k, "counts": [counts[km] for km in allk], "cutoffs": cuts, "error": None}
        except RuntimeError as e:
            row = {"k": k, "counts": [counts[km] for km in allk], "error": str(e)}
        files["quake_gc_model.jsonl"].write(json.dumps(row) + "\n")
        ng += 1
    # 4. correction with explicit per-AT cut-offs (60 cases) and 5. integer counts with explicit cut-off (40 cases)
    for mode, nmax, fn in (("gc", 60, "quake_gc_correct.jsonl"), ("int", 40, "quake_int_correct.jsonl")):
        for _ in range(nmax):
            k = rng.choice([8, 9, 10, 11])
            glen, rlen = rng.choice([(150, 40), (200, 45), (120, 36)])
            reads, quals = Q.simulate(rng, glen, rlen, rng.choice([20, 30]), rng.choice([.01, .02, .04]))
            learn_model = rng.random() < .7
            keep = rng.random() < .3
            if mode == "gc":
                counts = Q.count_qmers(reads, quals, k)
                cuts = [float(rng.choice([1.0, 2.0, 3.5, 5.0])) + (0.5 * a if rng.random() < .5 else 0) for a in range(k + 1)]
                ctx, nt = trusted_ctx(counts, k, cuts)
                extra = {"atCutoffs": cuts}
            else:
                counts = count_kmers_int(reads, k)
                cut = float(rng.choice([2, 3, 4, 6]))
                ctx, nt = trusted_ctx(counts, k, None, cut)
                extra = {"cutoff": cut}
            res = correct_all(reads, quals, ctx, learn_model, keep)
            files[fn].write(json.dumps({"k": k, "learn": learn_model, "keep": keep, "reads": reads, "quals": quals, **extra,
                                        "out": res, "trusted": nt}) + "\n")
    for f in files.values():
        f.close()


if __name__ == "__main__":
    main()
