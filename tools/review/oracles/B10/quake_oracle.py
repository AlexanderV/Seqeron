#!/usr/bin/env python3
"""ASSEMBLY-CORRECT-001 (R1-WP21b, A9-6) oracle: Quake q-mer error correction.

Independent transcription (Python, numpy float32 where the C++ uses `float`) of github.com/davek44/Quake:
  src/count-qmers.cpp   CountMers            -> count_qmers   (q-mer weights, canonical key, '%f' rounding)
  bin/cov_model.py + bin/cov_model_qmer.r    -> est_cov / fit_model / find_cutoff (R optim BFGS = vmmin transcription;
                                                dzeta/pgamma/dgamma from scipy.special = independent special functions)
  src/correct.cpp / src/Read.cpp / edit.cpp  -> learn / correct_read (error_region(_chop), correct_cc, check_trust, quick_trim)
Nothing of Quake was compiled or run (privacy/policy: downloaded third-party code is only read).
Usage (python3 -I is fine for `selfcheck`; `gen` imports numpy/scipy):
  python3 quake_oracle.py selfcheck
  python3 quake_oracle.py gen <seed> <n_cases> <out.jsonl>        # correction cases with explicit cutoff + learned model
  python3 quake_oracle.py modelgen <seed> <n_cases> <out.jsonl>   # coverage-model cases (counts -> cutoff, parameters)
"""
import heapq, json, math, random, struct, sys
import numpy as np
from scipy import special, optimize

F32 = np.float32
SPREAD, MINLIKE, LEARNLIKE = float(F32(0.1)), float(F32(0.000001)), float(F32(0.00001))
MAXQ, MAXQUEUE = 60, 400000
NTS = "ACGTN"
SCALE = 33


def r6(x):
    return float("%f" % x)


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def canon(s):
    r = revcomp(s)
    return s if s < r else r


def baseprob(q):
    return max(.25, 1.0 - 10.0 ** (-(q / 10.0)))


# ----------------------------------------------------------------------------- count-qmers
def count_qmers(reads, quals, k):
    t = {}
    for s, qs in zip(reads, quals):
        n = len(s)
        if n < k:
            continue
        p = [baseprob(ord(c) - SCALE) for c in qs]
        quality, nb = 1.0, 0
        for i in range(k - 1):
            quality *= p[i]
            nb = k if s[i] == "N" else (nb - 1 if nb > 0 else nb)
        for i in range(k - 1, n):
            quality = quality * p[i] if i == k - 1 else quality * (p[i] / p[i - k])
            nb = k if s[i] == "N" else (nb - 1 if nb > 0 else nb)
            if nb == 0 and quality > .0001:
                key = canon(s[i - k + 1:i + 1])
                t[key] = t.get(key, 0.0) + quality
    return {a: r6(v) for a, v in t.items()}


# ----------------------------------------------------------------------------- coverage model
MAXCOPY = 30


def est_cov(d):
    mx = int(round(max(d))) + 1  # numpy/py round = half-even like R
    hc = np.zeros(mx)
    for v in d:
        hc[0 if v <= 1 else int(math.ceil(v)) - 1] += 1
    valley, i = hc[0], 1
    while hc[i] < valley:
        valley = hc[i]
        i += 1
    mh, mc = hc[i], i + 1
    while i < len(hc):
        if hc[i] > mh:
            mh, mc = hc[i], i + 1
        i += 1
    if valley > 0 and mh / valley < 1.5:
        raise RuntimeError("no reliable peak")
    return mc


def dzeta(p):
    s = float(p) + 1.0
    return np.arange(1, MAXCOPY + 1) ** (-s) / special.zeta(s, 1)


def dgamma(x, shape, scale):
    from scipy.stats import gamma
    return gamma.pdf(x, shape, scale=scale)


def vmmin(fn, b0, maxit=1000):
    """R src/appl/optim.c vmmin + fmingr (ndeps 1e-3), transcribed."""
    stepredn, acctol, reltest = 0.2, 1e-4, 10.0
    reltol = math.sqrt(2.220446049250313e-16)
    n = len(b0)
    b = list(b0)

    def grad(x):
        g = []
        for i in range(n):
            xp = list(x); xp[i] = x[i] + 1e-3; v1 = fn(xp)
            xm = list(x); xm[i] = x[i] - 1e-3; v2 = fn(xm)
            gi = (v1 - v2) / 2e-3
            if not math.isfinite(gi):
                raise RuntimeError("non-finite finite-difference value")
            g.append(gi)
        return g

    f = fn(b)
    if not math.isfinite(f):
        raise RuntimeError("initial value not finite")
    fmin = f
    funcount = gradcount = 1
    g = grad(b)
    it = 1
    ilast = gradcount
    B = [[0.0] * n for _ in range(n)]
    t = [0.0] * n
    X = [0.0] * n
    c = [0.0] * n
    while True:
        if ilast == gradcount:
            for i in range(n):
                for j in range(i):
                    B[i][j] = 0.0
                B[i][i] = 1.0
        for i in range(n):
            X[i] = b[i]
            c[i] = g[i]
        gradproj = 0.0
        for i in range(n):
            s = 0.0
            for j in range(i + 1):
                s -= B[i][j] * g[j]
            for j in range(i + 1, n):
                s -= B[j][i] * g[j]
            t[i] = s
            gradproj += s * g[i]
        if gradproj < 0.0:
            steplength = 1.0
            accpoint = False
            while True:
                count = 0
                for i in range(n):
                    b[i] = X[i] + steplength * t[i]
                    if reltest + X[i] == reltest + b[i]:
                        count += 1
                if count < n:
                    f = fn(b)
                    funcount += 1
                    accpoint = math.isfinite(f) and f <= fmin + gradproj * steplength * acctol
                    if not accpoint:
                        steplength *= stepredn
                if count == n or accpoint:
                    break
            enough = f > -math.inf and abs(f - fmin) > reltol * (abs(fmin) + reltol)
            if not enough:
                count = n
                fmin = f
            if count < n:
                fmin = f
                g = grad(b)
                gradcount += 1
                it += 1
                D1 = 0.0
                for i in range(n):
                    t[i] = steplength * t[i]
                    c[i] = g[i] - c[i]
                    D1 += t[i] * c[i]
                if D1 > 0:
                    D2 = 0.0
                    for i in range(n):
                        s = 0.0
                        for j in range(i + 1):
                            s += B[i][j] * c[j]
                        for j in range(i + 1, n):
                            s += B[j][i] * c[j]
                        X[i] = s
                        D2 += s * c[i]
                    D2 = 1.0 + D2 / D1
                    for i in range(n):
                        for j in range(i + 1):
                            B[i][j] += (D2 * t[i] * t[j] - X[i] * t[j] - t[i] * X[j]) / D1
                else:
                    ilast = gradcount
            else:
                if ilast < gradcount:
                    count = 0
                    ilast = gradcount
        else:
            count = 0
            if ilast == gradcount:
                count = n
            else:
                ilast = gradcount
        if it >= maxit:
            break
        if gradcount - ilast > 2 * n:
            ilast = gradcount
        if not (count != n or ilast != gradcount):
            break
    return b, fmin


def fit_model(d, ratio=200):
    d = np.array(d, dtype=float)
    ce = est_cov(d)
    cov = d[d < 1.25 * MAXCOPY * ce]
    maxcov = cov.max()
    mcd = int(math.ceil(maxcov))
    cov = np.where(cov == 0, 1e-12, cov)
    ceilc = np.ceil(cov).astype(int)
    copies = np.arange(1, MAXCOPY + 1)

    def obj(x):
        zp, pe, sh, sc, uv, vv = x
        if zp <= 0 or pe <= 0 or pe >= 1 or sh <= 0 or sc <= 0 or vv <= 0:
            return -math.inf
        dc = dzeta(zp)
        cdf = special.gammainc(sh, np.arange(0, mcd + 1) / sc)
        dg = cdf[1:] - cdf[:-1]
        row = pe * dg[ceilc - 1]
        z = cov[:, None] - copies[None, :] * uv
        var = copies[None, :] * vv
        dn = np.exp(-z * z / (2 * var)) / np.sqrt(2 * np.pi * var)
        row = row + (dc[None, :] * (1 - pe) * dn).sum(axis=1)
        return -float(np.log(row).sum())

    p, fmin = vmmin(obj, [2, .9, .8, .5, ce, 3.0 * ce])
    return p, fmin, find_cutoff(p, ratio)


def find_cutoff(p, ratio):
    zp, pe, sh, sc, uv, vv = p
    dc = dzeta(zp)
    copies = np.arange(1, MAXCOPY + 1)

    def ratios(c):
        err = pe * dgamma(c, sh, sc)
        var = copies * vv
        ne = (dc * (1 - pe) * np.exp(-(c - copies * uv) ** 2 / (2 * var)) / np.sqrt(2 * np.pi * var)).sum()
        return err / ne

    covmax, dmax = 0.0, 0.0
    for i in range(3001):
        c = i * 0.01
        de = dgamma(c, sh, sc)
        if de > dmax:
            dmax, covmax = de, c
    best, rbest = 0.0, abs(ratios(0.0) - ratio)
    n = int((25 - covmax) / 0.01 + 1e-10)
    for i in range(n + 1):
        c = min(covmax + i * 0.01, 25)
        r = abs(ratios(c) - ratio)
        if r < rbest:
            best, rbest = c, r
    return best


# ----------------------------------------------------------------------------- correction
class Ctx:
    def __init__(self, k, trusted, prior, scale=33, trimq=3, minlen=30):
        self.k, self.trusted, self.prior, self.scale, self.trimq, self.minlen = k, trusted, prior, scale, trimq, minlen
        self.ntnt = [[[0.0 if i == j else 1.0 / 3.0 for j in range(4)] for i in range(4)] for _ in range(MAXQ)]


def make_ctx(counts, k, cutoff, **kw):
    trusted, at, gc = set(), 0, 0
    for kmer, c in counts.items():
        if c >= cutoff:
            trusted.add(kmer); trusted.add(revcomp(kmer))
            a = sum(ch in "AT" for ch in kmer)
            at += a; gc += k - a
    p0 = (at / (at + gc) / 2.0) if at + gc else 0.25
    return Ctx(k, trusted, [p0, .5 - p0, .5 - p0, p0], **kw), sum(1 for x in trusted if x <= revcomp(x))


def is_trusted(ctx, seq, st):
    w = seq[st:st + ctx.k]
    if any(v >= 4 for v in w):
        return False
    return "".join(NTS[v] for v in w) in ctx.trusted


class Read:
    def __init__(self, iseq, quals, untrusted, rl, ctx):
        self.ctx, self.rl, self.tl = ctx, rl, rl
        self.seq = list(iseq[:rl]); self.quals = list(quals[:rl])
        self.untrusted = untrusted
        self.prob = [F32(baseprob(q)) for q in self.quals]
        self.gl = F32(1.0)
        self.trusted_read = None
        for q in self.quals:
            if q >= MAXQ:
                raise ValueError("quality too high")

    def printc(self, cor, n):
        out = []
        for i in range(n):
            to = -1
            for (ix, t) in cor:
                if ix == i:
                    to = t
            out.append(NTS[to if to != -1 else self.seq[i]])
        return "".join(out)

    def like(self, parent, first, e, nt):
        pr = self.ctx.prior
        if self.seq[e] < 4:
            p = float(self.prob[e])
            core = (1.0 - p) * self.ctx.ntnt[self.quals[e]][nt][self.seq[e]] * pr[nt] / (p * pr[self.seq[e]])
            return F32(core) if first else F32(float(parent) * (1.0 - p) * self.ctx.ntnt[self.quals[e]][nt][self.seq[e]] * pr[nt] / (p * pr[self.seq[e]]))
        return F32(pr[nt] / (1.0 / 3.0)) if first else F32(float(parent) * pr[nt] / (1.0 / 3.0))

    def inter(self, sub, region):
        k = self.ctx.k
        st, en = 0, self.rl - 1
        for u in sub:
            if st <= u + k - 1 and u <= en:
                st, en = max(st, u), min(en, u + k - 1)
            else:
                return False
        region.extend(range(st, en + 1))
        return True

    def union(self, sub, region):
        s = set()
        for u in sub:
            s.update(range(u, u + self.ctx.k))
        region.extend(sorted(s))

    def region_big(self, sub):
        k = self.ctx.k
        region = []
        if not self.inter(sub, region):
            self.union(sub, region)
        f, b = region[0], region[-1]
        if k - 1 >= f:
            region.extend(range(f - 1, -1, -1))
        if self.tl - k <= b:
            region.extend(range(b + 1, self.tl))
        return region

    def region_chop(self, sub):
        k = self.ctx.k
        region = []
        if not self.inter(sub, region):
            self.union(sub, region)
        rlk = sub[0] - 1
        if rlk >= 0:
            region = [r for r in region if r > rlk + k - 1]
            pre = region[0] - 1
            if pre >= 0 and (float(self.prob[pre]) < .99 or self.prob[pre] <= self.prob[pre + 1]):
                region.insert(0, pre)
        else:
            region.extend(range(region[0] - 1, -1, -1))
        lrk = sub[-1] + 1
        if lrk + k - 1 < self.tl:
            region = [r for r in region if r < lrk]
        else:
            region.extend(range(region[-1] + 1, self.tl))
        return region

    def qsort(self, idx, left, right):
        i, j = left, right
        pivot = self.prob[idx[(left + right) // 2]]
        while i <= j:
            while self.prob[idx[i]] < pivot:
                i += 1
            while self.prob[idx[j]] > pivot:
                j -= 1
            if i <= j:
                idx[i], idx[j] = idx[j], idx[i]
                i += 1; j -= 1
        if left < j:
            self.qsort(idx, left, j)
        if i < right:
            self.qsort(idx, i, right)

    def check_trust(self, cr):
        if not cr["cors"]:
            return False
        save = []
        for (ix, t) in cr["cors"]:
            save.append(self.seq[ix]); self.seq[ix] = t
        k = self.ctx.k
        e = cr["cors"][-1][0]
        st, en = max(0, e - k + 1), min(e, self.tl - k)
        for i in range(st, en + 1):
            cr["unt"][i] = not is_trusted(self.ctx, self.seq, i)
        for (ix, _), s in zip(cr["cors"], save):
            self.seq[ix] = s
        return not any(cr["unt"])

    def correct_cc(self, region_in, sub, learning):
        k = self.ctx.k
        region = list(region_in)
        if region:
            self.qsort(region, 0, len(region) - 1)
        else:
            return 3
        nt99 = sum(1 for r in region if float(self.prob[r]) < .99)
        nonacgt = sum(1 for r in region if self.seq[r] >= 4)
        mylike, myglobal, myspread = MINLIKE, MINLIKE, SPREAD
        if learning:
            if nt99 >= 8 or nonacgt > 1:
                return 2
            mylike = myglobal = LEARNLIKE
            myspread = SPREAD / 2.0
        elif nt99 >= 13 or nonacgt > 2:
            return 2
        elif nt99 >= 11:
            mylike = .05
        elif nt99 >= 9:
            mylike = .001
        heap, order = [], [0]

        def push(cr):
            order[0] += 1
            heapq.heappush(heap, (-float(cr["like"]), cr["re"], order[0], cr))

        bit = [False] * (self.tl + 1)
        for u in sub:
            bit[u] = True
        added = True
        re = 0
        while re < len(region) and added:
            e = region[re]
            added = False
            for nt in range(4):
                if self.seq[e] != nt:
                    push({"cors": [(e, nt)], "unt": list(bit), "like": self.like(0, True, e, nt), "re": re + 1})
                    added = True
            re += 1
        self.trusted_read = None
        tl_like = F32(0)
        ambiguous = False
        while heap:
            if len(heap) > MAXQUEUE:
                self.trusted_read = None
                break
            cr = heapq.heappop(heap)[3]
            if self.trusted_read is not None:
                if float(cr["like"]) < float(tl_like) * myspread:
                    break
            elif float(cr["like"]) < mylike or float(self.gl * cr["like"]) < myglobal:
                break
            uc = sum(cr["unt"])
            if self.check_trust(cr):
                if self.trusted_read is None:
                    self.trusted_read, tl_like = cr, cr["like"]
                else:
                    ambiguous = True
                    self.trusted_read = None
                    break
            if (sum(cr["unt"]) - uc) * 3 < k:
                add = True
                re = cr["re"]
                while re < len(region) and add:
                    e = region[re]
                    add = False
                    for nt in range(4):
                        if self.seq[e] != nt:
                            lk = self.like(cr["like"], False, e, nt)
                            if self.trusted_read is not None:
                                if float(lk) < float(tl_like) * myspread:
                                    continue
                            elif float(lk) < mylike * myspread or float(self.gl * lk) < myglobal * myspread:
                                continue
                            push({"cors": cr["cors"] + [(e, nt)], "unt": list(cr["unt"]), "like": lk, "re": re + 1})
                            add = True
                    re += 1
        if self.trusted_read is not None:
            return 0
        return 1 if ambiguous else (2 if len(heap) > MAXQUEUE else 3)

    def correct(self, learning):
        k = self.ctx.k
        ccs = [[self.untrusted[0]]]
        for i in range(1, len(self.untrusted)):
            if self.untrusted[i - 1] + k - 1 < self.untrusted[i]:
                ccs.append([])
            ccs[-1].append(self.untrusted[i])
        multi = []
        for cc in ccs:
            chop = self.region_chop(cc)
            cc_code = self.correct_cc(chop, cc, learning)
            if cc_code > 0:
                big = self.region_big(cc)
                if len(chop) == len(big):
                    return self.printc(multi, chop[0] if cc_code == 1 else cc[0])
                bc = self.correct_cc(big, cc, learning)
                if bc == 1:
                    return self.printc(multi, chop[0] if cc_code == 1 else big[0])
                if bc in (2, 3):
                    return self.printc(multi, cc[0])
            self.gl = F32(self.gl * self.trusted_read["like"])
            multi.extend(self.trusted_read["cors"])
        self.trusted_read = {"cors": multi, "unt": self.trusted_read["unt"], "like": self.gl}
        return self.printc(multi, self.tl)


def correct_read(ctx, nt, qs, learning):
    n = len(nt)
    iseq = [NTS.index(c) for c in nt]
    quals = [ord(c) - ctx.scale for c in qs]
    untrusted = []
    if n < ctx.minlen:
        tl = 0
    else:
        for i in range(0, n - ctx.k + 1):
            if not is_trusted(ctx, iseq, i):
                untrusted.append(i)
        cur = mx = 0
        tl = n
        for i in range(n - 1, -1, -1):
            cur += ctx.trimq - quals[i]
            if cur > mx:
                mx, tl = cur, i
        while untrusted and untrusted[-1] > tl - ctx.k:
            untrusted.pop()
    if not untrusted:
        return nt[:tl], None
    r = Read(iseq, quals, untrusted, tl, ctx)
    out = r.correct(learning)
    return out, (r.trusted_read["cors"] if r.trusted_read else None)


def learn(ctx, reads, quals):
    counts = [[[0] * 4 for _ in range(4)] for _ in range(MAXQ)]
    samples = 0
    for nt, qs in zip(reads, quals):
        if samples > 200000:
            break
        out, cors = correct_read(ctx, nt, qs, True)
        if len(out) < ctx.minlen or cors is None:
            continue
        for (ix, to) in cors:
            o = NTS.index(nt[ix])
            if o < 4:
                counts[ord(qs[ix]) - ctx.scale][to][o] += 1
                samples += 1
    actual = [[sum(counts[q][i]) for i in range(4)] for q in range(MAXQ)]
    for q in range(1, MAXQ):
        for i in range(4):
            for j in range(4):
                num = den = 0.0
                for qr in range(1, MAXQ):
                    w = math.exp(-((qr - q) ** 2) / 8.0)
                    num += counts[qr][i][j] * w
                    den += actual[qr][i] * w
                if den > 0:
                    ctx.ntnt[q][i][j] = num / den


def pipeline(reads, quals, k, cutoff, learn_model=True, keep=False, trimq=3, minlen=30):
    counts = count_qmers(reads, quals, k)
    ctx, ntrusted = make_ctx(counts, k, cutoff, trimq=trimq, minlen=minlen)
    if learn_model:
        learn(ctx, reads, quals)
    out = []
    for idx, (nt, qs) in enumerate(zip(reads, quals)):
        cs, _ = correct_read(ctx, nt, qs, False)
        if len(cs) >= minlen:
            q = list(qs)
            for i in range(len(cs)):
                if cs[i] != nt[i]:
                    q[i] = chr(ctx.scale + 2)
            out.append([idx, cs, "".join(q[:len(cs)])])
        elif keep:
            out.append([idx, nt, qs])
    return out, ntrusted


# ----------------------------------------------------------------------------- case generation
def simulate(rng, glen, rlen, cov, err):
    g = "".join(rng.choice("ACGT") for _ in range(glen))
    reads, quals = [], []
    for _ in range(glen * cov // rlen):
        st = rng.randrange(glen - rlen + 1)
        s = list(g[st:st + rlen])
        if rng.random() < .5:
            s = list(revcomp("".join(s)))
        q = []
        for i in range(rlen):
            bad = rng.random() < err
            if bad:
                s[i] = rng.choice([c for c in "ACGT" if c != s[i]]) if rng.random() < .9 else "N"
                q.append(rng.randrange(2, 20))
            else:
                q.append(rng.randrange(8, 41) if rng.random() < .08 else rng.randrange(25, 41))
        reads.append("".join(s)); quals.append("".join(chr(33 + x) for x in q))
    return reads, quals


def main():
    mode = sys.argv[1]
    if mode == "selfcheck":
        # scipy BFGS cross-check of the vmmin transcription on a Rosenbrock + zeta/gamma special functions
        p, f = vmmin(lambda x: (1 - x[0]) ** 2 + 100 * (x[1] - x[0] ** 2) ** 2, [-1.2, 1])
        r = optimize.minimize(lambda x: (1 - x[0]) ** 2 + 100 * (x[1] - x[0] ** 2) ** 2, [-1.2, 1], method="BFGS")
        print("vmmin Rosenbrock", p, f, "scipy", r.x, r.fun)
        print("zeta(2.5)", special.zeta(2.5, 1), "gammainc(.8,1.3)", special.gammainc(.8, 1.3))
        return
    seed, n, out = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    rng = random.Random(seed)
    with open(out, "w") as fo:
        for c in range(n):
            if mode == "gen":
                k = rng.choice([8, 9, 10, 11])
                glen, rlen = rng.choice([(150, 40), (200, 45), (120, 36)])
                reads, quals = simulate(rng, glen, rlen, rng.choice([20, 30]), rng.choice([.01, .02, .04]))
                cutoff = rng.choice([2.0, 3.5, 5.0])
                learn_model = rng.random() < .7
                keep = rng.random() < .3
                res, nt = pipeline(reads, quals, k, cutoff, learn_model, keep)
                fo.write(json.dumps({"k": k, "cutoff": cutoff, "learn": learn_model, "keep": keep, "reads": reads, "quals": quals,
                                     "out": res, "trusted": nt}) + "\n")
            else:
                glen = rng.choice([1500, 2500])
                reads, quals = simulate(rng, glen, 50, rng.choice([25, 40]), rng.choice([.01, .02]))
                k = 12
                counts = count_qmers(reads, quals, k)
                ordered = [counts[a] for a in sorted(counts)]
                try:
                    p, fmin, cut = fit_model(ordered)
                except RuntimeError as e:
                    print("skip", e)
                    continue
                fo.write(json.dumps({"k": k, "reads": reads, "quals": quals, "n_counts": len(ordered), "cutoff": cut,
                                     "params": p, "nll": fmin}) + "\n")


if __name__ == "__main__":
    main()
