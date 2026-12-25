"""Oracle for ASSEMBLY-DBG-001 R5-WP2 (F670): SPAdes k-mer coverage model (GenomicInfoFiller / KMerCoverageModel::Fit).

Independent transcription of ablab/spades v3.15.5 `assembler/src/common/modules/coverage_model/kmer_coverage_model.cpp`,
`common/math/smooth.hpp` (Smooth3RS3R, size_t wrap-around reproduced with Python ints mod 2**64) and
`common/stages/genomic_info_filler.cpp`.  The numeric kernel is NOT re-implemented: the M step uses the real NLopt library
(`pip install nlopt`, LN_NELDERMEAD, set_max_objective, xtol_rel = ftol_rel = 1e-8, maxeval = 5*6*it), zeta from
scipy.special.zeta (boost::math::zeta equivalent) and the skew-normal pdf from scipy.stats.skewnorm
(boost::math::skew_normal equivalent), so the C# port (own simplex, own zeta/erfc) is compared with library code.

`python3 spades_covmodel_oracle.py gen <seed> <n> <out.jsonl>` writes one row per simulated k-mer coverage histogram (`expected` = this transcription).
`bash spades_covmodel_real.sh WORKDIR rows.jsonl` then compiles the REAL SPAdes `kmer_coverage_model.cpp` (Boost.Math zeta / skew_normal + system NLopt 2.7.1) and
replaces `expected` by its output (this transcription stays in `nloptOracle`); on the 126 committed rows the compiled SPAdes and this transcription agree on
converged / ec_bound / low threshold / genome size in 126/126 and on the mean to 1e-5 in 125/126.
"""
import json, math, random, sys
import numpy as np
import nlopt
from scipy import special
from scipy.special import zeta
from scipy.stats import skewnorm

M64 = (1 << 64) - 1
MAXCOPY = 10


def med3(u, v, w):
    if (u <= v <= w) or (u >= v >= w): return v
    if (u <= w <= v) or (u >= w >= v): return w
    return u


def idx_med3(u, v, w):
    if (u <= v <= w) or (u >= v >= w): return 0
    if (u <= w <= v) or (u >= w >= v): return 1
    return -1


def end_step(x, y, n, rule):
    if rule == 'copy':
        y[0] = x[0]; y[n - 1] = x[n - 1]; return False
    if rule == 'tukey':
        y[0] = med3((3 * y[1] - 2 * y[2]) & M64, x[0], y[1])
        c = y[0] != x[0]
        y[n - 1] = med3(y[n - 2], x[n - 1], (3 * y[n - 2] - 2 * y[n - 3]) & M64)
        return c or y[n - 1] != x[n - 1]
    return False


def sm3(x, y, n, rule):
    chg = False
    for i in range(1, n - 1):
        j = idx_med3(x[i - 1], x[i], x[i + 1])
        y[i] = x[i + j]
        chg = chg or j != 0
    return chg | end_step(x, y, n, rule)


def sm3r(x, y, z, n, rule):
    chg = sm3(x, y, n, 'copy')
    while chg:
        chg = sm3(y, z, n, 'no')
        if chg:
            for i in range(1, n - 1): y[i] = z[i]
    end_step(x, y, n, rule)


def split_test(x, i):
    if x[i] != x[i + 1]: return False
    if (x[i - 1] <= x[i] and x[i + 1] <= x[i + 2]) or (x[i - 1] >= x[i] and x[i + 1] >= x[i + 2]): return False
    return True


def split3(x, y, n):
    chg = False
    for i in range(n): y[i] = x[i]
    for i in range(2, n - 3):
        if split_test(x, i):
            j = idx_med3(x[i], x[i - 1], (3 * x[i - 1] - 2 * x[i - 2]) & M64)
            if j > -1:
                y[i] = x[i - 1] if j == 0 else (3 * x[i - 1] - 2 * x[i - 2]) & M64
                chg = y[i] != x[i]
            j = idx_med3(x[i + 1], x[i + 2], (3 * x[i + 2] - 2 * x[i + 3]) & M64)
            if j > -1:
                y[i + 1] = x[i + 2] if j == 0 else (3 * x[i + 2] - 2 * x[i + 3]) & M64
                chg = y[i + 1] != x[i + 1]
    return chg


def smooth(cov):
    n = len(cov)
    y = [0] * n; z = [0] * n; w = [0] * n
    sm3r(cov, y, z, n, 'tukey')
    if split3(y, z, n):
        sm3r(z, y, w, n, 'tukey')
    return y


def dzeta(x, p): return x ** (-p - 1) / zeta(p + 1, 1)


def perr(i, scale, shape):          # i: ndarray of coverages (>=1)
    return (1 + shape * (i - 1) / scale) ** (-1.0 / shape) - (1 + shape * i / scale) ** (-1.0 / shape)


_SQRT_2PI = math.sqrt(2 * math.pi)


def skew_pdf(x, a, loc, scale):
    """scipy.stats.skewnorm.pdf(x, a, loc, scale) without the argument-reduction overhead (same formula and the same scipy.special.ndtr; the result is bit-identical,
    checked against scipy on 20000 random calls; anything outside the plain finite case goes to scipy)."""
    if not (scale > 0 and math.isfinite(loc) and math.isfinite(scale) and math.isfinite(a)):
        return skewnorm.pdf(x, a, loc=loc, scale=scale)
    y = (x - loc) / scale
    v = np.exp(-y ** 2 / 2.0) / _SQRT_2PI
    if a != 0:
        v = 2. * v * special.ndtr(a * y)
    return v / scale


def pgood(i, zp, u, sd, shape, mix=None):
    res = np.zeros_like(i, dtype=float)
    for c in range(MAXCOPY):
        w = mix[c] if mix is not None else dzeta(c + 1, zp)
        res += w * skew_pdf(i, shape, (c + 1) * u, sd * math.sqrt(c + 1))
    return res


def estep(x, p, n):
    zp, shape, u, sd, scale, shape2 = x
    i = np.arange(1, n + 1, dtype=float)
    with np.errstate(all='ignore'):
        pe = p * perr(i, scale, shape)
        r = pe / (pe + (1 - p) * pgood(i, zp, u, sd, shape2))
    r = np.where(np.isfinite(r), r, 1.0)
    return [float(v) for v in r]


def rnd(t): return math.floor(t + 0.5 + 1e-10)


def fit(cov, pthr=0.05, sthr=0.999):
    n = len(cov)
    if n <= 10: return None
    sc = smooth(cov)
    v = sc[0]; idx = 1
    while idx < n and sc[idx] < v:
        v = sc[idx]; idx += 1
    valley = idx - 1
    maxcov = valley + 1
    at = lambda i: cov[i] if i < n else 0       # AtMaxCov: the valley can be the last bin; 0 stands for the out-of-range read (F2701)
    mh = at(maxcov)
    for i in range(valley + 1, n):
        if cov[i] > mh: mh = cov[i]; maxcov = i
    second = min(2 * maxcov - valley, n)
    after = sum(cov[valley + 1:second])
    cc = 0
    for i in range(valley + 1, second):
        if cc > after // 2:
            maxcov = max(i, maxcov); break
        cc += cov[i]
    mv = [0] * (1 + maxcov - valley)
    mv[0] = at(maxcov); tm = mv[0]
    for i in range(1, min(maxcov - valley, n - maxcov)):
        mv[i] = cov[maxcov + i] + cov[maxcov - i]; tm += mv[i]
    mad = 0; sd = math.sqrt(5 * maxcov)
    for i in range(maxcov - valley):
        if mad > tm // 2: sd = float(i); break
        mad += mv[i]
    sd *= 1.4826
    before = sum(cov[:valley + 1]); total = sum(cov)
    ep = before / total
    ep = min(1 - 1e-3, ep); ep = max(1e-3, ep)
    x = [3.0, 3.0, float(maxcov), sd, 1.0, 0.0]
    good = cov[:min(n, 5 * MAXCOPY * maxcov // 4)]
    prev = 2.0; it = 1
    while abs(prev - ep) > 1e-8:
        z = estep(x, ep, len(good))
        prev = ep
        ep = sum(z[i] * good[i] for i in range(len(good))) / total
        last = abs(prev - ep) <= 1e-8

        gz = np.array(z); gg = np.array(good, dtype=float)

        def f(xx, grad):
            zp, shape, u, s, scale, shape2 = xx
            if zp <= 1 or shape <= 0 or s <= 0 or u <= 0 or scale <= 0 or not all(map(math.isfinite, xx)):
                return -math.inf
            mix = [dzeta(c + 1, zp) for c in range(MAXCOPY)]
            i = np.arange(1, len(good) + 1, dtype=float)
            with np.errstate(all='ignore'):
                pe = perr(i, scale, shape)
                lp = gz * np.log(pe)
                g = pgood(i, zp, u, s, shape2, mix)
                val = np.log(g)
                val = np.where(np.isfinite(val), val, -1000.0)
                term = gg * (lp + (1 - gz) * val)
            term = np.where(gg == 0, 0.0, term)
            return float(np.sum(term))
        opt = nlopt.opt(nlopt.LN_NELDERMEAD, 6)
        opt.set_max_objective(f)
        if not last: opt.set_maxeval(5 * 6 * it)
        opt.set_xtol_rel(1e-8); opt.set_ftol_rel(1e-8)
        try:
            x = list(opt.optimize(x))
        except nlopt.RoundoffLimited:
            pass
        except Exception:
            return 'failure'
        it += 1
    dl = x[5] / math.sqrt(1 + x[5] ** 2)
    mean = x[2] + x[3] * dl * math.sqrt(2 / math.pi)
    sdc = x[3] * math.sqrt(1 - 2 * dl * dl / math.pi)
    conv = all(map(math.isfinite, x)) and math.isfinite(ep)
    et = 0; low = 0
    if conv and valley > x[2] and x[2] > 2:
        valley = rnd(x[2] / 2.0)
    if conv:
        z = estep(x, ep, len(good))
        conv = False
        for i in range(len(z)):
            if z[i] > sthr: low = min(i + 1, valley)
            elif z[i] < pthr:
                et = max(i + 1, valley); conv = True; break
    if conv:
        et = min(valley + int(mean - valley) // 2, et) if valley < mean else valley
    else:
        et = valley; low = 1
    gs = sum(good[et - 1:]) // 2 if et >= 1 else 0
    return dict(fitted=True, converged=conv, ecBound=float(et), estimatedMean=mean if conv else 0.0, low=low,
                genomeSize=gs, mean=mean, sd=sdc)


def sim_hist(rng):
    mean = rng.uniform(6, 80)
    sdv = mean * rng.uniform(0.12, 0.4)
    size = rng.choice([2e3, 1e4, 5e4, 2e5])
    err = rng.uniform(0.05, 0.6)
    skew = rng.uniform(-1.5, 3)
    hist = {}
    top = int(5 * mean * 2.2) + 20
    for _ in range(int(size)):
        if rng.random() < err:
            c = 1 + int(rng.expovariate(1 / rng.uniform(0.4, 2.5)))
        else:
            copy = 1 if rng.random() < 0.9 else rng.choice([2, 3])
            c = int(round(rng.gauss(copy * mean, sdv * math.sqrt(copy)))) + int(abs(rng.gauss(0, 1)) * skew)
        if c >= 1: hist[c] = hist.get(c, 0) + 2
    mx = max(hist) if hist else 0
    return [hist.get(i + 1, 0) for i in range(mx)]


def gen(seed, n, out):
    rng = random.Random(seed)
    rows = []
    while len(rows) < n:
        if len(rows) % 20 == 19:                       # tiny / degenerate histograms
            h = [rng.randint(0, 40) for _ in range(rng.randint(2, 12))]
        else:
            h = sim_hist(rng)
        if sum(h) == 0: continue
        r = fit(h)
        if r == 'failure': continue
        rows.append(dict(id=len(rows), hist=h, expected=r))
    with open(out, 'w') as f:
        for r in rows: f.write(json.dumps(r) + '\n')
    print('rows', len(rows), 'fitted', sum(1 for r in rows if r['expected']), 'converged', sum(1 for r in rows if r['expected'] and r['expected']['converged']))


if __name__ == '__main__':
    if sys.argv[1] == 'gen': gen(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
