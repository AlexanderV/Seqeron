#!/usr/bin/env python3
"""Oracle for GenomeAssemblyAnalyzer.FitGenomeScopeModel (A11-4, B10 R1-WP23).

Independent Python transcription of the GenomeScope 2.0 driver (genomescope.R main loop, estimate_genome_peak.R,
nls_peak.R, eval_model.R, score_model.R, report_results.R; github.com/tbenavi1/genomescope2.0 commit 8f25e3a2)
with scipy.optimize.least_squares(method='trf', bounds) replacing minpack.lm::nlsLM, and scipy.stats.nbinom
replacing R dnbinom.  Model coefficients come from genomescope_models.py (generated from model_functions.R).
Simulates spectra (planted parameters + Poisson noise + sequencing-error k-mers) and writes genomescope_fit_oracle.jsonl.
"""
import json, math, sys, os
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import nbinom
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genomescope_models as GM

TE = 1   # --transform_exp (genomescope.R / nls_peak.R: y_transform = x**TE * y; model x**TE*length*predict)
NUM_ROUNDS, START_SHIFT, TYPICAL_ERROR, MAX_ITER = 4, 5, 15, 200
SCORE_CLOSE = 0.20
P_TO_NUM_R = [0, 1, 2, 4, 6, 10]
P_TO_NUM_R_TOP = [0, 1, 2, 3, 4, 5]   # nls_peak.R: topologies >= 1
def num_r(p, top): return P_TO_NUM_R[p - 1] if top == 0 else P_TO_NUM_R_TOP[p - 1]

# R 4.3.3 nmath dnbinom_mu (dnbinom(x, size, mu = mu), what model_functions.R calls), transcribed (F813): size = Inf is the Poisson limit (nlsLM's clamping reaches
# bias = 0 -> size = kmercov*j/0 = Inf), x == 0 / x < 1e-10*size / dbinom_raw branches keep full accuracy for the huge sizes of the forward-difference step at bias = 0
# (scipy's nbinom.pmf is NaN at size = Inf and loses ~1e-5 relative at size 1e10, which made the optimiser lose R's trajectory).
_LN_SQRT_2PI = 0.918938533204672741780329736406
_SFERR_HALVES = [0.0, 0.15342640972002736, 0.08106146679532726, 0.05481412105191765, 0.0413406959554093, 0.03316287351993629, 0.02767792568499834,
                 0.023746163656297496, 0.020790672103765093, 0.018488450532673187, 0.016644691189821193, 0.015134973221917378, 0.013876128823070748,
                 0.012810465242920227, 0.01189670994589177, 0.011104559758206917, 0.010411265261972096, 0.009799416126158804, 0.009255462182712733,
                 0.008768700134139386, 0.00833056343336287, 0.00793411456431402, 0.007573675487951841, 0.007244554301320383, 0.00694284010720953,
                 0.006665247032707682, 0.006408994188004207, 0.006171712263039458, 0.0059513701127588475, 0.0057462165130101155, 0.005554733551962801]


def _stirlerr(n):
    if n <= 15.0:
        nn = n + n
        if nn == int(nn):
            return _SFERR_HALVES[int(nn)]
        return math.lgamma(n + 1.0) - (n + 0.5) * math.log(n) + n - _LN_SQRT_2PI
    nn = n * n
    s0, s1, s2, s3, s4 = 1 / 12., 1 / 360., 1 / 1260., 1 / 1680., 1 / 1188.
    if n > 500: return (s0 - s1 / nn) / n
    if n > 80: return (s0 - (s1 - s2 / nn) / nn) / n
    if n > 35: return (s0 - (s1 - (s2 - s3 / nn) / nn) / nn) / n
    return (s0 - (s1 - (s2 - (s3 - s4 / nn) / nn) / nn) / nn) / n


def _bd0(x, np_):
    if abs(x - np_) < 0.1 * (x + np_):
        v = (x - np_) / (x + np_); s = (x - np_) * v
        if abs(s) < 2.2250738585072014e-308: return s
        ej = 2 * x * v; v = v * v
        for j in range(1, 1000):
            ej *= v; s1 = s + ej / ((j << 1) + 1)
            if s1 == s: return s1
            s = s1
    return x * math.log(x / np_) + np_ - x


def _dbinom_raw(x, n, p, q):
    if p == 0: return 1.0 if x == 0 else 0.0
    if q == 0: return 1.0 if x == n else 0.0
    if x == 0:
        return math.exp((-_bd0(n, n * q) - n * p) if p < 0.1 else n * math.log(q))
    if x == n:
        return math.exp((-_bd0(n, n * p) - n * q) if q < 0.1 else n * math.log(p))
    if x < 0 or x > n: return 0.0
    lc = _stirlerr(n) - _stirlerr(x) - _stirlerr(n - x) - _bd0(x, n * p) - _bd0(n - x, n * q)
    lf = math.log(2 * math.pi) + math.log(x) + math.log1p(-x / n)
    return math.exp(lc - 0.5 * lf)


def _dpois_raw(x, lam):
    if lam == 0: return 1.0 if x == 0 else 0.0
    if math.isinf(lam): return 0.0
    if x < 0: return 0.0
    if x <= lam * 2.2250738585072014e-308: return math.exp(-lam)
    if lam < x * 2.2250738585072014e-308: return math.exp(-lam + x * math.log(lam) - math.lgamma(x + 1))
    return math.exp(-_stirlerr(x) - _bd0(x, lam)) / math.sqrt(2 * math.pi * x)


def _dnbinom_mu1(x, size, mu):
    if size < 0 or mu < 0 or size != size or mu != mu: return float('nan')
    if x < 0: return 0.0
    if x == 0 and size == 0: return 1.0
    if math.isinf(size): return _dpois_raw(x, mu)
    if x == 0:
        return math.exp(size * (math.log(size / (size + mu)) if size < mu else math.log1p(-mu / (size + mu))))
    if x < 1e-10 * size:
        p = math.log(size / (1 + size / mu)) if size < mu else math.log(mu / (1 + mu / size))
        return math.exp(x * p - mu - math.lgamma(x + 1) + math.log1p(x * (x - 1) / (2 * size)))
    p = size / (size + x)
    return p * _dbinom_raw(size, x + size, size / (size + mu), mu / (size + mu))


def dnbinom(x, size, mu):
    with np.errstate(all='ignore'):
        size = float(size) if np.isfinite(size) else (float('inf') if size > 0 else float('nan'))
    return np.array([_dnbinom_mu1(float(v), size, float(mu)) for v in x])

def mixture(p, unique, r, k, d, kmercov, bias, x, top=0):
    a = GM.ALPHAS[(p, top, unique)](r, k, d)
    out = np.zeros(len(x))
    if a is None:
        return out
    for j, aj in enumerate(a, 1):
        out += aj * dnbinom(x, kmercov * j / bias, kmercov * j)
    return out

def model(p, par, k, x, top=0):  # par = [d, r..., kmercov, bias, length]
    nr = num_r(p, top)
    d, r, kmercov, bias, length = par[0], par[1:1 + nr], par[1 + nr], par[2 + nr], par[3 + nr]
    return x ** TE * length * mixture(p, False, r, k, d, kmercov, bias, x, top)

def fit_one(p, x, y, k, kmercov0, length0, top=0):
    nr = num_r(p, top)
    x = x[:2000]; y = y[:2000]
    yt = x ** TE * y
    lo = np.array([0.0] + [1e-5] * nr + [0.0, 0.0, 0.0])
    hi = np.array([1.0] + [1.0] * nr + [np.inf] * 3)
    inits = [[0.001] * nr, [0.001 * (i + 1) for i in range(nr)], [0.001 * (nr - i) for i in range(nr)],
             [0.01] * nr, [0.01 * (i + 1) for i in range(nr)], [0.01 * (nr - i) for i in range(nr)]]
    best, bestdev = None, math.inf
    for ri in inits:
        p0 = np.array([0.10] + ri + [kmercov0, 0.5, length0 / p])
        def res(q):
            v = model(p, q, k, x, top) - yt
            return np.where(np.isfinite(v), v, 1e30)
        try:
            sol = least_squares(res, np.clip(p0, lo + 1e-12, hi), bounds=(lo, hi), method='trf', xtol=1e-14, ftol=1e-14,
                                gtol=1e-14, max_nfev=MAX_ITER * 20, x_scale='jac')
        except Exception:
            continue
        dev = float(np.sum(sol.fun ** 2))
        if np.isfinite(dev) and dev < bestdev:
            best, bestdev = sol, dev
    if best is None:
        return None
    J = best.jac; n = len(x); npar = len(best.x)
    try:
        cov = np.linalg.inv(J.T @ J) * bestdev / (n - npar)
        se = np.sqrt(np.diag(cov))
    except Exception:
        se = np.full(npar, np.nan)
    return dict(par=best.x, se=se, dev=bestdev, p=p, nr=nr, top=top)

def mm(v, se): return max(0.0, v - 2 * se)

def score(m, xo, yo, k):
    p, nr = m['p'], m['nr']
    pred = model(p, m['par'], k, xo, m['top'])
    yt = xo ** TE * yo
    kc = m['par'][1 + nr]; kcse = m['se'][1 + nr]
    kcf = max(1, math.floor(mm(kc, kcse)))
    ind = int(np.max(np.where(xo <= kcf)[0])) + 1 if np.any(xo <= kcf) else 1
    err = (yt[:ind] - pred[:ind]) / xo[:ind] ** TE
    fz = -1
    for i in range(ind):
        if err[i] < 1.0:
            fz = i + 1; break
    if fz == -1:
        fz = ind
    return float(np.sum((yt[fz - 1:] - pred[fz - 1:]) ** 2))

def ahet(m): return float(np.sum(m['par'][1:1 + m['nr']])) if m['p'] > 1 else 0.0

def eval_model(xo, yo, k, m0, m1):
    s0 = score(m0, xo, yo, k) if m0 else -1
    s1 = score(m1, xo, yo, k) if m1 else -1
    if m0:
        if m1:
            pdiff = abs(s0 - s1) / max(s0, s1)
            if pdiff < SCORE_CLOSE:
                h0, h1 = ahet(m0), ahet(m1)
                if h1 + 0.01 < h0: return m1
                elif h0 + 0.01 < h1: return m0
            return m0 if s0 < s1 else m1
        return m0
    return m1

def estimate_peak(xo, yo, x, y, k, p, topology=0):
    nk = float(np.sum(x * y))
    yt = x ** TE * y
    est1 = x[np.where(yt == yt.max())[0][0]]
    m00 = None
    for i in range(1, p + 1):
        est2 = est1 / i
        m0 = None
        for top in (range(1, TOPS[p - 1] + 1) if topology == -1 else [topology]):
            m0 = eval_model(xo, yo, k, m0, fit_one(p, x, y, k, est2, nk / est2, top))
        if i < p:
            m00 = eval_model(xo, yo, k, m00, m0)
    return eval_model(xo, yo, k, m00, m0)

TOPS = [1, 1, 1, 2, 5, 16]

def run(hist, k, p, max_kmercov=-1, topology=0):
    h = np.array(hist, dtype=float)
    prof = h[:-1]                       # drop overflow bin
    kt = prof[:, 0] ** TE * prof[:, 1]
    seg = kt[:TYPICAL_ERROR]
    start = int(np.max(np.where(seg == seg.min())[0])) + 1   # 1-based
    sm = kt[start - 1:]
    start_max = start + int(np.where(sm == sm.max())[0][0])
    maxidx = len(prof)
    best = None
    for rnd in range(NUM_ROUNDS):
        xo, yo = h[:maxidx, 0], h[:maxidx, 1]
        x, y = xo[start - 1:maxidx], yo[start - 1:maxidx]
        mp = estimate_peak(xo, yo, x, y, k, p, topology)
        if mp is not None:
            if best is None:
                best = mp
            else:
                pd = abs(mp['dev'] - best['dev']) / max(mp['dev'], best['dev'])
                if pd < SCORE_CLOSE:
                    hm, hb = ahet(mp), ahet(best)
                    if hb + 0.01 < hm: pass
                    elif hm + 0.01 < hb: best = mp
                    elif mp['dev'] < best['dev']: best = mp
                elif mp['dev'] < best['dev']:
                    best = mp
        start += START_SHIFT
    if best is None:
        return None
    return report(best, h[:maxidx, 0], h[:maxidx, 1], k)

def report(m, x, y, k):
    p, nr = m['p'], m['nr']
    par, se = m['par'], m['se']
    d, r, kc, bias, length = par[0], par[1:1 + nr], par[1 + nr], par[2 + nr], par[3 + nr]
    pred = model(p, par, k, x, m['top'])
    yt = x ** TE * y
    kcov_lo = mm(kc, se[1 + nr])
    cut = max(1, math.floor(kcov_lo))
    ind = int(np.max(np.where(x <= cut)[0])) + 1 if np.any(x <= cut) else 1
    err = (yt[:ind] - pred[:ind]) / x[:ind] ** TE
    fz = -1
    for i in range(ind):
        if fz == -1:
            if err[i] < 1.0: fz = i + 1
        else:
            err[i] = 0
    if fz == -1: fz = ind
    err = np.maximum(err, 1e-10)
    terr = float(np.sum(err * x[:ind]))
    total = float(np.sum(x * y))
    erate = 1 - (1 - terr / total) ** (1 / k)
    tlen = (total - terr) / (p * kc)
    ucurve = length * mixture(p, True, r, k, d, kc, bias, x, m['top'])
    ukm = float(np.sum(x * ucurve))
    rkm = max(0.0, total - ukm - terr)
    rlen = rkm / (p * kc)
    ulen = tlen if rkm == 0 else ukm / (p * kc)
    return dict(d=float(d), hets=[float(v) for v in r], het=float(np.sum(r)) if p > 1 else 0.0, kmercov=float(kc),
                bias=float(bias), length=float(length), genome_size=float(tlen), repeat_len=float(rlen), unique_len=float(ulen),
                error_rate=float(erate), deviance=float(m['dev']), kmercov_se=float(se[1 + nr]), topology=int(m['top']))

def simulate(p, k, L, hets, d, kc, bias, err_kmers, xmax, seed, top=0):
    rng = np.random.default_rng(seed)
    x = np.arange(1, xmax + 1, dtype=float)
    nr = num_r(p, top)
    par = np.array([d] + list(hets) + [kc, bias, L])
    # expected counts y = L * mixture
    exp = L * mixture(p, False, par[1:1 + nr], k, d, kc, bias, x, top)
    errc = err_kmers * 0.25 * np.exp(-0.9 * (x - 1))   # sequencing-error k-mers decaying with coverage
    y = rng.poisson(exp + errc)
    overflow = int(rng.poisson(10))
    hist = [[int(a), int(b)] for a, b in zip(x, y)] + [[int(xmax + 1), overflow]]
    return hist

CASES = [
    dict(name='diploid-low-het', p=2, k=21, L=2.0e6, hets=[0.002], d=0.05, kc=30.0, bias=0.8, err=2.0e6, xmax=200, seed=1),
    dict(name='diploid-high-het', p=2, k=21, L=1.5e6, hets=[0.015], d=0.10, kc=40.0, bias=0.6, err=3.0e6, xmax=300, seed=2),
    dict(name='diploid-repeats', p=2, k=21, L=3.0e6, hets=[0.006], d=0.25, kc=25.0, bias=1.0, err=1.0e6, xmax=300, seed=3),
    dict(name='haploid', p=1, k=21, L=4.0e6, hets=[], d=0.08, kc=35.0, bias=0.7, err=2.5e6, xmax=200, seed=4),
    dict(name='triploid', p=3, k=21, L=1.0e6, hets=[0.004, 0.006], d=0.05, kc=20.0, bias=0.5, err=1.0e6, xmax=300, seed=5),
    dict(name='tetraploid', p=4, k=21, L=8.0e5, hets=[0.003, 0.002, 0.004, 0.003], d=0.05, kc=15.0, bias=0.4, err=8.0e5, xmax=300, seed=6),
]

TOPO_CASES = [
    dict(name='p2-top1', p=2, top=1, k=21, L=2.0e6, hets=[0.006], d=0.05, kc=30.0, bias=0.7, err=1.5e6, xmax=200, seed=11),
    dict(name='p3-top1', p=3, top=1, k=21, L=1.2e6, hets=[0.004, 0.006], d=0.05, kc=20.0, bias=0.5, err=1.0e6, xmax=300, seed=12),
    dict(name='p4-top1', p=4, top=1, k=21, L=8.0e5, hets=[0.004, 0.006, 0.008], d=0.05, kc=15.0, bias=0.4, err=8.0e5, xmax=300, seed=13),
    dict(name='p4-top2', p=4, top=2, k=21, L=8.0e5, hets=[0.005, 0.004, 0.007], d=0.05, kc=15.0, bias=0.4, err=8.0e5, xmax=300, seed=14),
    dict(name='p5-top1', p=5, top=1, k=21, L=6.0e5, hets=[0.004, 0.005, 0.006, 0.008], d=0.04, kc=12.0, bias=0.4, err=6.0e5, xmax=300, seed=15),
    dict(name='p5-top3', p=5, top=3, k=21, L=6.0e5, hets=[0.005, 0.004, 0.006, 0.007], d=0.04, kc=12.0, bias=0.4, err=6.0e5, xmax=300, seed=16),
    dict(name='p6-top1', p=6, top=1, k=21, L=5.0e5, hets=[0.004, 0.005, 0.006, 0.007, 0.008], d=0.04, kc=10.0, bias=0.4, err=5.0e5, xmax=300, seed=17),
    dict(name='p4-top1-all', p=4, top=-1, true_top=1, k=21, L=8.0e5, hets=[0.004, 0.006, 0.008], d=0.05, kc=15.0, bias=0.4, err=8.0e5, xmax=300, seed=18),
]

TRANSFORM_CASES = [
    dict(name='te2-diploid-low-het', p=2, te=2, k=21, L=2.0e6, hets=[0.002], d=0.05, kc=30.0, bias=0.8, err=2.0e6, xmax=200, seed=21),
    dict(name='te2-diploid-high-het', p=2, te=2, k=21, L=1.5e6, hets=[0.015], d=0.10, kc=40.0, bias=0.6, err=3.0e6, xmax=300, seed=22),
    dict(name='te2-diploid-repeats', p=2, te=2, k=21, L=3.0e6, hets=[0.006], d=0.25, kc=25.0, bias=1.0, err=1.0e6, xmax=300, seed=23),
    dict(name='te2-haploid', p=1, te=2, k=21, L=4.0e6, hets=[], d=0.08, kc=35.0, bias=0.7, err=2.5e6, xmax=200, seed=24),
    dict(name='te3-triploid', p=3, te=3, k=21, L=1.0e6, hets=[0.004, 0.006], d=0.05, kc=20.0, bias=0.5, err=1.0e6, xmax=300, seed=25),
    dict(name='te2-tetraploid', p=4, te=2, k=21, L=8.0e5, hets=[0.003, 0.002, 0.004, 0.003], d=0.05, kc=15.0, bias=0.4, err=8.0e5, xmax=300, seed=26),
    dict(name='te0-diploid', p=2, te=0, k=21, L=2.0e6, hets=[0.004], d=0.05, kc=30.0, bias=0.8, err=2.0e6, xmax=200, seed=27),
    dict(name='te4-diploid', p=2, te=4, k=21, L=2.0e6, hets=[0.004], d=0.05, kc=30.0, bias=0.8, err=2.0e6, xmax=200, seed=28),
]

if __name__ == '__main__':
    if len(sys.argv) > 2 and sys.argv[2] == 'transform':
        with open(sys.argv[1], 'w') as f:
            for c in TRANSFORM_CASES:
                hist = simulate(c['p'], c['k'], c['L'], c['hets'], c['d'], c['kc'], c['bias'], c['err'], c['xmax'], c['seed'])
                globals()["TE"] = c["te"]
                res = run(hist, c['k'], c['p'])
                globals()["TE"] = 1
                rec = dict(name=c['name'], ploidy=c['p'], transformExp=c['te'], k=c['k'],
                           planted=dict(length=c['L'], hets=c['hets'], d=c['d'], kmercov=c['kc'], bias=c['bias']),
                           hist=hist, expected=res)
                f.write(json.dumps(rec) + '\n'); f.flush()
                print(c['name'], None if res is None else {a: (round(b, 5) if not isinstance(b, list) else [round(t, 5) for t in b]) for a, b in res.items()})
        sys.exit(0)
    if len(sys.argv) > 2 and sys.argv[2] == 'topology':
        with open(sys.argv[1], 'w') as f:
            for c in TOPO_CASES:
                gen_top = c.get('true_top', c['top'])
                hist = simulate(c['p'], c['k'], c['L'], c['hets'], c['d'], c['kc'], c['bias'], c['err'], c['xmax'], c['seed'], gen_top)
                res = run(hist, c['k'], c['p'], topology=c['top'])
                rec = dict(name=c['name'], ploidy=c['p'], topology=c['top'], k=c['k'],
                           planted=dict(length=c['L'], hets=c['hets'], d=c['d'], kmercov=c['kc'], bias=c['bias'], topology=gen_top),
                           hist=hist, expected=res)
                f.write(json.dumps(rec) + '\n'); f.flush()
                print(c['name'], None if res is None else {a: (round(b, 5) if not isinstance(b, list) else [round(t, 5) for t in b]) for a, b in res.items()})
        sys.exit(0)
    out = sys.argv[1] if len(sys.argv) > 1 else 'genomescope_fit_oracle.jsonl'
    with open(out, 'w') as f:
        for c in CASES:
            hist = simulate(c['p'], c['k'], c['L'], c['hets'], c['d'], c['kc'], c['bias'], c['err'], c['xmax'], c['seed'])
            res = run(hist, c['k'], c['p'])
            rec = dict(name=c['name'], ploidy=c['p'], k=c['k'],
                       planted=dict(length=c['L'], hets=c['hets'], d=c['d'], kmercov=c['kc'], bias=c['bias']),
                       hist=hist, expected=res)
            f.write(json.dumps(rec) + '\n')
            print(c['name'], None if res is None else {a: (round(b, 5) if not isinstance(b, list) else [round(t, 5) for t in b]) for a, b in res.items()})
