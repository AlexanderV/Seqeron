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

NUM_ROUNDS, START_SHIFT, TYPICAL_ERROR, MAX_ITER = 4, 5, 15, 200
SCORE_CLOSE = 0.20
P_TO_NUM_R = [0, 1, 2, 4, 6, 10]

def dnbinom(x, size, mu):
    return nbinom.pmf(x, size, size / (size + mu))

def mixture(p, unique, r, k, d, kmercov, bias, x):
    a = GM.ALPHAS[(p, unique)](r, k, d)
    out = np.zeros(len(x))
    if a is None:
        return out
    for j, aj in enumerate(a, 1):
        out += aj * dnbinom(x, kmercov * j / bias, kmercov * j)
    return out

def model(p, par, k, x):  # par = [d, r..., kmercov, bias, length]
    nr = P_TO_NUM_R[p - 1]
    d, r, kmercov, bias, length = par[0], par[1:1 + nr], par[1 + nr], par[2 + nr], par[3 + nr]
    return x * length * mixture(p, False, r, k, d, kmercov, bias, x)

def fit_one(p, x, y, k, kmercov0, length0):
    nr = P_TO_NUM_R[p - 1]
    x = x[:2000]; y = y[:2000]
    yt = x * y
    lo = np.array([0.0] + [1e-5] * nr + [0.0, 0.0, 0.0])
    hi = np.array([1.0] + [1.0] * nr + [np.inf] * 3)
    inits = [[0.001] * nr, [0.001 * (i + 1) for i in range(nr)], [0.001 * (nr - i) for i in range(nr)],
             [0.01] * nr, [0.01 * (i + 1) for i in range(nr)], [0.01 * (nr - i) for i in range(nr)]]
    best, bestdev = None, math.inf
    for ri in inits:
        p0 = np.array([0.10] + ri + [kmercov0, 0.5, length0 / p])
        def res(q):
            v = model(p, q, k, x) - yt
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
    return dict(par=best.x, se=se, dev=bestdev, p=p, nr=nr)

def mm(v, se): return max(0.0, v - 2 * se)

def score(m, xo, yo, k):
    p, nr = m['p'], m['nr']
    pred = model(p, m['par'], k, xo)
    yt = xo * yo
    kc = m['par'][1 + nr]; kcse = m['se'][1 + nr]
    kcf = max(1, math.floor(mm(kc, kcse)))
    ind = int(np.max(np.where(xo <= kcf)[0])) + 1 if np.any(xo <= kcf) else 1
    err = (yt[:ind] - pred[:ind]) / xo[:ind]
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

def estimate_peak(xo, yo, x, y, k, p):
    nk = float(np.sum(x * y))
    yt = x * y
    est1 = x[np.where(yt == yt.max())[0][0]]
    m00 = None
    for i in range(1, p + 1):
        est2 = est1 / i
        m1 = fit_one(p, x, y, k, est2, nk / est2)
        m0 = eval_model(xo, yo, k, None, m1)
        if i < p:
            m00 = eval_model(xo, yo, k, m00, m0)
    return eval_model(xo, yo, k, m00, m0)

def run(hist, k, p, max_kmercov=-1):
    h = np.array(hist, dtype=float)
    prof = h[:-1]                       # drop overflow bin
    kt = prof[:, 0] * prof[:, 1]
    seg = kt[:TYPICAL_ERROR]
    start = int(np.max(np.where(seg == seg.min())[0])) + 1   # 1-based
    sm = kt[start - 1:]
    start_max = start + int(np.where(sm == sm.max())[0][0])
    maxidx = len(prof)
    best = None
    for rnd in range(NUM_ROUNDS):
        xo, yo = h[:maxidx, 0], h[:maxidx, 1]
        x, y = xo[start - 1:maxidx], yo[start - 1:maxidx]
        mp = estimate_peak(xo, yo, x, y, k, p)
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
    pred = model(p, par, k, x)
    yt = x * y
    kcov_lo = mm(kc, se[1 + nr])
    cut = max(1, math.floor(kcov_lo))
    ind = int(np.max(np.where(x <= cut)[0])) + 1 if np.any(x <= cut) else 1
    err = (yt[:ind] - pred[:ind]) / x[:ind]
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
    ucurve = length * mixture(p, True, r, k, d, kc, bias, x)
    ukm = float(np.sum(x * ucurve))
    rkm = max(0.0, total - ukm - terr)
    rlen = rkm / (p * kc)
    ulen = tlen if rkm == 0 else ukm / (p * kc)
    return dict(d=float(d), hets=[float(v) for v in r], het=float(np.sum(r)) if p > 1 else 0.0, kmercov=float(kc),
                bias=float(bias), length=float(length), genome_size=float(tlen), repeat_len=float(rlen), unique_len=float(ulen),
                error_rate=float(erate), deviance=float(m['dev']), kmercov_se=float(se[1 + nr]))

def simulate(p, k, L, hets, d, kc, bias, err_kmers, xmax, seed, topo0=True):
    rng = np.random.default_rng(seed)
    x = np.arange(1, xmax + 1, dtype=float)
    nr = P_TO_NUM_R[p - 1]
    par = np.array([d] + list(hets) + [kc, bias, L])
    # expected counts y = L * mixture
    exp = L * mixture(p, False, par[1:1 + nr], k, d, kc, bias, x)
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

if __name__ == '__main__':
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
