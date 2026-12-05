#!/usr/bin/env python3
"""R2-WP8: GenomeScope 2.0 fit with the nlsLM optimiser (MINPACK lmdif, clamped bounds) — oracle for FitGenomeScopeModel(optimizer: Minpack).

Reuses the driver transcription of genomescope_fit_oracle.py and replaces only the optimiser: minpack_oracle.nls_lm (numpy transcription of
lmdif + nls_lm.c clamping; validated against scipy.optimize.leastsq in minpack_oracle.py) with nls_peak.R's control
(factor = 0.1, maxiter = 200), residual = lhs - rhs, no shift of the start into the bounds, deviance = sum of squared residuals at the returned
(clamped) parameters and standard errors from summary.nls on numericDeriv's forward-difference gradient (delta = sqrt(eps)|x|).
Usage: python3 -I genomescope_minpack_oracle.py OUT.jsonl
"""
import json, math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genomescope_fit_oracle as GF
import minpack_oracle as MP


def fit_one(p, x, y, k, kmercov0, length0, top=0):
    nr = GF.num_r(p, top)
    x = x[:2000]; y = y[:2000]
    yt = x * y
    lo = np.array([0.0] + [1e-5] * nr + [0.0, 0.0, 0.0])
    hi = np.array([1.0] + [1.0] * nr + [np.inf] * 3)
    inits = [[0.001] * nr, [0.001 * (i + 1) for i in range(nr)], [0.001 * (nr - i) for i in range(nr)],
             [0.01] * nr, [0.01 * (i + 1) for i in range(nr)], [0.01 * (nr - i) for i in range(nr)]]
    best, bestdev = None, math.inf
    for ri in inits:
        p0 = np.array([0.10] + ri + [kmercov0, 0.5, length0 / p])
        res = lambda q: yt - GF.model(p, q, k, x, top)
        try:
            par, fvec, info, nfev, njev = MP.nls_lm(res, p0, lo, hi, factor=0.1, maxiter=200)
            r0 = res(par)
            dev = float(np.sum(r0 ** 2))
            if not (np.isfinite(dev) and np.all(np.isfinite(par))):
                continue
            eps = 1.4901161193847656e-8
            J = np.zeros((len(x), len(par)))
            for j in range(len(par)):
                delta = eps if par[j] == 0 else abs(par[j]) * eps
                q = par.copy(); q[j] += delta
                J[:, j] = -(res(q) - r0) / delta
            cov = np.linalg.inv(J.T @ J) * dev / (len(x) - len(par))
            se = np.sqrt(np.diag(cov))
            if not np.all(np.isfinite(se)):
                continue
        except Exception:
            continue
        if dev < bestdev:
            best, bestdev = dict(par=par, se=se, dev=dev, p=p, nr=nr, top=top), dev
    return best


GF.fit_one = fit_one

if __name__ == '__main__':
    out = sys.argv[1]
    names = sys.argv[2].split(',') if len(sys.argv) > 2 else None
    with open(out, 'w') as f:
        for c in GF.CASES:
            if names and c['name'] not in names:
                continue
            hist = GF.simulate(c['p'], c['k'], c['L'], c['hets'], c['d'], c['kc'], c['bias'], c['err'], c['xmax'], c['seed'])
            res = GF.run(hist, c['k'], c['p'])
            rec = dict(name=c['name'], ploidy=c['p'], k=c['k'], hist=hist, expected=res)
            f.write(json.dumps(rec) + '\n'); f.flush()
            print(c['name'], None if res is None else {a: (round(b, 5) if not isinstance(b, list) else [round(t, 5) for t in b]) for a, b in res.items()}, flush=True)
