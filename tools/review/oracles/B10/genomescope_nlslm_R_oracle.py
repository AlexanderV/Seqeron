#!/usr/bin/env python3
"""R10-WP2 (A22-3): real R minpack.lm::nlsLM vs the numpy lmdif transcription (minpack_oracle.nls_lm) that locks Minpack in C#.
Runs the six nls_peak start vectors of the haploid/diploid GenomeScope oracle cases through both and reports max relative parameter /
deviance differences. Needs Rscript + r-cran-minpack.lm (apt).  Usage: python3 -I genomescope_nlslm_R_oracle.py OUT.jsonl"""
import json, os, subprocess, sys, tempfile
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genomescope_fit_oracle as GF
import minpack_oracle as MP

here = os.path.dirname(os.path.abspath(__file__))
rows = []
for c in GF.CASES:
    if c['p'] not in (1, 2):
        continue
    p, k = c['p'], c['k']
    hist = GF.simulate(p, k, c['L'], c['hets'], c['d'], c['kc'], c['bias'], c['err'], c['xmax'], c['seed'])
    x = np.array([h[0] for h in hist[:-1]], float); y = np.array([h[1] for h in hist[:-1]], float)
    # same start rule as the oracle driver: kmercov0 = coverage of the highest peak beyond the error valley, length0 = sum(x*y)/(kmercov0)
    kc0 = float(c['kc']); length0 = float((x * y).sum() / kc0)
    nr = GF.num_r(p, 0)
    inits = [[0.001] * nr, [0.001 * (i + 1) for i in range(nr)], [0.001 * (nr - i) for i in range(nr)],
             [0.01] * nr, [0.01 * (i + 1) for i in range(nr)], [0.01 * (nr - i) for i in range(nr)]]
    starts = [[0.10] + ri + [kc0, 0.5, length0 / p] for ri in inits]
    if p == 1: starts = [starts[0]]
    lo = np.array([0.0] + [1e-5] * nr + [0.0, 0.0, 0.0]); hi = np.array([1.0] + [1.0] * nr + [np.inf] * 3)
    yt = x * y
    with tempfile.NamedTemporaryFile('w', suffix='.json', delete=False) as f:
        json.dump(dict(p=p, k=k, x=x.tolist(), y=y.tolist(), starts=starts), f); path = f.name
    r = json.loads(subprocess.run(['Rscript', os.path.join(here, 'genomescope_nlslm_R_oracle.R'), path], capture_output=True, text=True, check=True).stdout)
    os.unlink(path)
    for s, rr in zip(starts, r):
        res = lambda q: yt - GF.model(p, q, k, x, 0)
        try:
            par, fvec, info, nfev, njev = MP.nls_lm(res, np.array(s), lo, hi, factor=0.1, maxiter=200)
            dev = float(np.sum(res(par) ** 2)); ok = bool(np.isfinite(dev))
        except Exception:
            ok = False
        if not ok or not rr.get('ok'):
            rows.append(dict(case=c['name'], start=s, py_ok=ok, r_ok=bool(rr.get('ok')))); continue
        rp = np.array(rr['par']); rel = float(np.max(np.abs(rp - par) / np.maximum(np.abs(par), 1e-12)))
        rows.append(dict(case=c['name'], start=s, py_ok=True, r_ok=True, max_rel_par=rel, rel_dev=abs(rr['dev'] - dev) / dev, r_par=rr['par'], py_par=par.tolist(), r_dev=rr['dev'], py_dev=dev, r_stop=rr['info'], py_info=int(info)))
with open(sys.argv[1], 'w') as f:
    for r in rows: f.write(json.dumps(r) + '\n')
good = [r for r in rows if r.get('max_rel_par') is not None]
print('rows', len(rows), 'both-ok', len(good), 'max rel par', max(r['max_rel_par'] for r in good), 'max rel dev', max(r['rel_dev'] for r in good))
for r in rows:
    print(r['case'], r.get('max_rel_par'), r.get('rel_dev'), r.get('r_stop'), r.get('py_info'), r['py_ok'], r['r_ok'])
