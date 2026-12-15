#!/usr/bin/env python3
"""R10 F813: C# FitGenomeScopeMinpack vs REAL R nlsLM (minpack.lm 1.2-4) on the low-coverage spectra of genomescope_optimizer_diff_open_cases.jsonl.
For every nls_peak.R call of the diploid driver (round / peak choice) and every distinct start vector it runs nlsLM (genomescope_nlslm_R_stable.R) and
once more from 3 starts perturbed by 1e-13 relative.  A start whose deviance moves by > 1e-6 relative under that perturbation is chaotic in R itself
(lmdif stops by xtol at a point set by rounding noise), so no implementation can reproduce it; the remaining 'stable' starts are the checkable ones.
Writes genomescope_lowcov_nlslm_R_oracle.jsonl (stable starts: x, y, k, start, R par/deviance/info/iter) and prints the summary.
Usage: python3 -I genomescope_lowcov_nlslm_R_oracle.py OUT.jsonl     (needs Rscript + r-cran-minpack.lm + r-cran-jsonlite; own code, no download run)"""
import json, os, subprocess, sys, tempfile
import numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import genomescope_fit_oracle as GF
calls = []
def trace_fit(p, x, y, k, kc0, l0, top=0):
    calls.append(dict(p=p, top=top, k=k, kc0=kc0, l0=l0, x=x[:2000].tolist(), y=y[:2000].tolist()))
    return None
GF.fit_one = trace_fit
rows = []
for line in open(os.path.join(here, 'genomescope_optimizer_diff_open_cases.jsonl')):
    d = json.loads(line)
    if d['ploidy'] != 2:
        continue
    calls.clear()
    try: GF.run(d['hist'], d['k'], d['ploidy'])
    except Exception: pass
    for ci, c in enumerate(calls):
        starts = [[0.10, r, c['kc0'], 0.5, c['l0'] / c['p']] for r in (0.001, 0.01)]
        with tempfile.NamedTemporaryFile('w', suffix='.json', delete=False) as f:
            json.dump(dict(k=c['k'], x=c['x'], y=c['y'], starts=starts), f); path = f.name
        R = json.loads(subprocess.run(['Rscript', os.path.join(here, 'genomescope_nlslm_R_stable.R'), path], capture_output=True, text=True, check=True).stdout)
        os.unlink(path)
        for s, r in zip(starts, R):
            if r.get('ok') and r['spread'] < 1e-6 and r['nfail'] == 0:
                rows.append(dict(name=f"{d['name']}-call{ci}-r{s[1]}", k=c['k'], x=c['x'], y=c['y'], start=s, par=r['par'], deviance=r['dev'], info=r['info'], iter=r['iter'], spread=r['spread']))
            print(d['name'], ci, s[1], 'ok' if r.get('ok') else 'R-fail', r.get('spread'), r.get('nfail'), flush=True)
with open(sys.argv[1], 'w') as f:
    for r in rows: f.write(json.dumps(r) + '\n')
print('stable rows', len(rows))
