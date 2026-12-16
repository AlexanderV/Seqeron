# R10-WP2 (A22-3a): scipy bounded trust-region vs nlsLM (lmdif transcription) GenomeScope fits on random low/high-coverage spectra; python3 -I genomescope_optimizer_diff_search.py N (30 -> 13 spectra differ by >1e-3, all kmercov <= 8)
import sys, os, json, random, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import genomescope_fit_oracle as GF
scipy_fit = GF.fit_one
import genomescope_minpack_oracle as GM
nls_fit = GM.fit_one
rng = random.Random(20261215)
rows=[]
t0=time.time()
for i in range(int(sys.argv[1])):
    p = rng.choice([1,2,2,2,3])
    kc = rng.choice([5,6,8,10,14,20,30])
    c = dict(name='rand%d'%i, p=p, k=21, L=rng.choice([3e5,1e6,2e6]), hets=[rng.choice([0.0005,0.002,0.008,0.02]) for _ in range(GF.num_r(p,0))],
             d=rng.choice([0.02,0.1,0.3]), kc=float(kc), bias=rng.choice([0.3,0.8,1.5]), err=rng.choice([3e5,2e6,8e6]), xmax=max(60,int(kc*6)), seed=1000+i)
    hist = GF.simulate(c['p'],c['k'],c['L'],c['hets'],c['d'],c['kc'],c['bias'],c['err'],c['xmax'],c['seed'])
    GF.fit_one = scipy_fit
    try: a = GF.run(hist, c['k'], c['p'])
    except Exception as e: a=None
    GF.fit_one = nls_fit
    try: b = GF.run(hist, c['k'], c['p'])
    except Exception as e: b=None
    row = dict(case=c, hist=hist)
    if a and b:
        d = {k: abs(a[k]-b[k])/max(abs(b[k]),1e-12) for k in ('kmercov','genome_size','error_rate','d')}
        d['het']=abs(a['het']-b['het'])
        row.update(scipy=a, nls=b, diff=d)
    else:
        row.update(scipy=a, nls=b, diff=None)
    rows.append(row)
    print(i, c['p'], kc, None if row['diff'] is None else {k: float('%.2e'%v) for k,v in row['diff'].items()}, 'none-scipy' if a is None else '', 'none-nls' if b is None else '', flush=True)
json.dump(rows, open('diffsearch.json','w'))
print('time', time.time()-t0)
