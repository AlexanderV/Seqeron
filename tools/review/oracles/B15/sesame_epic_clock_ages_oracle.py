#!/usr/bin/env python3
"""R4-A8 oracle: clock ages / matrix imputation with the Sesame EPIC reference vector, computed with biolearn 0.9.1's
own `imputation.hybrid_impute` (unmodified source from the PyPI sdist; `torch`/`biolearn.util` stubbed so it imports) and the
sdist's model files (Horvath2.csv, PhenoAge.csv, Horvath1.csv).
Usage: sesame_epic_clock_ages_oracle.py <biolearn-0.9.1 sdist dir> <sesame_450k_clock_medians.csv> <sesame_epic_clock_medians.csv>
The EPIC vector handed to hybrid_impute is the EPIC table completed with the 450K median for the 19 450K-only clock CpGs
(= EpigeneticsAnalyzer.GetClockReferenceMedians(Epic)). Profiles as in EpigeneticsAnalyzer_ClockReference_Tests."""
import sys, types, importlib.util, math
import pandas as pd, numpy as np
root, f450, fepic = sys.argv[1:4]
sys.modules['torch'] = types.ModuleType('torch')
u = types.ModuleType('biolearn.util'); u.get_data_file = lambda n: None
sys.modules['biolearn'] = types.ModuleType('biolearn'); sys.modules['biolearn.util'] = u
spec = importlib.util.spec_from_file_location('imp', f'{root}/biolearn/imputation.py'); imp = importlib.util.module_from_spec(spec); spec.loader.exec_module(imp)
rd = lambda p: pd.read_csv(p, comment='#').set_index('Probe_ID')['median']
m450, mepic = rd(f450), rd(fepic)
ref = m450.copy(); ref.update(mepic)
print('epic rows', len(mepic), 'completed', len(ref), 'mean|450k-epic|', float((m450[mepic.index]-mepic).abs().mean()))
def clock(name):
    d = pd.read_csv(f'{root}/biolearn/data/{name}.csv'); return {k: v for k, v in zip(d.CpGmarker, d.CoefficientTraining) if k.startswith('cg')}  # PhenoAge.csv has an 'intercept' row
clocks = {'skin_blood': (clock('Horvath2'), -0.447119319, True), 'phenoage': (clock('PhenoAge'), 60.664, False),
          'horvath2013': (clock('Horvath1'), 0.695507258, True)}
def anti(x): return 21 * math.exp(x) - 1 if x < 0 else 21 * x + 20
G1 = lambda i: ((i * 7919 + 13) % 1000) / 1000.0
for name, (coef, b0, tr) in clocks.items():
    ids = sorted(coef)
    # single sample: beta = g1(i) for i mod 3 != 0
    df = pd.DataFrame({'s': [G1(i) if i % 3 else np.nan for i in range(1, len(ids) + 1)]}, index=ids)
    for label, r in (('450K', m450), ('EPIC', ref)):
        out = imp.hybrid_impute(df, r, ids, 0.8).loc[ids, 's']
        x = b0 + sum(coef[c] * out[c] for c in ids)
        print(f'single {name} {label} {anti(x) if tr else x!r}')
    # 5-sample matrix; j = 0..4: beta = ((i*7919+13+j*4001)%1000)/1000 missing when (i+j)%4==0 or i%11==0
    cols = {}
    for j in range(5):
        cols[j] = [np.nan if ((i + j) % 4 == 0 or i % 11 == 0) else ((i * 7919 + 13 + j * 4001) % 1000) / 1000 for i in range(1, len(ids) + 1)]
    mat = pd.DataFrame(cols, index=ids)
    out = imp.hybrid_impute(mat, ref, ids, 0.8).loc[ids]
    ages = []
    for j in range(5):
        x = b0 + sum(coef[c] * out.loc[c, j] for c in ids); ages.append(anti(x) if tr else x)
    print(f'matrix {name} EPIC', ' '.join(repr(a) for a in ages))
    # a few matrix cells
    print(f'matrix {name} EPIC cells', ' '.join(f'{ids[k-1]}:{out.loc[ids[k-1], 0]!r}' for k in (4, 11, 22)))
