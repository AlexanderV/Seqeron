"""Oracle for the ctDNA sequencing-error model of ONCO-CTDNA-001 (audit A1).

Runs the unmodified reiterlab/ctdna 0.1.2 package (commit a23aa0ca, Avanzini et al. 2020).
Usage: python3 -I ctdna_detection_oracle.py <clone of github.com/reiterlab/ctdna>
"""
import logging
import sys

import numpy as np
from scipy import stats

sys.path.insert(0, sys.argv[1])
logging.disable(logging.CRITICAL)

from ctdna import detection as det, settings  # noqa: E402
from ctdna.bp_formulas import get_bms_at_size  # noqa: E402
from ctdna.utils import calculate_elimination_rate, diameter_cells  # noqa: E402

G = settings.FIT_GAMMA_PARAMS
EPS = calculate_elimination_rate(30)


def show(name, *values):
    print(name, *(f"{float(v):.17g}" for v in values))


print("# gamma.ppf(q, 1.86, scale=3.38); poisson.ppf(q, mu)")
for q in (0.001, 0.01, 0.25, 0.5, 0.75, 0.99, 0.999):
    show(f"gamma {q}", stats.gamma.ppf(q, 1.86, scale=3.38), stats.gamma.ppf(q, 0.3, scale=1), stats.gamma.ppf(q, 250, scale=0.1))
    print("poisson", q, *(int(stats.poisson.ppf(q, m)) for m in (0.02, 0.7, 5, 298.3, 57000)))

print("# calculate_bm_pvalues(k, coverage, error)")
for k, n, e in ((0, 7000, 1e-5), (1, 7262, 1e-5), (2, 13008, 1e-5), (5, 21262, 1e-5), (3, 1000, 1e-3), (1500, 1000, 0.5)):
    show(f"pvalue {k} {n} {e}", det.calculate_bm_pvalues(k, n, e))

print("# calculate_detection_probability(n_min, panel, n_muts, tumor hGE, normal hGE, err, fraction, ...)")
for n_min, panel, muts, tumor, normal, err, frac in (
        (1, 2000, 1, 300, 2500000, 1e-5, 0.0015), (1, 2000, 10, 3000, 2500000, 1e-5, 0.0015),
        (2, 2000, 10, 3000, 2500000, 1e-5, 0.0015), (3, 300000, 20, 20000, 2167000, 1.5e-5, 0.0015),
        (1, 2000, 0, 0, 2500000, 1e-5, 0.0015), (2, 5, 5, 3000, 2500000, 1e-5, 0.0015)):
    for th in (0.05, 1e-4, 2.1e-5):
        p, k = det.calculate_detection_probability(n_min, panel, muts, np.array([tumor]), normal, err, frac, pval_th=th)
        show(f"detect {n_min} {panel} {muts} {tumor} {normal} {err} {frac} pv={th} k={int(k[0])}", p[0])
    for k in (1, 3):
        p = det.calculate_detection_probability(n_min, panel, muts, np.array([tumor]), normal, err, frac, required_mt_frags=k)
        show(f"detect {n_min} {panel} {muts} {tumor} {normal} {err} {frac} frags={k}", p[0])

print("# threshold below the reference's fragment cap: np.argmin of an all-True column falls back to 1 fragment")
for th in (1e-11, 1e-12, 1e-13, 1e-20):
    p, k = det.calculate_detection_probability(1, 2000, 1, np.array([300]), 2500000, 1e-5, 0.0015, pval_th=th)
    show(f"detect-tiny pv={th} k={int(k[0])}", p[0])
    n = 2 * 2500300
    print("  smallest k with binom.sf(k-1) <= threshold:",
          next(j for j in range(1, 100) if stats.binom.sf(j - 1, n, 0.0015 * 1e-5) <= th))

print("# calculate_specificity(n_min, panel, seq_err=.., seq_eff=.., resolution=.., pval_th=..)")
for n_min, panel, err, eff, res, th in ((1, 2000, 1e-5, 0.5, 100, 2.1e-5), (2, 2000, 1e-5, 0.5, 100, 1e-3),
                                        (1, 300000, 1.5e-5, 1.0, 50, 1e-8), (1, 1, 1e-5, 0.5, 100, 0.03744832)):
    show(f"specificity {n_min} {panel} {err} {eff} {res} pv={th}",
         det.calculate_specificity(n_min, panel, seq_err=err, seq_eff=eff, resolution=res, pval_th=th))

print("# fragment rule: the reference's log line fails (f'{None:.3e}'), so its loop is evaluated without that line")
conc = np.array([stats.gamma.ppf(q, G["shape"], loc=0, scale=G["scale"]) for q in np.linspace(0.01, 0.99, 99)])
hge = np.rint(conc / settings.DIPLOID_GE_WEIGHT_ng * 5.0 * 0.55 * 1000)
try:
    det.calculate_specificity(1, 2000, required_mt_frags=3)
except TypeError as error:
    print("TypeError:", error)
for n_min, frags in ((1, 3), (2, 2)):
    tests = [det.calculate_detection_probability(n_min, 2000, 0, np.zeros(1), h, 1e-5, 0.0015, required_mt_frags=frags)[0]
             for h in hge]
    show(f"specificity {n_min} 2000 frags={frags}", 1.0 - sum(tests) / len(tests))

print("# calculate_sensitivity: tumour sizes, then fixed hGE")
sizes = np.array([diameter_cells(1), diameter_cells(1.5), diameter_cells(2)])
show("sizes", *sizes)
show("mean hGE", *(get_bms_at_size(s, 1.4e-4 * 0.136, 0.14 - 0.136, EPS) for s in sizes))
show("sensitivity sizes 1 1 1 pv=0.03744832", *det.calculate_sensitivity(
    0.14, 0.136, 1.4e-4, EPS, 1, 1, 1, seq_eff=0.5, tumor_sizes=sizes, pval_th=0.03744832))
show("sensitivity sizes 2 2000 20 pv=1e-3 res=20", *det.calculate_sensitivity(
    0.14, 0.136, 1.4e-4, EPS, 2, 2000, 20, seq_eff=0.5, tumor_sizes=sizes, pval_th=1e-3, resolution=20))
show("sensitivity hge 1 2000 10 pv=2.1e-5", *det.calculate_sensitivity(
    0.14, 0.136, 1.4e-4, EPS, 1, 2000, 10, seq_eff=0.5, hge_tumors=np.array([100, 1000, 5000]), pval_th=2.1e-5))

print("# PPV / NPV")
show("ppv", det.calculate_ppv(0.01, 0.6, 0.005))
show("npv", det.calculate_npv(0.99, 0.6, 0.005))
