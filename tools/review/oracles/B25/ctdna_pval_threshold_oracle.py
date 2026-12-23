"""Oracle for the p-value threshold of the ctDNA panel test (ONCO-CTDNA-001, audit A1).

Runs the unmodified compute_pval_th of reiterlab/ctdna 0.1.2 (commit a23aa0ca, Avanzini et al. 2020).
Needs numpy < 2.1. Usage: python -I ctdna_pval_threshold_oracle.py <clone of github.com/reiterlab/ctdna>
"""
import logging
import sys

import numpy as np
from scipy import stats

sys.path.insert(0, sys.argv[1])
logging.disable(logging.CRITICAL)

from ctdna import settings  # noqa: E402
from ctdna.detection import compute_pval_th  # noqa: E402
from ctdna.utils import calculate_elimination_rate  # noqa: E402

G = settings.FIT_GAMMA_PARAMS
EPS = calculate_elimination_rate(30)


def run(label, *args, **kwargs):
    print(label, f"{compute_pval_th(*args, **kwargs):.17g}")


# published test values: 1.8e-5 and 2.1e-5 (2 significant digits, by simulation), 0.03744832
run("cancerseek eff=1", 0.01, 2000, 1e-5, 1.0, dna_conc_gamma_params=G)
run("cancerseek eff=0.5", 0.01, 2000, 1e-5, 0.5, dna_conc_gamma_params=G)
run("one position", 0.01, 1, 1e-5, 0.5, G, epsilon=EPS)
run("quarterly", 0.01, 2000, 1e-5, 0.5, dna_conc_gamma_params=G, smp_frq=91.25)
run("two mutations", 0.01, 2000, 1e-5, 0.5, dna_conc_gamma_params=G, n_min_det_muts=2)
run("cappseq 3 mutations res=100", 0.05, 300000, 1.5e-5, 0.5, dna_conc_gamma_params=G, n_min_det_muts=3, resolution=100)
run("fixed 1000 hGE/mL", 0.01, 2000, 1e-5, 0.5, wt_hge_per_ml=1000)
run("never exceeded", 0.5, 1, 1e-5, 0.5, dna_conc_gamma_params=G)
run("benign 2x1e8 d=.1 q=1.4e-5 3 muts", 0.05, 2000, 1e-5, 0.5, dna_conc_gamma_params=G, n_bn_lesions=2, bn_lesion_size=1e8,
    d_bn=0.1, q_d_bn=1.4e-5, epsilon=EPS, muts_per_bn_lesion=3)
run("benign 1x1e9 d=.1 q=1.4e-5 1 mut, 2 required", 0.05, 2000, 1e-5, 0.5, dna_conc_gamma_params=G, n_min_det_muts=2,
    n_bn_lesions=1, bn_lesion_size=1e9, d_bn=0.1, q_d_bn=1.4e-5, epsilon=EPS, muts_per_bn_lesion=1)

# Strongly shedding benign lesions: the reference caps the fragment counts by the error rate alone; when even that count is
# too common, its loop stops at i = 0 and sorted_ind[i - 1] is the LARGEST p-value. False-positive rate it then gives:
ARGS = dict(n_bn_lesions=1, bn_lesion_size=5e9, d_bn=0.1, q_d_bn=1.4e-4, epsilon=EPS, muts_per_bn_lesion=1)
th = compute_pval_th(0.01, 2000, 1e-5, 0.5, wt_hge_per_ml=1000, **ARGS)
hge = 5e9 * 0.1 * 1.4e-4 / EPS
n = 2 * 1000 * 2750 + 2 * np.rint(hge)
f = 0.0015
p_err, v = f * 1e-5, hge / n
p_mut = f * ((1 - v) * 1e-5 + v * (1 - 1e-5))


def fpr(k):
    miss = stats.binom.cdf(k - 1, n, p_mut) * stats.binom.cdf(k - 1, n, p_err) ** 1999
    return 1 - miss


k_ref = next(k for k in range(1, 100) if stats.binom.sf(k - 1, n, p_err) <= th)
k_ok = next(k for k in range(1, 100) if fpr(k) <= 0.01)
print(f"strong benign: reference threshold {th:.17g} -> {k_ref} fragments, false-positive rate {fpr(k_ref):.6g}")
print(f"strong benign: smallest count within 1% is {k_ok} (rate {fpr(k_ok):.6g}; {k_ok - 1} gives {fpr(k_ok - 1):.6g}),"
      f" p-value {stats.binom.sf(k_ok - 1, n, p_err):.17g}")
