"""Reference values for the GSEA part of TRANS-DIFF-001.

Enrichment scores from the definition of Subramanian et al. (2005) evaluated position by position, the exact null
distribution by enumerating all gene sets of the same size, and gseapy (BSD licence; pip install gseapy) as second opinion.
The FDR q-values follow the Appendix, "Multiple Hypothesis Testing", step 4; `check_fdr` compares them with gseapy on random scores.
"""
from itertools import combinations
import numpy as np

METRIC = np.array([3.1, 2.4, 2.0, 1.2, .9, .5, -.1, -.4, -.8, -1.5, -2.2, -2.9])


def score(hits, weight=1.0):
    step = np.abs(METRIC) ** weight; total = step[list(hits)].sum(); run = high = low = 0.0
    for i in range(len(METRIC)):
        run += step[i] / total if i in hits else -1 / (len(METRIC) - len(hits))
        high, low = max(high, run), min(low, run)
    return high if high > -low + 1e-12 else low


for hits in [(0, 1, 3, 6), (2, 9, 10, 11), (0, 5, 6, 11)]:
    null = [score(c) for c in combinations(range(12), 4)]; es = score(hits)
    same = [abs(x) for x in null if (x >= 0) == (es >= 0)]
    print("hits", hits, "ES", es, "unweighted", score(hits, 0), "exact p", np.mean([x >= abs(es) - 1e-12 for x in same]), "exact NES", es / np.mean(same))


def fdr(observed, null):
    """Share of the null scores (all sets, same sign) at least as extreme, over that of the observed scores."""
    q = []
    for x in observed:
        sign = 1 if x >= 0 else -1
        n = [abs(v) for v in np.ravel(null) if (v >= 0) == (x >= 0)]; o = [abs(v) for v in observed if (v >= 0) == (x >= 0)]
        q.append(min(1, np.mean(np.array(n) >= sign * x - 1e-12) / np.mean(np.array(o) >= sign * x - 1e-12)))
    return q


# Sets of different sizes: with equal sizes the null scores of one set tie with the score of the other, and sampled means break the tie.
SETS = {"A": (0, 1, 3, 6), "D": (1, 2, 4), "F": (4, 7, 8, 9, 11), "G": (8, 11)}
observed, pooled = [], []
for hits in SETS.values():
    null = np.array([score(c) for c in combinations(range(12), len(hits))]); es = score(hits)
    positive, negative = null[null >= 0].mean(), -null[null < 0].mean()
    observed.append(es / (positive if es >= 0 else negative)); pooled.append(np.where(null >= 0, null / positive, null / negative))
# Every set weighs the same in the pool, whatever the number of sets of its size (66, 220, 495, 792).
pooled = [np.repeat(p, 11 * 720 // len(p)) for p in pooled]
print("exact NES", dict(zip(SETS, observed)), "\nexact FDR q", dict(zip(SETS, fdr(observed, pooled))))
OBSERVED = [1.8, 1.1, .7, -1.4, -.6]
NULL = [[1.9, -.5, .8, -1.2], [1.0, 1.2, -.9, .6], [-1.6, .9, 1.1, -.7], [.5, -1.4, 1.5, 1.3], [-.4, .7, -1.0, 1.8]]
print("small example FDR q", fdr(OBSERVED, NULL))


def check_fdr():
    from gseapy.algorithm import gsea_fdr
    print("small example, gseapy", gsea_fdr(np.array(OBSERVED), np.array(NULL)))
    rng = np.random.default_rng(4)
    cases = [(rng.normal(.4, 1.2, 8), rng.normal(0, 1, (8, 200))) for _ in range(20)]
    print("largest difference from gseapy:", max(np.abs(np.array(gsea_fdr(o.copy(), n.copy())) - fdr(o, n)).max() for o, n in cases))


try:
    import gseapy, pandas as pd
    check_fdr()
    r = gseapy.prerank(pd.Series(METRIC, [f"G{i}" for i in range(12)]), {k: [f"G{i}" for i in v] for k, v in SETS.items()},
                       min_size=1, permutation_num=20000, outdir=None, seed=1, no_plot=True)
    print(r.res2d[["Term", "ES", "NES", "NOM p-val", "FDR q-val", "Lead_genes"]].to_string())
except ImportError:
    print("gseapy not installed")
