"""Reference values for the GSEA part of TRANS-DIFF-001.

Enrichment scores from the definition of Subramanian et al. (2005) evaluated position by position, the exact null
distribution by enumerating all gene sets of the same size, and gseapy (BSD licence; pip install gseapy) as second opinion.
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
try:
    import gseapy, pandas as pd
    r = gseapy.prerank(pd.Series(METRIC, [f"G{i}" for i in range(12)]), {"A": ["G0", "G1", "G3", "G6"], "B": ["G2", "G9", "G10", "G11"]},
                       min_size=1, permutation_num=20000, outdir=None, seed=1, no_plot=True)
    print(r.res2d[["Term", "ES", "NES", "NOM p-val", "Lead_genes"]].to_string())
except ImportError:
    print("gseapy not installed")
