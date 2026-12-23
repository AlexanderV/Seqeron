#!/usr/bin/env python3
"""B19 CHROM-KARYO-001 oracle.

1. ginkgo_sos: line-by-line numpy transcription of the "Determine Copy Number (SoS Method)" block of Ginkgo
   scripts/process.R (github.com/robertaboukhalil/ginkgo, master; Garvin et al. 2015, Nat Methods 12:1058):
       fixed = fixed / mean(fixed); CNgrid = seq(1.5, 6, by=0.05)
       outerColsums = colSums((fixed %o% CNgrid - round(fixed %o% CNgrid))^2)
       CNmult = CNgrid[order(outerColsums)]; CN = CNmult[1]
       with a FACS estimate (f == 2): CN = CNmult[which(abs(CNmult - estimate) < .4)][1]
       final = round(fixed * CN)
   R round() and numpy round() are both half-to-even; R order() is stable.
2. detect_ploidy: numpy.median ratio x 2, numpy round, clamp (reference for DetectPloidy).
"""
import numpy as np


def ginkgo_sos(depths, estimate=None, lo=1.5, hi=6.0, by=0.05):
    fixed = np.asarray(depths, float)
    fixed = fixed / fixed.mean()
    grid = lo + np.arange(int(np.floor((hi - lo) / by + 1e-10)) + 1) * by   # R seq.default
    raw = np.outer(fixed, grid)
    sos = ((raw - np.round(raw)) ** 2).sum(axis=0)
    order = np.argsort(sos, kind="stable")
    mult = grid[order]
    if estimate is None:
        i = 0
    else:
        i = np.flatnonzero(np.abs(mult - estimate) < 0.4)[0]
    cn = mult[i]
    return cn, sos[order][i], np.round(fixed * cn).astype(int)


def detect_ploidy(depths, expected=1.0, max_ploidy=8):
    x = np.median(depths) / expected * 2
    p = int(np.clip(np.round(x), 1, max_ploidy))
    return p, max(0.0, 1 - 2 * abs(x - p))


if __name__ == "__main__":
    np.set_printoptions(linewidth=200)
    cases = {
        "A diploid 60, trisomic 20, monosomic 20 bins": ([1.0] * 60 + [1.5] * 20 + [0.5] * 20, None),
        "B near-triploid 3x50 2x30 4x15 1x5": ([30.0] * 50 + [20.0] * 30 + [40.0] * 15 + [10.0] * 5, None),
        "C tetraploid 4x70 3x20 5x10": ([4.0] * 70 + [3.0] * 20 + [5.0] * 10, None),
        "D uniform": ([7.0] * 10, None),
        "E noisy": ([2.02] * 40 + [2.95] * 25 + [1.04] * 10 + [4.1] * 15, None),
        "F uniform, prior 4": ([7.0] * 10, 4.0),
        "G case A, prior 4.1": ([1.0] * 60 + [1.5] * 20 + [0.5] * 20, 4.1),
    }
    for name, (d, est) in cases.items():
        cn, sos, cns = ginkgo_sos(d, est)
        vals, counts = np.unique(cns, return_counts=True)
        print(f"{name}: ploidy={cn!r} sos={sos!r} cn={dict(zip(vals.tolist(), counts.tolist()))}")
    for d, e, m in [([1, 1, 2, 2], 1, 8), ([6, 6, 6], 1, 8), ([6, 6, 6], 1, 12), ([1.2, 0.9, 3.1, 1.3], 1, 8), ([1.25], 1, 8), ([1.75], 1, 8)]:
        print("detect_ploidy", d, e, m, detect_ploidy(d, e, m))
