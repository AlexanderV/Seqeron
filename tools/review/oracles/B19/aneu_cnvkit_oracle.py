#!/usr/bin/env python3
"""B19 CHROM-ANEU-001 oracle: runs the real CNVkit (pip install cnvkit; 0.9.14 used) and prints the values locked in
ChromosomeAnalyzer_Aneuploidy_Tests.cs.

DetectAneuploidy(depth, median) == cnvkit call -m clonal on log2(depth / median), with
  is_haploid_x_reference=False (one baseline for autosomes and chrX). CNVkit always takes chrY as haploid in the
  reference; the baseline here is the same for every chromosome, so chrY rows are fed to CNVkit as log2(ratio) + 1.
"""
import math

import numpy as np
import pandas as pd
from cnvlib import call
from cnvlib.cnary import CopyNumArray

MEDIAN = 30.0


def cnvkit(rows, ploidy=2, purity=None, female=True):
    """rows: (chromosome, depth) -> [(chromosome, continuous copies, cn)]"""
    log2 = [(-math.inf if d == 0 else math.log2(d / MEDIAN)) + (1.0 if c == "chrY" else 0.0) for c, d in rows]
    table = pd.DataFrame({
        "chromosome": [c for c, _ in rows], "start": [i * 1000 for i in range(len(rows))],
        "end": [(i + 1) * 1000 for i in range(len(rows))], "gene": "-", "log2": log2, "probes": 1, "weight": 1.0})
    cna = CopyNumArray(table)
    if purity is None or purity == 1:
        absolute = call.absolute_pure(cna, ploidy, False)
    else:
        absolute = call.absolute_clonal(cna, ploidy, purity, False, None, female)
    out = call.do_call(cna, method="clonal", ploidy=ploidy, purity=purity, is_haploid_x_reference=False,
                       is_sample_female=female)
    return [(c, float(a), int(n)) for (c, _), a, n in zip(rows, np.asarray(absolute), out["cn"])]


if __name__ == "__main__":
    pure = [("chr1", d) for d in (0, 0.3, 7.4, 7.5, 7.6, 15, 22.5, 30, 37.5, 37.6, 45, 52.5, 60, 67.5, 75, 105, 150, 300)]
    print("pure, ploidy 2");            [print("  ", r) for r in cnvkit(pure)]
    print("pure, ploidy 3");            [print("  ", r) for r in cnvkit([("chr1", d) for d in (10, 20, 30, 40, 50)], ploidy=3)]
    mixed = [("chr1", 30), ("chr2", 33), ("chr3", 27), ("chr4", 36), ("chr5", 10), ("chrX", 15), ("chrX", 19.5), ("chrY", 15), ("chrY", 10.5)]
    print("male, purity 0.3");          [print("  ", r) for r in cnvkit(mixed, purity=0.3, female=False)]
    print("male, pure");                [print("  ", r) for r in cnvkit([("chrX", 15), ("chrX", 30), ("chrY", 15), ("chrY", 0)], female=False)]
