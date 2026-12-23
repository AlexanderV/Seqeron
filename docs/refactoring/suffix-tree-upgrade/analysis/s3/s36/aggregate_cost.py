#!/usr/bin/env python3
"""S3.6, row R4: the median over the processes of the median ratios (separated build / separator-free build) of the cells in a results directory, with min and max over the processes and the null (A' / A) beside.
usage: python3 -I aggregate_cost.py <results dir>   (reads cost_n<N>_r<R>_p<P>.txt: the lines 'S36-COST n= r= ... ratio= null_ratio=')"""
import os
import re
import statistics
import sys

cells = {}
for name in sorted(os.listdir(sys.argv[1])):
    m = re.match(r"cost_n(\d+)_r(\d+)_p(\d+)\.txt$", name)
    if not m:
        continue
    for line in open(os.path.join(sys.argv[1], name)):
        if line.startswith("S36-COST "):
            kv = dict(x.split("=") for x in line.split()[1:])
            cells.setdefault((int(m.group(1)), int(m.group(2))), []).append((float(kv["ratio"]), float(kv["null_ratio"]), float(kv["median_a_s"]), float(kv["median_b_s"])))
print("n\tr\tprocesses\tratio_median\tratio_min\tratio_max\tnull_median\tmedian_a_s\tmedian_b_s\tverdict (<= 1.05)")
for (n, r), rows in sorted(cells.items()):
    ratios = [x[0] for x in rows]
    median = statistics.median(ratios)
    print(f"{n}\t{r}\t{len(rows)}\t{median:.4f}\t{min(ratios):.4f}\t{max(ratios):.4f}\t{statistics.median(x[1] for x in rows):.4f}\t{statistics.median(x[2] for x in rows):.2f}\t{statistics.median(x[3] for x in rows):.2f}\t{'MET' if median <= 1.05 else 'NOT MET'}")
