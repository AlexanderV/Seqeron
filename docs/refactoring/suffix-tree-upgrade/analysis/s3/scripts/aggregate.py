#!/usr/bin/env python3
"""ST-S3 work package S3-0: reads the result files of analysis/s3/results (rows `R <row> <metric> <value> <unit> <notes>`) and prints, for every job family (the files
that differ only in the suffix _p1, _p2, _p3), the median and the [min .. max] of every numeric metric over the fresh processes, and the registered decision rules
(M2, M3, M4, M5, M9, M10, M12, M13, M14) evaluated per process. Writes nothing; the output of the run is analysis/s3/results/SUMMARY.txt.

usage: python3 aggregate.py [results directory]
"""
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / "results"
fam = defaultdict(list)
for f in sorted(root.glob("*.tsv")):
    fam[re.sub(r"_p\d+$", "", f.stem)].append(f)


def rows(f):
    out = []
    for line in f.read_text(encoding="utf-8").splitlines():
        if line.startswith("R\t"):
            p = line.split("\t")
            while len(p) < 6:
                p.append("")
            out.append((p[1], p[2], p[3], p[4], p[5]))
    return out


def num(v):
    try:
        return float(v)
    except ValueError:
        return None


def fmt(x):
    return f"{x:.6g}"


print("# SUMMARY of analysis/s3/results (median [min..max] over the processes; n = number of processes)")
data = {}
for name, files in fam.items():
    print(f"\n## {name}  ({len(files)} process(es): {', '.join(f.name for f in files)})")
    keys = []
    vals = defaultdict(list)
    units = {}
    texts = {}
    for f in files:
        for row, metric, value, unit, notes in rows(f):
            k = (row, metric)
            if k not in units:
                keys.append(k)
            units[k] = unit
            n = num(value)
            if n is not None:
                vals[k].append(n)
            else:
                texts.setdefault(k, value)
    for k in keys:
        v = vals.get(k)
        if v:
            med = statistics.median(v)
            span = f" [{fmt(min(v))}..{fmt(max(v))}]" if len(v) > 1 else ""
            print(f"{k[0]}\t{k[1]}\t{fmt(med)}{span}\t{units[k]}\tn={len(v)}")
        else:
            print(f"{k[0]}\t{k[1]}\t{texts.get(k, '')}\t{units[k]}")
    data[name] = vals

# the registered decision rules
print("\n## decision rules, per process")
for name, vals in data.items():
    if not name.startswith("ms_1e"):
        continue
    size = "1e8" if "1e8" in name else "1e7"
    for k, v in vals.items():
        if k[1] == "div1 C/A":
            print(f"M2 {name}: C/A on the 1 % query per process {[round(x, 2) for x in v]}: rule >= 3.0 -> {'MET' if all(x >= 3.0 for x in v) else 'NOT MET'}")
        if k[1] == "div1 A/B":
            print(f"M3 {name}: A/B on the 1 % query per process {[round(x, 2) for x in v]}: rule >= 1.15 in every process (the rule is read at 1e8) -> {'B' if all(x >= 1.15 for x in v) else 'production walk'}")
        if k[1] == "div1 B rate":
            print(f"M4 {name}: B rate on the 1 % query per process {[round(x, 2) for x in v]} M symbols/s")
        if k[1] == "div1 A rate":
            print(f"M4 {name}: A rate on the 1 % query per process {[round(x, 2) for x in v]} M symbols/s")
