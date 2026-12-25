#!/usr/bin/env python3
"""S3.7, rows R3, R4 and R18: the medians over the processes of the figures of the plain probe in a results directory, with min and max over the processes.
usage: python3 -I aggregate.py <results dir>   (reads list_*.txt, memory_*.txt and walk_*.txt: the lines S37-LIST, S37-COUNT, S37-KCOMMON, S37-WALK)"""
import os
import re
import statistics
import sys


def lines(prefix):
    for name in sorted(os.listdir(sys.argv[1])):
        if name.startswith(prefix) and name.endswith(".txt"):
            for line in open(os.path.join(sys.argv[1], name)):
                yield name, line


def kv(line):
    return dict(x.split("=", 1) for x in line.split()[1:] if "=" in x)


def table(title, rows, key, value, limit, unit):
    print(title)
    print("cell\tprocesses\tmedian\tmin\tmax\tlimit\tverdict")
    for cell, values in sorted(rows.items()):
        m = statistics.median(values)
        verdict = "reported" if limit is None else ("MET" if m <= limit else "NOT MET")
        print(f"{cell}\t{len(values)}\t{m:.1f}\t{min(values):.1f}\t{max(values):.1f}\t{limit if limit is not None else '-'}\t{verdict} ({unit})")
    print()


listing, scan = {}, {}
for _, line in lines("list_"):
    if line.startswith("S37-LIST ") and "median_ns_per_occurrence" in line:
        d = kv(line)
        cell = (int(d["n"]), int(d["r"]), int(d["target"]))
        listing.setdefault(cell, []).append(float(d["median_ns_per_occurrence"]))
        scan.setdefault(cell, []).append(float(d["scan_only_median_ns"]))
table("R3 listing: ns per occurrence of the whole call (limit 120)", {f"n={c[0]} r={c[1]} interval~{c[2]}": v for c, v in listing.items()}, None, None, 120.0, "ns per occurrence")
table("R3 listing: ns per occurrence of the scan of the slice without the descent (reported)", {f"n={c[0]} r={c[1]} interval~{c[2]}": v for c, v in scan.items()}, None, None, None, "ns per occurrence")

count, above, kcommon = {}, {}, {}
for _, line in lines("memory_"):
    if line.startswith("S37-COUNT ") and "pass_seconds" in line:
        d = kv(line)
        cell = (int(d["n"]), int(d["r"]))
        count.setdefault(cell, []).append(float(d["ns_per_symbol"]))
        above.setdefault(cell, []).append(float(d["peak_above_open_mb"]))

table("R4 (a) the colour-counting pass: ns per symbol (limit 40 at n = 10^8)", {f"n={c[0]} r={c[1]}": v for c, v in count.items()}, None, None, 40.0, "ns per symbol")
table("R4 (b) the colour-counting pass: peak RssAnon beyond the open index (limit 320 MB)", {f"n={c[0]} r={c[1]}": v for c, v in above.items()}, None, None, 320.0, "MB")
for _, line in lines("kcommon_"):
    if line.startswith("S37-KCOMMON ") and "ns_per_symbol" in line:
        d = kv(line)
        kcommon.setdefault((int(d["n"]), int(d["r"])), []).append((float(d["ns_per_symbol"]), float(d["peak_above_open_mb"])))
table("R4 (d) the k-common pass: ns per symbol (reported)", {f"n={c[0]} r={c[1]}": [x[0] for x in v] for c, v in kcommon.items()}, None, None, None, "ns per symbol")
table("R4 (d) the k-common pass: peak RssAnon beyond the open index (reported)", {f"n={c[0]} r={c[1]}": [x[1] for x in v] for c, v in kcommon.items()}, None, None, None, "MB")

walk = {}
for _, line in lines("walk_"):
    if line.startswith("S37-WALK "):
        d = kv(line)
        walk.setdefault((int(d["n"]), int(d["r"])), []).append((float(d["ratio"]), float(d["null_ratio"])))
print("R18 the MEM walk of the collection over the member of the strand layer (limit 1.10)")
print("cell\tprocesses\tratio_median\tmin\tmax\tnull_median\tverdict")
for (n, r), v in sorted(walk.items()):
    ratios = [x[0] for x in v]
    m = statistics.median(ratios)
    print(f"n={n} r={r}\t{len(v)}\t{m:.3f}\t{min(ratios):.3f}\t{max(ratios):.3f}\t{statistics.median(x[1] for x in v):.3f}\t{'MET' if m <= 1.10 else 'NOT MET'}")
