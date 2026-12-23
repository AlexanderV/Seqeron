"""Test data and expected values of the PredictGBands unit test on real data (human chromosome 18).

Writes the GC content of every 10-kb step of GRCh38 chr18 in percent, one character per step: chr(40 + percent), or "~"
for a step without A/C/G/T. The test expands a step to 100 bases, i.e. chromosome and windows are 100 times smaller.
Prints the bands that the independent implementation in gband_oracle.py gives for the expanded sequence, and their
agreement with the UCSC cytoBand track (dark/light, per step).

  python3 -I gband_profile.py hg38.2bit cytoBand.txt.gz grch38_chr18_gc.txt
"""
import gzip
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gband_oracle as oracle  # noqa: E402

SCALE = 100
gc, valid = oracle.read_2bit(sys.argv[1], "chr18")
bands = [line.rstrip("\n").split("\t") for line in gzip.open(sys.argv[2], "rt") if line.startswith("chr18\t")]
steps = np.arange(0, len(gc), oracle.STEP)
g, n = np.add.reduceat(gc, steps, dtype=np.int64), np.add.reduceat(valid, steps, dtype=np.int64)
percent = [int(round(100 * a / b)) if b else -1 for a, b in zip(g, n)]
with open(sys.argv[3], "w") as out:
    out.write("".join("~" if p < 0 else chr(40 + p) for p in percent))

g = np.concatenate([np.arange(SCALE) < p for p in percent])
v = np.concatenate([np.full(SCALE, p >= 0) for p in percent])
acen = [b for b in bands if b[4] == "acen"]
start, end = int(acen[0][1]) // SCALE, int(acen[-1][2]) // SCALE
oracle.STEP, oracle.LOCAL, oracle.REGIONAL = (x // SCALE for x in (oracle.STEP, oracle.LOCAL, oracle.REGIONAL))

reference = {}
for _, s, e, _, colour in bands:
    for step in range(int(s) // 10_000, -(-int(e) // 10_000)):
        reference[step] = colour
same = total = 0
print("centromere", start, end, "length", len(g))
for lo, hi in ((0, start), (end, len(g))):
    call = oracle.stain(g[lo:hi], v[lo:hi])
    for i, value in enumerate(call):
        if value >= 0:
            total += 1
            same += (reference[lo // SCALE + i] != "gneg") == value
    for a, b, value in oracle.runs(call):
        a, b = lo + a * SCALE, min(lo + b * SCALE, hi)
        if value < 0 or not v[a:b].any():
            continue
        content = g[a:b].sum() / v[a:b].sum()
        colour = min(oracle.STAINS, key=lambda x: abs(oracle.STAINS[x] - content)) if value else "gneg"
        print(a, b, colour, f"{content:.4f}")
print("same dark/light call:", same, "of", total)
