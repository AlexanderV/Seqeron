#!/usr/bin/env python3
"""B09 WP114e (audit R15-14d) measurement of the Altschul/Gish parameter response of the installed `ssearch36` 36.3.8i (the `proc_hist_a` branch of the shuffle statistics).
Nothing of the program's source tables is copied: for every built-in matrix and every gap pair (-f open, -g extension) the program is RUN (`ssearch36 -z 3 -T 1 -q`: Altschul/Gish statistics) on one small protein pair and the
line `Statistics: Altschul/Gish params: n0: .. Lambda: .. K: .. H: ..` is recorded. Lambda / K / H are printed with three decimals, so the K values below 0.01 (and any H / K with a fourth decimal) are refined by a second step:
the Z-score and bit-score lines of the same run depend on K and H (`z = lambda*score - log(K*np*mp)`, `np = n1 - log(K*n0)/H - log(n1)/H`), and a set of random pairs with different lengths and scores pins the decimal that the printed
parameters hide (candidate grid search; all candidates that reproduce every printed Z-score, bit score and E-value are kept and the shortest decimal is taken).
Output: a TSV (matrix, f, g, status, lambda, K, H) written into this script's work directory (REFUSES an absolute / `..` / `~` output path).
Usage: python3 scripts/alignment/extract_fasta_ag_parameters.py OUT.tsv   (needs ssearch36; OUT relative)"""
import glob
import itertools
import math
import os
import random
import re
import subprocess
import sys
from multiprocessing import Pool

AA = "ACDEFGHIKLMNPQRSTVWY"
MATRICES = ["BL50", "BL62", "BL80", "P250", "OPT5", "VT200", "VT160", "P120", "VT120", "VT80", "MD40", "VT40", "MD20", "VT20", "MD10", "VT10"]
FAKETIME_LIB = (glob.glob("/usr/lib/*/faketime/libfaketime.so.1") + ["/usr/lib/x86_64-linux-gnu/faketime/libfaketime.so.1"])[0]
ENV = {"PATH": "/usr/bin:/bin", "LC_ALL": "C", "LD_PRELOAD": FAKETIME_LIB, "FAKETIME": "2026-01-01 00:00:00.500000"}
F_MAX, G_MAX = 40, 20


def pair_files(work, tag, qlen, llen, seed):
    r = random.Random(seed)
    core = "".join(r.choices(AA, k=int(min(qlen, llen) * r.choice([0.0, 0.1, 0.3, 0.6, 0.9]))))
    q = "".join(r.choices(AA, k=qlen - len(core))) + core
    lib = core + "".join(r.choices(AA, k=llen - len(core)))
    qf, lf = os.path.join(work, tag + "q.fa"), os.path.join(work, tag + "l.fa")
    open(qf, "w").write(">q\n" + q + "\n")
    open(lf, "w").write(">l\n" + lib + "\n")
    return qf, lf


def run_ag(args):
    work, matrix, f, g, qf, lf = args
    p = subprocess.run(["/usr/bin/ssearch36", "-T", "1", "-q", "-z", "3", "-s", matrix, "-f", "-%d" % f, "-g", "-%d" % g, qf, lf], env=ENV, capture_output=True, text=True, timeout=120)
    m = re.search(r"Altschul/Gish params: n0: (\d+) Lambda: (\S+) K: (\S+) H: (\S+)", p.stdout)
    s = re.search(r"s-w opt:\s+(-?\d+)\s+Z-score:\s+(\S+)\s+bits:\s+(\S+)\s+E\(1\):\s+(\S+)", p.stdout)
    if not m or not s:
        return (matrix, f, g, "none", None, None, None, None)
    return (matrix, f, g, "ok", float(m.group(2)), float(m.group(3)), float(m.group(4)), (int(m.group(1)), s.group(1), s.group(2), s.group(3)))


def f32(x):
    import struct
    return struct.unpack("f", struct.pack("f", x))[0]


def predict(lam, k, h, n0, n1, score):
    """find_za / zs_to_bit / zs_to_E of the program for given float parameters."""
    EG, PS = 0.57721566490153286060, 1.28254983016186409554
    a0f = math.log(k * n0) / h
    a1f = math.log(n1) / h
    mp = max(n0 - a0f - a1f, 1.0)
    np_ = max(n1 - a0f - a1f, 1.0)
    z = lam * score - math.log(k * np_ * mp)
    z = (-z + EG) / -PS
    zs = 50.0 + z * 10.0
    zz = (zs - 50.0) / 10.0
    bits = (PS * zz + EG + math.log(n0 * n1)) / math.log(2.0)
    if zz > 400.0:
        e = 0.0
    else:
        ex = math.exp(-(zz * PS + EG))
        e = 1.0 - math.exp(-ex) if ex > 0.01 else ex
    return "%.1f" % zs, "%.1f" % bits, ("%4.2g" % e).strip()


def probe(work, matrix, f, g, seed):
    r = random.Random(seed)
    n0, n1 = r.randint(12, 1200), r.randint(12, 1200)
    qf, lf = pair_files(work, "p%d_%d" % (os.getpid(), seed), n0, n1, seed)
    p = subprocess.run(["/usr/bin/ssearch36", "-T", "1", "-q", "-z", "3", "-s", matrix, "-f", "-%d" % f, "-g", "-%d" % g, qf, lf], env=ENV, capture_output=True, text=True, timeout=120)
    s = re.search(r"s-w opt:\s+(-?\d+)\s+Z-score:\s+(\S+)\s+bits:\s+(\S+)\s+E\(1\):\s+(\S+)", p.stdout)
    for x in (qf, lf):
        os.remove(x)
    return (n0, n1, int(s.group(1)), s.group(2), s.group(3), s.group(4))


def refine(args):
    work, matrix, f, g, lam0, k0, h0 = args
    probes = [probe(work, matrix, f, g, 1000 + i) for i in range(150)]
    sols = []
    steps = [x / 10000.0 for x in range(-5, 6)]
    for dl in steps:
        lam = f32(round(lam0 + dl, 4))
        for dk in steps:
            k = round(k0 + dk, 4)
            if k <= 0:
                continue
            kf = f32(k)
            for dh in steps:
                h = round(h0 + dh, 4)
                if h <= 0:
                    continue
                hf = f32(h)
                if all(predict(lam, kf, hf, n0, n1, sc) == (z, b, e) for n0, n1, sc, z, b, e in probes):
                    sols.append((abs(dl) + abs(dk) / max(k0, 0.01) + abs(dh), round(lam0 + dl, 4), k, h))
    sols.sort()
    return (matrix, lam0, k0, h0, sols[:1], len(sols))


def main():
    out = sys.argv[1]
    if os.path.isabs(out) or out.startswith("~") or ".." in out.replace("\\", "/").split("/"):
        sys.exit("refused: the output path must be relative, without '..' and without '~'")
    import tempfile
    work = tempfile.mkdtemp(prefix="ag-measure-")
    qf, lf = pair_files(work, "g", 130, 140, 1)
    jobs = [(work, m, f, g, qf, lf) for m in MATRICES for f in range(0, F_MAX + 1) for g in range(0, G_MAX + 1)]
    with Pool(4) as pool:
        rows = pool.map(run_ag, jobs, chunksize=50)
    groups = {}
    for r in rows:
        if r[3] == "ok" and r[4] > 0:
            groups.setdefault((r[0], r[4], r[5], r[6]), (r[1], r[2]))
    with Pool(4) as pool:
        refined = pool.map(refine, [(work, m, f, g, l, k, h) for (m, l, k, h), (f, g) in sorted(groups.items())], chunksize=4)
    best = {}
    for m, l, k, h, sol, n in refined:
        best[(m, l, k, h)] = (list(sol[0][1:]) if sol else ["", "", ""], n)
    with open(out, "w") as fh:
        for r in rows:
            vals = list(r[:7])
            if r[3] == "ok" and r[4] > 0:
                sol, n = best[(r[0], r[4], r[5], r[6])]
                vals += sol + [n]
            fh.write("\t".join("" if v is None else str(v) for v in vals) + "\n")
    print(len(rows), "cells,", sum(1 for r in rows if r[3] == "ok" and r[4] > 0), "defined,", len(groups), "groups,", sum(1 for v in best.values() if not v[0][0]), "unresolved", file=sys.stderr)


if __name__ == "__main__":
    main()
