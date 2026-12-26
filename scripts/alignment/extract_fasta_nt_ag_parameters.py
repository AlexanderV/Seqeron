#!/usr/bin/env python3
"""B09 WP114e2 (audit R15-14d2) measurement of the Altschul/Gish parameter response of the installed `ssearch36 -n` 36.3.8i for NUCLEOTIDE matrices (the DNA branch of `proc_hist_a`). The program picks its parameter table by the
name of the matrix and by its extreme scores: a matrix with the name "DNA" (every `-r`) or the extremes +5/-4 uses one table, +3/-2 and +1/-3 others, any other matrix the +3/-2 one first. Nothing of the program's source tables is
copied: for every class the program is RUN (`ssearch36 -n -3 -z 3 -T 1 -q`) for every gap pair (-f open 0..40, -g extension 0..20) on one small DNA pair and the printed line `Statistics: Altschul/Gish params: n0: .. Lambda: .. K: .. H: ..` is
recorded; the digits the line hides are refined exactly as in extract_fasta_ag_parameters.py (150 random pairs per parameter triple, candidates that reproduce every printed Z-score / bit score / E-value, shortest decimal).
Classes (label: how the program is called): NT54 = `-r 5/-4`, NT32 = `-s` file with the extremes +3/-2, NT13 = `-s` file with +1/-3, NTX = `-s` file with +2/-3 (any other extremes).
Output: a TSV in the same format as extract_fasta_ag_parameters.py (class, f, g, status, lambda, K, H, n0, z, bits, ...). Writes only below its own work directory and to the relative output path (REFUSES absolute / `..` / `~`).
Usage: python3 scripts/alignment/extract_fasta_nt_ag_parameters.py OUT.tsv   (needs ssearch36)"""
import os
import random
import re
import subprocess
import sys
import tempfile
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import extract_fasta_ag_parameters as ag  # noqa: E402

DNA = "ACGT"
F_MAX, G_MAX = 40, 20


def write_matrix(work, name, hi, lo):
    path = os.path.join(work, name + ".mat")
    rows = ["   A  C  G  T"] + [x + " " + " ".join("%3d" % (hi if x == y else lo) for y in DNA) for x in DNA]
    open(path, "w").write("\n".join(rows) + "\n")
    return name + ".mat"


def class_args(work):
    return {"NT54": ["-r", "5/-4"], "NT32": ["-s", write_matrix(work, "nt32", 3, -2)], "NT13": ["-s", write_matrix(work, "nt13", 1, -3)], "NTX": ["-s", write_matrix(work, "ntx", 2, -3)]}


def pair_files(work, tag, qlen, llen, seed):
    r = random.Random(seed)
    core = "".join(r.choices(DNA, k=int(min(qlen, llen) * r.choice([0.0, 0.1, 0.3, 0.6, 0.9]))))
    q = "".join(r.choices(DNA, k=qlen - len(core))) + core
    lib = core + "".join(r.choices(DNA, k=llen - len(core)))
    open(os.path.join(work, tag + "q.fa"), "w").write(">q\n" + q + "\n")
    open(os.path.join(work, tag + "l.fa"), "w").write(">l\n" + lib + "\n")
    return tag + "q.fa", tag + "l.fa"


def call(work, cls, f, g, qf, lf):
    p = subprocess.run(["/usr/bin/ssearch36", "-T", "1", "-q", "-n", "-3", "-z", "3"] + cls + ["-f", "-%d" % f, "-g", "-%d" % g, qf, lf], env=ag.ENV, capture_output=True, text=True, timeout=120, cwd=work)
    return p.stdout


def run_cell(a):
    work, label, cls, f, g, qf, lf = a
    out = call(work, cls, f, g, qf, lf)
    m = re.search(r"Altschul/Gish params: n0: (\d+) Lambda: (\S+) K: (\S+) H: (\S+)", out)
    s = re.search(r"s-w opt:\s+(-?\d+)\s+Z-score:\s+(\S+)\s+bits:\s+(\S+)\s+E\(1\):\s+(\S+)", out)
    if not m or not s:
        return (label, f, g, "none", None, None, None, None)
    return (label, f, g, "ok", float(m.group(2)), float(m.group(3)), float(m.group(4)), (int(m.group(1)), s.group(1), s.group(2), s.group(3)))


def probe(work, cls, f, g, seed):
    r = random.Random(seed)
    n0, n1 = r.randint(12, 1200), r.randint(12, 1200)
    qf, lf = pair_files(work, "p%d_%d" % (os.getpid(), seed), n0, n1, seed)
    out = call(work, cls, f, g, qf, lf)
    s = re.search(r"s-w opt:\s+(-?\d+)\s+Z-score:\s+(\S+)\s+bits:\s+(\S+)\s+E\(1\):\s+(\S+)", out)
    for x in (qf, lf):
        os.remove(os.path.join(work, x))
    return (n0, n1, int(s.group(1)), s.group(2), s.group(3), s.group(4))


def refine(a):
    work, label, cls, f, g, lam0, k0, h0 = a
    probes = [probe(work, cls, f, g, 1000 + i) for i in range(150)]
    sols = []
    steps = [x / 10000.0 for x in range(-5, 6)]
    for dl in steps:
        lam = ag.f32(round(lam0 + dl, 4))
        for dk in steps:
            k = round(k0 + dk, 4)
            if k <= 0:
                continue
            kf = ag.f32(k)
            for dh in steps:
                h = round(h0 + dh, 4)
                if h <= 0:
                    continue
                hf = ag.f32(h)
                if all(ag.predict(lam, kf, hf, n0, n1, sc) == (z, b, e) for n0, n1, sc, z, b, e in probes):
                    sols.append((abs(dl) + abs(dk) / max(k0, 0.01) + abs(dh), round(lam0 + dl, 4), k, h))
    sols.sort()
    return (label, lam0, k0, h0, sols[:1], len(sols))


def main():
    out = sys.argv[1]
    if os.path.isabs(out) or out.startswith("~") or ".." in out.replace("\\", "/").split("/"):
        sys.exit("refused: the output path must be relative, without '..' and without '~'")
    work = tempfile.mkdtemp(prefix="ag-nt-measure-")
    classes = class_args(work)
    qf, lf = pair_files(work, "g", 130, 140, 1)
    jobs = [(work, lab, cls, f, g, qf, lf) for lab, cls in classes.items() for f in range(0, F_MAX + 1) for g in range(0, G_MAX + 1)]
    with Pool(4) as pool:
        rows = pool.map(run_cell, jobs, chunksize=50)
    groups = {}
    for r in rows:
        if r[3] == "ok" and r[4] > 0:
            groups.setdefault((r[0], r[4], r[5], r[6]), (r[1], r[2]))
    with Pool(4) as pool:
        refined = pool.map(refine, [(work, lab, classes[lab], f, g, l, k, h) for (lab, l, k, h), (f, g) in sorted(groups.items())], chunksize=2)
    best = {}
    for lab, l, k, h, sol, n in refined:
        best[(lab, l, k, h)] = (list(sol[0][1:]) if sol else ["", "", ""], n)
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
