#!/usr/bin/env python3
"""B09 WP114 (audit R15-14a) oracle of the PRSS procedure of the FASTA package: the installed `ssearch36` 36.3.8i (Debian `fasta3`; `prss36` is a link to it, EMBOSS 6.6.0 has no `prss`) compares a query with ONE library sequence and
estimates the significance of the score from shuffles of the library sequence with the program's own generator, seeded by `tv_usec % 65535`.
Determinism: `-T 1` (one worker thread; with more threads the buffers are served in a race) and `LD_PRELOAD=libfaketime.so.1` with `FAKETIME="2026-01-01 00:00:00.<microseconds>"` (a frozen clock WITH a fractional second: both
generators get the seed of that microsecond reading; the `faketime` command wrapper advances and is not deterministic). Every row is run twice and the two outputs are compared byte for byte; a row whose two runs differ or whose
status is not 0 is classified with valgrind (`--error-exitcode=99`) and recorded as refused. A sample of ordinary rows is also run under valgrind (classification `clean`). The reference program gets a minimal environment
(PATH, LD_PRELOAD, FAKETIME, LC_ALL; no HOME / MODE / generic names).
The pairs are our own random proteins: related (mutated shared core), unrelated, composition-skewed, repeats (narrow shuffled-score range), tiny library sequences (< 10 residues), with several shuffle counts (-k), the 16 built-in matrices (BL50 BL62 BL80 P250 OPT5 VT200 VT160 P120 VT120 VT80 MD40 VT40 MD20 VT20 MD10 VT10) and gap costs (-f / -g).
Output: one JSON object per line, gzip: id, query, library, k, matrix, gapopen, gapext, usec (the tv_usec the program saw, measured by a probe under the same FAKETIME: libfaketime reads the fraction in floating point, so 0.535588 is seen as 535587), usec_requested, branch ("mle" or "other"), lambda, kappa (the printed strings), score, zscore, bits, evalue (the printed strings), stats_line, score_line, valgrind.
The generator writes only into its own work directory; it REFUSES (SystemExit) an output path that is absolute, starts with `~` or has a `..` component.
Usage: python3 scripts/alignment/generate_prss_oracle.py OUT.jsonl.gz [rows=260] [seed=20261216]   (needs ssearch36, libfaketime, valgrind; OUT is a relative path without `..`)"""
import glob
import gzip
import json
import os
import random
import re
import subprocess
import sys
import tempfile

AA = "ACDEFGHIKLMNPQRSTVWY"
FAKETIME_LIB = (glob.glob("/usr/lib/*/faketime/libfaketime.so.1") + ["/usr/lib/x86_64-linux-gnu/faketime/libfaketime.so.1"])[0]
MATRICES = ["BL50", "BL50", "BL62", "BL62", "BL80", "P250", "OPT5", "VT200", "VT160", "P120", "VT120", "VT80", "MD40", "VT40", "MD20", "VT20", "MD10", "VT10"]
GAPS = {"BL50": [(10, 2), (12, 2), (10, 1), (8, 2), (14, 3)], "BL62": [(11, 1), (10, 1), (12, 2)], "BL80": [(10, 2), (10, 1), (11, 1)], "P250": [(10, 2), (12, 2)]}
DEFAULT_GAPS = [(10, 2), (12, 2), (16, 2), (8, 1), (14, 3)]
KS = [500] * 12 + [100, 200, 250, 300, 400, 1000, 51, 101, 333]


def rand(r, n, w=None):
    return "".join(r.choices(AA, weights=w, k=n))


def mutate(r, s, p):
    out = []
    for c in s:
        x = r.random()
        if x < p * 0.8:
            out.append(r.choice(AA))
        elif x < p * 0.9:
            continue
        elif x < p:
            out.append(c + rand(r, r.randint(1, 3)))
        else:
            out.append(c)
    return "".join(out)


def skew(r):
    chosen = r.sample(AA, r.randint(3, 8))
    return [r.choice([6, 10, 20]) if a in chosen else 1 for a in AA]


def make_pair(r, kind):
    if kind == "related":
        core = rand(r, r.randint(20, 150))
        q = rand(r, r.randint(0, 100)) + core + rand(r, r.randint(0, 100))
        lib = rand(r, r.randint(0, 150)) + mutate(r, core, r.choice([0.05, 0.15, 0.3])) + rand(r, r.randint(0, 150))
    elif kind == "unrelated":
        q, lib = rand(r, r.randint(12, 300)), rand(r, r.randint(10, 500))
    elif kind == "skewed":
        w = skew(r)
        q, lib = rand(r, r.randint(30, 250), w), rand(r, r.randint(30, 400), skew(r) if r.random() < 0.5 else w)
    elif kind == "repeat":
        unit = rand(r, r.randint(1, 3))
        q, lib = unit * r.randint(8, 30), unit * r.randint(8, 40)
    else:  # tiny
        q, lib = rand(r, r.randint(10, 60)), rand(r, r.randint(3, 9))
    return q, lib


PROBE = "import ctypes\nclass T(ctypes.Structure): _fields_=[('s',ctypes.c_long),('u',ctypes.c_long)]\nt=T(); ctypes.CDLL(None).gettimeofday(ctypes.byref(t),None); print(t.u)"


def seen_usec(env):
    """The tv_usec that gettimeofday returns under this FAKETIME (the library parses the fraction in floating point: 0.535588 is read as 535587)."""
    return int(subprocess.run([sys.executable, "-I", "-c", PROBE], env=env, capture_output=True, text=True, timeout=60).stdout)


def run(cmd, env):
    p = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=1800)
    # the CPU-time fields are measured, not faked: masked (every other byte must be equal)
    p.stdout = re.sub(r"(Scan time:|Display time:)\s+[0-9.]+", r"\1 <t>", p.stdout)
    return p


def parse(out):
    stats = re.search(r"^Statistics: .*$", out, re.M)
    sline = re.search(r"^ s-w opt: .*$", out, re.M)
    d = {"stats_line": stats.group(0) if stats else None, "score_line": sline.group(0) if sline else None, "branch": "other"}
    if stats:
        m = re.search(r"\(shuffled \[(\d+)\]\) MLE statistics: Lambda=\s*([0-9.]+);\s+K=\s*(\S+)", stats.group(0))
        if m:
            d.update(branch="mle", shuffled=int(m.group(1)), lam=m.group(2), kappa=m.group(3))
    if sline:
        m = re.search(r"s-w opt:\s+(-?\d+)\s+Z-score:\s+(\S+)\s+bits:\s+(\S+)\s+E\(1\):\s+(\S+)", sline.group(0))
        if m:
            d.update(score=int(m.group(1)), zscore=m.group(2), bits=m.group(3), evalue=m.group(4))
    return d


def main():
    out_path = sys.argv[1]
    if os.path.isabs(out_path) or out_path.startswith("~") or ".." in out_path.replace("\\", "/").split("/"):
        sys.exit("refused: the output path must be relative, without '..' and without '~'")
    rows = int(sys.argv[2]) if len(sys.argv) > 2 else 260
    r = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 20261216)
    kinds = ["related"] * 5 + ["unrelated"] * 3 + ["skewed"] * 2 + ["repeat"] + ["tiny"]
    base_env = {"PATH": "/usr/bin:/bin", "LC_ALL": "C", "LD_PRELOAD": FAKETIME_LIB}
    work = tempfile.mkdtemp(prefix="prss-oracle-")
    result = []
    for i in range(rows):
        kind = r.choice(kinds)
        q, lib = make_pair(r, kind)
        matrix = r.choice(MATRICES)
        gopen, gext = r.choice(GAPS.get(matrix, DEFAULT_GAPS))
        k = r.choice(KS)
        usec = r.randint(0, 999999)
        qf, lf = os.path.join(work, "q.fa"), os.path.join(work, "l.fa")
        open(qf, "w").write(">q\n" + q + "\n")
        open(lf, "w").write(">l\n" + lib + "\n")
        env = dict(base_env, FAKETIME="2026-01-01 00:00:00.%06d" % usec)
        seen = seen_usec(env)
        cmd = ["/usr/bin/ssearch36", "-T", "1", "-q", "-k", str(k), "-s", matrix, "-f", "-%d" % gopen, "-g", "-%d" % gext, qf, lf]
        a, b = run(cmd, env), run(cmd, env)
        row = {"id": i, "kind": kind, "query": q, "library": lib, "k": k, "matrix": matrix, "gapopen": gopen, "gapext": gext, "usec_requested": usec, "usec": seen, "valgrind": None}
        if a.returncode != 0 or a.stdout != b.stdout:
            vg = run(["valgrind", "--error-exitcode=99", "-q"] + cmd, env)
            row.update(branch="refused", status=a.returncode, valgrind="exit %d: %s" % (vg.returncode, (vg.stderr.strip().splitlines() or [""])[0][:200]))
        else:
            row.update(parse(a.stdout))
            if i % 25 == 0:
                vg = run(["valgrind", "--error-exitcode=99", "-q"] + cmd, env)
                row["valgrind"] = "clean" if vg.returncode == 0 and vg.stdout == a.stdout else "exit %d" % vg.returncode
        result.append(row)
        print(i, kind, row["branch"], file=sys.stderr)
    with gzip.open(out_path, "wt", encoding="utf-8") as f:
        for row in result:
            f.write(json.dumps(row, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
