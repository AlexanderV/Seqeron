#!/usr/bin/env python3
"""Reads the nucleotide scoring matrix BUILT INTO the FASTA package program ssearch36 (36.3.8i; `ssearch36 -n` without -r / -s: "+5/-4") by measuring it, residue pair by residue pair, on our own generated inputs
(WP114e2, B09 row R15-14d2). For every ordered pair of the 17 symbols (ACGTURYMWSKDHVBNX) the program aligns the query  G*8 + a + G*8  against the library  G*8 + b + G*8  (forward strand only: -3) and prints
"s-w opt: S"; the matrix entry is  S - 16 * score(G,G). Also measured: the matrix of `-r MAT/MIS` for the pairs given as further arguments (e.g. 3/-2), written next to the default one.
Output: text tables (header line + 17 rows) in the relative output directory (REFUSES an absolute / `..` / `~` path). No file of the package is read or copied.
Usage: extract_fasta_nt_matrix.py OUT_DIR [MAT/MIS ...]"""
import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

SYMBOLS = "ACGTURYMWSKDHVBNX"
PROGRAM = "/usr/bin/ssearch36"


def score(args):
    extra, a, b, work = args
    flank = "G" * 8
    with tempfile.TemporaryDirectory(dir=work) as d:
        qf, lf = os.path.join(d, "q.fa"), os.path.join(d, "l.fa")
        open(qf, "w").write(">q\n" + flank + a + flank + "\n")
        open(lf, "w").write(">l\n" + flank + b + flank + "\n")
        p = subprocess.run([PROGRAM, "-T", "1", "-q", "-n", "-3", "-m", "9", "-k", "20", "-f", "-60", "-g", "-60"] + extra + [qf, lf], capture_output=True, text=True, env={"PATH": "/usr/bin:/bin", "LC_ALL": "C"}, timeout=300)
        m = re.search(r"s-w opt:\s+(-?\d+)", p.stdout)
        if not m:
            raise SystemExit("no score for %s %s %s: %s" % (extra, a, b, p.stdout[-300:] + p.stderr[-300:]))
        return int(m.group(1))


def measure(name, extra, work):
    jobs = [(extra, a, b, work) for a in SYMBOLS for b in SYMBOLS]
    with ThreadPoolExecutor(max_workers=8) as pool:
        res = list(pool.map(score, jobs))
    n = len(SYMBOLS)
    gg = res[SYMBOLS.index("G") * n + SYMBOLS.index("G")]
    if gg % 17:
        sys.exit("%s: the G flank score %d is not a multiple of 17: the method does not apply" % (name, gg))
    gscore = gg // 17
    text = ["# " + name + " measured from ssearch36 36.3.8i (own inputs), residue pairs as ordered query:library", "   " + "  ".join(SYMBOLS)]
    for i, a in enumerate(SYMBOLS):
        text.append(a + " " + " ".join("%3d" % (res[i * n + j] - 16 * gscore) for j in range(n)))
    return "\n".join(text) + "\n", [[res[i * n + j] - 16 * gscore for j in range(n)] for i in range(n)]


def main():
    out = sys.argv[1]
    if os.path.isabs(out) or out.startswith("~") or ".." in out.replace("\\", "/").split("/"):
        sys.exit("refused: the output directory must be relative, without '..' and without '~'")
    os.makedirs(out, exist_ok=True)
    work = tempfile.mkdtemp(prefix="fasta-nt-matrix-")
    items = [("DNA55", [])] + [("R%s" % s.replace("/", "_"), ["-r", s]) for s in sys.argv[2:]]
    for name, extra in items:
        text, m = measure(name, extra, work)
        open(os.path.join(out, name + ".txt"), "w").write(text)
        asym = [(SYMBOLS[i], SYMBOLS[j]) for i in range(17) for j in range(i) if m[i][j] != m[j][i]]
        print(name, "asymmetric pairs:", asym, file=sys.stderr)


if __name__ == "__main__":
    main()
