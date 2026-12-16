#!/usr/bin/env python3
"""Reads the scoring matrices BUILT INTO the FASTA package program ssearch36 (36.3.8i) by measuring them, residue pair by residue pair, on our own generated inputs (WP114b, B09 row R15-14a).

For every ordered pair of the 23 residue symbols (ARNDCQEGHILKMFPSTWYVBZX) the program aligns the query  W*8 + a + W*8  against the library  W*8 + b + W*8  (W = tryptophan: the largest diagonal score of every matrix, so the
only best local alignment runs through the pair) and prints  "s-w opt: S" ; the matrix entry is  S - 16 * score(W,W).  The matrix of each name is then written as text (header line + 23 rows) into the work directory.
Usage: extract_fasta_matrices.py OUT_DIR NAME [NAME ...]    (NAME: BL50 BL62 BL80 P250 ...). OUT_DIR is relative to the current directory: absolute, '..' and '~' are refused.
The recorded numbers are the measured outputs of the program on our own inputs; no file of the package is read or copied.
"""
import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

SYMBOLS = "ARNDCQEGHILKMFPSTWYVBZX"
PROGRAM = "/usr/bin/ssearch36"


def score(args):
    matrix, a, b, work = args
    flank = "W" * 8
    with tempfile.TemporaryDirectory(dir=work) as d:
        qf, lf = os.path.join(d, "q.fa"), os.path.join(d, "l.fa")
        open(qf, "w").write(">q\n" + flank + a + flank + "\n")
        open(lf, "w").write(">l\n" + flank + b + flank + "\n")
        p = subprocess.run([PROGRAM, "-T", "1", "-q", "-m", "9", "-k", "20", "-s", matrix, "-f", "-30", "-g", "-30", qf, lf], capture_output=True, text=True, env={"PATH": "/usr/bin:/bin", "LC_ALL": "C"}, timeout=300)
        m = re.search(r"s-w opt:\s+(-?\d+)", p.stdout)
        if not m:
            raise SystemExit("no score for %s %s %s: %s" % (matrix, a, b, p.stdout[-300:] + p.stderr[-300:]))
        return int(m.group(1))


def main():
    out = sys.argv[1]
    if os.path.isabs(out) or out.startswith("~") or ".." in out.replace("\\", "/").split("/"):
        sys.exit("refused: the output directory must be relative, without '..' and without '~'")
    os.makedirs(out, exist_ok=True)
    work = tempfile.mkdtemp(prefix="fasta-matrix-")
    for name in sys.argv[2:]:
        jobs = [(name, a, b, work) for a in SYMBOLS for b in SYMBOLS]
        with ThreadPoolExecutor(max_workers=8) as pool:
            res = list(pool.map(score, jobs))
        ww = res[SYMBOLS.index("W") * len(SYMBOLS) + SYMBOLS.index("W")]
        # the flank scores 16 * W:W once, plus the pair itself: the W:W entry is the flank-with-pair difference
        if ww % 17:
            sys.exit("%s: the W flank score %d is not a multiple of 17: the method does not apply" % (name, ww))
        wscore = ww // 17
        for i in range(len(SYMBOLS)):
            for j in range(i):
                if res[i * len(SYMBOLS) + j] != res[j * len(SYMBOLS) + i]:
                    sys.exit("%s: asymmetric entry %s/%s" % (name, SYMBOLS[i], SYMBOLS[j]))
        text = ["# " + name + " measured from ssearch36 36.3.8i (own inputs), residue pairs as ordered query:library", "   " + "  ".join(SYMBOLS)]
        for i, a in enumerate(SYMBOLS):
            row = [res[i * len(SYMBOLS) + j] - 16 * wscore for j in range(len(SYMBOLS))]
            text.append(a + " " + " ".join("%3d" % v for v in row))
        open(os.path.join(out, name + ".txt"), "w").write("\n".join(text) + "\n")
        print(name, "W:W =", wscore, file=sys.stderr)


if __name__ == "__main__":
    main()
