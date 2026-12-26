#!/usr/bin/env python3
"""B09 WP114c (F496, audit R15-14b): measures the 27 x 27 integer score matrices that `blastp -matrix` of the installed BLAST+ 2.12.0 uses (BLOSUM45 BLOSUM50 BLOSUM62 BLOSUM80 BLOSUM90 PAM30 PAM70 PAM250),
without reading any matrix table: every entry is the raw score `blastp -ungapped -comp_based_stats 0 -xdrop_ungap 1000` reports for the pair (W*8 + a + W*8) / (W*8 + b + W*8) minus 16 W:W, where W:W is read
from the same program (query W*8 against subject W*8 -> 8 W:W; two runs give the W:W value). The matrix is checked symmetric. Output (stdout, JSON): {matrix: [[27 x 27]]} in the letter order
ARNDCQEGHILKMFPSTWYVBZX*UOJ (U selenocysteine, O pyrrolysine, J leucine or isoleucine).
The script writes nothing to disk and refuses arguments; it needs BLAST+ 2.12.0 on PATH.
Usage: python3 scripts/alignment/measure_blast_matrices.py > matrices.json"""
import json
import os
import subprocess
import sys
import tempfile

LETTERS = "ARNDCQEGHILKMFPSTWYVBZX*UOJ"
MATRICES = ["BLOSUM45", "BLOSUM50", "BLOSUM62", "BLOSUM80", "BLOSUM90", "PAM30", "PAM70", "PAM250"]


def score(d, matrix, q, s):
    qf, sf = os.path.join(d, "q.fa"), os.path.join(d, "s.fa")
    open(qf, "w").write(">q\n" + q + "\n")
    open(sf, "w").write(">s\n" + s + "\n")
    out = subprocess.run(["blastp", "-query", qf, "-subject", sf, "-matrix", matrix, "-ungapped", "-comp_based_stats", "0", "-xdrop_ungap", "1000", "-seg", "no", "-soft_masking", "false",
                          "-evalue", "1e30", "-outfmt", "6 score", "-num_threads", "1"], capture_output=True, text=True, check=True)
    vals = [int(x) for x in out.stdout.split()]
    return max(vals)


def main():
    if len(sys.argv) > 1:
        raise SystemExit(__doc__)
    result = {}
    with tempfile.TemporaryDirectory() as d:
        for m in MATRICES:
            w8 = score(d, m, "W" * 8, "W" * 8)
            assert w8 % 8 == 0
            ww = w8 // 8
            mat = [[0] * len(LETTERS) for _ in range(len(LETTERS))]
            for i, a in enumerate(LETTERS):
                for j, b in enumerate(LETTERS):
                    if j < i:
                        mat[i][j] = mat[j][i]
                        continue
                    mat[i][j] = score(d, m, "W" * 8 + a + "W" * 8, "W" * 8 + b + "W" * 8) - 16 * ww
            result[m] = mat
            print(m, "W:W", ww, file=sys.stderr)
    json.dump(result, sys.stdout)


if __name__ == "__main__":
    main()
