"""String decomposition of a sequence into monomers of both strands, written from the problem statement in
Dvorkina, Bzikadze & Pevzner 2020 (doi:10.1093/bioinformatics/btaa454); match +1, mismatch/insertion/deletion -1.
No code of the GPL-2.0 StringDecomposer tool is used.

Full score matrix with an explicit traceback (the C# code keeps one row and propagates block starts instead).

Comparison with the tool's published output (three files of stringdecomposer/test_data in its repository):
  python3 monomer_decomposition.py read.fa DXZ1_star_monomers.fa final_decomposition_fc89af8.tsv
"""
import sys

import edlib
import numpy as np
from numba import njit

RC = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(RC)[::-1]


def read_fasta(path):
    out = []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            out.append([line[1:].split()[0], ""])
        elif line:
            out[-1][1] += line.upper()
    return [tuple(r) for r in out]


def aai(a, b):
    """Percent identical columns of the minimum-edit-distance global alignment."""
    path = edlib.align(a, b, mode="NW", task="path")["cigar"]
    same = total = 0
    number = ""
    for ch in path:
        if ch.isdigit():
            number += ch
        else:
            total += int(number)
            same += int(number) if ch == "=" else 0
            number = ""
    return 100.0 * same / total


@njit(cache=False)
def _fill(seq, mono, off):
    n, k = len(seq), len(off) - 1
    # H[i, off[j] + c]: first i bases aligned, last block = first c bases of monomer j
    H = np.empty((n + 1, off[-1]), np.int32)
    best = np.zeros(n + 1, np.int32)
    who = np.zeros(n + 1, np.int32)
    for j in range(k):
        for c in range(off[j + 1] - off[j]):
            H[0, off[j] + c] = -c
    for i in range(1, n + 1):
        b = -(10 ** 9)
        for j in range(k):
            o, m = off[j], off[j + 1] - off[j] - 1
            H[i, o] = H[i - 1, o] - 1
            for c in range(1, m + 1):
                s = 1 if mono[o + c] == seq[i - 1] and seq[i - 1] != 78 else -1
                H[i, o + c] = max(H[i - 1, o + c - 1] + s, H[i - 1, o + c] - 1, H[i, o + c - 1] - 1)
            if H[i, o + m] > b:
                b, who[i] = H[i, o + m], j
        best[i] = b
        for j in range(k):
            for c in range(off[j + 1] - off[j]):
                H[i, off[j] + c] = max(H[i, off[j] + c], b - c)
    blocks = []
    end = n
    while end > 0:
        j = who[end]
        o, i, c = off[j], end, off[j + 1] - off[j] - 1
        first = True
        while True:
            # a block may open here (score best[i] - c), except where it closes
            if not first and H[i, o + c] == best[i] - c and (i == 0 or not _inside(H, seq, mono, o, i, c)):
                break
            first = False
            if i > 0 and c > 0 and H[i, o + c] == H[i - 1, o + c - 1] + (1 if mono[o + c] == seq[i - 1] and seq[i - 1] != 78 else -1):
                i, c = i - 1, c - 1
            elif i > 0 and H[i, o + c] == H[i - 1, o + c] - 1:
                i -= 1
            else:
                c -= 1
        blocks.append((j, i, end))
        end = i
    return blocks


@njit(cache=False)
def _inside(H, seq, mono, o, i, c):
    """True when the cell is reached at the same score without opening a new block."""
    if c > 0 and H[i, o + c] == H[i - 1, o + c - 1] + (1 if mono[o + c] == seq[i - 1] and seq[i - 1] != 78 else -1):
        return True
    return H[i, o + c] == H[i - 1, o + c] - 1


def decompose(seq, monomers):
    """[(name, "'" appended for the reverse strand; start; inclusive end)] for [(name, sequence)]."""
    strands = [(n, s) for n, s in monomers] + [(n + "'", rc(s)) for n, s in monomers]
    off = np.cumsum([0] + [len(s) + 1 for _, s in strands]).astype(np.int64)
    mono = np.frombuffer("".join("-" + s for _, s in strands).encode(), np.uint8)
    blocks = _fill(np.frombuffer(seq.encode(), np.uint8), mono, off)
    return [(strands[j][0], int(a), int(b) - 1) for j, a, b in reversed(blocks)]


if __name__ == "__main__":
    read = read_fasta(sys.argv[1])[0][1]
    ref = read_fasta(sys.argv[2])
    seqs = dict(ref)
    want = [l.split("\t") for l in open(sys.argv[3]).read().splitlines()]
    got = decompose(read, ref)
    same = {(r[1], int(r[2]), int(r[3])) for r in want} & set(got)
    print(f"{len(got)} blocks, tool {len(want)}, identical name and coordinates {len(same)}")
    for g in got:
        if g not in same:
            print("  only here", g)
    for r in want:
        if (r[1], int(r[2]), int(r[3])) not in same:
            print("  only tool", r[1:5])
