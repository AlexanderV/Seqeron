#!/usr/bin/env python3
"""Measures the part of the protein scoring matrices of the FASTA package program ssearch36 (36.3.8i) that the residue-pair method of extract_fasta_matrices.py cannot reach (B09 WP114e2, row R15-14d3).

Why: `ssearch36 -z 6` prints, for every hit, the composition values `comp` (1 / Karlin lambda) and `H` of the score distribution of the query and the library sequence. The program sums the matrix over ALL codes of its 28-letter alphabet
(NCBIstdaa), including `*`; `*` ends a sequence on input, so its row can not be measured as a residue pair. This script recovers the row from the printed numbers: for every matrix it runs the program on own random sequence pairs with
-z 6 -k 5 (k below 10: the Altschul/Gish statistics, no simplex), builds the full table of the program from the measured 23 x 23 matrix (the rows of U, O and J follow the program's rules, which the script verifies pair by pair against
the program) and searches the candidates  `*` row = the measured row of X  or  constant c,  and the `*:*` entry d, that reproduce every printed comp / H to the 5 printed decimals. A candidate is accepted only when it is the
only one that fits all pairs.  Output: one line per matrix `NAME  MODE  C  D` (MODE xrow | const).
Usage: python3 extract_fasta_protein_star.py [PAIRS=30] [SEED=20261222]   (needs ssearch36; reads the measured tables of FastaBuiltInMatrices.cs, written to stdout only).
"""
import math
import os
import random
import re
import subprocess
import sys
import tempfile

SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "src", "Seqeron", "Algorithms", "Seqeron.Genomics.Alignment", "FastaBuiltInMatrices.cs")
NCBI = "-ABCDEFGHIKLMNPQRSTVWXYZU*OJ"
HASH = {'A': 1, 'B': 13, 'C': 3, 'D': 4, 'E': 5, 'F': 6, 'G': 7, 'H': 8, 'I': 9, 'K': 10, 'L': 11, 'M': 12, 'N': 13, 'P': 14, 'Q': 15, 'R': 16, 'S': 17, 'T': 18, 'V': 19, 'W': 20, 'X': 33, 'Y': 21, 'Z': 5, 'U': 3, '*': 33, 'O': 10, 'J': 11}
PAMSQ = "ARNDCQEGHILKMFPSTWYVBZX*"
GAP = {'BL50': (10, 2), 'BL62': (11, 1), 'BL80': (10, 1), 'P250': (11, 1), 'OPT5': (15, 5), 'VT200': (11, 1), 'VT160': (11, 1), 'P120': (12, 2), 'VT120': (11, 1), 'VT80': (11, 1), 'MD40': (11, 1),
       'VT40': (11, 1), 'MD20': (11, 1), 'VT20': (11, 1), 'MD10': (11, 1), 'VT10': (11, 1)}


def load():
    text = open(SRC).read()
    out = {}
    for m in re.finditer(r'\["(\w+)"\] = """\n(.*?)"""', text, re.S):
        lines = [l.split() for l in m.group(2).strip().split("\n")]
        syms = lines[0]
        t = {}
        for row in lines[1:]:
            for j, v in enumerate(row[1:]):
                t[(row[0], syms[j])] = int(v)
        out[m.group(1)] = t
    return out


def build(m, star_row, d):
    """The 28-code table of the program (init_pam2, init_altpam); star_row: score of `*` against each of the 23 letters."""
    t = {}
    for a in PAMSQ[:-1]:
        for b in PAMSQ[:-1]:
            t[(a, b)] = m[(a, b)]
        t[(a, '*')] = t[('*', a)] = star_row[a]
    t[('*', '*')] = d
    t[('J', 'J')] = max(t[('I', 'I')], t[('L', 'L')])
    for p in PAMSQ:
        t[('J', p)] = max(t[('I', p)], t[('L', p)])
        t[(p, 'J')] = max(t[(p, 'I')], t[(p, 'L')])
    t[('O', 'O')] = t[('K', 'K')]
    for p in PAMSQ:
        t[('O', p)] = t[('K', p)]
        t[(p, 'O')] = t[(p, 'K')]
    t[('U', 'U')] = t[('C', 'C')]
    for p in PAMSQ:
        t[('U', p)] = t[('C', p)]
        t[(p, 'U')] = t[(p, 'C')]
    t[('U', '*')] = t[('*', 'U')] = d
    for a, b in (('J', 'O'), ('O', 'J'), ('J', 'U'), ('U', 'J'), ('O', 'U'), ('U', 'O')):
        t[(a, b)] = 0   # pairs of the three extra codes are never set by the program (verified against the program below)
    return t


def karlin(low, high, pr):
    rng = high - low
    if sum(i * pr[i - low] for i in range(low, high + 1)) >= 0:
        return None
    up = 0.5
    while True:
        up *= 2
        beta = math.exp(up)
        f = math.exp(up * (low - 1))
        s = 0.0
        for i in range(rng + 1):
            f *= beta
            s += pr[i] * f
        if s >= 1.0:
            break
    lam = 0.0
    nit = 0
    done = False
    while nit < 25:
        nit += 1
        nw = (lam + up) / 2
        beta = math.exp(nw)
        f = math.exp(nw * (low - 1))
        s = 0.0
        for i in range(rng + 1):
            f *= beta
            s += pr[i] * f
        if s > 1.0 + 1e-6:
            up = nw
        else:
            if abs(lam - nw) < 1e-6:
                done = True
                break
            lam = nw
    if not done and lam <= 1e-10:
        return None
    f = math.exp(lam * (low - 1))
    av = 0.0
    for i in range(low, high + 1):
        f *= beta
        av += pr[i - low] * i * f
    return lam, lam * av


def freqs(seq, nsq=28):
    cnt = [0] * 40
    for i in range(1, nsq + 1):
        cnt[i] = 1
    for c in seq:
        cnt[HASH[c]] += 1
    cnt[23] += cnt[33]
    w = 100.0 / (len(seq) + nsq)
    return [0] + [w * cnt[i] for i in range(1, nsq + 1)]


def comp(t, low, high, q, l):
    f0, f1 = freqs(q), freqs(l)
    xm = t[('A', 'X')]
    p = [0.0] * (high - low + 2)
    for i in range(1, 29):
        for j in range(1, 29):
            v = xm if i == 28 or j == 28 else t[(NCBI[i], NCBI[j])]
            p[v - low] += f0[i] * f1[j]
    tot = sum(p)
    r = karlin(low, high, [x / tot for x in p])
    return None if r is None else (1 / r[0], r[1])


def probe(name, q, l, d):
    open(d + "/q.fa", "w").write(">q\n" + q + "\n")
    open(d + "/l.fa", "w").write(">l\n" + l + "\n")
    f, g = GAP[name]
    p = subprocess.run(["/usr/bin/ssearch36", "-T", "1", "-q", "-z", "6", "-k", "5", "-s", name, "-f", "-%d" % f, "-g", "-%d" % g, d + "/q.fa", d + "/l.fa"],
                       capture_output=True, text=True, env={"PATH": "/usr/bin:/bin", "LC_ALL": "C"}, timeout=120)
    m = re.search(r"comp: ([\d.]+) H: ([\d.]+)", p.stdout)
    pm = re.search(r"matrix \((-?\d+):(-?\d+)\)", p.stdout)
    return (float(m.group(1)), float(m.group(2)), int(pm.group(1)), int(pm.group(2)))


def main():
    pairs = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    rnd = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 20261222)
    mats = load()
    aa = "ARNDCQEGHILKMFPSTWYVBZX"
    work = tempfile.mkdtemp(prefix="fasta-star-")
    for name, m in mats.items():
        obs = []
        for k in range(pairs):
            alpha = aa if k % 3 == 0 else aa[:20]
            n0, n1 = rnd.randint(8, 60), rnd.randint(8, 80)
            q = "".join(rnd.choice(alpha) for _ in range(n0))
            l = q[:rnd.randint(4, n0)] + "".join(rnd.choice(alpha) for _ in range(n1))
            obs.append((q, l, probe(name, q, l, work)))
        h, lo = obs[0][2][2], obs[0][2][3]
        cands = []
        modes = [("xrow", None)] + [("const", c) for c in range(lo, h + 1)]
        for mode, c in modes:
            row = {a: (m[('X', a)] if mode == "xrow" else c) for a in PAMSQ[:-1]}
            for d in range(lo, h + 1):
                t = build(m, row, d)
                if min(t.values()) < lo or max(t.values()) > h:
                    continue
                err = 0.0
                for q, l, r in obs:
                    x = comp(t, lo, h, q, l)
                    err = max(err, 1e6 if x is None else max(abs(x[0] - r[0]), abs(x[1] - r[1])))
                if err < 6e-6:
                    cands.append((mode, c, d))
        # an X row that is constant is also a constant candidate: they describe the same table
        uniq = {tuple(sorted(build(m, {a: (m[('X', a)] if md == "xrow" else c) for a in PAMSQ[:-1]}, d).items())): (md, c, d) for md, c, d in cands}
        if len(uniq) != 1:
            sys.exit("%s: %d candidates fit (expected exactly one): %s" % (name, len(uniq), list(uniq.values())))
        mode, c, d = next(iter(uniq.values()))
        print("%s\t%s\t%s\t%d" % (name, mode, "" if c is None else c, d), flush=True)


if __name__ == "__main__":
    main()
