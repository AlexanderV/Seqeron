#!/usr/bin/env python3
"""ASSEMBLY-OLC-001 strand oracle: greedy shortest-common-superstring over reads + reverse complements.

Reference model: Blum et al. 1994 GREEDY (repeatedly merge the pair with maximum suffix-prefix overlap;
Langmead greedy_scs) applied to double-stranded reads (Myers 2005 bidirected string graph /
Kececioglu & Myers 1995: both orientations of every read are nodes, merging a pair merges the twin pair).
Independent of the C# implementation: works on whole strings, recomputes overlaps naively.
Exact overlaps only (identity 1.0).  Usage: python3 ASSEMBLY-OLC-001-strand.py [n_cases] [seed] > cases.json
Contigs are reported as min(contig, revcomp(contig)); the list is sorted.
"""
import json, random, sys

COMP = str.maketrans("ACGT", "TGCA")
def rc(s): return s.translate(COMP)[::-1]

def overlap(a, b, l):
    for k in range(min(len(a), len(b)), l - 1, -1):
        if a[-k:] == b[:k]: return k
    return 0

def greedy_double(reads, l):
    # 1. drop reads contained (either strand) in a longer read (equal length: lower index keeps it)
    keep = []
    for j, r in enumerate(reads):
        contained = False
        for i, h in enumerate(reads):
            if i == j: continue
            if (len(h) > len(r) or (len(h) == len(r) and i < j)) and len(r) >= l and (r in h or rc(r) in h):
                contained = True; break
        if not contained: keep.append(r)
    # 2. each path is a string; consider both orientations of every current string
    strings = list(keep)
    while True:
        best = None
        for i in range(len(strings)):
            for j in range(len(strings)):
                if i == j: continue
                for a in (strings[i], rc(strings[i])):
                    for b in (strings[j], rc(strings[j])):
                        k = overlap(a, b, l)
                        if k and (best is None or k > best[0]): best = (k, i, j, a, b)
        if best is None: break
        k, i, j, a, b = best
        merged = a + b[k:]
        strings = [s for t, s in enumerate(strings) if t not in (i, j)] + [merged]
    return sorted(min(s, rc(s)) for s in strings)

def make_case(rng):
    # repeat-free genome (no repeated 10-mer on either strand) so the greedy result is unique
    while True:
        g = "".join(rng.choice("ACGT") for _ in range(rng.randint(60, 140)))
        ks = [g[i:i+10] for i in range(len(g) - 9)]
        ks += [rc(k) for k in ks]
        if len(set(ks)) == len(ks): break
    reads = []
    pos = 0
    while pos < len(g):
        L = rng.randint(25, 40)
        r = g[pos:pos + L]
        reads.append(rc(r) if rng.random() < 0.5 else r)
        pos += rng.randint(L - 20, L - 12)   # next read overlaps the previous by 12..20
        if rng.random() < 0.15: pos += L        # occasionally leave a gap -> several contigs
    rng.shuffle(reads)
    return {"reads": reads, "minOverlap": 12, "genome": g}

if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 20261203)
    out = []
    for _ in range(n):
        c = make_case(rng)
        c["expected"] = greedy_double(c["reads"], c["minOverlap"])
        out.append(c)
    json.dump(out, sys.stdout)
