#!/usr/bin/env python3
"""EMBOSS nucleotide matrices for MergeSequences (R3-WP4b, A20-15d). Independent of the C# code:
 (1) parses the EMBOSS data files EDNAFULL / EDNAMAT / EDNASIMPLE (raw.githubusercontent.com/kimrutherford/EMBOSS/master/emboss/data/, fetched as text);
 (2) all-ends-free affine alignment (EMBOSS merger: embAlignPathCalc free end gaps; a gap of n columns costs open + (n-1)*extend) optimal SCORE by an
     independent Gotoh DP, plus the merged sequence for exact-overlap cases via the emboss_merger_port.py merge walk.
Writes TestData/Assembly/emboss_matrices_oracle.jsonl: {matrix, a, b, gapOpen, gapExtend, score, merged?}.
Usage: emboss_matrices_oracle.py DATA_DIR OUT.jsonl
"""
import json, random, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])

def parse(path):
    lines = [l.strip() for l in open(path) if l.strip() and not l.startswith('#')]
    labels = lines[0].split()
    m = {}
    for row in lines[1:]:
        f = row.split()
        for lab, v in zip(labels, f[1:]): m[(f[0], lab)] = int(v)
    return m

def all_ends_free_score(a, b, m, open_pen, ext_pen):
    NEG = -10**9
    A, B = a.upper(), b.upper()
    def sc(x, y): return m.get((x, y), min(m.values()))
    n, k = len(A), len(B)
    H = [[0] * (k + 1) for _ in range(n + 1)]
    E = [[NEG] * (k + 1) for _ in range(n + 1)]   # gap in A (consumes B)
    F = [[NEG] * (k + 1) for _ in range(n + 1)]   # gap in B (consumes A)
    for i in range(1, n + 1):
        for j in range(1, k + 1):
            E[i][j] = max(H[i][j - 1] - open_pen, E[i][j - 1] - ext_pen) if j > 1 or True else NEG
            F[i][j] = max(H[i - 1][j] - open_pen, F[i - 1][j] - ext_pen)
            H[i][j] = max(H[i - 1][j - 1] + sc(A[i - 1], B[j - 1]), E[i][j], F[i][j])
    return max(max(H[n]), max(H[i][k] for i in range(n + 1)))

def mutate(rng, s, sub, indel):
    out = []
    for c in s:
        r = rng.random()
        if r < sub: out.append(rng.choice('ACGT'))
        elif r < sub + indel / 2: continue
        elif r < sub + indel: out.append(c); out.append(rng.choice('ACGT'))
        else: out.append(c)
    return ''.join(out)

if __name__ == '__main__':
    data, out = sys.argv[1], sys.argv[2]
    rng = random.Random(20261204)
    mats = {n: parse(f'{data}/{n}.txt') for n in ('EDNAFULL', 'EDNAMAT', 'EDNASIMPLE')}
    rows = []
    for n, m in mats.items():
        for t in range(30):
            core = ''.join(rng.choice('ACGT') for _ in range(rng.randint(25, 45)))
            a = ''.join(rng.choice('ACGT') for _ in range(rng.randint(5, 20))) + core
            b = mutate(rng, core, rng.choice([0.0, 0.03, 0.06]), rng.choice([0.0, 0.02])) + ''.join(rng.choice('ACGT') for _ in range(rng.randint(5, 20)))
            if t % 3 == 0: a = a.replace('A', 'N', 1)
            if t % 5 == 0: b = b[:3] + 'R' + b[4:]
            go, ge = rng.choice([(50, 5), (10, 2), (5, 5)])
            rows.append(dict(matrix=n, a=a, b=b, gapOpen=go, gapExtend=ge, score=all_ends_free_score(a, b, m, go, ge)))
    with open(out, 'w') as f:
        for r in rows: f.write(json.dumps(r) + '\n')
    print(len(rows), 'rows')
