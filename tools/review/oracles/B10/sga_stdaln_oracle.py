#!/usr/bin/env python3
"""R10 F-SGA-variants oracle: SGA's aln_stdaln(seq1, seq2, &aln_param_blast, ALN_TYPE_GLOBAL, 1) (jts/sga master src/Thirdparty/stdaln.c, Heng Li, MIT: aln_stdaln_aux,
aln_global_core, aln_path2cigar32; read as text, never compiled) as an independent transcription: a full-matrix formulation of the banded DP (three score matrices M/I/D over
(i, j) and a band mask instead of stdaln's rolling rows and shifted row pointers).  Parameters of aln_param_blast: gap_open 5, gap_ext 2, gap_end 2, matrix aln_sm_blast
(match 1, mismatch -3, any pair with N -2), row 5, band_width 50; aln_nt4_table folds A/G/C/T (either case) to 0..3 and everything else to 4.
Band: b1 = len1-len2+b and b2 = b when len1 > len2, else b1 = b and b2 = len2-len1+b (b = 50), both capped at len1 / len2; cell (i, j) lies in the band iff
i >= 0 when j <= b2 else j-b2+1 <= i, and i <= j+b1-1 (row 0: i <= b1-1).  Cells outside the band are 'infinity' (MINOR_INF = -1073741823).
gap_end equals gap_ext in aln_param_blast, so the set_end_I/D variants of the macros equal set_I/D numerically (same comparison, same penalty).
Tie-breaks as the macros: set_M prefers M, then I (strictly greater than D), else D; set_I/set_D open a gap only if M - gap_open > I (resp. D) strictly; the end cell prefers M, then
I only if strictly greater, then D only if strictly greater.  Output per case: score, CIGAR ("MID"[ctype] runs), columns, differences (mismatch + gap columns = blanks of outm),
total gap length, maxGapLength (running cumulative, = total), aligned strings.
Usage: python3 -I sga_stdaln_oracle.py SEED N OUT.jsonl
"""
import json, random, sys

INF = -1073741823
GO, GE = 5, 2
BAND = 50
MAT = [[1, -3, -3, -3, -2], [-3, 1, -3, -3, -2], [-3, -3, 1, -3, -2], [-3, -3, -3, 1, -2], [-2, -2, -2, -2, -2]]
NT4 = {'A': 0, 'a': 0, 'G': 1, 'g': 1, 'C': 2, 'c': 2, 'T': 3, 't': 3}
FM, FI, FD = 0, 1, 2


def nt4(c): return NT4.get(c, 4)


def stdaln(s1, s2):
    n, m = len(s1), len(s2)
    a = [0] + [nt4(c) for c in s1]
    b = [0] + [nt4(c) for c in s2]
    if n > m:
        b1, b2 = n - m + BAND, BAND
    else:
        b1, b2 = BAND, m - n + BAND
    b1, b2 = min(b1, n), min(b2, m)

    def inband(i, j):
        if i < 0 or i > n or j < 0 or j > m: return False
        if j == 0: return i <= b1 - 1
        lo = 0 if j <= b2 else j - b2 + 1
        return lo <= i <= min(n, j + b1 - 1)

    M = [[INF] * (n + 1) for _ in range(m + 1)]
    I = [[INF] * (n + 1) for _ in range(m + 1)]
    D = [[INF] * (n + 1) for _ in range(m + 1)]
    Mt = [[0] * (n + 1) for _ in range(m + 1)]
    It = [[0] * (n + 1) for _ in range(m + 1)]
    Dt = [[0] * (n + 1) for _ in range(m + 1)]
    M[0][0] = 0
    for j in range(m + 1):
        for i in range(n + 1):
            if (i, j) == (0, 0) or not inband(i, j): continue
            # M from (i-1, j-1)
            if i >= 1 and j >= 1 and inband(i - 1, j - 1):
                pm, pi, pd = M[j - 1][i - 1], I[j - 1][i - 1], D[j - 1][i - 1]
                sc = MAT[b[j]][a[i]]
                if pm >= pi:
                    if pm >= pd: M[j][i], Mt[j][i] = pm + sc, FM
                    else: M[j][i], Mt[j][i] = pd + sc, FD
                else:
                    if pi > pd: M[j][i], Mt[j][i] = pi + sc, FI
                    else: M[j][i], Mt[j][i] = pd + sc, FD
            # I from (i, j-1): gap in seq1 (consumes seq2)
            if j >= 1 and inband(i, j - 1):
                if M[j - 1][i] - GO > I[j - 1][i]: I[j][i], It[j][i] = M[j - 1][i] - GO - GE, FM
                else: I[j][i], It[j][i] = I[j - 1][i] - GE, FI
            # D from (i-1, j): gap in seq2 (consumes seq1)
            if i >= 1 and inband(i - 1, j):
                if M[j][i - 1] - GO > D[j][i - 1]: D[j][i], Dt[j][i] = M[j][i - 1] - GO - GE, FM
                else: D[j][i], Dt[j][i] = D[j][i - 1] - GE, FD
    i, j = n, m
    mx, typ, ctype = M[j][i], Mt[j][i], FM
    if I[j][i] > mx: mx, typ, ctype = I[j][i], It[j][i], FI
    if D[j][i] > mx: mx, typ, ctype = D[j][i], Dt[j][i], FD
    path = [(ctype, i, j)]
    while True:
        if ctype == FM: i, j = i - 1, j - 1
        elif ctype == FI: j -= 1
        else: i -= 1
        ctype = typ
        typ = (Mt, It, Dt)[ctype][j][i]
        path.append((ctype, i, j))
        if i == 0 and j == 0: break
    path = path[:-1]
    o1, o2, diff = [], [], 0
    for ct, pi, pj in reversed(path):
        if ct == FM:
            o1.append(s1[pi - 1]); o2.append(s2[pj - 1])
            if not (a[pi] == b[pj] and a[pi] != 5): diff += 1
        elif ct == FI: o1.append('-'); o2.append(s2[pj - 1]); diff += 1
        else: o1.append(s1[pi - 1]); o2.append('-'); diff += 1
    ops = []
    for ct, _, _ in reversed(path):
        if ops and ops[-1][0] == ct: ops[-1][1] += 1
        else: ops.append([ct, 1])
    gap = sum(r for ct, r in ops if ct != FM)
    return dict(score=mx, cigar=''.join('%d%s' % (r, 'MID'[ct]) for ct, r in ops), columns=len(path), diff=diff, gap=gap, maxgap=gap, a1=''.join(o1), a2=''.join(o2))


def mutate(rng, s, k):
    s = list(s)
    for _ in range(k):
        t = rng.random()
        if not s: break
        p = rng.randrange(len(s))
        if t < 0.5: s[p] = rng.choice([c for c in 'ACGT' if c != s[p]])
        elif t < 0.75: del s[p]
        else: s.insert(p, rng.choice('ACGT'))
    return ''.join(s)


def gen(rng):
    kind = rng.random()
    L = rng.choice([1, 2, 3, 5, 8, 15, 30, 60, 90, 120, 200])
    s = ''.join(rng.choice('ACGT') for _ in range(L))
    if kind < 0.25: t = ''.join(rng.choice('ACGT') for _ in range(max(1, rng.choice([L, L // 2 + 1, L + 7, L * 2]))))
    elif kind < 0.7: t = mutate(rng, s, rng.randint(0, 6)) or 'A'
    elif kind < 0.8:
        t = s[:len(s) // 3] + ''.join(rng.choice('ACGT') for _ in range(rng.randint(1, 80))) + s[len(s) // 3:]   # long insertion (beyond the band)
    elif kind < 0.9: t = s[:len(s) // 3] + s[len(s) // 3 + rng.randint(1, 70):] or 'C'
    else:
        s = ''.join(rng.choice('ACGTN') for _ in range(L)); t = mutate(rng, s.replace('N', 'A'), 2) or 'A'
        if rng.random() < 0.5: t = t.lower()
    return s, t


if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1]))
    fixed = [('ACGT', 'ACGT'), ('A', 'A'), ('A', 'C'), ('A', 'ACGT'), ('ACGT', 'A'), ('ACGTACGT', 'ACGACGT'), ('ACGTNACGT', 'ACGTNACGT'), ('AAAAACCCCC', 'AAAAACCCCC'[::-1]),
             ('ACGTACGTACGT', 'ACGTACCGTACGT'), ('GATTACA', 'GCATGCU')]
    with open(sys.argv[3], 'w') as f:
        cases = fixed + [gen(rng) for _ in range(int(sys.argv[2]))]
        for s, t in cases:
            r = stdaln(s, t); r.update(s1=s, s2=t)
            f.write(json.dumps(r) + '\n')
