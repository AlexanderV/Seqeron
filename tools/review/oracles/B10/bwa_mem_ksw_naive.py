#!/usr/bin/env python3
"""Naive (unbanded, no Z-drop) transcription of the DP of BWA 0.7.17 ksw_extend2 / ksw_global2 / ksw_align2 used to derive the hand-checkable unit values of the BWA-MEM port tests (R19a-WP14).

ext(query, target, h0, a, b, o_del, e_del, o_ins, e_ins) -> (score, qle, tle, gscore, gtle): the seed-extension score (H(-1,-1) = h0 is the start, a cell is H = max(M, E, F), a cell that reaches 0 ends the path),
the best score over all cells, the query / target lengths at that cell, the best score that consumes the whole query and the target length of it.
glob(query, target, ...) -> the global alignment score; local(query, target, ...) -> the Smith-Waterman score. The scoring matrix: match a, mismatch -b, N -1."""
NEG = -10 ** 9


def s(x, y, a, b):
    if x > 3 or y > 3:
        return -1
    return a if x == y else -b


def ext(q, t, h0, a=1, b=4, o_del=6, e_del=1, o_ins=6, e_ins=1):
    n, m = len(q), len(t)
    H = [[NEG] * (n + 1) for _ in range(m + 1)]      # H[i][j]: i target bases, j query bases consumed
    E = [[NEG] * (n + 1) for _ in range(m + 1)]
    F = [[NEG] * (n + 1) for _ in range(m + 1)]
    H[0][0] = h0
    for i in range(1, m + 1):
        H[i][0] = max(0, h0 - (o_del + e_del * i))
    for j in range(1, n + 1):
        H[0][j] = max(0, h0 - (o_ins + e_ins * j))
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            M = H[i - 1][j - 1]
            M = M + s(q[j - 1], t[i - 1], a, b) if M > 0 else 0
            E[i][j] = max(H[i - 1][j] - o_del - e_del if H[i - 1][j] > 0 else 0, E[i - 1][j] - e_del if i > 1 else NEG, 0)
            F[i][j] = max(H[i][j - 1] - o_ins - e_ins if H[i][j - 1] > 0 else 0, F[i][j - 1] - e_ins if j > 1 else NEG, 0)
            H[i][j] = max(M, E[i][j], F[i][j])
    best, bi, bj = h0, -1, -1
    for i in range(m + 1):
        for j in range(n + 1):
            if (i, j) != (0, 0) and H[i][j] > best:
                best, bi, bj = H[i][j], i - 1, j - 1
    g, gi = -1, -1
    for i in range(m + 1):
        if H[i][n] > g:
            g, gi = H[i][n], i - 1
    return best, bj + 1, bi + 1, g, gi + 1


def glob(q, t, a=1, b=4, o_del=6, e_del=1, o_ins=6, e_ins=1):
    n, m = len(q), len(t)
    H = [[NEG] * (n + 1) for _ in range(m + 1)]
    E = [[NEG] * (n + 1) for _ in range(m + 1)]
    F = [[NEG] * (n + 1) for _ in range(m + 1)]
    H[0][0] = 0
    for i in range(1, m + 1):
        H[i][0] = -(o_del + e_del * i)
    for j in range(1, n + 1):
        H[0][j] = -(o_ins + e_ins * j)
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            M = H[i - 1][j - 1] + s(q[j - 1], t[i - 1], a, b)
            E[i][j] = max(H[i - 1][j] - o_del - e_del, E[i - 1][j] - e_del)
            F[i][j] = max(H[i][j - 1] - o_ins - e_ins, F[i][j - 1] - e_ins)
            H[i][j] = max(M, E[i][j], F[i][j])
    return H[m][n]


def local(q, t, a=1, b=4, o_del=6, e_del=1, o_ins=6, e_ins=1):
    n, m = len(q), len(t)
    H = [[0] * (n + 1) for _ in range(m + 1)]
    E = [[0] * (n + 1) for _ in range(m + 1)]
    F = [[0] * (n + 1) for _ in range(m + 1)]
    best = 0
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            E[i][j] = max(H[i - 1][j] - o_del - e_del, E[i - 1][j] - e_del, 0)
            F[i][j] = max(H[i][j - 1] - o_ins - e_ins, F[i][j - 1] - e_ins, 0)
            H[i][j] = max(H[i - 1][j - 1] + s(q[j - 1], t[i - 1], a, b), E[i][j], F[i][j], 0)
            best = max(best, H[i][j])
    return best


def enc(x):
    return [{'A': 0, 'C': 1, 'G': 2, 'T': 3}.get(c, 4) for c in x]


if __name__ == '__main__':
    cases = [
        ('exact', 'ACGTACGTAC', 'ACGTACGTAC', 20),
        ('mismatch', 'ACGTACGTACGTACGTACGT', 'ACGTACGAACGTACGTACGT', 20),
        ('deletion in query (target has 2 extra bases)', 'ACGTACGTACGTACGTACGT', 'ACGTACGTACTTGTACGTACGT', 20),
        ('insertion in query', 'ACGTACGTAAACGTACGTACGT', 'ACGTACGTACGTACGTACGT', 20),
        ('ragged end: query longer than target', 'ACGTACGTACGTACGT', 'ACGTACGTAC', 12),
        ('divergent tail', 'ACGTACGTACTTTTTTTTTT', 'ACGTACGTACGGGGGGGGGG', 12),
    ]
    for name, q, t, h0 in cases:
        print(name, ext(enc(q), enc(t), h0))
    print('global', glob(enc('ACGTACGTAC'), enc('ACGTTCGTAC')), glob(enc('ACGTACGTACGT'), enc('ACGTACGTTACGT')))
    print('local', local(enc('TTACGTACGTGG'), enc('CCACGTACGTCC')), local(enc('ACGTACGT'), enc('ACGTTTACGT')))
