#!/usr/bin/env python3
"""Independent oracle for GenomeAssemblyAnalyzer.CompareAssembliesMinHash (Mash bottom-s sketch of two assemblies).
Uses the pip package mmh3 (MurmurHash3_x64_128, same code as Mash hash.cpp) and re-implements canonical k-mers, the bottom-s
sketch and Mash's CommandDistance merge (compareSketches) + distance formula independently of the C# code.
Output: JSON lines {name, a:[[id,seq]], b:[[id,seq]], k, s, seed, len1, len2, n1, n2, shared, denom, jaccard, distance,
vectors:[[text, seed, h1, h2]]}.   Usage: minhash_assembly_oracle.py > minhash_assembly_oracle.jsonl
"""
import json
import math
import random

import mmh3

COMP = str.maketrans('ACGT', 'TGCA')


def canon(w):
    r = w.translate(COMP)[::-1]
    return w if w <= r else r


def sketch(records, k, s, seed):
    kmers, length = set(), 0
    for _, seq in records:
        seq = seq.upper()
        if len(seq) < k:
            continue
        length += len(seq)
        for i in range(len(seq) - k + 1):
            w = seq[i:i + k]
            if set(w) <= set('ACGT'):
                kmers.add(canon(w))
    use64 = 4 ** k > 2 ** 32
    hs = set()
    for w in kmers:
        h = mmh3.hash128(w, seed, x64arch=True, signed=False) & (2 ** 64 - 1)  # h1 = low word
        hs.add(h if use64 else h & 0xFFFFFFFF)
    return sorted(hs)[:s], length


def compare(a, b, s, k):
    sz = min(s, s)
    i = j = common = denom = 0
    while denom < sz and i < len(a) and j < len(b):
        if a[i] < b[j]:
            i += 1
        elif b[j] < a[i]:
            j += 1
        else:
            i += 1
            j += 1
            common += 1
        denom += 1
    if denom < sz:
        denom += (len(a) - i) + (len(b) - j)
        denom = min(denom, sz)
    jac = common / denom if denom else 0.0
    if common == denom:
        d = 0.0
    elif common == 0:
        d = 1.0
    else:
        d = min(1.0, -math.log(2 * jac / (1 + jac)) / k)
    return common, denom, jac, d


def rnd(r, n, alphabet='ACGT'):
    return ''.join(r.choice(alphabet) for _ in range(n))


def mut(r, s, p):
    return ''.join(r.choice('ACGT') if r.random() < p else c for c in s)


def main():
    r = random.Random(20260915)
    vec = [[t, sd] + [(lambda h: [h & (2 ** 64 - 1), h >> 64])(mmh3.hash128(t, sd, x64arch=True, signed=False))][0]
           for t, sd in [('', 0), ('', 42), ('a', 42), ('ACGT', 42), ('hello', 0), ('The quick brown fox jumps over the lazy dog', 42),
                         ('ACGTACGTACGTACGTACGTA', 42), ('TTTTTTTTTTTTTTTTTTTTT', 42)]]
    cfgs = [(21, 1000, 42), (21, 100, 42), (16, 200, 42), (17, 500, 42), (11, 50, 42), (31, 1000, 42), (21, 1000, 7), (8, 30, 42)]
    for n, (k, s, seed) in enumerate(cfgs):
        for rep in range(3):
            g1 = [['c1', rnd(r, 6000 + 500 * rep)], ['c2', rnd(r, 1500)], ['c3', rnd(r, k - 1)]]
            p = [0.0, 0.01, 0.05][rep]
            g2 = [['d1', mut(r, g1[0][1], p)], ['d2', mut(r, g1[1][1], p) + 'N' * 5 + rnd(r, 300)]]
            if rep == 2:
                g2[0][1] = g2[0][1][::-1].translate(COMP)  # reverse strand: canonical k-mers unaffected
            a, la = sketch(g1, k, s, seed)
            b, lb = sketch(g2, k, s, seed)
            common, denom, jac, d = compare(a, b, s, k)
            print(json.dumps(dict(name='mh%d_%d' % (n, rep), a=g1, b=g2, k=k, s=s, seed=seed, len1=la, len2=lb, n1=len(a), n2=len(b),
                                  shared=common, denom=denom, jaccard=jac, distance=d, vectors=vec if n == 0 and rep == 0 else [])))


if __name__ == '__main__':
    main()
