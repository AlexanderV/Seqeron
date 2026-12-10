#!/usr/bin/env python3
"""S2.15 gate row G2.7 (PROGRESS-S2.md, "S2.15 pre-registered gate rows"): the query set and the comparison of the three answer files.

  g2_queries.py gen <text file> <seed> <out.tsv>
      the 1,500 queries, lengths 1 .. 1,000, drawn with SplitMix64 from the seed (the gate uses 20261210). Lengths are log-uniform, L = 1 + floor(1000^u), u in [0, 1); the first query of every class has L = 1 and the second L = 1,000.
      Classes, in this order: cut (600: a substring at a uniform position), end (150: a substring that ends within the last 1,000 symbols of the text), start (100: a substring that starts within the first 1,000 symbols),
      subst (450: a substring with one symbol replaced by another letter of ACGT), random (200: a uniform string over ACGT). Whether a query is a hit or a miss is decided by the oracles, not by the class.
      One line per query: <index> TAB <class> TAB <pattern>.
  g2_queries.py compare <queries.tsv> <engine answers> <oracle A answers> <oracle B answers> <report out>
      the engine's file has <index> TAB <count> TAB <hash> TAB <count32> TAB <findall check> (QueryGate); the oracles' files <index> TAB <count> TAB <hash> (g2_oracle). Reports the number of queries, hits, misses, the sum of the counts,
      the mismatches between engine and A, engine and B, A and B, the first mismatch, and the check of the engine's own two paths. Exit code 0 = no mismatch at all.
  The hash is the sum of mix64(position) modulo 2^64 over all occurrences (mix64: the SplitMix64 finalizer of position + 0x9E3779B97F4A7C15)."""
import hashlib, mmap, sys
M = (1 << 64) - 1


class SplitMix:
    def __init__(self, seed):
        self.s = seed & M

    def next(self):
        self.s = (self.s + 0x9E3779B97F4A7C15) & M
        z = self.s
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M
        return z ^ (z >> 31)

    def unit(self):
        return (self.next() >> 11) / float(1 << 53)

    def below(self, n):
        return self.next() % n


def gen(text_path, seed, out):
    f = open(text_path, 'rb')
    t = mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ)
    n = len(t)
    r = SplitMix(seed)
    classes = [('cut', 600), ('end', 150), ('start', 100), ('subst', 450), ('random', 200)]
    rows = []
    for name, count in classes:
        for k in range(count):
            L = 1 if k == 0 else 1000 if k == 1 else min(1000, 1 + int(1000 ** r.unit()))
            L = min(L, n)
            if name == 'cut':
                pos = r.below(n - L + 1); p = t[pos:pos + L].decode('ascii')
            elif name == 'end':
                pos = max(0, n - L - r.below(1000)); p = t[pos:pos + L].decode('ascii')
            elif name == 'start':
                pos = min(r.below(1000), n - L); p = t[pos:pos + L].decode('ascii')
            elif name == 'subst':
                pos = r.below(n - L + 1); p = list(t[pos:pos + L].decode('ascii')); i = r.below(L)
                others = [c for c in 'ACGT' if c != p[i]]; p[i] = others[r.below(len(others))]; p = ''.join(p)
            else:
                p = ''.join('ACGT'[r.below(4)] for _ in range(L))
            rows.append((name, p))
    with open(out, 'w') as o:
        for i, (name, p) in enumerate(rows):
            o.write('%d\t%s\t%s\n' % (i, name, p))
    print('queries', len(rows), 'seed', seed, 'sha256', hashlib.sha256(open(out, 'rb').read()).hexdigest())


def read(path, fields):
    d = {}
    for line in open(path):
        x = line.rstrip('\n').split('\t')
        d[int(x[0])] = x[1:fields]
    return d


def compare(q, e, a, b, out):
    qs = {int(l.split('\t')[0]): l.rstrip('\n').split('\t') for l in open(q)}
    E, A, B = read(e, 5), read(a, 3), read(b, 3)
    lines = []
    bad = {'engine_vs_A': [], 'engine_vs_B': [], 'A_vs_B': [], 'engine_paths': []}
    hits = misses = total = 0
    lengths = []
    for i in sorted(qs):
        L = len(qs[i][2]); lengths.append(L)
        if i not in E or i not in A or i not in B:
            for k in bad: bad[k].append((i, 'missing answer'))
            continue
        ec, eh = int(E[i][0]), E[i][1]; ac, ah = int(A[i][0]), A[i][1]; bc, bh = int(B[i][0]), B[i][1]
        if ac > 0: hits += 1
        else: misses += 1
        total += ac
        if (ec, eh) != (ac, ah): bad['engine_vs_A'].append((i, qs[i][1], L, 'engine %d %s oracleA %d %s' % (ec, eh, ac, ah)))
        if (ec, eh) != (bc, bh): bad['engine_vs_B'].append((i, qs[i][1], L, 'engine %d %s oracleB %d %s' % (ec, eh, bc, bh)))
        if (ac, ah) != (bc, bh): bad['A_vs_B'].append((i, qs[i][1], L, 'oracleA %d %s oracleB %d %s' % (ac, ah, bc, bh)))
        if int(E[i][2]) != ec or E[i][3] == '0': bad['engine_paths'].append((i, qs[i][1], L, 'count32 %s findall check %s' % (E[i][2], E[i][3])))
    lines.append('queries %d (lengths %d .. %d), hits %d, misses %d, sum of the counts %d' % (len(qs), min(lengths), max(lengths), hits, misses, total))
    ok = True
    for k, v in bad.items():
        lines.append('%s mismatches %d%s' % (k, len(v), '' if not v else '  first: ' + str(v[0])))
        if v: ok = False
    lines.append('RESULT %s' % ('NO MISMATCH' if ok else 'MISMATCH'))
    open(out, 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    return 0 if ok else 1


if __name__ == '__main__':
    if sys.argv[1] == 'gen':
        gen(sys.argv[2], int(sys.argv[3]), sys.argv[4])
    elif sys.argv[1] == 'compare':
        sys.exit(compare(*sys.argv[2:7]))
    else:
        raise SystemExit(__doc__)
