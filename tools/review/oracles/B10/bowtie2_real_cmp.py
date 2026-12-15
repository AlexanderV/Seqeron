#!/usr/bin/env python3
"""Compare real Bowtie 2 SAM (no header) with the C# placement TSV (name,pos,cigar,AS,XS,MAPQ,flag16)."""
import sys, re
def bt(fn):
    d = {}
    for l in open(fn):
        f = l.rstrip('\n').split('\t')
        if f[1] == '4': d[f[0]] = None; continue
        AS = int(re.search(r'AS:i:(-?\d+)', l).group(1)); m = re.search(r'XS:i:(-?\d+)', l)
        d[f[0]] = (int(f[3]), f[5], AS, int(m.group(1)) if m else None, int(f[4]), int(f[1]) & 16)
    return d
def cs(fn):
    d = {}
    for l in open(fn):
        f = l.rstrip('\n').split('\t')
        d[f[0]] = None if f[1] == 'unaligned' else (int(f[1]), f[2], int(f[3]), None if f[4] == '-' else int(f[4]), int(f[5]), int(f[6]))
    return d
if __name__ == '__main__':
    b = bt(sys.argv[1]); c = cs(sys.argv[2])
    keys = ['pos', 'cigar', 'AS', 'XS', 'mapq', 'strand']
    cnt = {k: 0 for k in keys}; unal = 0; ex = []
    for k in b:
        if b[k] is None or c.get(k) is None:
            if (b[k] is None) != (c.get(k) is None): unal += 1; ex.append((k, b[k], c.get(k)))
            continue
        bad = False
        for i, kk in enumerate(keys):
            if b[k][i] != c[k][i]: cnt[kk] += 1; bad = True
        if bad: ex.append((k, b[k], c[k]))
    print(len(b), 'unaligned-mismatch', unal, cnt, 'rows differing', len(ex))
    for e in ex[:int(sys.argv[3]) if len(sys.argv) > 3 else 5]: print(e)
