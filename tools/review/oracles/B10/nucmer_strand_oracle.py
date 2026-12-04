#!/usr/bin/env python3
"""nucmer -f / -r oracle (R3-WP4b, A20-15a). MUMmer 4 nucmer.cc: `if(options.orientation & FORWARD)` clusters the forward query matches,
`if(options.orientation & REVERSE)` the matches of the reverse-complemented query; nucmer_main.cc -f -> opts.forward(), -r -> opts.reverse()
(nucmer_cmdline.yaggo: -f "Use only the forward strand of the Query sequences", -r "Use only the reverse complement of the Query sequences",
-r conflicts with -f). Oracle = the independent single-cluster extension transcription of nucmer_extend_oracle.py applied to the query (-f)
and to its reverse complement (-r, record mapped back to delta coordinates sQ = |Q| - sB + 1). Rows: reference, query, fwd record, rev record.
Usage: nucmer_strand_oracle.py OUT.jsonl
"""
import json, random, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import nucmer_extend_oracle as o

COMP = str.maketrans('ACGT', 'TGCA')
def rc(s): return s.translate(COMP)[::-1]

def cluster(ref, q):
    ms = o.mums(ref, q, 20)
    if not ms: return None
    ms.sort(key=lambda m: m[1])
    ok = all(b[0] >= a[0] + a[2] and b[1] >= a[1] + a[2] and b[1] - (a[1] + a[2]) <= 90
             and abs((b[1] - b[0]) - (a[1] - a[0])) <= max(5, int(0.12 * (b[1] - (a[1] + a[2]))))
             for a, b in zip(ms, ms[1:]))
    if not ok or sum(m[2] for m in ms) < 65: return None
    return [(i + 1, j + 1, l) for i, j, l in ms]

def main(out):
    rng = random.Random(20261204)
    rows = []
    while len(rows) < 12:
        ref = ''.join(rng.choice('ACGT') for _ in range(rng.randint(420, 520)))
        cut = rng.randint(180, 240)
        a = o.mutate(rng, ref[:cut - 20], sub=rng.choice([0.0, 0.02]), indel=rng.choice([0.0, 0.01]))
        b = o.mutate(rng, ref[cut + 20:], sub=rng.choice([0.0, 0.02]), indel=rng.choice([0.0, 0.01]))
        gap = ''.join(rng.choice('ACGT') for _ in range(rng.randint(10, 30)))
        q = a + gap + rc(b)
        mf, mr = cluster(ref, q), cluster(ref, rc(q))
        if mf is None or mr is None: continue
        f = o.extend_single_cluster(ref, q, mf)
        r = o.extend_single_cluster(ref, rc(q), mr)
        n = len(q)
        r = dict(r, sB=n - r['sB'] + 1, eB=n - r['eB'] + 1)
        rows.append(dict(reference=ref, query=q, fwd=f, rev=r))
    with open(out, 'w') as fh:
        for r in rows: fh.write(json.dumps(r) + '\n')
    print(len(rows), 'rows')

if __name__ == '__main__': main(sys.argv[1])
