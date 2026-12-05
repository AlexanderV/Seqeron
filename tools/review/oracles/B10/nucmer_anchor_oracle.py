#!/usr/bin/env python3
"""ASSEMBLY-COMPARE-001 (R4-WP11a, A21-39) oracle: the anchor match types of nucmer 4 (--maxmatch / --mumreference / --mum).

Brute-force transcription of the DEFINITIONS in mummer4/mummer include/mummer/sparseSA.hpp (read as text):
  findMEM_each / collectMEMs_each / find_Lmaximal   -> mem(): every (ref, query, len >= l) that is right- and left-maximal
  findMAM_each                                      -> mam(): per query position the longest prefix of P[q:] that occurs in the reference
                                                       (cur.depth); emitted when that occurrence is unique (cur.size() == 1), len >= l and
                                                       is_leftmaximal (q == 0 || r == 0 || P[q-1] != S[r-1])
  findMUM_each (MAM + cleanMUMcand)                 -> mum(): MAM matches whose substring also occurs exactly once in the query
nucmer.hpp indexes all reference records as one text and, per query, matches the forward strand and then its reverse complement
(`-f`/`-r` select one); non-ACGT symbols never match.  Output rows: [record, refPos1, qryPos1, len, strand] with strand 1 = reverse.
Usage: python3 nucmer_anchor_oracle.py <seed> <n> <out.jsonl>
"""
import json, random, sys

COMP = str.maketrans('ACGT', 'TGCA')


def revcomp(s):
    return s.translate(COMP)[::-1]


def lcp(a, ai, b, bi):
    n = 0
    while ai + n < len(a) and bi + n < len(b) and a[ai + n] == b[bi + n]:
        n += 1
    return n


def mem(S, P, l):
    out = []
    for r in range(len(S)):
        for q in range(len(P)):
            n = lcp(S, r, P, q)
            if n >= l and (r == 0 or q == 0 or S[r - 1] != P[q - 1]):
                out.append((r, q, n))          # right-maximal because n is the full common extension
    return out


def mam(S, P, l):
    out = []
    for q in range(len(P)):
        best, occ = 0, []
        for r in range(len(S)):
            n = lcp(S, r, P, q)
            if n > best:
                best, occ = n, [r]
            elif n == best and n > 0:
                occ.append(r)
        if best >= l and len(occ) == 1:
            r = occ[0]
            if q == 0 or r == 0 or P[q - 1] != S[r - 1]:
                out.append((r, q, best))
    return out


def count_occ(T, sub):
    n, i = 0, T.find(sub)
    while i >= 0:
        n += 1
        i = T.find(sub, i + 1)
    return n


def mum(S, P, l):
    return [(r, q, n) for (r, q, n) in mam(S, P, l) if count_occ(P, P[q:q + n]) == 1]


def case(rng):
    nrec = rng.randint(1, 3)
    unit = ''.join(rng.choice('ACGT') for _ in range(rng.randint(12, 30)))
    refs = []
    for i in range(nrec):
        s = ''.join(rng.choice('ACGT') for _ in range(rng.randint(30, 70)))
        if rng.random() < .6:      # plant a repeat so that MEM != MAM
            k = rng.randrange(len(s) - len(unit))
            s = s[:k] + unit + s[k + len(unit):]
            if rng.random() < .5:
                s = s + unit
        if rng.random() < .2:
            k = rng.randrange(len(s))
            s = s[:k] + 'N' + s[k + 1:]
        refs.append(("r%d" % i, s))
    qrys = []
    for qi in range(rng.randint(1, 2)):
        parts = []
        for _ in range(rng.randint(1, 3)):
            if rng.random() < .7:
                src = rng.choice(refs)[1]
                a = rng.randrange(len(src) - 20)
                seg = src[a:a + rng.randint(15, len(src) - a)]
                seg = ''.join(c if rng.random() > .04 else rng.choice('ACGT') for c in seg)
            else:
                seg = ''.join(rng.choice('ACGT') for _ in range(rng.randint(10, 30)))
            if rng.random() < .35:
                seg = revcomp(seg.replace('N', 'A'))
            parts.append(seg)
        if rng.random() < .3:
            parts.append(unit)
            parts.append(unit)
        q = ''.join(parts)
        if rng.random() < .2:
            k = rng.randrange(len(q)); q = q[:k] + 'N' + q[k + 1:]
        qrys.append(("q%d" % qi, q))
    l = rng.choice([4, 5, 6, 8, 10])
    return refs, qrys, l


def norm(s, sep):
    return ''.join(c if c in 'ACGT' else sep for c in s)


def anchors(refs, qrys, l, mode, fwd_only, rev_only):
    S, starts = '', []
    for _, s in refs:
        if S: S += '#'
        starts.append(len(S)); S += norm(s, '#')
    rows = []
    fn = {'maxmatch': mem, 'mumreference': mam, 'mum': mum}[mode]
    for qi, (qid, q) in enumerate(qrys):
        f = norm(q, '$')
        for strand in (0, 1):
            if (strand == 1 and fwd_only) or (strand == 0 and rev_only):
                continue
            P = f if strand == 0 else revcomp(f.replace('$', 'N')).replace('N', '$')
            for r, qq, n in fn(S, P, l):
                rec = max(i for i, st in enumerate(starts) if st <= r)
                rows.append([rec, qi, r - starts[rec] + 1, qq + 1, n, strand])
    rows.sort()
    return rows


def main():
    seed, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    with open(out, 'w') as fo:
        for _ in range(n):
            refs, qrys, l = case(rng)
            fo_, ro_ = (True, False) if rng.random() < .12 else ((False, True) if rng.random() < .12 else (False, False))
            exp = {m: anchors(refs, qrys, l, m, fo_, ro_) for m in ('maxmatch', 'mumreference', 'mum')}
            fo.write(json.dumps(dict(refs=refs, qrys=qrys, minMatch=l, forwardOnly=fo_, reverseOnly=ro_, expected=exp)) + "\n")


if __name__ == '__main__':
    main()
