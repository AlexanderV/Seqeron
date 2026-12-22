#!/usr/bin/env python3
"""R10 oracle for `sga filter` (jts/sga master src/SGA/filter.cpp, src/Algorithm/QCProcess.cpp / QCProcess.h, src/SuffixTools/BWTAlgorithms.cpp countSequenceOccurrences / findIntervalPair,
src/Util/Util.h SeqItem::write; read as text, never compiled).  Independent of the C# FM-index code: every query the source answers with BWT intervals is answered by scanning all reads.
  * occurrences(s) = number of (read, offset) pairs with read[offset:offset+len(s)] == s; BWTAlgorithms::countSequenceOccurrences(s) = occurrences(s) + occurrences(revcomp(s)).
  * performKmerCheck: the two-stage window (initialise the k-mer at i, extend by one base; if the longer string is seen <= threshold times recompute the k-mer; the count is fwd + rc, or min with
    --kmer-both-strand) transcribed literally; a read shorter than k fails.
  * performDuplicateCheck: DCR_SUBSTRING if the read or its reverse complement has any base to the left or right in some occurrence (getExtCount(...).hasDNAChar() on both sides); otherwise the
    group of full-length matches (the read and its reverse complement) is claimed by the first read that gets here (the shared bit vector at the canonical row min(row($w), row($rc(w))));
    UNIQUE for the claimer, FULL_LENGTH_DUPLICATE for the rest.  dupPassed = UNIQUE (or != SUBSTRING with --substring-only).
  * performHomopolymerCheck / performDegenerateCheck literally, with hpKmerLength 51, hpMinLength 6, hpMinContext 5, hpHardAcceptCount 10, hpMinProportion (double)0.1f, degenProportion 0.90.
  * process(): dup first; k-mer only if dup passed; hp only if both passed; degenerate only if all passed; QCPostProcess: failed-kmer if !kmerPassed, else dup, else hp, else degenerate;
    kept reads as '>id\\nSEQ\\n', discarded as '>id,seqrank=N\\nSEQ\\n'.
usage: sga_filter_oracle.py <seed> <n_cases> <out.jsonl>
"""
import json, random, struct, sys

COMP = str.maketrans('ACGT', 'TGCA')


def rc(s): return s.translate(COMP)[::-1]


def occ(reads, s):
    n = 0
    for r in reads:
        for i in range(len(r) - len(s) + 1):
            if r[i:i + len(s)] == s: n += 1
    return n


def count_both(reads, s): return occ(reads, s) + occ(reads, rc(s))


def kmer_check(reads, w, k, thr, both):
    if len(w) < k: return False
    def cnt(s):
        f, r = occ(reads, s), occ(reads, rc(s))
        return min(f, r) if both else f + r
    nk = len(w) - k + 1
    init, start, end, i = False, 0, 0, 0
    while i < nk:
        if init:
            if cnt(w[start:end + k + 1]) <= thr: init = False      # extend the window by one base; too rare -> recompute the k-mer at i
            else: end += 1
        if not init:
            start, end, init = i, i, True
        if cnt(w[start:end + k]) <= thr: return False             # count of the (possibly extended) window
        i += 1
    return True


def dup_check(reads, w, claimed):
    for s in (w, rc(w)):
        for r in reads:
            for i in range(len(r) - len(s) + 1):
                if r[i:i + len(s)] == s and (i > 0 or i + len(s) < len(r)): return 'sub'
    key = min(w, rc(w))
    if key in claimed: return 'dup'
    claimed.add(key)
    return 'uniq'


def hp_check(reads, w):
    k, minlen, minctx, hard, minprop = 51, 6, 5, 10, struct.unpack('f', struct.pack('f', 0.1))[0]
    n = len(w)
    if n < k: return True
    mrl = mrs = 0; crs = 0; crl = 1; prev = w[0]; rch = prev
    for i in range(1, n):
        if w[i] == prev: crl += 1
        if w[i] != prev or i == n - 1:
            if crl > mrl: mrl, mrs, rch = crl, crs, prev
            crl, prev, crs = 1, w[i], i
    if not (mrl >= minlen and mrl < k // 2): return True
    mid = mrs + mrl // 2
    est = mid - k // 2
    tks = est
    if est < 0: tks = 0
    if est + k > n: tks = n - k
    ln = mrs - tks
    prefix = w[tks:] if ln < 0 else w[tks:tks + ln]
    rend = mrs + mrl
    ln2 = tks + k - rend
    suffix = w[rend:] if ln2 < 0 else w[rend:rend + ln2]
    if len(prefix) < minctx or len(suffix) < minctx: return True
    hl = hc = ac = 0
    for l in range(mrl - 2, mrl + 3):
        c = count_both(reads, prefix + rch * l + suffix)
        if l == mrl: ac = c
        if c > hc: hc, hl = c, l
    prop = ac / hc
    return hl == mrl or ac >= hard or prop >= minprop


def degen_check(w):
    return not (max(w.count(b) for b in 'ACGT') / len(w) > 0.90)


def run(c):
    reads = [r[1] for r in c['reads']]
    o = c['opt']
    claimed = set()
    out, pas, dis = [], '', ''
    cnt = dict(kmer=0, dup=0, hp=0, degen=0)
    for i, (rid, w) in enumerate(c['reads']):
        dp = kp = hp = gp = True
        if o['dup']:
            d = dup_check(reads, w, claimed)
            dp = (d == 'uniq') if not o['substr'] else (d != 'sub')
        if o['kmer'] and dp: kp = kmer_check(reads, w, o['k'], o['x'], o['both'])
        if kp and dp and o['hp']: hp = hp_check(reads, w)
        if o['degen'] and dp and kp and hp: gp = degen_check(w)
        ok = kp and dp and hp and gp
        fail = 'none'
        if not ok:
            if not kp: fail = 'kmer'; cnt['kmer'] += 1
            elif not dp: fail = 'dup'; cnt['dup'] += 1
            elif not hp: fail = 'hp'; cnt['hp'] += 1
            else: fail = 'degen'; cnt['degen'] += 1
            dis += '>%s,seqrank=%d\n%s\n' % (rid, i, w)
        else:
            pas += '>%s\n%s\n' % (rid, w)
        out.append(fail)
    return dict(fail=out, kept=len(out) - sum(1 for f in out if f != 'none'), counts=cnt, pass_fasta=pas, discard_fasta=dis)


def rnd(rng, n): return ''.join(rng.choice('ACGT') for _ in range(n))


def gen_case(rng):
    G = rnd(rng, rng.randint(150, 400))
    rl = rng.choice([30, 40, 60, 80])
    reads = []
    for _ in range(rng.randint(25, 70)):
        st = rng.randrange(0, len(G) - rl + 1)
        r = G[st:st + rl]
        t = rng.random()
        if t < 0.12:
            p = rng.randrange(rl); r = r[:p] + rng.choice([b for b in 'ACGT' if b != r[p]]) + r[p + 1:]
        if rng.random() < 0.4: r = rc(r)
        reads.append(r)
    for _ in range(rng.randint(0, 6)): reads.append(rng.choice(reads))                       # exact duplicates
    for _ in range(rng.randint(0, 4)): reads.append(rc(rng.choice(reads)))                    # reverse-complement duplicates
    for _ in range(rng.randint(0, 5)):
        r = rng.choice(reads); a = rng.randint(0, max(0, len(r) // 3)); b = len(r) - rng.randint(0, len(r) // 3)
        if b - a >= 12: reads.append(r[a:b] if rng.random() < 0.5 else rc(r[a:b]))        # substrings
    for _ in range(rng.randint(0, 3)): reads.append(rnd(rng, rng.randint(5, 25)))             # short / junk
    for _ in range(rng.randint(0, 3)): reads.append(rng.choice('ACGT') * rng.randint(20, 40) + rnd(rng, rng.randint(0, 3)))  # low complexity
    hp = rng.random() < 0.6
    if hp:   # homopolymer-length variants of a 70-mer context (sga's hp filter looks at 51-mers around a 6-24 base run)
        ctx_l, ctx_r = rnd(rng, 30), rnd(rng, 30)
        base = rng.choice('ACGT'); dom = rng.randint(7, 14)
        for rl2, copies in ((dom, rng.randint(10, 25)), (dom + 1, rng.randint(0, 2)), (dom - 1, rng.randint(0, 2)), (dom + 2, rng.randint(0, 1))):
            for _ in range(copies):
                r = ctx_l + base * rl2 + ctx_r
                if rng.random() < 0.5 and copies > 3:    # vary the flanks of the dominant copies so they are not all duplicates of each other (the 51-mer window is the same)
                    r = rnd(rng, 3) + r[3:]
                reads.append(rc(r) if rng.random() < 0.3 else r)
    rng.shuffle(reads)
    reads = [r for r in reads if r]
    k = rng.choice([9, 11, 13, 15, 21, 27])
    opt = dict(k=k, x=rng.choice([1, 2, 3]), kmer=rng.random() < 0.9, both=rng.random() < 0.3, dup=rng.random() < 0.8, substr=rng.random() < 0.3,
               hp=hp and rng.random() < 0.85, degen=rng.random() < 0.5)
    c = dict(reads=[['r%d' % i, r] for i, r in enumerate(reads)], opt=opt)
    c['exp'] = run(c)
    return c


def main():
    seed, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    rows = [gen_case(rng) for _ in range(n)]
    with open(out, 'w') as f:
        for r in rows: f.write(json.dumps(r) + '\n')
    tot = {k: sum(r['exp']['counts'][k] for r in rows) for k in ('kmer', 'dup', 'hp', 'degen')}
    print(len(rows), 'cases; reads', sum(len(r['reads']) for r in rows), 'kept', sum(r['exp']['kept'] for r in rows), 'failed', tot, file=sys.stderr)


if __name__ == '__main__':
    main()
