"""B10 R13 (A22-10) oracle: direct values of BlastSumStatistics.LinkUnevenGap, independent transcription of the NCBI C text.

Source opened (NCBI C++ toolkit, src/algo/blast/core/link_hsps.c): s_BlastUnevenGapLinkHSPs (greedy linking), s_SumHSPEvalue,
s_LinkedHSPSetsAdmissible, s_MergeLinkedHSPSets, s_CombineLinkedHSPSets, s_HSPOffsetBinarySearch, s_HSPOffsetEndBinarySearch,
s_LinkedHSPSetArrayIndexQueryEnds, s_FwdCompareLinkedHSPSets, s_SumScoreCompareLinkedHSPSets; blast_hits.c ScoreCompareHSPs;
blast_stat.c BLAST_GapDecayDivisor / BLAST_UnevenGapSumE (via blast_helpers_oracle.py).
The code is a pointer-free restatement (set = list per head), not a line-by-line port of the C# class: the linked-list prev/next of the C
structure is represented by explicit python lists and the queryId (single context) by a constant. tblastn parameters of
blast_parameters.c: gap_size 40, overlap_size 9, longest_intron (122-2)/3 = 40 residues, gap_decay_rate 0.1.
Usage: python3 -I link_uneven_oracle.py OUT.jsonl SEED   (needs numpy + scipy through blast_helpers_oracle.py)."""
import json, math, random, sys, os
from functools import cmp_to_key

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blast_helpers_oracle as bh  # noqa: E402

GAP, OVERLAP, INTRON, DECAY = 40, 9, 40, 0.1


def decay_divisor(rate, n):
    return (1.0 - rate) * rate ** (n - 1)


def cmp(a, b):
    return (a > b) - (a < b)


def score_compare(h1, h2):  # ScoreCompareHSPs
    if h1['score'] != h2['score']: return cmp(h2['score'], h1['score'])
    if h1['so'] != h2['so']: return cmp(h1['so'], h2['so'])
    if h1['se'] != h2['se']: return cmp(h2['se'], h1['se'])
    if h1['qo'] != h2['qo']: return cmp(h1['qo'], h2['qo'])
    return cmp(h2['qe'], h1['qe'])


def link(hsps, lam, logk, qlen, slen, ladj, ssp):
    n = len(hsps)
    H = [dict(h, i=i, sum=lam * h['score'] - logk, num=1, ev=h['ev'], prev=None, next=None) for i, h in enumerate(hsps)]
    if n <= 1:
        return [(h['ev'], 1) for h in H]
    by_score = sorted(H, key=cmp_to_key(lambda a, b: (1 if a['sum'] < b['sum'] else -1 if a['sum'] > b['sum'] else score_compare(a, b))))
    by_off = sorted(H, key=cmp_to_key(lambda a, b: cmp(a['qo'], b['qo']) or cmp(a['so'], b['so'])))
    qend = [0] * n
    cur_end, cur_idx = by_off[0]['qe'], 0
    for i in range(1, n):
        if by_off[i]['qe'] > cur_end:
            cur_idx, cur_end = i, by_off[i]['qe']
        qend[i] = cur_idx

    def off_search(offset):
        b, e = 0, n
        while b < e:
            m = (b + e) // 2
            if by_off[m]['qo'] >= offset: e = m
            else: b = m + 1
        return e

    def end_search(offset):
        b, e = 0, n
        while b < e:
            r = (b + e) // 2
            l = qend[r]
            if by_off[l]['qe'] >= offset: e = l
            else: b = r + 1
        return e

    def head_of(x):
        while x['prev'] is not None: x = x['prev']
        return x

    def chain(x):
        x = head_of(x)
        out = []
        while x is not None:
            out.append(x); x = x['next']
        return out

    def merge(s1, s2):
        a, b = chain(s1), chain(s2)
        out, i, j = [], 0, 0
        while i < len(a) or j < len(b):
            if j >= len(b) or (i < len(a) and a[i]['qo'] < b[j]['qo']):
                out.append(a[i]); i += 1
            else:
                out.append(b[j]); j += 1
        return out

    def admissible(s1, s2):
        if s1['prev'] is not None: return False
        s2 = head_of(s2)
        if s1 is s2: return False
        if cmp(s1['frame'], 0) != cmp(s2['frame'], 0): return False
        m = merge(s1, s2)
        for k in range(len(m) - 1):
            l, r = m[k], m[k + 1]
            if l['qe'] < r['qo'] - GAP: return False
            if l['qo'] >= r['qo']: return False
            if l['qe'] > r['qo'] + OVERLAP or l['qe'] >= r['qe']: return False
            if (l['se'] > r['so'] + OVERLAP or l['se'] < r['so'] - INTRON or l['so'] >= r['so'] or l['se'] >= r['se']):
                return False
        return True

    def sum_evalue(head, new):
        num = head['num'] + new['num']
        qeff = max(qlen - ladj, 1)
        seff = max(slen // 3 - ladj, 1)
        ssum = new['sum'] + head['sum']
        e = bh.uneven_gap(OVERLAP + GAP + 1, OVERLAP + INTRON + 1, num, ssum, qeff, seff, ssp, decay_divisor(DECAY, num))
        return e, ssum

    head, index = None, 0
    while index < n:
        if head is None:
            while index < n and (by_score[index]['next'] is not None or by_score[index]['prev'] is not None):
                index += 1
            if index == n: break
            head = by_score[index]
        tail = head
        while tail['next'] is not None: tail = tail['next']
        best_e, best_sum, best = head['ev'], head['sum'], None
        left_offset = head['qo'] - GAP
        lo = end_search(left_offset)
        hi = off_search(tail['qe'] + GAP)
        for j in range(lo, hi):
            lh = by_off[j]
            if lh['prev'] is not None and lh['prev']['qe'] >= left_offset: continue
            if admissible(head, lh):
                e, s = sum_evalue(head, lh)
                if e < min(best_e, lh['ev']):
                    best, best_e, best_sum = lh, e, s
        if best is not None:
            m = merge(head, best)
            for k, x in enumerate(m):
                x['prev'] = m[k - 1] if k > 0 else None
                x['next'] = m[k + 1] if k < len(m) - 1 else None
                x['sum'], x['ev'], x['num'] = best_sum, best_e, len(m)
            head = m[0]
        else:
            head = None
            index += 1
    return [(h['ev'], h['num']) for h in H]


def gen_case(rng):
    lam = rng.choice([0.267, 0.3176, 0.2, 0.25, 0.318])
    k = rng.choice([0.041, 0.134, 0.0215, 0.05])
    qlen = rng.randint(80, 400)
    slen = 3 * rng.randint(150, 1500)  # nucleotide length of the subject
    ladj = rng.randint(0, 30)
    ssp = rng.randint(10 ** 7, 10 ** 10)
    hsps, used = [], set()

    def add(qo, ql, so, sl, score, frame):
        if (qo, so) in used: return
        used.add((qo, so))
        e = ssp * math.exp(-lam * score + math.log(k)) / decay_divisor(DECAY, 1)
        hsps.append(dict(qo=qo, qe=qo + ql, so=so, se=so + sl, score=score, frame=frame, ev=e))

    # planted chains of 2..5 consecutive exons (admissible gaps/overlaps, some violating)
    for _ in range(rng.randint(1, 4)):
        frame = rng.choice([-3, -2, -1, 1, 2, 3])
        q, s = rng.randint(0, 40), rng.randint(0, 100)
        for _ in range(rng.randint(2, 5)):
            ql = rng.randint(12, 60)
            sl = max(5, ql + rng.randint(-4, 4))
            score = max(12, int(ql * rng.uniform(1.0, 3.2)))
            add(q, ql, s, sl, score, frame)
            q += ql + rng.randint(-12, 44)
            s += sl + rng.randint(-12, 44)
    # random noise HSPs
    for _ in range(rng.randint(0, 8)):
        ql = rng.randint(10, 80)
        add(rng.randint(0, max(1, qlen - ql)), ql, rng.randint(0, slen // 3 - 100), max(5, ql + rng.randint(-5, 5)),
            rng.randint(25, 160), rng.choice([-3, -2, -1, 1, 2, 3]))
    rng.shuffle(hsps)
    res = link(hsps, lam, math.log(k), qlen, slen, ladj, ssp)
    return dict(lambda_=lam, logK=math.log(k), queryLength=qlen, subjectLength=slen, lengthAdjustment=ladj, searchSpaceEff=ssp,
                hsps=[[h['qo'], h['qe'], h['so'], h['se'], h['score'], h['frame'], h['ev']] for h in hsps],
                expected=[[e, c] for e, c in res])


def main():
    out, seed = sys.argv[1], int(sys.argv[2])
    rng = random.Random(seed)
    linked_sets = 0
    with open(out, 'w') as f:
        for i in range(150):
            c = gen_case(rng)
            c['id'] = i
            linked_sets += sum(1 for _, nm in c['expected'] if nm > 1)
            f.write(json.dumps(c) + '\n')
    print('cases 150, hsps in linked sets', linked_sets)


if __name__ == '__main__':
    main()
