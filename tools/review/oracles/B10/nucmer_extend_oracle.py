#!/usr/bin/env python3
"""Independent oracle of the MUMmer 4 nucmer anchor extension (A13-3) and delta-filter (A13-4).

Transcribed from mummer4/mummer master (opened from raw.githubusercontent.com, neutral UA):
  include/mummer/sw_align.hh, src/tigr/sw_align.cc, include/mummer/sw_alignscore.hh   (_alignEngine, generateDelta)
  include/mummer/postnuc.hh, src/tigr/postnuc.cc                                      (extendBackward/Forward, parseDelta)
  src/tigr/delta.cc, src/tigr/delta-filter.cc                                         (flagScore/QLIS/RLIS/UNIQ, UpdateBest, PickBest)

Single-cluster oracle (the multi-cluster fusion paths are covered by invariants in the C# tests):
  * engine scores are cross-checked with Biopython PairwiseAligner (global, match 3, mismatch -7, open -10, extend -7);
  * `rand()` of delta-filter comes from the system libc through ctypes (srand(1)).

Usage: nucmer_extend_oracle.py gen   -> writes nucmer_extend_oracle.jsonl, delta_filter_oracle.jsonl next to this file
"""
import ctypes, json, math, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from libstdcxx_sort import std_sort  # noqa: E402

MIN = -(1 << 63)
DELETE, INSERT, MATCH, START, NONE = 0, 1, 2, 3, 4
FORWARD_ALIGN, FORCED_FWD, BACKWARD_SEARCH = 0x1, 0x5, 0x2
OPT, SEQEND = 0x8, 0x10
GOOD, OPEN, CONT = 3, -10, -7


def wrap(x):  # int64 wrap-around like the C++ build
    x &= (1 << 64) - 1
    return x - (1 << 64) if x >= (1 << 63) else x


def score_match(a, b):
    a = a.upper() if a.isalpha() else 'O'
    b = b.upper() if b.isalpha() else 'O'
    return 3 if (a == b and a in 'ACGT') else -7


def score_edit(d, i, m):
    if d > i:
        return (d, DELETE) if d > m else (m, MATCH)
    if i > m:
        return (i, INSERT)
    return (m, MATCH)


def engine(A0, astart, aend, B0, bstart, bend, mo, brk=200, banding=0):
    """returns (reached, aend, bend, delta or None). A0/B0 are 1-based (index 0 pad)."""
    high, xhigh = MIN, MIN
    max_diff = GOOD * brk
    dl, lb, rb = 2, 0, 0
    fct = fcdi = xfct = xfcdi = 0
    dband = banding / 2.0
    if mo & 1:
        ab, bb = astart - 1, bstart - 1
        N, M = aend - astart + 1, bend - bstart + 1
        dr = 1
    else:
        ab, bb = astart + 1, bstart + 1
        N, M = astart - aend + 1, bstart - bend + 1
        dr = -1
    diag = [dict(l=0, r=0, I=[dict(v=[MIN, MIN, 0], u=[NONE, NONE, START], m=MATCH)])]
    rb = 1
    L = min(N, M)
    dct = 1
    while dct <= N + M and (dct - fct) <= brk and lb <= rb:
        cur = dict(l=lb, r=rb, I=[])
        diag.append(cur)
        ds = rb - lb + 1
        if dct <= N:
            iadj, madj = 0, -1
        else:
            iadj, madj = 1, (0 if dct == N + 1 else 1)
        dadj = iadj - 1
        prev = diag[dct - 1]
        pds = prev['r'] - prev['l'] + 1
        pdi = lb + dadj - prev['l']
        ppct = dct - 2
        pp = diag[max(0, ppct)]
        if ppct >= 0:
            ppds = pp['r'] - pp['l'] + 1
            ppdi = lb + madj - pp['l']
        else:
            ppdi = ppds = 0
        if mo & 4:
            high = MIN
        for cdi in range(lb, rb + 1):
            node = dict(v=[0, 0, 0], u=[NONE] * 3, m=0)
            if 0 <= pdi < pds:
                p = prev['I'][pdi]
                v, u = score_edit(wrap(p['v'][0] + (0 if p['u'][0] == NONE else CONT)),
                                  wrap(p['v'][1] + (0 if p['u'][1] == NONE else OPEN)),
                                  wrap(p['v'][2] + (0 if p['u'][2] == NONE else OPEN)))
                node['v'][0], node['u'][0] = v, u
            else:
                node['v'][0], node['u'][0] = MIN, NONE
            pdi += 1
            if 0 <= pdi < pds:
                p = prev['I'][pdi]
                v, u = score_edit(wrap(p['v'][0] + (0 if p['u'][0] == NONE else OPEN)),
                                  wrap(p['v'][1] + (0 if p['u'][1] == NONE else CONT)),
                                  wrap(p['v'][2] + (0 if p['u'][2] == NONE else OPEN)))
                node['v'][1], node['u'][1] = v, u
            else:
                node['v'][1], node['u'][1] = MIN, NONE
            if 0 <= ppdi < ppds:
                q = pp['I'][ppdi]
                v, u = score_edit(q['v'][0], q['v'][1], q['v'][2])
                if dct <= N:
                    ac, bc = A0[ab + (dct - cdi) * dr], B0[bb + cdi * dr]
                else:
                    ac, bc = A0[ab + (N - cdi) * dr], B0[bb + (dct - N + cdi) * dr]
                node['v'][2], node['u'][2] = wrap(v + score_match(ac, bc)), u
            else:
                node['v'][2], node['u'][2] = MIN, NONE
            ppdi += 1
            vv = node['v']
            if vv[0] > vv[1]:
                node['m'] = DELETE if vv[0] > vv[2] else MATCH
            else:
                node['m'] = INSERT if vv[1] > vv[2] else MATCH
            cur['I'].append(node)
            mx = vv[node['m']]
            if mx >= high:
                high, fct, fcdi = mx, dct, cdi
        if (mo & SEQEND) and dct >= L:
            if L == N:
                if lb == 0:
                    mx = cur['I'][0]['v'][cur['I'][0]['m']]
                    if mx >= xhigh:
                        xhigh, xfct, xfcdi = mx, dct, 0
            else:
                if rb == M:
                    nd = cur['I'][M - cur['l']]
                    mx = nd['v'][nd['m']]
                    if mx >= xhigh:
                        xhigh, xfct, xfcdi = mx, dct, M
        for nd in cur['I']:
            if wrap(high - nd['v'][nd['m']]) > max_diff:
                lb += 1
            else:
                break
        for nd in reversed(cur['I']):
            if wrap(high - nd['v'][nd['m']]) > max_diff:
                rb -= 1
            else:
                break
        if dct < N and dct < M:
            dl += 1; rb += 1; dmid = (dct + 1) / 2.0
        elif dct >= N and dct >= M:
            dl -= 1; lb -= 1; dmid = N - (dct + 1) / 2.0
        elif dct >= N:
            lb -= 1; dmid = N - (dct + 1) / 2.0
        else:
            rb += 1; dmid = (dct + 1) / 2.0
        if dband > 0:
            lb = max(lb, math.ceil(dmid - dband))
            rb = min(rb, math.floor(dmid + dband))
        lb = max(lb, 0)
        if rb >= dl:
            rb = dl - 1
        dct += 1
    dct -= 1
    reached = False
    if dct == N + M:
        if not (mo & OPT) or (mo & SEQEND):
            reached, fct, fcdi = True, N + M, 0
        elif fct == dct:
            reached = True
    elif (mo & SEQEND) and xfct != 0:
        fct, fcdi = xfct, xfcdi
    aadj = fct - fcdi - 1 if fct <= N else N - fcdi - 1
    badj = fcdi - 1 if fct <= N else fct - N + fcdi - 1
    if not (mo & 1):
        aadj, badj = -aadj, -badj
    delta = None
    if not (mo & 2):
        delta = gen_delta(diag, fct, fcdi, N)
    return reached, astart + aadj, bstart + badj, delta


def gen_delta(diag, fct, fcdi, N):
    dct, cdi = fct, fcdi
    path = []
    edit = diag[dct]['I'][cdi - diag[dct]['l']]['m']
    while dct >= 0:
        node = diag[dct]['I'][cdi - diag[dct]['l']]
        used = node['u'][edit]
        path.append(edit)
        if edit == DELETE:
            cdi = cdi - 1 if dct <= N else cdi
            dct -= 1
        elif edit == INSERT:
            cdi = cdi if dct <= N else cdi + 1
            dct -= 1
        elif edit == MATCH:
            cdi = cdi - 1 if dct <= N else (cdi if dct == N + 1 else cdi + 1)
            dct -= 2
        elif edit == START:
            dct = -1
        else:
            raise RuntimeError('bad edit')
        edit = used
    out, cnt = [], 1
    for pi in range(len(path) - 2, -1, -1):
        e = path[pi]
        if e == DELETE:
            out.append(-cnt); cnt = 1
        elif e == INSERT:
            out.append(cnt); cnt = 1
        elif e == MATCH:
            cnt += 1
    return out


def parse_delta(A, B, sA, sB, eA, delta):
    apos, bpos, remain = sA, sB, eA - sA + 1
    err = sim = nonal = 0

    def sc(c1, c2):
        nonlocal err, sim, nonal
        if not c1.isalpha():
            c1 = 'O'; nonal += 1
        if not c2.isalpha():
            c2 = 'O'; nonal += 1
        c1, c2 = c1.upper(), c2.upper()
        if 1 > score_match(c1, c2):
            sim += 1
        if c1 != c2:
            err += 1
    for d in delta:
        dd = abs(d)
        for _ in range(1, dd):
            sc(A[apos], B[bpos]); apos += 1; bpos += 1
        remain -= dd - 1
        err += 1; sim += 1
        if d > 0:
            apos += 1; remain -= 1
        else:
            bpos += 1
    for _ in range(remain):
        sc(A[apos], B[bpos]); apos += 1; bpos += 1
    return err, sim, nonal


def extend_single_cluster(ref, qry, matches, brk=200, to_seqend=False):
    """One forward cluster, no neighbours: matches = [(sA,sB,len)] 1-based. Returns the delta record."""
    A = '\0' + ref.lower() + '\0'
    B = '\0' + qry.lower() + '\0'
    Alen, Blen = len(ref), len(qry)
    sA, sB, ln = matches[0]
    al = dict(sA=sA, sB=sB, eA=sA + ln - 1, eB=sB + ln - 1, delta=[], dapos=0)

    def ext_fwd(al, targetA, targetB, mo):
        di = len(al['delta'])
        _, ea, eb, d = engine(A, al['eA'], targetA, B, al['eB'], targetB, mo, brk)
        reached = _
        al['delta'].extend(d)
        if di < len(al['delta']):
            valA = (al['eA'] - al['sA'] + 1) - al['dapos'] - 1
            al['delta'][di] += valA if al['delta'][di] > 0 else -valA
            assert al['delta'][di] != 0 and valA >= 0
            for x in al['delta'][di:]:
                al['dapos'] += x if x > 0 else abs(x) - 1
        al['eA'], al['eB'] = ea, eb
        return reached

    # backward extension to the sequence start (no target alignment): alignSearch OPTIMAL, then forced alignTarget
    tA, tB = 1, 1
    mo = BACKWARD_SEARCH | OPT
    if to_seqend:
        mo |= SEQEND
    _, tA, tB, _d = engine(A, al['sA'], tA, B, al['sB'], tB, mo, brk)
    _, _, _, d = engine(A, tA, al['sA'], B, tB, al['sB'], FORCED_FWD, brk)
    al['delta'] = list(d)
    al['sA'], al['sB'] = tA, tB
    for x in al['delta']:
        al['dapos'] += x if x > 0 else abs(x) - 1
    for i in range(len(matches) - 1):
        ext_fwd(al, matches[i + 1][0], matches[i + 1][1], FORWARD_ALIGN)
        al['eA'] += matches[i + 1][2] - 1
        al['eB'] += matches[i + 1][2] - 1
    mo = FORWARD_ALIGN | OPT | (SEQEND if to_seqend else 0)
    ext_fwd(al, Alen, Blen, mo)
    err, sim, nonal = parse_delta(A, B, al['sA'], al['sB'], al['eA'], al['delta'])
    total = abs(al['eA'] - al['sA']) + 1 + sum(1 for x in al['delta'] if x < 0)
    return dict(sA=al['sA'], eA=al['eA'], sB=al['sB'], eB=al['eB'], errors=err, sim=sim, nonalpha=nonal,
                delta=al['delta'], total=total)


def mums(ref, qry, l):
    """maximal unique matches (unique in both), brute force."""
    from collections import defaultdict
    out = []
    ks = defaultdict(list)
    for i in range(len(ref) - l + 1):
        ks[ref[i:i + l]].append(i)
    qk = defaultdict(list)
    for j in range(len(qry) - l + 1):
        qk[qry[j:j + l]].append(j)
    cand = set()
    for k, rp in ks.items():
        if k in qk:
            for i in rp:
                for j in qk[k]:
                    cand.add((i, j))
    for i, j in sorted(cand):
        if i > 0 and j > 0 and ref[i - 1] == qry[j - 1]:
            continue
        n = l
        while i + n < len(ref) and j + n < len(qry) and ref[i + n] == qry[j + n]:
            n += 1
        sub = ref[i:i + n]
        if ref.count(sub) == 1 and qry.count(sub) == 1 and _occ(ref, sub) == 1 and _occ(qry, sub) == 1:
            out.append((i, j, n))
    return out


def _occ(s, sub):
    c, p = 0, s.find(sub)
    while p >= 0:
        c += 1; p = s.find(sub, p + 1)
    return c


def mutate(rng, s, sub=0.05, indel=0.02):
    out = []
    for ch in s:
        r = rng.random()
        if r < sub:
            out.append(rng.choice([c for c in 'ACGT' if c != ch]))
        elif r < sub + indel / 2:
            continue
        elif r < sub + indel:
            out.append(ch); out.append(rng.choice('ACGT'))
        else:
            out.append(ch)
    return ''.join(out)


def gen_extend_cases(n, seed=7):
    rng = random.Random(seed)
    cases = []
    while len(cases) < n:
        L = rng.randint(150, 400)
        ref = ''.join(rng.choice('ACGT') for _ in range(L))
        q = mutate(rng, ref, sub=rng.choice([0.0, 0.02, 0.05]), indel=rng.choice([0.0, 0.01, 0.03]))
        pre = ''.join(rng.choice('ACGT') for _ in range(rng.randint(0, 40)))
        post = ''.join(rng.choice('ACGT') for _ in range(rng.randint(0, 40)))
        q = pre + q + post
        ms = mums(ref, q, 20)
        if not ms:
            continue
        ms.sort(key=lambda m: m[1])
        # single colinear cluster, non-overlapping, gaps <= 90 (mgaps default) and diagonal-consistent
        ok = all(b[0] >= a[0] + a[2] and b[1] >= a[1] + a[2] and b[1] - (a[1] + a[2]) <= 90
                 and abs((b[1] - b[0]) - (a[1] - a[0])) <= max(5, int(0.12 * (b[1] - (a[1] + a[2]))))
                 for a, b in zip(ms, ms[1:]))
        if not ok or sum(m[2] for m in ms) < 65:
            continue
        mm = [(i + 1, j + 1, l) for i, j, l in ms]
        rec = extend_single_cluster(ref, q, mm)
        cases.append(dict(reference=ref, query=q, matches=mm, **rec))
    return cases


# ------------------------------------------------------------------ delta-filter
libc = ctypes.CDLL(None)
libc.srand.argtypes = [ctypes.c_uint]


def f32(x):
    import struct
    return struct.unpack('f', struct.pack('f', x))[0]


def alignment_idy(a):
    total = f32(abs(a['eR'] - a['sR']) + 1.0)
    for d in a['delta']:
        if d < 0:
            total = f32(total + 1)
    return f32(f32(f32(total - f32(a['errors'])) / total) * 100.0)


def score_local(scorej, leni, lenj, olap, idyi, maxolap):
    if olap > 0 and (f32(f32(olap) / f32(leni)) * 100.0 > maxolap or f32(f32(olap) / f32(lenj)) * 100.0 > maxolap):
        return -1
    return scorej + int((leni - olap) * (idyi ** 2))


def delta_filter(aligns, opt):
    """aligns: list of dict(ref,qry,lenR,lenQ,sR,eR,sQ,eQ,errors,delta). opt: dict(i,l,u,q,r,o,eps). Returns kept indexes (output order)."""
    libc.srand(1)
    es = []
    for k, a in enumerate(aligns):
        e = dict(k=k, a=a, good=True, qlis=False, rlis=False, idy=f32(alignment_idy(a) / 100.0),
                 loR=a['sR'], hiR=a['eR'], loQ=a['sQ'], hiQ=a['eQ'])
        if e['hiR'] < e['loR']:
            e['loR'], e['hiR'] = e['hiR'], e['loR']
        if e['hiQ'] < e['loQ']:
            e['loQ'], e['hiQ'] = e['hiQ'], e['loQ']
        es.append(e)
    stream = not (opt.get('u', 0) > 0 or opt.get('q') or opt.get('r'))
    mini, minl = f32(opt.get('i', 0)), opt.get('l', 0)
    if stream:
        return [e['k'] for e in es if not (alignment_idy(e['a']) < mini
                or abs(e['a']['eR'] - e['a']['sR']) + 1 < minl or abs(e['a']['eQ'] - e['a']['sQ']) + 1 < minl)]
    if opt.get('i', 0) > 0 or minl > 0:
        for e in es:
            if e['idy'] * 100.0 < mini or e['hiR'] - e['loR'] + 1 < minl or e['hiQ'] - e['loQ'] + 1 < minl:
                e['good'] = False
    if opt.get('u', 0) > 0:
        for side in ('R', 'Q'):
            groups = {}
            for e in es:
                groups.setdefault(e['a']['ref' if side == 'R' else 'qry'], []).append(e)
            for key, g in groups.items():
                ln = g[0]['a']['lenR' if side == 'R' else 'lenQ']
                cov = [0] * (ln + 2)
                gd = [e for e in g if e['good']]
                for e in gd:
                    for p in range(e['lo' + side], e['hi' + side] + 1):
                        cov[p] = min(255, cov[p] + 1)
                for e in gd:
                    uniq = sum(1 for p in range(e['lo' + side], e['hi' + side] + 1) if cov[p] == 1)
                    if f32(f32(uniq) / f32(e['hi' + side] - e['lo' + side] + 1)) * 100.0 < opt['u']:
                        e['good'] = False
    eps, mo = f32(opt.get('eps', -1.0)), f32(opt.get('o', 100.0))

    def lis_side(side):
        lo, hi = 'lo' + side, 'hi' + side
        nodes = sorted({e['a']['ref' if side == 'R' else 'qry'] for e in es})
        for nid in nodes:
            edg = [e for e in es if e['a']['ref' if side == 'R' else 'qry'] == nid and e['good']]
            # std::sort (EdgeletQCmp_t / EdgeletRCmp_t: lo asc, then ScoreLocal(len,idy) desc): libstdc++ introsort for full ties
            def _before(x, y):
                if x[lo] != y[lo]:
                    return x[lo] < y[lo]
                return score_local(0, x[hi] - x[lo] + 1, 0, 0, x['idy'], 0) > score_local(0, y[hi] - y[lo] + 1, 0, 0, y['idy'], 0)
            std_sort(edg, _before)
            n = len(edg)
            lis = [dict(used=False, a=None, score=0, diff=0, frm=-1) for _ in range(n)]
            allbest = []
            while True:
                for i in range(n):
                    if lis[i]['used']:
                        continue
                    lis[i]['a'] = edg[i]
                    leni = edg[i][hi] - edg[i][lo] + 1
                    lis[i].update(score=score_local(0, leni, 0, 0, edg[i]['idy'], 0), frm=-1, diff=0)
                    for j in range(i):
                        if lis[j]['used']:
                            continue
                        if lis[j]['frm'] >= 0 and lis[lis[j]['frm']]['a'][hi] >= edg[i][lo]:
                            continue
                        lenj = lis[j]['a'][hi] - lis[j]['a'][lo] + 1
                        olap = max(0, lis[j]['a'][hi] - edg[i][lo] + 1)
                        ai, aj = edg[i], lis[j]['a']
                        d = ((abs(aj['hiR'] - ai['loR']) if aj['loR'] < ai['loR'] else abs(ai['hiR'] - aj['loR']))
                             + (abs(aj['hiQ'] - ai['loQ']) if aj['loQ'] < ai['loQ'] else abs(ai['hiQ'] - aj['loQ'])))
                        diff = lis[j]['diff'] + d
                        sc = score_local(lis[j]['score'], leni, lenj, olap, edg[i]['idy'], mo)
                        if sc > lis[i]['score'] or (sc == lis[i]['score'] and diff < lis[i]['diff']):
                            lis[i].update(frm=j, score=sc, diff=diff)
                # UpdateBest
                if n == 0:
                    break
                best = next((b for b in range(n) if not lis[b]['used']), n)
                for i in range(best + 1, n):
                    if not lis[i]['used'] and (lis[i]['score'] > lis[best]['score'] or (
                            lis[i]['score'] == lis[best]['score'] and lis[i]['diff'] < lis[best]['diff'])):
                        best = i
                if allbest and (best == n or (eps < 0 and lis[best]['score'] < lis[allbest[0]]['score']) or (
                        eps >= 0 and f32(f32(lis[allbest[0]]['score'] - lis[best]['score']) / f32(lis[allbest[0]]['score'])) * 100.0 > eps)):
                    break
                allbest.append(best)
                i = best
                while 0 <= i < n:
                    lis[i]['used'] = True
                    i = lis[i]['frm']
            size = len(allbest)
            if eps < 0 and size != 0:
                eqc = 0
                while eqc < size and lis[allbest[eqc]]['diff'] == lis[allbest[0]]['diff']:
                    eqc += 1
                beg = int(float(eqc) * libc.rand() / (2147483647 + 1.0))
            else:
                beg = size
            end = size
            if beg == end:
                beg = 0
            else:
                end = beg + 1
            for b in range(beg, end):
                i = allbest[b]
                while 0 <= i < n:
                    lis[i]['a'][side.lower() + 'lis'] = True
                    i = lis[i]['frm']
            for e in edg:
                if not e[side.lower() + 'lis']:
                    e['good'] = False
    if opt.get('q'):
        lis_side('Q')
    if opt.get('r'):
        lis_side('R')
    # output: queries in ordinal order, records/alignments in input order
    order = sorted(range(len(es)), key=lambda k: (es[k]['a']['qry'], k))
    return [k for k in order if es[k]['good']]


def gen_filter_cases(n, seed=11):
    rng = random.Random(seed)
    cases = []
    for _ in range(n):
        lenR, lenQ = 2000, rng.choice([1500, 2500])
        k = rng.randint(3, 9)
        al = []
        for _ in range(k):
            ln = rng.randint(70, 600)
            sR = rng.randint(1, lenR - ln)
            sQ = rng.randint(1, lenQ - ln)
            rev = rng.random() < 0.3
            errors = rng.randint(0, ln // 4)
            a = dict(ref=rng.choice(['r1', 'r2']), qry=rng.choice(['q1', 'q2']), lenR=lenR, lenQ=lenQ,
                     sR=sR, eR=sR + ln - 1, sQ=(sQ + ln - 1) if rev else sQ, eQ=sQ if rev else (sQ + ln - 1),
                     errors=errors, delta=[])
            al.append(a)
        al.sort(key=lambda a: (a['ref'], a['qry']))
        opt = rng.choice([dict(i=90), dict(l=200), dict(q=True), dict(r=True), dict(q=True, r=True),
                          dict(u=50), dict(q=True, o=30), dict(i=80, l=100, q=True), dict(q=True, eps=5)])
        keep = delta_filter(al, opt)
        cases.append(dict(alignments=al, options=opt, keep=keep))
    return cases


def biopython_check(trials=200, seed=3):
    """The forced engine alignment equals the Biopython optimum (match 3 / mismatch -7 / open -10 / extend -7)."""
    from Bio import Align
    rng = random.Random(seed)
    pa = Align.PairwiseAligner()
    pa.mode = 'global'
    pa.match_score, pa.mismatch_score = 3, -7
    pa.open_gap_score, pa.extend_gap_score = -10, -7
    bad = 0
    for _ in range(trials):
        a = ''.join(rng.choice('ACGT') for _ in range(rng.randint(30, 120)))
        b = mutate(rng, a, 0.05, 0.03)
        A, B = '\0' + a.lower() + '\0', '\0' + b.lower() + '\0'
        ok, ea, eb, d = engine(A, 1, len(a), B, 1, len(b), FORCED_FWD)
        assert ok and ea == len(a) and eb == len(b)
        # replay the path with affine accounting (a gap run of k costs open + (k-1)*extend)
        gaps, sc, i, j, prev = [], 0, 1, 1, None
        for dd in d:
            for _ in range(abs(dd) - 1):
                sc += score_match(A[i], B[j]); i += 1; j += 1
                prev = None
            sc += CONT if prev == (dd > 0) else OPEN
            prev = dd > 0
            if dd > 0:
                i += 1
            else:
                j += 1
        while i <= len(a) and j <= len(b):
            sc += score_match(A[i], B[j]); i += 1; j += 1
        bp = pa.score(a, b)
        if sc != bp:
            bad += 1
    return bad


if __name__ == '__main__':
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..', 'tests', 'Seqeron', 'Seqeron.Genomics.Tests', 'TestData', 'Assembly')
    if sys.argv[1:] == ['gen']:
        ec = gen_extend_cases(14)
        with open(os.path.join(here, 'nucmer_extend_oracle.jsonl'), 'w') as f:
            for c in ec:
                f.write(json.dumps(c) + '\n')
        fc = gen_filter_cases(24)
        with open(os.path.join(here, 'delta_filter_oracle.jsonl'), 'w') as f:
            for c in fc:
                f.write(json.dumps(c) + '\n')
        print('extend', len(ec), 'filter', len(fc))
    elif sys.argv[1:] == ['biopython']:
        print('mismatching scores vs Biopython:', biopython_check())
    else:
        print(__doc__)
