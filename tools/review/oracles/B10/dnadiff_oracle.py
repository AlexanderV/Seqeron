#!/usr/bin/env python3
"""Independent transcription of MUMmer 4 dnadiff.pl (MakeReport) + show-coords -rclTH + show-snps -rlTHC + show-diff -r/-q.

Input  (stdin or argv[1]): JSON lines {name, ref:[[id,seq]], qry:[[id,seq]], delta1:<delta text of delta-filter -1>,
        deltaM:<delta text of delta-filter -m>, flags:[[isRLIS,isQLIS],...] (one per alignment of deltaM, file order)}.
        The RLIS/QLIS flags come from the C# delta-filter port (verified separately by the nucmer/delta-filter oracle);
        everything else is derived here from the delta TEXT and the FASTA records only.
Output (stdout): JSON lines with the report fields (same names as the C# test reads).
Sources: mummer4/mummer scripts/dnadiff.pl, src/tigr/show-coords.cc, show-snps.cc, show-diff.cc, tigrinc.cc (opened raw.githubusercontent.com).
"""
import json
import struct
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from libstdcxx_sort import std_sort  # noqa: E402


def f32(x):
    return struct.unpack('f', struct.pack('f', x))[0]


def parse_delta(text):
    lines = text.split('\n')
    # lines[0] = paths, lines[1] = NUCMER
    recs = []  # alignments in file order
    i = 2
    cur = None
    while i < len(lines):
        ln = lines[i]
        i += 1
        if not ln:
            continue
        if ln[0] == '>':
            idr, idq, lr, lq = ln[1:].split()
            cur = (idr, idq, int(lr), int(lq))
            continue
        sr, er, sq, eq, idyc, simc, stpc = [int(x) for x in ln.split()]
        deltas = []
        while True:
            d = int(lines[i])
            i += 1
            if d == 0:
                break
            deltas.append(d)
        recs.append(dict(idr=cur[0], idq=cur[1], lr=cur[2], lq=cur[3], sr=sr, er=er, sq=sq, eq=eq,
                         idyc=idyc, deltas=deltas, edge_key=None))
    return recs


def idy_of(a):
    # DeltaAlignment_t::read: total = |eR-sR|+1 (+ number of negative deltas); idy = (total - (float)idyc)/total*100
    total = abs(a['er'] - a['sr']) + 1
    total += sum(1 for d in a['deltas'] if d < 0)
    t = f32(total)
    v = f32(f32(t - f32(a['idyc'])) / t)
    return f32(v * 100.0)


def coords_rows(recs):
    rows = []
    for a in recs:
        idy = idy_of(a)
        if idy > 99.99 and idy != 100:
            idy = 99.99
        idy_s = float('%.2f' % idy)
        len1 = abs(a['er'] - a['sr']) + 1
        len2 = abs(a['eq'] - a['sq']) + 1
        rows.append((a['idr'], a['sr'], a['idq'], a['sq'], len1, len2, idy_s, a))
    rows.sort(key=lambda r: (r[0], r[1], r[2], r[3]))
    return rows


def summarize(rows):
    n = len(rows)
    rs = sum(r[4] for r in rows)
    qs = sum(r[5] for r in rows)
    idy_sum = 0.0
    rq = 0
    for r in rows:
        idy_sum += (r[6] / 100.0) * (r[4] + r[5])
        rq += r[4] + r[5]
    return dict(count=n, rlen=rs, qlen=qs, ravg=rs / n if n else 0.0, qavg=qs / n if n else 0.0,
                idy=idy_sum / rq * 100.0 if rq else 0.0)


# ------------------------------------------------------------------ show-diff
class E:
    pass


def build_edgelets(recs, flags):
    out = []
    prev = None
    edge = None
    for a, (isr, isq) in zip(recs, flags):
        key = (a['idr'], a['idq'])
        if edge is None or prev != key:
            edge = object()
        prev = key
        e = E()
        e.edge = edge
        e.idr, e.idq = a['idr'], a['idq']
        e.isR, e.isQ = bool(isr), bool(isq)
        e.dirR = a['er'] < a['sr']
        e.dirQ = a['eq'] < a['sq']
        e.loR, e.hiR = min(a['sr'], a['er']), max(a['sr'], a['er'])
        e.loQ, e.hiQ = min(a['sq'], a['eq']), max(a['sq'], a['eq'])
        e.stpc = 0
        out.append(e)
    return out


def slope(e):
    return 1 if e.dirR == e.dirQ else -1


def show_diff(items, lens_ref, lens_qry, ref_side):
    """ref_side=True -> `show-diff -r`; False -> `-q` (R and Q swapped as in show-diff.cc)."""
    feats = []
    ids = sorted({(e.idr if ref_side else e.idq) for e in items})
    for sid in ids:
        aligns = [e for e in items if (e.idr if ref_side else e.idq) == sid]
        L = (lens_ref if ref_side else lens_qry)[sid]
        lpad, rpad = E(), E()
        for p in (lpad, rpad):
            p.edge = None
            p.isR = p.isQ = True
            p.dirR = p.dirQ = False
            p.stpc = 0
            p.idr = p.idq = None
        lpad.loR = lpad.hiR = lpad.loQ = lpad.hiQ = 0
        BIG = 2 ** 63 - 1
        if ref_side:
            rpad.loR = rpad.hiR = L + 1
            rpad.loQ = rpad.hiQ = BIG
        else:
            rpad.loQ = rpad.hiQ = L + 1
            rpad.loR = rpad.hiR = BIG
        al = aligns + [lpad, rpad]
        lo = (lambda e: e.loR) if ref_side else (lambda e: e.loQ)
        hi = (lambda e: e.hiR) if ref_side else (lambda e: e.hiQ)
        olo = (lambda e: e.loQ) if ref_side else (lambda e: e.loR)
        ohi = (lambda e: e.hiQ) if ref_side else (lambda e: e.hiR)
        own = (lambda e: e.isR) if ref_side else (lambda e: e.isQ)
        oth = (lambda e: e.isQ) if ref_side else (lambda e: e.isR)
        oid = (lambda e: e.idq) if ref_side else (lambda e: e.idr)
        def _id_lo_before(x, y):        # EdgeletIdQLoQCmp_t / EdgeletIdRLoRCmp_t (node pointer order = id order here)
            if x.edge is not None and y.edge is not None:
                if oid(x) != oid(y):
                    return oid(x) < oid(y)
            elif x.edge is None and y.edge is not None:
                return True
            elif x.edge is not None and y.edge is None:
                return False
            return olo(x) < olo(y)
        std_sort(al, _id_lo_before)
        j = 0
        for e in al:
            if oth(e):
                e.stpc = j
                j += 1
            else:
                e.stpc = -1
        std_sort(al, lambda x, y: lo(x) < lo(y))       # EdgeletLoRCmp_t / EdgeletLoQCmp_t on the same vector
        assert al[0] is lpad and al[-1] is rpad
        PA = PGA = al[0]
        for A in al[1:]:
            if not own(A):
                continue
            gap = lo(A) - hi(PA) - 1
            s, e_ = hi(PA) + 1, lo(A) - 1

            def brk():
                if e_ - s + 1 > 0:
                    feats.append((sid, 'BRK', s, e_, e_ - s + 1, 0, 0, None, None))

            if A.edge is None:
                brk()
            elif oth(A) and A.edge is PGA.edge:
                if slope(A) != slope(PGA) or A.stpc != PGA.stpc + slope(PGA):
                    t = 'JMP' if slope(A) == slope(PGA) else 'INV'
                    feats.append((sid, t, s, e_, e_ - s + 1, 0, 0, None, None))
                elif PA is PGA:
                    if A.dirR == A.dirQ:
                        g2 = olo(A) - ohi(PGA) - 1
                    else:
                        g2 = olo(PGA) - ohi(A) - 1
                    feats.append((sid, 'GAP', s, e_, gap, g2, gap - g2, None, None))
                else:
                    brk()
            elif not oth(A):
                brk()
                feats.append((sid, 'DUP', lo(A), hi(A), hi(A) - lo(A) + 1, 0, 0, None, None))
            elif PGA.edge is not None:
                prev = oid(PGA) if ref_side else oid(PA)
                feats.append((sid, 'SEQ', s, e_, e_ - s + 1, 0, 0, prev, oid(A)))
            else:
                brk()
            if oth(A):
                PGA = A
            PA = A
    return feats


# ------------------------------------------------------------------ show-snps
COMP = dict(zip('acgtrysw' 'mkbdhv', 'tgcayrsw' 'kmvhdb'))


def comp(c):
    c = c.lower()
    return COMP.get(c, c)


SETS = {'a': 'a', 'c': 'c', 'g': 'g', 't': 't', 'r': 'ag', 'y': 'ct', 's': 'cg', 'w': 'at', 'm': 'ac', 'k': 'gt',
        'b': 'cgt', 'd': 'agt', 'h': 'act', 'v': 'acg'}


def iupac_ok(x, y):
    x, y = x.lower(), y.lower()
    if x in 'nx' or y in 'nx':
        return True
    if x not in SETS or y not in SETS:
        return False
    return bool(set(SETS[x]) & set(SETS[y]))


def norm_seq(s):
    out = []
    for ch in s:
        c = ch.lower()
        if not (c.isascii() and c.isalpha()) and c != '*':
            c = 'x'
        out.append(c)
    return out


def rc(seq):
    return [comp(c) for c in reversed(seq)]


def show_snps(recs, refs, qrys):
    # per-alignment snp lists
    per = []
    for a in recs:
        lr, lq = a['lr'], a['lq']
        dirR, dirQ = a['er'] < a['sr'], a['eq'] < a['sq']
        loR, hiR = min(a['sr'], a['er']), max(a['sr'], a['er'])
        loQ, hiQ = min(a['sq'], a['eq']), max(a['sq'], a['eq'])
        R = [None] + (rc(norm_seq(refs[a['idr']])) if dirR else norm_seq(refs[a['idr']]))
        Q = [None] + (rc(norm_seq(qrys[a['idq']])) if dirQ else norm_seq(qrys[a['idq']]))
        fR = -1 if dirR else 1
        fQ = -1 if dirQ else 1
        sR, eR = (lr - hiR + 1, lr - loR + 1) if dirR else (loR, hiR)
        sQ, eQ = (lq - hiQ + 1, lq - loQ + 1) if dirQ else (loQ, hiQ)

        def N(c, l, f):
            return l - c + 1 if f < 0 else c

        rpos, qpos, remain = sR, sQ, eR - sR + 1
        snps = []
        for d in a['deltas'] + [0]:
            if d == 0:
                for _ in range(remain):
                    rpos += 1
                    qpos += 1
                    if R[rpos - 1] != Q[qpos - 1] and not iupac_ok(R[rpos - 1], Q[qpos - 1]):
                        snps.append([N(rpos - 1, lr, fR), N(qpos - 1, lq, fQ), R[rpos - 1].upper(), Q[qpos - 1].upper()])
                break
            sign = 1 if d > 0 else -1
            dl = abs(d)
            i = 1
            while i < dl:
                rpos += 1
                qpos += 1
                if R[rpos - 1] != Q[qpos - 1] and not iupac_ok(R[rpos - 1], Q[qpos - 1]):
                    snps.append([N(rpos - 1, lr, fR), N(qpos - 1, lq, fQ), R[rpos - 1].upper(), Q[qpos - 1].upper()])
                i += 1
            if sign > 0:
                pR = N(rpos, lr, fR)
                pQ = N(qpos - 1, lq, fQ) if fQ > 0 else N(qpos, lq, fQ)
                snps.append([pR, pQ, R[rpos].upper(), '.'])
                rpos += 1
                remain -= i
            else:
                pQ = N(qpos, lq, fQ)
                pR = N(rpos - 1, lr, fR) if fR > 0 else N(rpos, lr, fR)
                snps.append([pR, pQ, '.', Q[qpos].upper()])
                qpos += 1
                remain -= i - 1
        snps.sort(key=lambda s: (s[0], s[1]))
        for k, s in enumerate(snps):
            b = 1 + min(s[0] - loR, hiR - s[0])
            if k > 0 and s[0] - snps[k - 1][0] < b:
                b = s[0] - snps[k - 1][0]
            if k + 1 < len(snps) and snps[k + 1][0] - s[0] < b:
                b = snps[k + 1][0] - s[0]
            s.append(b)
        per.append((a, snps))
    rcov, qcov = {}, {}
    for a in recs:
        rc_ = rcov.setdefault(a['idr'], [0] * (a['lr'] + 2))
        qc_ = qcov.setdefault(a['idq'], [0] * (a['lq'] + 2))
        for i in range(min(a['sr'], a['er']), max(a['sr'], a['er']) + 1):
            rc_[i] = min(255, rc_[i] + 1)
        for i in range(min(a['sq'], a['eq']), max(a['sq'], a['eq']) + 1):
            qc_[i] = min(255, qc_[i] + 1)
    out = []
    for a, snps in per:
        for s in snps:
            if rcov[a['idr']][s[0]] - 1 == 0 and qcov[a['idq']][s[1]] - 1 == 0:
                out.append((s[2], s[3], s[4]))
    return out


# ------------------------------------------------------------------ dnadiff.pl MakeReport
def report(case, snp_buff=20):
    refs = {i: s for i, s in case['ref']}
    qrys = {i: s for i, s in case['qry']}
    r1 = parse_delta(case['delta1'])
    rm = parse_delta(case['deltaM'])
    rows1, rowsM = coords_rows(r1), coords_rows(rm)
    s1, sM = summarize(rows1), summarize(rowsM)
    rl = {k: len(v) for k, v in refs.items()}
    ql = {k: len(v) for k, v in qrys.items()}
    rABases = qABases = 0
    rA, qA = set(), set()
    rBrk = qBrk = 0
    for (idr, sr, idq, sq, l1, l2, idy, a) in rowsM:
        if rl[idr] > 0 and idr not in rA:
            rA.add(idr)
            rABases += rl[idr]
        if ql[idq] > 0 and idq not in qA:
            qA.add(idq)
            qABases += ql[idq]
        lo, hi = min(a['sr'], a['er']), max(a['sr'], a['er'])
        rBrk += (lo != 1) + (hi != a['lr'])
        lo, hi = min(a['sq'], a['eq']), max(a['sq'], a['eq'])
        qBrk += (lo != 1) + (hi != a['lq'])
    items = build_edgelets(rm, case['flags'])
    out = dict(name=case['name'])
    for side, feats, brk in (('ref', show_diff(items, rl, ql, True), rBrk), ('qry', show_diff(items, rl, ql, False), qBrk)):
        nIns = sIns = nT = sT = inv = rel = trn = 0
        ab = 0
        for f in feats:
            _, typ, s, e, gap, g2, diff, _, _ = f
            ins = gap
            if typ == 'GAP':
                if diff > gap:
                    ins = diff
                if gap <= 0 and g2 <= 0 and diff > 0:
                    nT += 1
                    sT += diff
            if typ != 'DUP' and gap > 0:
                ab += gap
            if ins > 0:
                nIns += 1
                sIns += ins
            inv += typ == 'INV'
            rel += typ == 'JMP'
            trn += typ == 'SEQ'
        out[side] = dict(brk=brk, rel=rel, trn=trn, inv=inv, ins=nIns, insSum=sIns, tins=nT, tinsSum=sT,
                         features=[list(f) for f in feats])
        if side == 'ref':
            rABases -= ab
        else:
            qABases -= ab
    snps = show_snps(r1, refs, qrys)
    cnt, gcnt = {}, {}
    nS = nI = gS = gI = 0
    for r, q, b in snps:
        cnt[r + q] = cnt.get(r + q, 0) + 1
        ind = r == '.' or q == '.'
        nI += ind
        nS += not ind
        if b >= snp_buff:
            gcnt[r + q] = gcnt.get(r + q, 0) + 1
            gI += ind
            gS += not ind
    out.update(
        refSeqs=len(refs), qrySeqs=len(qrys), refASeqs=len(rA), qryASeqs=len(qA),
        refBases=sum(rl.values()), qryBases=sum(ql.values()), refABases=rABases, qryABases=qABases,
        one=s1, many=sM, snps=nS, indels=nI, gsnps=gS, gindels=gI, counts=cnt, gcounts=gcnt,
        unref=sorted(set(refs) - rA), unqry=sorted(set(qrys) - qA))
    return out


if __name__ == '__main__':
    src = open(sys.argv[1]) if len(sys.argv) > 1 else sys.stdin
    for line in src:
        line = line.strip()
        if line:
            print(json.dumps(report(json.loads(line)), sort_keys=True))
