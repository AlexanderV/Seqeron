#!/usr/bin/env python3
"""Independent Python transcription of MUMmer 4 `show-snps` (src/tigr/show-snps.cc FindSNPs/CheckSNPs/PrintHuman/PrintTabular,
include/mummer/delta.hh, src/tigr/delta.cc build/loadSequences, src/tigr/tigrinc.cc CompareIUPAC/Reverse_Complement), nucmer data type.
It works on delta TEXT + FASTA text (it never sees the C# objects). `gen N` writes N generated cases (random planted alignments with
SNPs, indels, N, IUPAC symbols, reverse alignments, overlapping alignments) with the expected show-snps text for several flag sets
as JSON lines:  show_snps_oracle.py gen <seed0> <count> > show_snps_cases.jsonl
Source opened: raw.githubusercontent.com/mummer4/mummer master src/tigr/show-snps.cc, delta.cc, include/mummer/delta.hh."""
import json
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from libstdcxx_sort import std_sort

# tigrinc.cc IUPAC complement / bit table (lower case, as Read_String lower-cases)
COMP = {'a': 't', 't': 'a', 'c': 'g', 'g': 'c', 'r': 'y', 'y': 'r', 's': 's', 'w': 'w', 'm': 'k', 'k': 'm', 'b': 'v', 'v': 'b',
        'd': 'h', 'h': 'd', 'n': 'n', 'x': 'x'}
# CompareIUPAC: ambiguity sets (tigrinc.cc table; n and u read 0, x/n wildcards handled before)
SETS = {'a': 1, 'c': 2, 'g': 4, 't': 8, 'r': 5, 'y': 10, 's': 6, 'w': 9, 'm': 3, 'k': 12, 'b': 14, 'v': 7, 'd': 13, 'h': 11}


def mask(c):
    return SETS.get(c, 0)


def cmp_iupac(x, y):
    x, y = x.lower(), y.lower()
    if x in 'nx' or y in 'nx':
        return True
    return (mask(x) & mask(y)) != 0


def read_fasta(text):
    out, name, buf = {}, None, []
    for line in text.split('\n'):
        if line.startswith('>'):
            if name is not None:
                out[name] = ''.join(buf)
            name, buf = line[1:].split()[0], []
        elif line.strip():
            buf.append(line.strip())
    if name is not None:
        out[name] = ''.join(buf)
    return out


def norm_seq(s):
    # Read_String: letters lower-cased, '*' kept, everything else -> 'x'
    return ''.join(c.lower() if c.isascii() and c.isalpha() else ('*' if c == '*' else 'x') for c in s)


def rev_comp(s):
    return ''.join(COMP.get(c, c) for c in reversed(s))


def parse_delta(text):
    lines = text.split('\n')
    refpath, qrypath = lines[0].split(' ')[:2]
    assert lines[1] == 'NUCMER'
    recs, i = [], 2
    while i < len(lines):
        ln = lines[i]
        if not ln:
            i += 1
            continue
        assert ln.startswith('>')
        idr, idq, lr, lq = ln[1:].split(' ')
        i += 1
        while i < len(lines) and lines[i] and not lines[i].startswith('>'):
            sR, eR, sQ, eQ, err, sim, stp = map(int, lines[i].split(' '))
            i += 1
            d = []
            while True:
                v = int(lines[i]); i += 1
                if v == 0:
                    break
                d.append(v)
            recs.append(dict(idR=idr, idQ=idq, lenR=int(lr), lenQ=int(lq), sR=sR, eR=eR, sQ=sQ, eQ=eQ, delta=d))
    return refpath, qrypath, recs


def show_snps(delta_text, ref_fa, qry_fa, o):
    refpath, qrypath, recs = parse_delta(delta_text)
    R0 = {k: norm_seq(v) for k, v in read_fasta(ref_fa).items()}
    Q0 = {k: norm_seq(v) for k, v in read_fasta(qry_fa).items()}
    ctx = o.get('x', 0)
    sortq = o.get('q', False) and not o.get('r', False)
    edges = []
    for r in recs:
        dirR = 'rev' if r['eR'] < r['sR'] else 'fwd'
        dirQ = 'rev' if r['eQ'] < r['sQ'] else 'fwd'
        e = dict(r)
        e.update(loR=min(r['sR'], r['eR']), hiR=max(r['sR'], r['eR']), loQ=min(r['sQ'], r['eQ']), hiQ=max(r['sQ'], r['eQ']),
                 dirR=dirR, dirQ=dirQ, snps=[])
        edges.append(e)

    def RevC(c, l): return l - c + 1

    def Norm(c, l, f): return RevC(c, l) if f < 0 else c

    for e in edges:
        lenR, lenQ = e['lenR'], e['lenQ']
        assert len(R0[e['idR']]) == lenR and len(Q0[e['idQ']]) == lenQ
        if e['dirR'] == 'rev':
            sR, eR, frameR = RevC(e['hiR'], lenR), RevC(e['loR'], lenR), -1
            R = ' ' + rev_comp(R0[e['idR']])
        else:
            sR, eR, frameR = e['loR'], e['hiR'], 1
            R = ' ' + R0[e['idR']]
        if e['dirQ'] == 'rev':
            sQ, eQ, frameQ = RevC(e['hiQ'], lenQ), RevC(e['loQ'], lenQ), -1
            Q = ' ' + rev_comp(Q0[e['idQ']])
        else:
            sQ, eQ, frameQ = e['loQ'], e['hiQ'], 1
            Q = ' ' + Q0[e['idQ']]
        rpos, qpos, remain = sR, sQ, eR - sR + 1
        snps = e['snps']

        def ctxs(S, pos, alen, ch):
            out = []
            for k in range(pos - ctx - 1, pos + ctx):
                if k < 1 or k > alen:
                    out.append('-')
                elif k == pos - 1:
                    out.append(ch)
                else:
                    out.append(S[k].upper())
            return ''.join(out)

        def sub():
            cr, cq = R[rpos - 1].upper(), Q[qpos - 1].upper()
            return dict(pR=Norm(rpos - 1, lenR, frameR), pQ=Norm(qpos - 1, lenQ, frameQ), cR=cr, cQ=cq,
                        xR=ctxs(R, rpos, lenR, cr), xQ=ctxs(Q, qpos, lenQ, cq), e=e, frmR=frameR, frmQ=frameQ)

        for d in e['delta']:
            sign = 1 if d > 0 else -1
            delta = abs(d)
            for i in range(1, delta):
                a, b = R[rpos], Q[qpos]
                rpos += 1
                qpos += 1
                if a != b and not cmp_iupac(a, b):
                    snps.append(sub())
            i = delta
            s = dict(e=e, frmR=frameR, frmQ=frameQ)
            xr = [('-' if k < 1 else R[k].upper()) for k in range(rpos - ctx, rpos)]
            xq = [('-' if k < 1 else Q[k].upper()) for k in range(qpos - ctx, qpos)]
            rctx, qctx = rpos, qpos
            if sign > 0:
                s['pR'] = Norm(rpos, lenR, frameR)
                s['pQ'] = Norm(qpos - 1, lenQ, frameQ) if frameQ > 0 else Norm(qpos, lenQ, frameQ)
                s['cR'] = R[rpos].upper()
                rpos += 1
                s['cQ'] = '.'
                remain -= i
                rctx += 1
            else:
                s['pQ'] = Norm(qpos, lenQ, frameQ)
                s['pR'] = Norm(rpos - 1, lenR, frameR) if frameR > 0 else Norm(rpos, lenR, frameR)
                s['cR'] = '.'
                s['cQ'] = Q[qpos].upper()
                qpos += 1
                remain -= i - 1
                qctx += 1
            xr.append(s['cR'])
            while rctx < rpos + ctx:
                xr.append('-' if rctx > lenR else R[rctx].upper())
                rctx += 1
            xq.append(s['cQ'])
            while qctx < qpos + ctx:
                xq.append('-' if qctx > lenQ else Q[qctx].upper())
                qctx += 1
            s['xR'], s['xQ'] = ''.join(xr), ''.join(xq)
            snps.append(s)
        for _ in range(remain):
            a, b = R[rpos], Q[qpos]
            rpos += 1
            qpos += 1
            if a != b and not cmp_iupac(a, b):
                snps.append(sub())
        if not sortq:
            snps.sort(key=lambda s: (s['pR'], s['pQ']))
            for k, s in enumerate(snps):
                s['buff'] = 1 + min(s['pR'] - e['loR'], e['hiR'] - s['pR'])
                if k > 0 and s['pR'] - snps[k - 1]['pR'] < s['buff']:
                    s['buff'] = s['pR'] - snps[k - 1]['pR']
                if k + 1 < len(snps) and snps[k + 1]['pR'] - s['pR'] < s['buff']:
                    s['buff'] = snps[k + 1]['pR'] - s['pR']
        else:
            snps.sort(key=lambda s: (s['pQ'], s['pR']))
            for k, s in enumerate(snps):
                s['buff'] = 1 + min(s['pQ'] - e['loQ'], e['hiQ'] - s['pQ'])
                if k > 0 and s['pQ'] - snps[k - 1]['pQ'] < s['buff']:
                    s['buff'] = s['pQ'] - snps[k - 1]['pQ']
                if k + 1 < len(snps) and snps[k + 1]['pQ'] - s['pQ'] < s['buff']:
                    s['buff'] = snps[k + 1]['pQ'] - s['pQ']

    # CheckSNPs
    rcov, qcov = {}, {}
    for e in edges:
        rc = rcov.setdefault(e['idR'], [0] * (e['lenR'] + 2))
        qc = qcov.setdefault(e['idQ'], [0] * (e['lenQ'] + 2))
        for i in range(e['loR'], e['hiR'] + 1):
            rc[i] = min(rc[i] + 1, 255)
        for i in range(e['loQ'], e['hiQ'] + 1):
            qc[i] = min(qc[i] + 1, 255)
    allsnps = []
    for e in edges:
        for s in e['snps']:
            rc, qc = rcov[e['idR']], qcov[e['idQ']]
            s['conR'] = rc[s['pR']] - 1 if 1 <= s['pR'] < len(rc) else -1
            s['conQ'] = qc[s['pQ']] - 1 if 1 <= s['pQ'] < len(qc) else -1
            if (not o.get('C', False) or (s['conR'] == 0 and s['conQ'] == 0)) and \
                    (not o.get('I', False) or (s['cR'] != '.' and s['cQ'] != '.')):
                allsnps.append(s)
    # main(): collected in graph order (reference nodes by id, edges / edgelets in delta order), then std::sort (libstdc++ order of equal keys, R20b)
    allsnps.sort(key=lambda s: s['e']['idR'].encode())  # stable: std::map<string> order of the reference nodes
    if sortq:
        std_sort(allsnps, lambda a, b: (a['e']['idQ'].encode(), a['pQ'], a['e']['idR'].encode(), a['pR']) < (b['e']['idQ'].encode(), b['pQ'], b['e']['idR'].encode(), b['pR']))
    else:
        std_sort(allsnps, lambda a, b: (a['e']['idR'].encode(), a['pR'], a['e']['idQ'].encode(), a['pQ']) < (b['e']['idR'].encode(), b['pR'], b['e']['idQ'].encode(), b['pQ']))

    conflict = not o.get('C', False)
    out = []
    ctxw = 2 * ctx + 1
    ctxc = max(ctxw, 7)
    if not o.get('H', False):
        out.append('%s %s\nNUCMER\n\n' % (refpath, qrypath))
        if o.get('T', False):
            out.append('%s\t%s\t%s\t%s\t' % ('[P1]', '[SUB]', '[SUB]', '[P2]'))
            out.append('%s\t%s\t' % ('[BUFF]', '[DIST]'))
            if conflict: out.append('%s\t%s\t' % ('[R]', '[Q]'))
            if o.get('l'): out.append('%s\t%s\t' % ('[LEN R]', '[LEN Q]'))
            if ctx: out.append('%s\t%s\t' % ('[CTX R]', '[CTX Q]'))
            out.append('[FRM]\t')
            out.append('[TAGS]\n')
        else:
            out.append('%8s  %5s  %-8s  | ' % ('[P1]', '[SUB]', '[P2]'))
            out.append('%8s %8s  | ' % ('[BUFF]', '[DIST]'))
            if conflict: out.append('%4s %4s  | ' % ('[R]', '[Q]'))
            if o.get('l'): out.append('%8s %8s  | ' % ('[LEN R]', '[LEN Q]'))
            if ctx:
                out.append(' ' * (ctxc - 7) + ' [CTX R]  ' + ' ' * (ctxc - 7) + '[CTX Q]  | ')
            out.append('%5s  ' % '[FRM]')
            out.append('[TAGS]')
            out.append('\n')
            if conflict: out.append('=============')
            if o.get('l'): out.append('=====================')
            if ctx: out.append('=' * (2 * ctxc + 7))
            out.append('=================================' '==================================\n')
    for s in allsnps:
        e = s['e']
        distR = s['pR'] if s['pR'] < e['lenR'] - s['pR'] + 1 else e['lenR'] - s['pR'] + 1
        distQ = s['pQ'] if s['pQ'] < e['lenQ'] - s['pQ'] + 1 else e['lenQ'] - s['pQ'] + 1
        dist = distR if distR < distQ else distQ
        if o.get('T', False):
            out.append('%d\t%s\t%s\t%d\t' % (s['pR'], s['cR'], s['cQ'], s['pQ']))
            out.append('%d\t%d\t' % (s['buff'], dist))
            if conflict: out.append('%d\t%d\t' % (s['conR'], s['conQ']))
            if o.get('l'): out.append('%d\t%d\t' % (e['lenR'], e['lenQ']))
            if ctx: out.append('%s\t%s\t' % (s['xR'], s['xQ']))
            out.append('%d\t%d\t' % (s['frmR'], s['frmQ']))
            out.append('%s\t%s\n' % (e['idR'], e['idQ']))
        else:
            out.append('%8d   %s %s   %-8d  | ' % (s['pR'], s['cR'], s['cQ'], s['pQ']))
            out.append('%8d %8d  | ' % (s['buff'], dist))
            if conflict: out.append('%4d %4d  | ' % (s['conR'], s['conQ']))
            if o.get('l'): out.append('%8d %8d  | ' % (e['lenR'], e['lenQ']))
            if ctx:
                out.append(' ' * (ctxc - ctxw) + ' %s  ' % s['xR'] + ' ' * (ctxc - ctxw) + '%s  | ' % s['xQ'])
            out.append('%2d %2d  ' % (s['frmR'], s['frmQ']))
            out.append('%s\t%s\n' % (e['idR'], e['idQ']))
    return ''.join(out)


# ---------------------------------------------------------------- generator
OPTSETS = [{}, {'C': True, 'T': True, 'H': True}, {'q': True, 'l': True, 'x': 3}, {'I': True, 'x': 2, 'T': True}, {'r': True, 'T': True, 'l': True, 'x': 1},
           {'q': True, 'C': True, 'I': True, 'x': 5, 'H': True}]


def rnd(r, n, amb=0.0):
    out = []
    for _ in range(n):
        x = r.random()
        if x < amb * 0.4: out.append('N')
        elif x < amb * 0.8: out.append(r.choice('RYSWKMBDHV'))
        elif x < amb: out.append(r.choice('acgtn'))
        else: out.append(r.choice('ACGT'))
    return ''.join(out)


def rc_s(s):
    comp = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'R': 'Y', 'Y': 'R', 'S': 'S', 'W': 'W', 'K': 'M', 'M': 'K', 'B': 'V', 'V': 'B',
            'D': 'H', 'H': 'D', 'N': 'N', 'a': 't', 'c': 'g', 'g': 'c', 't': 'a', 'n': 'n'}
    return ''.join(comp[c] for c in reversed(s))


def plant(r, refseq, rs, re_, snp, ind):
    """edit script over refseq[rs-1:re] -> (query segment, delta list, ops count)."""
    q, delta, run = [], [], 0
    i = rs - 1
    while i < re_:
        x = r.random()
        if x < snp:
            c = refseq[i]
            q.append(r.choice([b for b in 'ACGTNRYacgt' if b != c]))
            run += 1
            i += 1
        elif x < snp + ind / 2:        # deletion in query: ref base skipped, positive delta (consecutive indels allowed)
            if i < re_ - 1:
                delta.append(run + 1)
                run = 0
                i += 1
            else:
                q.append(refseq[i]); run += 1; i += 1
        elif x < snp + ind:            # insertion in query: negative delta
            delta.append(-(run + 1))
            run = 0
            q.append(r.choice('ACGT'))
        else:
            q.append(refseq[i]); run += 1; i += 1
    return ''.join(q), delta


def case(seed):
    r = random.Random(seed)
    refs = {'r%d' % k: rnd(r, r.randint(400, 900), amb=0.01) for k in range(r.randint(1, 3))}
    rids = sorted(refs)
    qry, alns = {}, []
    for qi in range(r.randint(1, 3)):
        qid = 'q%d' % qi
        contig = rnd(r, r.randint(20, 60))
        pieces = []
        nal = r.randint(1, 3)
        cur = contig
        spans = []
        for _ in range(nal):
            rid = r.choice(rids)
            L = len(refs[rid])
            rs = r.randint(2, L - 120)
            re_ = min(L, rs + r.randint(100, 300))
            seg, delta = plant(r, refs[rid], rs, re_, r.choice([0.0, 0.02, 0.05]), r.choice([0.0, 0.01, 0.03]))
            # the delta must account for the ref span; the generator guarantees rs..re consumed
            rev = r.random() < 0.35
            pre = rnd(r, r.randint(0, 30))
            if rev:
                piece = rc_s(seg)
            else:
                piece = seg
            spans.append((rid, rs, re_, delta, rev, len(cur) + len(pre), len(seg)))
            cur = cur + pre + piece
        cur = cur + rnd(r, r.randint(0, 30))
        qry[qid] = cur
        for rid, rs, re_, delta, rev, off, qlen in spans:
            # off: 0-based offset of the planted piece in the contig
            if rev:
                lo, hi = off + 1, off + qlen
                alns.append(dict(ref=rid, qry=qid, rs=rs, re=re_, qs=hi, qe=lo, delta=delta))
            else:
                alns.append(dict(ref=rid, qry=qid, rs=rs, re=re_, qs=off + 1, qe=off + qlen, delta=delta))
    # a few reference-reversed alignments (dirR) are produced by reversing the entry
    if r.random() < 0.15:
        a = alns[0]
        a['rs'], a['re'] = a['re'], a['rs']
        a['qs'], a['qe'] = a['qe'], a['qs']
    return refs, qry, alns


def delta_text(refs, qry, alns):
    out = ['ref.fa qry.fa\nNUCMER\n']
    # nucmer order: grouped by (ref,qry) pairs in input order of first appearance
    seen = []
    for a in alns:
        k = (a['ref'], a['qry'])
        if k not in seen:
            seen.append(k)
    lines = ['ref.fa qry.fa', 'NUCMER']
    for k in seen:
        lines.append('>%s %s %d %d' % (k[0], k[1], len(refs[k[0]]), len(qry[k[1]])))
        for a in alns:
            if (a['ref'], a['qry']) == k:
                lines.append('%d %d %d %d 0 0 0' % (a['rs'], a['re'], a['qs'], a['qe']))
                lines.extend(str(d) for d in a['delta'])
                lines.append('0')
    return '\n'.join(lines) + '\n'


def fasta(d):
    return ''.join('>%s\n%s\n' % (k, v) for k, v in d.items())


def gen(seed0, n):
    for s in range(seed0, seed0 + n):
        refs, qry, alns = case(s)
        # skip cases whose planted delta does not fit the ref span (generator invariant)
        ok = True
        for a in alns:
            lo, hi = min(a['rs'], a['re']), max(a['rs'], a['re'])
            ql = abs(a['qe'] - a['qs']) + 1
            ins = sum(1 for d in a['delta'] if d < 0)
            dele = sum(1 for d in a['delta'] if d > 0)
            if (hi - lo + 1) - dele + ins != ql:
                ok = False
        if not ok:
            continue
        dt = delta_text(refs, qry, alns)
        res = []
        for o in OPTSETS:
            res.append(show_snps(dt, fasta(refs), fasta(qry), o))
        print(json.dumps(dict(name='ss%d' % s, ref=list(refs.items()), qry=list(qry.items()), alns=alns, opts=OPTSETS, expected=res,
                              delta=dt), separators=(',', ':')))


if __name__ == '__main__':
    if sys.argv[1] == 'gen':
        gen(int(sys.argv[2]), int(sys.argv[3]))
