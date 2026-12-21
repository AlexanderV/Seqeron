#!/usr/bin/env python3
"""Independent oracle for MUMmer 4.0.1 show-coords and show-aligns (src/tigr/show-coords.cc, show-aligns.cc, delta.cc DeltaAlignment_t::read).

A transcription of the C++ text read via curl (nothing downloaded was compiled or run). It does not use the C# code: the delta files are random,
the expected stdout is computed here. Float arithmetic follows C (every float operation rounded to binary32, double expressions rounded to float on
assignment), printf formats come from Python's %-operator (exact binary value, round-half-even), rand()/srand() are the libc ones (ctypes).

std::sort: libstdc++ introsort (libstdcxx_sort.std_sort), so ties order as in a gcc build at any size.

usage: show_coords_oracle.py <out.jsonl> <seed> <sw_alignscore.hh> <translate.hh>
"""
import ctypes
import json
import random
import struct
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from libstdcxx_sort import std_sort  # noqa: E402

LIBC = ctypes.CDLL(None)
LIBC.srand.argtypes = [ctypes.c_uint]
LIBC.rand.restype = ctypes.c_int


def f32(x):
    return struct.unpack('f', struct.pack('f', x))[0]


def revC2(c, n):
    return n - c + 1


def revC(c, n):
    assert n - c + 1 > 0
    return n - c + 1


# ---------------------------------------------------------------- delta reader (delta.cc)
class Align:
    pass


def read_delta(text):
    tok = text.split()
    p = 0
    ref_path, qry_path, dtype = tok[0], tok[1], tok[2]
    p = 3
    assert dtype in ('NUCMER', 'PROMER')
    promer = dtype == 'PROMER'
    while p < len(tok) and not tok[p].startswith('>'):
        p += 1
    recs = []
    while p < len(tok):
        t = tok[p]
        p += 1
        if len(t) > 1:
            idR = t[1:]
        else:
            idR = tok[p]
            p += 1
        idQ, lenR, lenQ = tok[p], int(tok[p + 1]), int(tok[p + 2])
        p += 3
        aligns = []
        while p < len(tok) and not tok[p].startswith('>'):
            a = Align()
            a.sR, a.eR, a.sQ, a.eQ, idyc, simc, stpc = [int(x) for x in tok[p:p + 7]]
            p += 7
            total = f32(abs(a.eR - a.sR) + 1.0)
            if promer:
                total = f32(total / 3.0)
            a.deltas = []
            while True:
                d = int(tok[p])
                p += 1
                if d == 0:
                    break
                if d < 0:
                    total = f32(total + 1.0)
                a.deltas.append(d)
            q = f32(f32(total - f32(idyc)) / total)
            a.idy = f32(q * 100.0)
            q = f32(f32(total - f32(simc)) / total)
            a.sim = f32(q * 100.0)
            a.stp = f32(f32(stpc) / (total * 2.0) * 100.0)
            aligns.append(a)
        recs.append((idR, idQ, lenR, lenQ, aligns))
    return ref_path, qry_path, dtype, recs


# ---------------------------------------------------------------- show-coords
class S:
    pass


def show_coords(text, opt, date='Jan 01 2000'):
    warn = []
    o = dict(b=False, k=False, B=False, d=False, T=False, H=True, q=False, r=False, g=False, G=False, c=False, l=False, o=False, w=False, I=0.0, L=0)
    o.update(opt)
    isBrief, isKnockout, isBtab, isShowDir, isPrintTabular, isPrintHeader = o['b'], o['k'], o['B'], o['d'], o['T'], o['H']
    isSortByQuery, isSortByReference, isLAS, isWLAS = o['q'], o['r'], o['g'] or o['G'], o['G']
    isShowCoverage, isShowSeqLens, isAnnotateOverlaps, isShowWarnings = o['c'], o['l'], o['o'], o['w']
    idyCutoff = f32(o['I'])
    lenCutoff = o['L']
    if isShowWarnings and isAnnotateOverlaps:
        warn.append('WARNING: -o and -w are mutually exclusive, -w ignored')
        isShowWarnings = False
    if isWLAS or isShowWarnings:
        warn.append('WARNING: hidden option used, I hope you know what you are doing')
    if isLAS and (not isSortByReference and not isSortByQuery):
        warn.append('WARNING: -g option requires -r or -q, using -r')
        isSortByReference = True
    if isBtab and (not isPrintHeader or isShowCoverage or isShowSeqLens or isPrintTabular or isShowWarnings or isBrief or isAnnotateOverlaps):
        warn.append('WARNING: the options -bdHcloTw are all ignored for btab')
        isPrintHeader = isShowCoverage = isShowSeqLens = isPrintTabular = isShowWarnings = isBrief = isAnnotateOverlaps = False
    if isBrief and (isKnockout or isLAS):
        warn.append('WARNING: -k and -g have no effect when used with -b, -k and -g ignored')
        isKnockout = False
        isLAS = False
    if isSortByReference and isSortByQuery:
        warn.append('WARNING: both -r and -q were passed, -q ignored')
    isAnnotation = isShowWarnings or isAnnotateOverlaps

    LIBC.srand(o.get('seed', 1))
    ref_path, qry_path, dtype, recs = read_delta(text)
    promer = dtype == 'PROMER'
    stats = []
    for idR, idQ, lenR, lenQ, aligns in recs:
        for a in aligns:
            c = S()
            c.SeqLenA, c.SeqLenB, c.IdA, c.IdB = lenR, lenQ, idR, idQ
            c.sA, c.eA, c.sB, c.eB = a.sR, a.eR, a.sQ, a.eQ
            c.Idy, c.Sim, c.Stp = a.idy, a.sim, a.stp
            c.annot = ''
            c.isLAS = False
            if c.Idy < idyCutoff:
                continue
            if c.Idy > 99.99 and c.Idy != 100:
                c.Idy = f32(99.99)
            if c.Sim > 99.99 and c.Sim != 100:
                c.Sim = f32(99.99)
            if c.Stp > 99.99 and c.Stp != 100:
                c.Stp = f32(99.99)
            if c.Stp < 0.01 and c.Stp != 0:
                c.Stp = f32(0.01)
            if abs(c.sA - c.eA) + 1 < lenCutoff or abs(c.sB - c.eB) + 1 < lenCutoff:
                continue
            sA, eA, sB, eB = c.sA, c.eA, c.sB, c.eB
            frameA = frameB = 1
            if sA > eA:
                sA, eA = revC(sA, c.SeqLenA), revC(eA, c.SeqLenA)
                frameA += 3
            if sB > eB:
                sB, eB = revC(sB, c.SeqLenB), revC(eB, c.SeqLenB)
                frameB += 3
            if isBrief:
                c.FrameA = -(frameA - 3) if frameA > 3 else frameA
                c.FrameB = -(frameB - 3) if frameB > 3 else frameB
                stats.append(c)
                continue
            if not promer:
                assert frameA == 1 and frameB in (1, 4)
            else:
                frameA += (sA + 2) % 3
                frameB += (sB + 2) % 3
                if o.get('aa'):
                    c.sA, c.eA, c.sB, c.eB = (sA + 2) // 3, eA // 3, (sB + 2) // 3, eB // 3
            c.FrameA = -(frameA - 3) if frameA > 3 else frameA
            c.FrameB = -(frameB - 3) if frameB > 3 else frameB
            stats.append(c)

    if isKnockout and not promer:
        warn.append('WARNING: -k only applies to PROmer data, -k ignored')
        isKnockout = False
    if promer:
        isShowDir = True
    if isBrief or isKnockout:
        simplify(stats, isBrief, isKnockout)
    if isLAS:
        flag_las(stats, isWLAS)
    if isSortByReference:
        std_sort(stats, lambda x, y: (x.IdA.encode(), x.sA, x.IdB.encode(), x.sB) < (y.IdA.encode(), y.sA, y.IdB.encode(), y.sB))
    elif isSortByQuery:
        std_sort(stats, lambda x, y: (x.IdB.encode(), x.sB, x.IdA.encode(), x.sA) < (y.IdB.encode(), y.sB, y.IdA.encode(), y.sA))
    if isShowWarnings:
        gen_warnings(stats)
    if isAnnotateOverlaps:
        annotate(stats)

    out = []
    tname = 'PROMER' if promer else 'NUCMER'
    if isBtab:
        for s in stats:
            if s.sA < 0:
                continue
            ln = abs(s.eB - s.sB) + 1
            out.append('%s\t%s\t%d\t%s\t%s\t%s\t' % (s.IdB, date, s.SeqLenB, tname, ref_path, s.IdA))
            out.append('%d\t%d\t%d\t%d\t%f\t%f\t%d\t0\t0\tNULL\t' % (s.sB, s.eB, s.sA, s.eA, s.Idy, s.Sim, ln))
            out.append('%d\t%s\t%d\t0\t0\n' % (0 if not promer else s.FrameA, 'Minus' if s.FrameB < 0 else 'Plus', s.SeqLenA))
        return ''.join(out), warn
    if isPrintTabular:
        if isPrintHeader:
            out.append('%s %s\n%s\n\n' % (ref_path, qry_path, tname))
            out.append('[S1]\t[E1]\t[S2]\t[E2]\t[LEN 1]\t[LEN 2]\t')
            if not isBrief:
                out.append('[% IDY]\t')
                if promer:
                    out.append('[% SIM]\t[% STP]\t')
            if isShowSeqLens:
                out.append('[LEN R]\t[LEN Q]\t')
            if isShowCoverage:
                out.append('[COV R]\t[COV Q]\t')
            if not isBrief and isShowDir:
                out.append('[FRM]\t')
            out.append('[TAGS]\n')
        for s in stats:
            if s.sA < 0:
                continue
            l1, l2 = abs(s.eA - s.sA) + 1, abs(s.eB - s.sB) + 1
            covA = f32(f32(f32(l1) / f32(s.SeqLenA)) * 100.0)
            covB = f32(f32(f32(l2) / f32(s.SeqLenB)) * 100.0)
            out.append('%d\t%d\t%d\t%d\t%d\t%d\t' % (s.sA, s.eA, s.sB, s.eB, l1, l2))
            if not isBrief:
                out.append('%.2f\t' % s.Idy)
                if promer:
                    out.append('%.2f\t%.2f\t' % (s.Sim, s.Stp))
            if isShowSeqLens:
                out.append('%d\t%d\t' % (s.SeqLenA, s.SeqLenB))
            if isShowCoverage:
                out.append('%.2f\t%.2f\t' % (covA, covB))
            if not isBrief and isShowDir:
                out.append('%d\t%d\t' % (s.FrameA, s.FrameB))
            out.append('%s\t%s' % (s.IdA, s.IdB))
            if isAnnotation:
                out.append('\t%s' % s.annot)
            out.append('\n')
        return ''.join(out), warn
    if isPrintHeader:
        out.append('%s %s\n%s\n\n' % (ref_path, qry_path, tname))
        out.append('%8s %8s  | ' % ('[S1]', '[E1]'))
        out.append('%8s %8s  | ' % ('[S2]', '[E2]'))
        out.append('%8s %8s  | ' % ('[LEN 1]', '[LEN 2]'))
        if not isBrief:
            out.append('%8s ' % '[% IDY]')
            if promer:
                out.append('%8s %8s ' % ('[% SIM]', '[% STP]'))
            out.append(' | ')
        if isShowSeqLens:
            out.append('%8s %8s  | ' % ('[LEN R]', '[LEN Q]'))
        if isShowCoverage:
            out.append('%8s %8s  | ' % ('[COV R]', '[COV Q]'))
        if not isBrief and isShowDir:
            out.append('%5s  ' % '[FRM]')
        out.append('[TAGS]\n')
        if isShowSeqLens:
            out.append('=' * 21)
        if isShowCoverage:
            out.append('=' * 21)
        if not isBrief:
            out.append('=' * 12)
            if isShowDir:
                out.append('=' * 7)
            if promer:
                out.append('=' * 18)
        out.append('=' * 36 + '=' * 37 + '\n')
    for s in stats:
        if s.sA < 0:
            continue
        l1, l2 = abs(s.eA - s.sA) + 1, abs(s.eB - s.sB) + 1
        covA = f32(f32(f32(l1) / f32(s.SeqLenA)) * 100.0)
        covB = f32(f32(f32(l2) / f32(s.SeqLenB)) * 100.0)
        out.append('%8d %8d  | ' % (s.sA, s.eA))
        out.append('%8d %8d  | ' % (s.sB, s.eB))
        out.append('%8d %8d  | ' % (l1, l2))
        if not isBrief:
            out.append('%8.2f ' % s.Idy)
            if promer:
                out.append('%8.2f %8.2f ' % (s.Sim, s.Stp))
            out.append(' | ')
        if isShowSeqLens:
            out.append('%8d %8d  | ' % (s.SeqLenA, s.SeqLenB))
        if isShowCoverage:
            out.append('%8.2f %8.2f  | ' % (covA, covB))
        if not isBrief and isShowDir:
            out.append('%2d %2d  ' % (s.FrameA, s.FrameB))
        out.append('%s\t%s' % (s.IdA, s.IdB))
        if isAnnotation:
            out.append('\t%s' % s.annot)
        out.append('\n')
    return ''.join(out), warn


def simplify(stats, isBrief, isKnockout):
    sp = 0
    n = len(stats)
    while sp < n:
        sep = sp
        while sep < n:
            if stats[sp].IdA != stats[sep].IdA or stats[sp].IdB != stats[sep].IdB:
                break
            e = stats[sep]
            if e.FrameA < 0:
                e.sA, e.eA = e.eA, e.sA
            if e.FrameB < 0:
                e.sB, e.eB = e.eB, e.sB
            if isBrief:
                e.FrameA = e.FrameB = 1
            sep += 1
        part = stats[sp:sep]
        std_sort(part, lambda x, y: x.sA < y.sA)
        stats[sp:sep] = part
        while sp < sep:
            p = stats[sp]
            if p.sA >= 0:
                si = sp + 1
                while si < sep:
                    q = stats[si]
                    if q.sA > p.eA:
                        break
                    if isBrief:
                        if q.sB <= p.eB and q.eB >= p.sB:
                            p.sA = min(p.sA, q.sA)
                            p.sB = min(p.sB, q.sB)
                            p.eA = max(p.eA, q.eA)
                            p.eB = max(p.eB, q.eB)
                            q.sA *= -1
                    elif isKnockout:
                        if (p.FrameA * p.FrameB) * (q.FrameA * q.FrameB) < 0:
                            si += 1
                            continue
                        lenA, lenAi = p.eA - p.sA + 1, q.eA - q.sA + 1
                        lenB, lenBi = p.eB - p.sB + 1, q.eB - q.sB + 1
                        olapA = p.eA - q.sA + 1
                        olapB = p.eB - p.sB + 1
                        tmp = p.eB - q.eB
                        if tmp > 0:
                            olapB -= tmp
                        tmp = q.sB - p.sB
                        if tmp > 0:
                            olapB -= tmp
                        if f32(olapA / f32(min(lenA, lenAi))) >= f32(0.5) and f32(olapB / f32(min(lenB, lenBi))) >= f32(0.5):
                            if p.Sim > q.Sim and f32(f32(lenA) / f32(lenAi)) >= f32(0.75) and f32(f32(lenB) / f32(lenBi)) >= f32(0.75):
                                q.sA *= -1
                            else:
                                p.sA *= -1
                                break
                    si += 1
                if p.sA > 0 and p.FrameA < 0:
                    p.sA, p.eA = p.eA, p.sA
                if p.sA > 0 and p.FrameB < 0:
                    p.sB, p.eB = p.eB, p.sB
            sp += 1


def flag_las(stats, isWLAS):
    sp = 0
    n_all = len(stats)
    while sp < n_all:
        las = []
        sep = sp
        while sep < n_all:
            e = stats[sep]
            if stats[sp].IdA != e.IdA or stats[sp].IdB != e.IdB:
                break
            e.isLAS = False
            sep += 1
            if e.sA < 0:
                continue
            if e.FrameA < 0:
                e.sA, e.eA = e.eA, e.sA
            if e.FrameB < 0:
                e.sB, e.eB = e.eB, e.sB
            a = S()
            if (e.FrameA < 0 and e.FrameB < 0) or (e.FrameA > 0 and e.FrameB > 0):
                a.ori = 0
            else:
                a.ori = 1
                e.sB, e.eB = e.eB, e.sB
                e.sB, e.eB = revC(e.sB, e.SeqLenB), revC(e.eB, e.SeqLenB)
            lenA, lenB = e.eA - e.sA + 1, e.eB - e.sB + 1
            a.score = a.wscore = min(lenA, lenB)
            a.frm = a.wfrom = -1
            a.wpoint = False
            a.asi = e
            las.append(a)
        std_sort(las, lambda x, y: x.asi.sA < y.asi.sA)
        n = len(las)
        for i in range(n):
            for j in range(i):
                if las[i].ori != las[j].ori:
                    continue
                lenA = las[i].asi.eA - las[i].asi.sA + 1
                lenB = las[i].asi.eB - las[i].asi.sB + 1
                ln = min(lenA, lenB)
                olapA = las[j].asi.eA - las[i].asi.sA + 1
                olap = olapA if olapA > 0 else 0
                if las[j].score + ln - olap > las[i].wscore:
                    las[i].wfrom, las[i].wscore, las[i].wpoint = j, las[j].score + ln - olap, True
                olapB = las[j].asi.eB - las[i].asi.sB + 1
                olap = olapB if olapB > olap else olap
                if las[j].score + ln - olap > las[i].score:
                    las[i].frm, las[i].score = j, las[j].score + ln - olap
                if las[j].wscore + ln - olap > las[i].wscore:
                    las[i].wfrom, las[i].wscore, las[i].wpoint = j, las[j].wscore + ln - olap, False
        best = 0
        if n:
            key = (lambda x: x.wscore) if isWLAS else (lambda x: x.score)
            for i in range(n):
                if key(las[i]) > key(las[best]) or (key(las[i]) == key(las[best]) and las[i].asi.Idy > las[best].asi.Idy):
                    best = i
            ties = []
            for i in range(n):
                asi = las[i].asi
                if las[i].ori == 1:
                    asi.sB, asi.eB = asi.eB, asi.sB
                    asi.sB, asi.eB = revC(asi.sB, asi.SeqLenB), revC(asi.eB, asi.SeqLenB)
                if asi.FrameA < 0:
                    asi.sA, asi.eA = asi.eA, asi.sA
                if asi.FrameB < 0:
                    asi.sB, asi.eB = asi.eB, asi.sB
                if key(las[i]) == key(las[best]) and asi.Idy >= f32(las[best].asi.Idy - f32(0.01)):
                    ties.append(i)
            if len(ties) > 1:
                best = ties[int(len(ties) * LIBC.rand() / (2147483647 + 1.0))]
            if isWLAS:
                wrap = False
                i = best
                while i >= 0:
                    las[i].asi.isLAS = True
                    if wrap:
                        nxt = las[i].frm
                        las[i].wpoint = False
                    else:
                        nxt = las[i].wfrom
                    if las[i].wpoint:
                        wrap = True
                    i = nxt
            else:
                i = best
                while i >= 0:
                    las[i].asi.isLAS = True
                    i = las[i].frm
        sp = sep
    for s in stats:
        if s.sA > 0 and not s.isLAS:
            s.sA *= -1


def annotate(stats):
    for s in stats:
        s.annot = ''
        if s.sA < 0:
            continue
        loR, hiR, loQ, hiQ = s.sA, s.eA, s.sB, s.eB
        if s.FrameA < 0:
            loR, hiR = hiR, loR
        if s.FrameB < 0:
            loQ, hiQ = hiQ, loQ
        if not (s.FrameA < 0 and s.FrameB < 0) and not (s.FrameA > 0 and s.FrameB > 0):
            loQ, hiQ = hiQ, loQ
            loQ, hiQ = revC(loQ, s.SeqLenB), revC(hiQ, s.SeqLenB)
        m = hiR - loR + 1 if hiR - loR > hiQ - loQ else hiQ - loQ + 1
        mo = int(f32(0.05) * f32(m))
        if (loR <= mo or loQ <= mo) and (hiR + mo > s.SeqLenA or hiQ + mo > s.SeqLenB):
            if loR <= mo and loQ <= mo and hiR + mo > s.SeqLenA and hiQ + mo > s.SeqLenB:
                s.annot = '[IDENTITY]'
            elif loR <= mo and hiR + mo > s.SeqLenA:
                s.annot = '[CONTAINED]'
            elif loQ <= mo and hiQ + mo > s.SeqLenB:
                s.annot = '[CONTAINS]'
            elif loQ <= mo:
                s.annot = '[END]'
            elif loR <= mo:
                s.annot = '[BEGIN]'
            else:
                raise AssertionError


def gen_warnings(stats):
    if stats:
        stats[0].annot = ''
    for i in range(1, len(stats)):
        s = stats[i]
        s.annot = ''
        if s.sA < 0:
            continue
        pi = i - 1
        while pi >= 0 and stats[pi].sA < 0:
            pi -= 1
        if pi < 0 or s.IdA != stats[pi].IdA or s.IdB != stats[pi].IdB:
            continue
        pv = stats[pi]
        ps1, pe1, ps2, pe2 = pv.sA, pv.eA, pv.sB, pv.eB
        s1, e1, s2, e2 = s.sA, s.eA, s.sB, s.eB
        if pv.FrameA < 0:
            ps1, pe1 = pe1, ps1
        if pv.FrameB < 0:
            ps2, pe2 = pe2, ps2
        if s.FrameA < 0:
            s1, e1 = e1, s1
        if s.FrameB < 0:
            s2, e2 = e2, s2
        if s1 == ps1 and s2 == ps2 and e1 == pe1 and e2 == pe2:
            s.annot = '[DUPLICATE]'
        elif s1 < ps1 and s2 < ps2 and e1 > pe1 and e2 > pe2:
            s.annot = '[CONTAINS]'
        elif ps1 < s1 and ps2 < s2 and pe1 > e1 and pe2 > e2:
            s.annot = '[SHADOWED]'
        elif (ps1 <= s1 <= pe1) or (ps1 <= e1 <= pe1):
            s.annot = '[OVERLAPS]'
        elif (ps2 <= s2 <= pe2) or (ps2 <= e2 <= pe2):
            s.annot = '[OVERLAPS]'


# ---------------------------------------------------------------- show-aligns
COMP = {'a': 't', 'c': 'g', 'g': 'c', 't': 'a', 'r': 'y', 'y': 'r', 's': 's', 'w': 'w', 'm': 'k', 'k': 'm', 'b': 'v', 'd': 'h', 'h': 'd', 'v': 'b'}

TR = {}


def load_translate(path):
    """translate.hh: compdna[], transdna[256], universal[16*16*16] parsed from the header text."""
    import re
    s = open(path).read()
    defs = {m.group(1): int(m.group(2)) for m in re.finditer(r'#define\s+(DNA_\w+|BAD_PEP_CHAR|SKIP_PEP_CHAR)\s+(-?\d+)', s)}

    def block(name):
        i = s.index(name)
        j = s.index('{', i)
        k = s.index('};', j)
        return s[j + 1:k]
    comp = [defs[t] for t in re.findall(r'(DNA_\w+)', block('const int\tcompdna'))]
    trans = []
    for line in block('const int\ttransdna[256]').split('\n'):
        line = re.sub(r'/\*.*?\*/', '', line)
        for t in re.findall(r'(DNA_\w+|BAD_PEP_CHAR|SKIP_PEP_CHAR)', line):
            trans.append(defs[t])
    univ = re.findall(r"'(.)'", re.sub(r'/\*.*?\*/', '', block('const char\tuniversal')))
    assert len(comp) == 16 and len(trans) == 256 and len(univ) == 4096, (len(comp), len(trans), len(univ))
    TR.update(comp=comp, trans=trans, univ=univ)


def sym(c):
    v = TR['trans'][ord(c)] if ord(c) < 256 else -1
    return 14 if v == -1 else v  # "Forcing unrecognized DNA char to N"


def translate(dna, frame):
    n = len(dna)
    out = []
    if frame <= 3:
        p = frame - 1
        while p <= n - 3:
            out.append(TR['univ'][(sym(dna[p]) << 8) + (sym(dna[p + 1]) << 4) + sym(dna[p + 2])])
            p += 3
    else:
        f = frame - 3
        p = n - f
        while p >= 2:
            a, b, c = [14 if TR['trans'][ord(dna[p - i])] == -1 else TR['comp'][TR['trans'][ord(dna[p - i])]] for i in range(3)]
            out.append(TR['univ'][(a << 8) + (b << 4) + c])
            p -= 3
    return ''.join(out)


def blosum_scores():
    import importlib
    return None


def show_aligns(text, idR, idQ, refs, qrys, opt):
    warn = []
    screen = opt.get('w')
    marker = opt.get('m', 10)
    matrix = opt.get('x', 2)
    colorize = opt.get('c', False)
    sort_q, sort_r = opt.get('q', False), opt.get('r', False)
    if screen is None:
        screen = 60
    elif screen <= 12:
        warn.append('WARNING: invalid screen width %d, using default' % screen)
        screen = 60
    if matrix < 1 or matrix > 3:
        warn.append('WARNING: invalid matrix type %d, using default' % matrix)
        matrix = 2
    if sort_q and sort_r:
        warn.append('WARNING: both -r and -q were passed, -q ignored')
    ref_path, qry_path, dtype, recs = read_delta(text)
    promer = dtype == 'PROMER'
    aligns = None
    for r in recs:
        if r[0] == idR and r[1] == idQ:
            aligns = r[4]
            break
    assert aligns is not None

    def find(records, i):
        for h, s in records:
            if h.split(' ')[0].split('\t')[0] == i:
                return s.lower()
        raise KeyError(i)

    R, Q = find(refs, idR), find(qrys, idQ)
    lenR, lenQ = len(R), len(Q)
    if sort_r:
        aligns = sorted(aligns, key=lambda a: a.sR)
    elif sort_q:
        aligns = sorted(aligns, key=lambda a: a.sQ)
    sc = MATRICES[matrix]
    out = ['%s %s\n\n' % (ref_path, qry_path), '=' * screen, '\n-- Alignments between %s and %s\n\n' % (idR, idQ)]
    A = {}
    B = {}
    if not promer:
        A[1] = R
        A[4] = ''.join(COMP.get(c, c) for c in reversed(R))
        B[1] = Q
        B[4] = ''.join(COMP.get(c, c) for c in reversed(Q))

    def toFwd(coord, ln, frame):
        newc = coord
        if promer:
            newc = newc * 3 - (3 - abs(frame))
        return revC2(newc, ln) if frame < 0 else newc

    st = dict(b1='', b2='', b3='', n1=0, bright=[False, False], color=[-1, -1])

    # coloured buffer emulation: [text, bases, bright, color]
    class CB:
        def __init__(self):
            self.t = ''
            self.bases = 0
            self.bright = False
            self.color_ = -1

        def clear(self):
            self.t = ''
            self.bases = 0

        def add(self, s):
            self.t += s
            self.bases += len(s)

        def reset(self):
            if self.bright or self.color_ != -1:
                self.t += '\033[0m'
            self.bright = False
            self.color_ = -1

        def color(self, c, b):
            if c == self.color_ and b == self.bright:
                return
            if self.bright and not b:
                self.reset()
            self.t += '\033[3%d%sm' % (c, ';7' if b else '')
            self.color_ = c
            self.bright = b

    b1, b2 = CB(), CB()
    b3 = ['']

    def print_markers(max_len):
        if marker <= 0:
            out.append('\n')
            return
        mx = [1, 10, 100, 1000, 10000, 100000, 1000000][min(6, marker - 1)]
        out.append(' ' * 12)
        if colorize:
            out.append('\033[4m')
        i = marker
        while i <= max_len - 12:
            if i < mx:
                out.append('%*d|' % (marker - 1, i))
            else:
                out.append('%*s|' % (marker - 1, ''))
            i += marker
        if colorize:
            i -= marker
            if i < max_len - 12:
                out.append('%*s' % (max_len - 12 - i, ''))
            out.append('\033[0m')
        out.append('\n')

    def print_buffers():
        print_markers(b1.bases)
        if colorize:
            b1.reset()
            b2.reset()
            b3[0] += '\033[0m'
        out.append('%s\n%s\n%*s%s\n' % (b1.t, b2.t, 12, '', b3[0]))
        b1.clear()
        b2.clear()
        b3[0] = ''

    def add_prefix(b, pos, ln, frame):
        b.clear()
        b.add('%-11d ' % toFwd(pos, ln, frame))

    def base_color(b, c, m):
        col = {'a': 2, 'c': 4, 'g': 0, 't': 1}.get(c.lower())
        if col is None:
            b.reset()
        else:
            b.color(col, m)
        b.add(c)

    def append(c1, c2, c3):
        if not colorize or promer:
            b1.add(c1)
            b2.add(c2)
        else:
            mismatch = c3 == '^'
            base_color(b1, c1, mismatch)
            base_color(b2, c2, mismatch)
            if b3[0] == '':
                b3[0] += '\033[1m'
        b3[0] += c3

    for ap in aligns:
        sR, eR, sQ, eQ = ap.sR, ap.eR, ap.sQ, ap.eQ
        fR = fQ = 1
        if sR > eR:
            sR, eR = revC2(sR, lenR), revC2(eR, lenR)
            fR += 3
        if sQ > eQ:
            sQ, eQ = revC2(sQ, lenQ), revC2(eQ, lenQ)
            fQ += 3
        if promer:
            fR += (sR + 2) % 3
            fQ += (sQ + 2) % 3
            sR, eR = (sR + 2) // 3, eR // 3
            sQ, eQ = (sQ + 2) // 3, eQ // 3
        ai, bi = fR, fQ
        if fR > 3:
            fR = -(fR - 3)
        if fQ > 3:
            fQ = -(fQ - 3)
        if ai not in A:
            A[ai] = translate(R, ai)
        if bi not in B:
            B[bi] = translate(Q, bi)
        sa, sb = A[ai], B[bi]
        hd = '[ %s%d %d - %d | %s%d %d - %d ]' % ('+' if fR > 0 else '-', abs(fR), ap.sR, ap.eR, '+' if fQ > 0 else '-', abs(fQ), ap.sQ, ap.eQ)
        out.append('-- BEGIN alignment %s\n\n' % hd)
        apos, bpos = sR, sQ
        remain = eR - sR + 1
        add_prefix(b1, apos, lenR, fR)
        add_prefix(b2, bpos, lenQ, fQ)
        pos = 12

        def mark(x, y):
            if not promer:
                return ' ' if x == y else '^'
            if x == y:
                return x
            a = ord(x.upper()) - 65
            b = ord(y.upper()) - 65
            return '+' if sc(a, b) > 0 else ' '

        def newline_if_full():
            nonlocal pos
            if pos >= screen:
                print_buffers()
                add_prefix(b1, apos, lenR, fR)
                add_prefix(b2, bpos, lenQ, fQ)
                pos = 12

        for d0 in ap.deltas:
            sign = 1 if d0 > 0 else -1
            d = abs(d0)
            i = 1
            while i < d:
                newline_if_full()
                x, y = sa[apos - 1], sb[bpos - 1]
                append(x, y, mark(x, y))
                apos += 1
                bpos += 1
                pos += 1
                i += 1
            remain -= i - 1
            newline_if_full()
            if sign == 1:
                append(sa[apos - 1], '.', ' ' if promer else '^')
                apos += 1
                remain -= 1
                pos += 1
            else:
                append('.', sb[bpos - 1], ' ' if promer else '^')
                bpos += 1
                pos += 1
        for _ in range(remain):
            newline_if_full()
            x, y = sa[apos - 1], sb[bpos - 1]
            append(x, y, mark(x, y))
            apos += 1
            bpos += 1
            pos += 1
        if pos > 12:
            print_buffers()
            add_prefix(b1, apos, lenR, fR)
            add_prefix(b2, bpos, lenQ, fQ)
            pos = 12
        out.append('\n--   END alignment %s\n' % hd)
    out.append('\n')
    out.append('=' * screen)
    out.append('\n')
    return ''.join(out), warn


# ---------------------------------------------------------------- matrices (sw_alignscore.hh) are read from the table file given by the C# test data
MATRIX_FILE = None


def load_matrices(path):
    import re
    s = open(path).read()
    i = s.index('MATCH_SCORE [4][26][26]')
    body = s[i:]
    rows = []
    for m in re.finditer(r'\{([+\-\d ,]+)\}', body):
        rows.append([int(x) for x in m.group(1).split(',')])
    rows = [r for r in rows if len(r) == 26]
    assert len(rows) == 4 * 26, len(rows)
    flat = [v for r in rows for v in r]

    def make(m):
        def f(a, b):
            idx = m * 676 + a * 26 + b
            assert 0 <= idx < len(flat)
            return flat[idx]
        return f
    return {m: make(m) for m in (1, 2, 3)}


MATRICES = {}


# ---------------------------------------------------------------- random cases
def rand_dna(rng, n):
    return ''.join(rng.choice('acgt') for _ in range(n))


def make_alignment(rng, promer, lenR, lenQ, nuc_rev_ref=False):
    """returns (raw header ints, deltas, forward-space intervals) with the walk consistent with the sequence lengths."""
    for _ in range(100):
        la = rng.randint(3, 40) if promer else rng.randint(5, 80)
        nd = rng.randint(0, 4)
        deltas = []
        used = 0
        for _ in range(nd):
            d = rng.randint(1, 12)
            if rng.random() < 0.5:
                deltas.append(d)
                used += d
            else:
                deltas.append(-d)
                used += d - 1
        if used > la:
            continue
        npos = sum(1 for d in deltas if d > 0)
        nneg = sum(1 for d in deltas if d < 0)
        lb = la - npos + nneg
        if lb < 1:
            continue
        revR = nuc_rev_ref or (promer and rng.random() < 0.4)
        revQ = rng.random() < 0.4
        if promer:
            def pick(ln, n_aa):
                o = rng.randint(0, 2)
                naa = (ln - o) // 3
                if naa < n_aa:
                    return None
                k = rng.randint(0, naa - n_aa)
                lo = 3 * k + o + 1
                return lo, lo + 3 * n_aa - 1
            ri, qi = pick(lenR, la), pick(lenQ, lb)
            if ri is None or qi is None:
                continue
            (loR, hiR), (loQ, hiQ) = ri, qi
        else:
            if la > lenR or lb > lenQ:
                continue
            loR = rng.randint(1, lenR - la + 1)
            hiR = loR + la - 1
            loQ = rng.randint(1, lenQ - lb + 1)
            hiQ = loQ + lb - 1
        sR, eR = (lenR - loR + 1, lenR - hiR + 1) if revR else (loR, hiR)
        sQ, eQ = (lenQ - loQ + 1, lenQ - hiQ + 1) if revQ else (loQ, hiQ)
        return sR, eR, sQ, eQ, deltas
    return None


def delta_text(promer, recs, rp='ref.fa', qp='qry.fa'):
    out = '%s %s\n%s\n' % (rp, qp, 'PROMER' if promer else 'NUCMER')
    for idR, idQ, lR, lQ, aligns in recs:
        out += '>%s %s %d %d\n' % (idR, idQ, lR, lQ)
        for sR, eR, sQ, eQ, idyc, simc, stpc, deltas in aligns:
            out += '%d %d %d %d %d %d %d\n' % (sR, eR, sQ, eQ, idyc, simc, stpc)
            for d in deltas:
                out += '%d\n' % d
            out += '0\n'
    return out


def random_records(rng, promer, small_groups=True, for_aligns=False):
    ids_r = ['r1', 'r2', 'ctgA']
    ids_q = ['q1', 'q2', 'scaf9']
    recs = []
    used_pairs = set()
    for _ in range(rng.randint(1, 3)):
        idR, idQ = rng.choice(ids_r), rng.choice(ids_q)
        if (idR, idQ) in used_pairs:
            continue
        used_pairs.add((idR, idQ))
        lenR, lenQ = rng.randint(150, 700), rng.randint(150, 700)
        aligns = []
        seen = set()
        for _ in range(rng.randint(1, 7)):
            a = make_alignment(rng, promer, lenR, lenQ)
            if a is None:
                continue
            sR, eR, sQ, eQ, deltas = a
            if (idR, sR, idQ, sQ) in seen:
                continue
            seen.add((idR, sR, idQ, sQ))
            span = abs(eR - sR) // (3 if promer else 1) + 1
            idyc = rng.choice([0, 0, rng.randint(0, max(1, span // 8)), rng.randint(0, max(1, span // 4)), rng.randint(0, max(1, span))])
            simc = idyc if promer is False else rng.randint(0, idyc)
            stpc = rng.choice([0, 0, rng.randint(0, 3)])
            aligns.append((sR, eR, sQ, eQ, idyc, simc, stpc, deltas))
        if aligns:
            recs.append((idR, idQ, lenR, lenQ, aligns))
    return recs


def unique_keys(recs):
    keys = set()
    for idR, idQ, _, _, aligns in recs:
        for a in aligns:
            k = (idR, a[0], idQ, a[2])
            if k in keys:
                return False
            keys.add(k)
    return True


def main():
    out_path = sys.argv[1]
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 20260101
    global MATRICES
    MATRICES = load_matrices(sys.argv[3])
    load_translate(sys.argv[4])
    rng = random.Random(seed)
    cases = []
    letters = 'bBcdHIlLkgGoqrTw'
    n_coords = 0
    while n_coords < 200:
        promer = rng.random() < 0.5
        recs = random_records(rng, promer)
        if not recs or not unique_keys(recs):
            continue
        if sum(len(r[4]) for r in recs) > 16:
            continue
        opt = {}
        for ch in 'bBcdlkgGoqrTw':
            if rng.random() < 0.18:
                opt[ch] = True
        if rng.random() < 0.2:
            opt['H'] = False
        if rng.random() < 0.2:
            opt['I'] = rng.choice([0.0, 50.0, 75.5, 90.0, 99.5, 100.0, 12.3])
        if rng.random() < 0.15:
            opt['L'] = rng.choice([0, 10, 25, 40])
        if promer and rng.random() < 0.25:
            opt['aa'] = True
        if rng.random() < 0.3:
            opt['seed'] = rng.randint(1, 100000)
        text = delta_text(promer, recs)
        exp, warn = show_coords(text, opt)
        cases.append(dict(kind='coords', delta=text, options=opt, expected=exp, warnings=warn))
        n_coords += 1
    # one case with > 16 unique-key alignments (introsort path of std::sort) in -r / -q order
    for promer in (False, True):
        for srt in ('r', 'q', 'b'):
            recs = []
            lenR = lenQ = 5000
            aligns = []
            seen = set()
            while len(aligns) < 40:
                a = make_alignment(rng, promer, lenR, lenQ)
                if a is None or (a[0], a[2]) in seen:
                    continue
                seen.add((a[0], a[2]))
                aligns.append((a[0], a[1], a[2], a[3], rng.randint(0, 3), rng.randint(0, 3), 0, a[4]))
            recs.append(('r1', 'q1', lenR, lenQ, aligns))
            if srt == 'b':
                opt = {'b': True}
            else:
                opt = {srt: True, 'o': True}
            text = delta_text(promer, recs)
            exp, warn = show_coords(text, opt)
            cases.append(dict(kind='coords', delta=text, options=opt, expected=exp, warnings=warn))
    n_al = 0
    while n_al < 160:
        promer = rng.random() < 0.5
        recs = random_records(rng, promer, for_aligns=True)
        if not recs:
            continue
        r = rng.choice(recs)
        lenR, lenQ = r[2], r[3]
        seqs_r = {}
        seqs_q = {}
        for rec in recs:
            seqs_r[rec[0]] = rand_dna(rng, rec[2])
            seqs_q[rec[1]] = rand_dna(rng, rec[3])
        # a repeated id with a different record length would break the consistency: keep one length per id
        ok = len({(x[0], x[2]) for x in recs}) == len({x[0] for x in recs}) and len({(x[1], x[3]) for x in recs}) == len({x[1] for x in recs})
        if not ok:
            continue
        if rng.random() < 0.3:  # sprinkle ambiguity symbols (the oracle reads universal[] of translate.hh)
            for k in seqs_r:
                s = list(seqs_r[k])
                for _ in range(rng.randint(0, 4)):
                    s[rng.randrange(len(s))] = rng.choice('NnRYkM')
                seqs_r[k] = ''.join(s)
        refs = [(k + (' desc' if rng.random() < 0.5 else ''), v.upper() if rng.random() < 0.3 else v) for k, v in seqs_r.items()]
        qrys = [(k + ('\tx' if rng.random() < 0.3 else ''), v) for k, v in seqs_q.items()]
        opt = {}
        if rng.random() < 0.5:
            opt['w'] = rng.choice([20, 30, 40, 60, 80, 12, 5])
        if rng.random() < 0.4:
            opt['m'] = rng.choice([0, 1, 2, 5, 10, 20, -1, 8])
        if rng.random() < 0.3:
            opt['c'] = True
        if rng.random() < 0.3:
            opt['x'] = rng.choice([1, 2, 3, 0, 7])
        if rng.random() < 0.3:
            opt['q'] = True
        if rng.random() < 0.3:
            opt['r'] = True
        text = delta_text(promer, recs)
        try:
            exp, warn = show_aligns(text, r[0], r[1], refs, qrys, opt)
        except (IndexError, KeyError):
            continue
        cases.append(dict(kind='aligns', delta=text, refId=r[0], qryId=r[1], refs=refs, qrys=qrys, options=opt, expected=exp, warnings=warn))
        n_al += 1
    with open(out_path, 'w') as f:
        for c in cases:
            f.write(json.dumps(c) + '\n')
    print(len(cases), 'cases', sum(1 for c in cases if c['kind'] == 'coords'), 'coords', sum(1 for c in cases if c['kind'] == 'aligns'), 'aligns')


if __name__ == '__main__':
    main()
