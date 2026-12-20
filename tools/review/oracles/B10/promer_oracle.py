#!/usr/bin/env python3
"""ASSEMBLY-COMPARE-001 (R4-WP11c, A21-39) oracle: MUMmer 4 `promer` stages 2-4 (protein match finder, mgaps, postpro) -> PROMER delta.

Independent end-to-end Python transcription (sources read as text from raw.githubusercontent.com, nothing built or run):
  scripts/promer.pl             driver, defaults (-l 6 -c 20 -g 30 -d .11 -b 60 -x 2 -m 8), `mummer -mumreference -l`, `mgaps -l -s -f`, `postpro -x -b`
  src/essaMEM/mummer.cpp, fasta.cpp, include/mummer/sparseSA.hpp   mummer lower-cases both files, no -n; MEM / MAM / MUM definitions
                                (brute-force definitions of nucmer_anchor_oracle.py are reused: mem / mam / mum)
  src/tigr/mgaps_main.cc, mgaps.cc, include/mummer/mgaps.hh   mgaps (compare_oracle.py `mgaps` is reused; Print_Cluster adj)
  src/tigr/postpro.cc           main (coordinate remap, clusters), extendClusters, extendBackward/Forward, getForward/ReverseTarget*,
                                isShadowedCluster, parseDelta, flushAlignments, flushSyntenys, transC, refLen
  include/mummer/sw_align.hh, src/tigr/sw_align.cc  engine (nucmer_extend_oracle.py `engine`, with the scoring globals swapped for the matrix)
  include/mummer/sw_alignscore.hh  GOOD_SCORE {3,10,8,8}, CONT_GAP_SCORE {-7,-1,-1,-1}, MATCH_SCORE BLOSUM45/62/80 (embedded below; the
                                BLOSUM45 and BLOSUM62 equal Biopython's (NCBI) tables on the 23 letters; the header's BLOSUM80 is a different scale of the family
                                (A/A 5, not NCBI's 7) and is kept as mummer ships it; `selfcheck`)
  promer_prepro_oracle.py       prepro (translate, mask_frame, read_string)
Usage: python3 promer_oracle.py gen <seed> <n> <out.jsonl>   |   python3 promer_oracle.py selfcheck
Run without -I (imports its sibling oracles).
"""
import json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nucmer_extend_oracle as nx
import nucmer_anchor_oracle as na
import compare_oracle as co
import promer_prepro_oracle as pp
from libstdcxx_sort import std_sort

GOOD_SCORE = [3, 10, 8, 8]
CONT_GAP_SCORE = [-7, -1, -1, -1]
BLOSUM = {
    1: [
    [5,-1,-1,-2,-1,-2,0,-2,-1,0,-1,-1,-1,-1,-5,-1,-1,-2,1,0,0,0,-2,0,-2,-1],
    [-1,4,-2,5,1,-3,-1,0,-3,-1,0,-3,-2,4,-5,-2,0,-1,0,0,-1,-3,-4,-1,-2,2],
    [-1,-2,12,-3,-3,-2,-3,-3,-3,-2,-3,-2,-2,-2,-5,-4,-3,-3,-1,-1,-2,-1,-5,-2,-3,-3],
    [-2,5,-3,7,2,-4,-1,0,-4,-1,0,-3,-3,2,-5,-1,0,-1,0,-1,-1,-3,-4,-1,-2,1],
    [-1,1,-3,2,6,-3,-2,0,-3,-1,1,-2,-2,0,-5,0,2,0,0,-1,-1,-3,-3,-1,-2,4],
    [-2,-3,-2,-4,-3,8,-3,-2,0,-1,-3,1,0,-2,-5,-3,-4,-2,-2,-1,-1,0,1,-1,3,-3],
    [0,-1,-3,-1,-2,-3,7,-2,-4,-1,-2,-3,-2,0,-5,-2,-2,-2,0,-2,-1,-3,-2,-1,-3,-2],
    [-2,0,-3,0,0,-2,-2,10,-3,-1,-1,-2,0,1,-5,-2,1,0,-1,-2,-1,-3,-3,-1,2,0],
    [-1,-3,-3,-4,-3,0,-4,-3,5,-1,-3,2,2,-2,-5,-2,-2,-3,-2,-1,-1,3,-2,-1,0,-3],
    [0,-1,-2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-5,-1,-1,-1,0,0,-1,-1,-2,-1,-1,-1],
    [-1,0,-3,0,1,-3,-2,-1,-3,-1,5,-3,-1,0,-5,-1,1,3,-1,-1,-1,-2,-2,-1,-1,1],
    [-1,-3,-2,-3,-2,1,-3,-2,2,-1,-3,5,2,-3,-5,-3,-2,-2,-3,-1,-1,1,-2,-1,0,-2],
    [-1,-2,-2,-3,-2,0,-2,0,2,-1,-1,2,6,-2,-5,-2,0,-1,-2,-1,-1,1,-2,-1,0,-1],
    [-1,4,-2,2,0,-2,0,1,-2,-1,0,-3,-2,6,-5,-2,0,0,1,0,-1,-3,-4,-1,-2,0],
    [-5,-5,-5,-5,-5,-5,-5,-5,-5,-5,-5,-5,-5,-5,4,-5,-5,-5,-5,-5,-5,-5,-5,-5,-5,-5],
    [-1,-2,-4,-1,0,-3,-2,-2,-2,-1,-1,-3,-2,-2,-5,9,-1,-2,-1,-1,-1,-3,-3,-1,-3,-1],
    [-1,0,-3,0,2,-4,-2,1,-2,-1,1,-2,0,0,-5,-1,6,1,0,-1,-1,-3,-2,-1,-1,4],
    [-2,-1,-3,-1,0,-2,-2,0,-3,-1,3,-2,-1,0,-5,-2,1,7,-1,-1,-1,-2,-2,-1,-1,0],
    [1,0,-1,0,0,-2,0,-1,-2,0,-1,-3,-2,1,-5,-1,0,-1,4,2,0,-1,-4,0,-2,0],
    [0,0,-1,-1,-1,-1,-2,-2,-1,0,-1,-1,-1,0,-5,-1,-1,-1,2,5,0,0,-3,0,-1,-1],
    [0,-1,-2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-5,-1,-1,-1,0,0,-1,-1,-2,-1,-1,-1],
    [0,-3,-1,-3,-3,0,-3,-3,3,-1,-2,1,1,-3,-5,-3,-3,-2,-1,0,-1,5,-3,-1,-1,-3],
    [-2,-4,-5,-4,-3,1,-2,-3,-2,-2,-2,-2,-2,-4,-5,-3,-2,-2,-4,-3,-2,-3,15,-2,3,-2],
    [0,-1,-2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-5,-1,-1,-1,0,0,-1,-1,-2,-1,-1,-1],
    [-2,-2,-3,-2,-2,3,-3,2,0,-1,-1,0,0,-2,-5,-3,-1,-1,-2,-1,-1,-1,3,-1,8,-2],
    [-1,2,-3,1,4,-3,-2,0,-3,-1,1,-2,-1,0,-5,-1,4,0,0,-1,-1,-3,-2,-1,-2,4],
],
    2: [
    [4,-2,0,-2,-1,-2,0,-2,-1,0,-1,-1,-1,-2,-4,-1,-1,-1,1,0,0,0,-3,0,-2,-1],
    [-2,4,-3,4,1,-3,-1,0,-3,-1,0,-4,-3,3,-4,-2,0,-1,0,-1,-1,-3,-4,-1,-3,1],
    [0,-3,9,-3,-4,-2,-3,-3,-1,-2,-3,-1,-1,-3,-4,-3,-3,-3,-1,-1,-2,-1,-2,-2,-2,-3],
    [-2,4,-3,6,2,-3,-1,-1,-3,-1,-1,-4,-3,1,-4,-1,0,-2,0,-1,-1,-3,-4,-1,-3,1],
    [-1,1,-4,2,5,-3,-2,0,-3,-1,1,-3,-2,0,-4,-1,2,0,0,-1,-1,-2,-3,-1,-2,4],
    [-2,-3,-2,-3,-3,6,-3,-1,0,-1,-3,0,0,-3,-4,-4,-3,-3,-2,-2,-1,-1,1,-1,3,-3],
    [0,-1,-3,-1,-2,-3,6,-2,-4,-1,-2,-4,-3,0,-4,-2,-2,-2,0,-2,-1,-3,-2,-1,-3,-2],
    [-2,0,-3,-1,0,-1,-2,8,-3,-1,-1,-3,-2,1,-4,-2,0,0,-1,-2,-1,-3,-2,-1,2,0],
    [-1,-3,-1,-3,-3,0,-4,-3,4,-1,-3,2,1,-3,-4,-3,-3,-3,-2,-1,-1,3,-3,-1,-1,-3],
    [0,-1,-2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-4,-2,-1,-1,0,0,-1,-1,-2,-1,-1,-1],
    [-1,0,-3,-1,1,-3,-2,-1,-3,-1,5,-2,-1,0,-4,-1,1,2,0,-1,-1,-2,-3,-1,-2,1],
    [-1,-4,-1,-4,-3,0,-4,-3,2,-1,-2,4,2,-3,-4,-3,-2,-2,-2,-1,-1,1,-2,-1,-1,-3],
    [-1,-3,-1,-3,-2,0,-3,-2,1,-1,-1,2,5,-2,-4,-2,0,-1,-1,-1,-1,1,-1,-1,-1,-1],
    [-2,3,-3,1,0,-3,0,1,-3,-1,0,-3,-2,6,-4,-2,0,0,1,0,-1,-3,-4,-1,-2,0],
    [-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4],
    [-1,-2,-3,-1,-1,-4,-2,-2,-3,-2,-1,-3,-2,-2,-4,7,-1,-2,-1,-1,-2,-2,-4,-2,-3,-1],
    [-1,0,-3,0,2,-3,-2,0,-3,-1,1,-2,0,0,-4,-1,5,1,0,-1,-1,-2,-2,-1,-1,3],
    [-1,-1,-3,-2,0,-3,-2,0,-3,-1,2,-2,-1,0,-4,-2,1,5,-1,-1,-1,-3,-3,-1,-2,0],
    [1,0,-1,0,0,-2,0,-1,-2,0,0,-2,-1,1,-4,-1,0,-1,4,1,0,-2,-3,0,-2,0],
    [0,-1,-1,-1,-1,-2,-2,-2,-1,0,-1,-1,-1,0,-4,-1,-1,-1,1,5,0,0,-2,0,-2,-1],
    [0,-1,-2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-4,-2,-1,-1,0,0,-1,-1,-2,-1,-1,-1],
    [0,-3,-1,-3,-2,-1,-3,-3,3,-1,-2,1,1,-3,-4,-2,-2,-3,-2,0,-1,4,-3,-1,-1,-2],
    [-3,-4,-2,-4,-3,1,-2,-2,-3,-2,-3,-2,-1,-4,-4,-4,-2,-3,-3,-2,-2,-3,11,-2,2,-3],
    [0,-1,-2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-4,-2,-1,-1,0,0,-1,-1,-2,-1,-1,-1],
    [-2,-3,-2,-3,-2,3,-3,2,-1,-1,-2,-1,-1,-2,-4,-3,-1,-2,-2,-2,-1,-1,2,-1,7,-2],
    [-1,1,-3,1,4,-3,-2,0,-3,-1,1,-3,-1,0,-4,-1,3,0,0,-1,-1,-2,-3,-1,-2,4],
],
    3: [
    [5,-2,-1,-2,-1,-3,0,-2,-2,-1,-1,-2,-1,-2,-6,-1,-1,-2,1,0,-1,0,-3,-1,-2,-1],
    [-2,4,-4,4,1,-4,-1,-1,-4,-2,-1,-4,-3,4,-6,-2,0,-2,0,-1,-2,-4,-5,-2,-3,0],
    [-1,-4,9,-4,-5,-3,-4,-4,-2,-3,-4,-2,-2,-3,-6,-4,-4,-4,-2,-1,-3,-1,-3,-3,-3,-4],
    [-2,4,-4,6,1,-4,-2,-2,-4,-2,-1,-5,-4,1,-6,-2,-1,-2,-1,-1,-2,-4,-6,-2,-4,1],
    [-1,1,-5,1,6,-4,-3,0,-4,-1,1,-4,-2,-1,-6,-2,2,-1,0,-1,-1,-3,-4,-1,-3,4],
    [-3,-4,-3,-4,-4,6,-4,-2,-1,-2,-4,0,0,-4,-6,-4,-4,-4,-3,-2,-2,-1,0,-2,3,-4],
    [0,-1,-4,-2,-3,-4,6,-3,-5,-2,-2,-4,-4,-1,-6,-3,-2,-3,-1,-2,-2,-4,-4,-2,-4,-3],
    [-2,-1,-4,-2,0,-2,-3,8,-4,-2,-1,-3,-2,0,-6,-3,1,0,-1,-2,-2,-4,-3,-2,2,0],
    [-2,-4,-2,-4,-4,-1,-5,-4,5,-2,-3,1,1,-4,-6,-4,-3,-3,-3,-1,-2,3,-3,-2,-2,-4],
    [-1,-2,-3,-2,-1,-2,-2,-2,-2,-1,-1,-2,-1,-1,-6,-2,-1,-1,-1,-1,-1,-1,-3,-1,-2,-1],
    [-1,-1,-4,-1,1,-4,-2,-1,-3,-1,5,-3,-2,0,-6,-1,1,2,-1,-1,-1,-3,-4,-1,-3,1],
    [-2,-4,-2,-5,-4,0,-4,-3,1,-2,-3,4,2,-4,-6,-3,-3,-3,-3,-2,-2,1,-2,-2,-2,-3],
    [-1,-3,-2,-4,-2,0,-4,-2,1,-1,-2,2,6,-3,-6,-3,0,-2,-2,-1,-1,1,-2,-1,-2,-2],
    [-2,4,-3,1,-1,-4,-1,0,-4,-1,0,-4,-3,6,-6,-3,0,-1,0,0,-1,-4,-4,-1,-3,0],
    [-6,-6,-6,-6,-6,-6,-6,-6,-6,-6,-6,-6,-6,-6,4,-6,-6,-6,-6,-6,-6,-6,-6,-6,-6,-6],
    [-1,-2,-4,-2,-2,-4,-3,-3,-4,-2,-1,-3,-3,-3,-6,8,-2,-2,-1,-2,-2,-3,-5,-2,-4,-2],
    [-1,0,-4,-1,2,-4,-2,1,-3,-1,1,-3,0,0,-6,-2,6,1,0,-1,-1,-3,-3,-1,-2,3],
    [-2,-2,-4,-2,-1,-4,-3,0,-3,-1,2,-3,-2,-1,-6,-2,1,6,-1,-1,-1,-3,-4,-1,-3,0],
    [1,0,-2,-1,0,-3,-1,-1,-3,-1,-1,-3,-2,0,-6,-1,0,-1,5,1,-1,-2,-4,-1,-2,0],
    [0,-1,-1,-1,-1,-2,-2,-2,-1,-1,-1,-2,-1,0,-6,-2,-1,-1,1,5,-1,0,-4,-1,-2,-1],
    [-1,-2,-3,-2,-1,-2,-2,-2,-2,-1,-1,-2,-1,-1,-6,-2,-1,-1,-1,-1,-1,-1,-3,-1,-2,-1],
    [0,-4,-1,-4,-3,-1,-4,-4,3,-1,-3,1,1,-4,-6,-3,-3,-3,-2,0,-1,4,-3,-1,-2,-3],
    [-3,-5,-3,-6,-4,0,-4,-3,-3,-3,-4,-2,-2,-4,-6,-5,-3,-4,-4,-4,-3,-3,11,-3,2,-4],
    [-1,-2,-3,-2,-1,-2,-2,-2,-2,-1,-1,-2,-1,-1,-6,-2,-1,-1,-1,-1,-1,-1,-3,-1,-2,-1],
    [-2,-3,-3,-4,-3,3,-4,2,-2,-2,-3,-2,-2,-3,-6,-4,-2,-3,-2,-2,-2,-2,2,-2,7,-3],
    [-1,0,-4,1,4,-4,-3,0,-4,-1,1,-3,-2,0,-6,-2,3,0,0,-1,-1,-3,-4,-1,-3,4],
],
}


def set_matrix(m):
    nx.GOOD = GOOD_SCORE[m]
    nx.CONT = CONT_GAP_SCORE[m]
    M = BLOSUM[m]

    def sm(a, b):
        a = a.upper() if a.isalpha() else 'O'
        b = b.upper() if b.isalpha() else 'O'
        return M[ord(a) - 65][ord(b) - 65]
    nx.score_match = sm


def cdiv(a, b):  # C integer division (truncates toward zero)
    return int(a / b)


def ref_len(n):
    return (n + 1) << 1


def trans_c(coord, frame, ln):
    if frame > 3:
        return ln - (coord * 3 - (3 - (frame - 3))) + 1
    return coord * 3 - (3 - frame)


def locate(sA, ln, nts):
    """postpro main(): remap a pooled aaref coordinate; None when postpro prints the boundary warning and `continue`s."""
    seqi = 0
    while seqi < len(nts) and sA > ref_len(nts[seqi]):
        sA -= ref_len(nts[seqi])
        seqi += 1
    if seqi >= len(nts):
        return None
    n = nts[seqi]
    i = 0
    while i < 6 and sA > cdiv(n - (i % 3), 3) + 1:
        sA -= cdiv(n - (i % 3), 3) + 1
        i += 1
    if i >= 6:
        return None
    frame = i + 1
    if sA + ln - 1 > cdiv(n - ((frame - 1) % 3), 3) + 1 or sA <= 0:
        return None
    if sA + ln - 1 > ref_len(n) or sA <= 0:
        return None
    return seqi, frame, sA


class Al:
    def __init__(s, fa, fb, sA, sB, eA, eB):
        s.fa, s.fb, s.sA, s.sB, s.eA, s.eB = fa, fb, sA, sB, eA, eB
        s.delta, s.dapos, s.err, s.sim, s.nonal = [], 0, 0, 0, 0


def frame_arr(dna, f):
    return '\0' + pp.translate(dna, f) + '\0'


def parse_delta(als, Adna, Bdna):
    AA, BB = {}, {}
    for al in als:
        A = AA.setdefault(al.fa, frame_arr(Adna, al.fa))
        B = BB.setdefault(al.fb, frame_arr(Bdna, al.fb))
        apos, bpos = al.sA, al.sB
        err = sim = nonal = 0
        remain = al.eA - al.sA + 1

        def sc(c1, c2):
            nonlocal err, sim, nonal
            if not c1.isalpha():
                c1 = 'O'; nonal += 1
            if not c2.isalpha():
                c2 = 'O'; nonal += 1
            c1, c2 = c1.upper(), c2.upper()
            if 1 > nx.score_match(c1, c2):
                sim += 1
            if c1 != c2:
                err += 1
        for d in al.delta:
            dd = abs(d)
            for _ in range(1, dd):
                sc(A[apos], B[bpos]); apos += 1; bpos += 1
            remain -= dd - 1
            err += 1; sim += 1
            if d > 0:
                if not A[apos].isalpha():
                    nonal += 1
                apos += 1; remain -= 1
            else:
                if not B[bpos].isalpha():
                    nonal += 1
                bpos += 1
        for _ in range(remain):
            sc(A[apos], B[bpos]); apos += 1; bpos += 1
        al.err, al.sim, al.nonal = err, sim, nonal


def extend_clusters(clusters, Adna, Bdna, o):
    """postpro extendClusters with DO_DELTA; clusters: list of dict(fa, fb, m=[(sA,sB,len)]). Returns Al list (parseDelta applied)."""
    brk = o['breakLen']
    DO_EXTEND, TO_SEQEND = o['extend'], not o['optimize']
    std_sort(clusters, lambda x, y: x['m'][0][0] < y['m'][0][0])   # sort (Clusters.begin(), Clusters.end(), AscendingClusterSort()): libstdc++ introsort
    OPT, SEQEND, FWD, FORCED, BACK = 0x8, 0x10, 0x1, 0x5, 0x2
    Aarr, Barr = {}, {}
    Alen = {i + 1: cdiv(len(Adna) - (i % 3), 3) for i in range(6)}
    Blen = {i + 1: cdiv(len(Bdna) - (i % 3), 3) for i in range(6)}
    als = []
    good, cont = nx.GOOD, nx.CONT

    def ext_fwd(al, A, tA, B, tB, mo):
        di = len(al.delta)
        valA, valB = tA - al.eA + 1, tB - al.eB + 1
        over = dbl = False
        if valA > 10000:
            tA = al.eA + 10000 - 1; over = True; mo |= OPT
        if valB > 10000:
            tB = al.eB + 10000 - 1
            if over: dbl = True
            else: over = True
            mo |= OPT
        if dbl:
            mo &= ~SEQEND
        reached, ea, eb, d = nx.engine(A, al.eA, tA, B, al.eB, tB, mo, brk)
        al.delta.extend(d)
        tA, tB = ea, eb
        if reached and over:
            reached = False
        if di < len(al.delta):
            vA = (al.eA - al.sA + 1) - al.dapos - 1
            al.delta[di] += vA if al.delta[di] > 0 else -vA
            if al.delta[di] == 0 or vA < 0:
                raise RuntimeError("failed to merge alignments")
            for x in al.delta[di:]:
                al.dapos += x if x > 0 else abs(x) - 1
        al.eA, al.eB = tA, tB
        return reached

    def ext_back(cur_i, tgt_i, A, B):
        cur = als[cur_i]
        mo = BACK
        over = dbl = False
        if tgt_i != len(als):
            tA, tB = als[tgt_i].eA, als[tgt_i].eB
        else:
            tA = tB = 1
            mo |= OPT
        if cur.sA - tA + 1 > 10000:
            tA = cur.sA - 10000 + 1; over = True; mo |= OPT
        if cur.sB - tB + 1 > 10000:
            tB = cur.sB - 10000 + 1
            if over: dbl = True
            else: over = True
            mo |= OPT
        if TO_SEQEND and not dbl:
            mo |= SEQEND
        reached, tA, tB, _ = nx.engine(A, cur.sA, tA, B, cur.sB, tB, mo, brk)
        if over or tgt_i == len(als):
            reached = False
        if reached:
            ext_fwd(als[tgt_i], A, cur.sA, B, cur.sB, FORCED)
            als[tgt_i].eA, als[tgt_i].eB = cur.eA, cur.eB
            als.pop()
        else:
            _r, _a, _b, d = nx.engine(A, tA, cur.sA, B, tB, cur.sB, FORCED, brk)
            cur.delta.extend(d)
            cur.sA, cur.sB = tA, tB
            for x in cur.delta:
                cur.dapos += x if x > 0 else abs(x) - 1
        return reached

    def rev_target(cur_i):
        cur = als[cur_i]
        sA, sB = cur.sA, cur.sB
        dist = min(sA, sB)
        ap = len(als)
        for aip in range(cur_i - 1, -1, -1):
            al = als[aip]
            if cur.fa == al.fa and cur.fb == al.fb:
                eA, eB = al.eA, al.eB
                if eA <= sA and eB <= sB:
                    if sA - eA > sB - eB:
                        greater, lesser = sA - eA, sB - eB
                    else:
                        lesser, greater = sA - eA, sB - eB
                    if greater <= brk or lesser * good + (greater - lesser) * cont > 0:
                        ap = aip
                        break
                    elif (greater << 1) - lesser < dist:
                        ap = aip
                        dist = (greater << 1) - lesser
        return ap

    def fwd_target(cp_i, tA, tB):
        cc = clusters[cp_i]
        sA = cc['m'][-1][0] + cc['m'][-1][2] - 1
        sB = cc['m'][-1][1] + cc['m'][-1][2] - 1
        dist = min(tA - sA, tB - sB)
        cp = len(clusters)
        for cip in range(cp_i + 1, len(clusters)):
            ci = clusters[cip]
            if cc['fa'] == ci['fa'] and cc['fb'] == ci['fb']:
                eA, eB = ci['m'][0][0], ci['m'][0][1]
                if (eA < sA or eB < sB) and ci['m'][-1][0] >= sA and ci['m'][-1][1] >= sB:
                    k = 0
                    while k < len(ci['m']) and (eA < sA or eB < sB):
                        eA, eB = ci['m'][k][0], ci['m'][k][1]
                        k += 1
                if eA >= sA and eB >= sB:
                    if eA - sA > eB - sB:
                        greater, lesser = eA - sA, eB - sB
                    else:
                        lesser, greater = eA - sA, eB - sB
                    if greater <= brk or lesser * good + (greater - lesser) * cont > 0:
                        return cip, eA, eB
                    elif (greater << 1) - lesser < dist:
                        cp, tA, tB = cip, eA, eB
                        dist = (greater << 1) - lesser
        return cp, tA, tB

    def shadowed(cc, ap):
        sA, eA = cc['m'][0][0], cc['m'][-1][0] + cc['m'][-1][2] - 1
        sB, eB = cc['m'][0][1], cc['m'][-1][1] + cc['m'][-1][2] - 1
        if als:
            for i in range(ap, -1, -1):
                a = als[i]
                if a.fa == cc['fa'] and a.fb == cc['fb'] and a.eA >= eA and a.eB >= eB and a.sA <= sA and a.sB <= sB:
                    return True
        return False

    reached = False
    cur_ap = 0
    tgt_cp = len(clusters)
    prev_cp = cur_cp = 0
    while cur_cp < len(clusters):
        cc = clusters[cur_cp]
        if DO_EXTEND and not reached and (cc.get('fused') or shadowed(cc, cur_ap)):
            cc['fused'] = True
            prev_cp += 1
            cur_cp = prev_cp
            continue
        if cc['fa'] not in Aarr:
            Aarr[cc['fa']] = frame_arr(Adna, cc['fa'])
            Alen[cc['fa']] = len(Aarr[cc['fa']]) - 2
        if cc['fb'] not in Barr:
            Barr[cc['fb']] = frame_arr(Bdna, cc['fb'])
            Blen[cc['fb']] = len(Barr[cc['fb']]) - 2
        A, B = Aarr[cc['fa']], Barr[cc['fb']]
        for mi, (msA, msB, mln) in enumerate(cc['m']):
            if reached:
                if als[cur_ap].eA != msA or als[cur_ap].eB != msB:
                    assert mi < len(cc['m']) - 1
                    continue
                als[cur_ap].eA += mln - 1
                als[cur_ap].eB += mln - 1
            else:
                als.append(Al(cc['fa'], cc['fb'], msA, msB, msA + mln - 1, msB + mln - 1))
                cur_ap = len(als) - 1
                if DO_EXTEND or mi != 0:
                    t = rev_target(cur_ap)
                    if ext_back(cur_ap, t, A, B):
                        cur_ap = t
            mo = FWD
            if mi < len(cc['m']) - 1:
                reached = ext_fwd(als[cur_ap], A, cc['m'][mi + 1][0], B, cc['m'][mi + 1][1], mo)
            elif DO_EXTEND:
                tA, tB = Alen[cc['fa']], Blen[cc['fb']]
                tgt_cp, tA, tB = fwd_target(cur_cp, tA, tB)
                if tgt_cp == len(clusters):
                    mo |= OPT
                    if TO_SEQEND:
                        mo |= SEQEND
                reached = ext_fwd(als[cur_ap], A, tA, B, tB, mo)
        if tgt_cp == len(clusters):
            reached = False
        cc['fused'] = True
        if not reached:
            prev_cp += 1
            cur_cp = prev_cp
        else:
            cur_cp = tgt_cp
    parse_delta(als, Adna, Bdna)
    return als


def sframe(f):
    return -(f - 3) if f > 3 else f


def pipeline(refs, qrys, o):
    """returns anchors, clusters(sorted per synteny), alignments rows, delta text."""
    set_matrix(o['matrix'])
    mask, l = o['mask'], o['minMatch']
    rnorm = [(rid, pp.read_string(s)) for rid, s in refs]
    qnorm = [(qid, pp.read_string(s)) for qid, s in qrys]
    nts = [len(s) for _, s in rnorm]
    reftext = ''.join(pp.mask_frame(pp.translate(s, f), 'X', mask) for _, s in rnorm for f in range(1, 7)).lower()
    fn = na.mem if o['mode'] == 'maxmatch' else na.mum if o['mode'] == 'mum' else na.mam
    anchors, clusters_out, rows = [], [], []
    delta = ["reference.fa query.fa\nPROMER\n"]
    for qi, (qid, qs) in enumerate(qnorm):
        syn = []          # list of (refidx, [clusters])
        cur = None
        idA = frA = frB = None
        for fB in range(1, 7):
            text = pp.mask_frame(pp.translate(qs, fB), 'O', mask).lower()
            ms = [(r + 1, q + 1, n) for r, q, n in fn(reftext, text, l)] if reftext and len(text) >= l else []
            for r, q, n in sorted(ms, key=lambda x: (x[1], x[0])):
                anchors.append([qid, fB, r, q, n])
            chains = co.mgaps(ms, o['fixed'], o['maxGap'], o['minCluster'], o['diagFactor'])
            for chain in chains:
                prev_header = True
                for (s1, s2, ln) in chain:
                    loc = locate(s1, ln, nts)
                    if loc is None:
                        continue
                    seqi, fA, sA = loc
                    if cur is None or idA != seqi or frA != fA or frB != fB:
                        cur = next((s for s in syn if s[0] == seqi), None)
                        if cur is None:
                            cur = (seqi, [])
                            syn.append(cur)
                        idA, frA, frB = seqi, fA, fB
                        cur[1].append(dict(fa=fA, fb=fB, m=[]))
                    elif prev_header:
                        cur[1].append(dict(fa=fA, fb=fB, m=[]))
                    if ln > 1:
                        cur[1][-1]['m'].append((sA, s2, ln))
                    prev_header = False
        for seqi, cls in syn:
            if not cls:
                continue
            rid, rs = rnorm[seqi]
            # cluster listing (sorted as extendClusters sorts before the DO_DELTA test)
            cl_sorted = list(cls)
            std_sort(cl_sorted, lambda x, y: x['m'][0][0] < y['m'][0][0])
            for c in cl_sorted:
                clusters_out.append([rid, qid, len(rs), len(qs), sframe(c['fa']), sframe(c['fb']), [list(m) for m in c['m']]])
            als = extend_clusters([dict(c) for c in cls], rs, qs, o)
            delta.append(">%s %s %d %d\n" % (rid, qid, len(rs), len(qs)))
            for a in als:
                sR = trans_c(a.sA, a.fa, len(rs))
                eR = trans_c(a.eA, a.fa, len(rs)) + (-2 if a.fa > 3 else 2)
                sQ = trans_c(a.sB, a.fb, len(qs))
                eQ = trans_c(a.eB, a.fb, len(qs)) + (-2 if a.fb > 3 else 2)
                rows.append([rid, qid, sR, eR, sQ, eQ, a.err, a.sim, a.nonal, list(a.delta)])
                delta.append("%d %d %d %d %d %d %d\n" % (sR, eR, sQ, eQ, a.err, a.sim, a.nonal))
                delta.extend("%d\n" % d for d in a.delta)
                delta.append("0\n")
    return anchors, clusters_out, rows, ''.join(delta)


# ---------------------------------------------------------------- case generator
def rand_codons(rng, n):
    return ''.join(rng.choice('ACGT') for _ in range(3 * n))


def mutate_protein_dna(rng, dna, aa_rate, indel_rate):
    """codon-level divergence: mutate whole codons (nonsynonymous in most cases), plus 3k indels and rare frame-shifting single-base indels."""
    out = []
    i = 0
    while i + 3 <= len(dna):
        cod = dna[i:i + 3]
        r = rng.random()
        if r < aa_rate:
            cod = ''.join(rng.choice('ACGT') for _ in range(3))
        elif r < aa_rate + 0.25 * aa_rate:
            p = rng.randrange(3)
            cod = cod[:p] + rng.choice('ACGT') + cod[p + 1:]       # point mutation (often synonymous)
        r = rng.random()
        if r < indel_rate / 2:
            i += 3
            continue
        out.append(cod)
        if r > 1 - indel_rate / 2:
            out.append(rand_codons(rng, rng.randint(1, 3)))
        i += 3
    return ''.join(out)


def revcomp(s):
    return s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def gen_case(rng):
    nref = rng.randint(1, 3)
    refs = []
    for i in range(nref):
        s = rand_codons(rng, rng.randint(25, 110))
        if rng.random() < .15:
            s = s + 'AC'[:rng.randint(0, 1)]
        if rng.random() < .15:
            k = rng.randrange(len(s)); s = s[:k] + 'N' + s[k + 1:]
        refs.append(("r%d" % i, s))
    qrys = []
    for qi in range(rng.randint(1, 3)):
        parts = []
        for _ in range(rng.randint(1, 3)):
            if rng.random() < .8:
                src = rng.choice(refs)[1]
                a = rng.randrange(0, max(1, len(src) - 30)); a -= a % 3
                seg = src[a:a + rng.randint(45, max(46, len(src) - a))].replace('N', 'A')
                seg = mutate_protein_dna(rng, seg, rng.choice([0.0, 0.05, 0.12, 0.2]), rng.choice([0.0, 0.03, 0.08]))
                if rng.random() < .35:
                    seg = revcomp(seg)
                if rng.random() < .3:
                    seg = seg[rng.randint(0, 2):]
            else:
                seg = rand_codons(rng, rng.randint(8, 30))
            parts.append(seg)
        q = ''.join(parts)
        if rng.random() < .15:
            k = rng.randrange(len(q)); q = q[:k] + rng.choice('NRY') + q[k + 1:]
        qrys.append(("q%d" % qi, q))
    o = dict(minMatch=rng.choice([3, 4, 5, 6]), minCluster=rng.choice([6, 8, 10, 14, 20]), maxGap=rng.choice([10, 20, 30]),
             diagFactor=rng.choice([0.11, 0.11, 0.2]), fixed=rng.choice([5, 5, 3]), breakLen=rng.choice([20, 40, 60]),
             matrix=rng.choice([1, 2, 2, 3]), mask=rng.choice([0, 4, 8, 8]), mode=rng.choice(['mumreference', 'mumreference', 'mum', 'maxmatch']),
             extend=rng.random() > .15, optimize=rng.random() > .2)
    return refs, qrys, o


def selfcheck():
    from Bio.Align import substitution_matrices as sm
    names = {1: 'BLOSUM45', 2: 'BLOSUM62', 3: 'BLOSUM80'}
    letters = 'ARNDCQEGHILKMFPSTWYVBZX'
    for m, name in names.items():
        B = sm.load(name)
        bad = sum(BLOSUM[m][ord(a) - 65][ord(b) - 65] != int(B[a][b]) for a in letters for b in letters)
        print("%s: %d of 529 entries differ from Biopython/NCBI %s" % (name, bad, name))
        if m != 3:
            assert bad == 0
    # sw_alignscore.hh's "BLOSUM80" is not NCBI's BLOSUM80 (A/A = 5 vs 7, W/W = 11 in both): it is kept as the mummer table.
    assert BLOSUM[3][0][0] == 5 and BLOSUM[3][22][22] == 11
    for m in (1, 2, 3):
        assert all(BLOSUM[m][i][j] == BLOSUM[m][j][i] for i in range(26) for j in range(26))
    print("matrices symmetric")


def gen(seed, n, out):
    rng = random.Random(seed)
    with open(out, 'w') as fo:
        for _ in range(n):
            refs, qrys, o = gen_case(rng)
            anchors, clusters, rows, delta = pipeline(refs, qrys, o)
            fo.write(json.dumps(dict(refs=refs, qrys=qrys, options=o, anchors=anchors, clusters=clusters, alignments=rows, delta=delta)) + "\n")


if __name__ == '__main__':
    if sys.argv[1] == 'selfcheck':
        selfcheck()
    else:
        gen(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
