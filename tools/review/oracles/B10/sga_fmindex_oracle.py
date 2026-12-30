#!/usr/bin/env python3
"""Independent Python transcription of the SGA FM-index overlap step (jts/sga master, read as text):
SuffixTools/RLBWT (getOcc/getPC/getFullOcc), BWTAlgorithms (initInterval, updateInterval, updateBothL/R, getExtCount, findInterval),
Algorithm/OverlapAlgorithm.cpp (overlapReadExact/Inexact, findOverlapBlocksExact/Inexact, calculateSeedParameters, createSearchSeeds,
extendSeeds*, extendSeedInexactRight/Left, computeIrreducibleBlocks, _processIrreducibleBlocksExactIterative/Inexact,
extendActiveBlocksRight, isBlockSubstring, calculateBlockErrorRate), Algorithm/OverlapBlock.cpp (removeSubMaximalBlocks, resolveOverlap,
partitionBlockList, removeContainmentBlocks), Algorithm/SearchHistory.cpp (countDifferences, normalize), Util.h isErrorRateAcceptable.

The BWT is built by naive suffix sorting of the '$'-terminated reads (suffix string, then read id), NOT with a concatenated text, so it is
independent of the C# suffix-array construction. The seed de-duplication (std::sort + std::unique) calls the real libstdc++ std::sort through a
shim compiled here with g++, because which of several seeds with one BWT range survives depends on the order of its unstable introsort.

  python3 sga_fmindex_oracle.py gen  <seed> <n_cases>   -> jsonl on stdout
  python3 sga_fmindex_oracle.py brute-check <seed> <n>  -> compares exhaustive exact/inexact search with brute force and prints recall
"""
import ctypes
import json
import os
import random
import subprocess
import sys
import tempfile

import struct
_TOL = struct.unpack('f', struct.pack('f', 0.000001))[0]
SYM = '$ACGT'
CODE = {c: i for i, c in enumerate(SYM)}
COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', '$': '$'}


_SHIM = r"""
#include <algorithm>
struct K { long lo, hi; int i; };
extern "C" void seed_order(const long* lo, const long* hi, int n, int* out) {
    K* k = new K[n];
    for (int i = 0; i < n; ++i) k[i] = K{lo[i], hi[i], i};
    std::sort(k, k + n, [](const K& a, const K& b) { return a.lo == b.lo ? a.hi < b.hi : a.lo < b.lo; });
    for (int i = 0; i < n; ++i) out[i] = k[i].i;
    delete[] k;
}
"""
_shim = None

def std_sort_seeds(seeds):
    """The order in which libstdc++ std::sort(compareLeftRange) leaves the seeds."""
    global _shim
    if _shim is None:
        d = tempfile.mkdtemp()
        with open(os.path.join(d, 'shim.cpp'), 'w') as f: f.write(_SHIM)
        subprocess.run(['g++', '-O2', '-shared', '-fPIC', '-o', os.path.join(d, 'shim.so'), os.path.join(d, 'shim.cpp')], check=True)
        _shim = ctypes.CDLL(os.path.join(d, 'shim.so'))
    n = len(seeds)
    lo = (ctypes.c_long * n)(*[s['rng'][0][0] for s in seeds])
    hi = (ctypes.c_long * n)(*[s['rng'][0][1] for s in seeds])
    out = (ctypes.c_int * n)()
    _shim.seed_order(lo, hi, n, out)
    return [seeds[i] for i in out]

def comp(s): return ''.join(COMP[c] for c in s)
def rev(s): return s[::-1]
def rc(s): return rev(comp(s))


class BWT:
    def __init__(self, reads):
        rows = []
        for rid, s in enumerate(reads):
            t = s + '$'
            for off in range(len(t)):
                rows.append((t[off:], rid, off))
        rows.sort(key=lambda x: (x[0], x[1]))
        self.rows = rows
        self.b = []
        for suf, rid, off in rows:
            self.b.append('$' if off == 0 else (reads[rid] + '$')[off - 1])
        self.n = len(self.b)
        cnt = {c: self.b.count(c) for c in SYM}
        self.pc = {}
        acc = 0
        for c in SYM:
            self.pc[c] = acc
            acc += cnt[c]
        self.rank_read = [rid for (suf, rid, off), ch in zip(rows, self.b) if ch == '$']

    def occ(self, c, i):
        if i < 0: return 0
        return sum(1 for x in self.b[:i + 1] if x == c)

    def full(self, i):
        return {c: self.occ(c, i) for c in SYM}

    def text(self): return ''.join(self.b)


def init_interval(c, bwt):
    lo = bwt.pc[c]
    return [lo, lo + bwt.occ(c, bwt.n - 1) - 1]


def init_pair(c, bwt, rbwt): return [init_interval(c, bwt), init_interval(c, rbwt)]


def update_interval(iv, c, bwt):
    pb = bwt.pc[c]
    return [pb + bwt.occ(c, iv[0] - 1), pb + bwt.occ(c, iv[1]) - 1]


def less(diff, c): return sum(diff[x] for x in SYM if x < c)


def update_l(pair, c, bwt):
    l, u = bwt.full(pair[0][0] - 1), bwt.full(pair[0][1])
    diff = {x: u[x] - l[x] for x in SYM}
    r0 = pair[1][0] + less(diff, c)
    r1 = r0 + diff[c] - 1
    pb = bwt.pc[c]
    return [[pb + l[c], pb + u[c] - 1], [r0, r1]]


def update_r(pair, c, rbwt):
    l, u = rbwt.full(pair[1][0] - 1), rbwt.full(pair[1][1])
    diff = {x: u[x] - l[x] for x in SYM}
    l0 = pair[0][0] + less(diff, c)
    l1 = l0 + diff[c] - 1
    pb = rbwt.pc[c]
    return [[l0, l1], [pb + l[c], pb + u[c] - 1]]


def valid_iv(iv): return iv[0] <= iv[1]
def valid_pair(p): return valid_iv(p[0]) and valid_iv(p[1])


def ext_count(iv, bwt):
    a, b = bwt.full(iv[0] - 1), bwt.full(iv[1])
    return {c: b[c] - a[c] for c in SYM}


def has_dna(cnt): return any(cnt[c] > 0 for c in 'ACGT')
def unique_dna(cnt): return sum(1 for c in 'ACGT' if cnt[c] > 0) == 1
def get_unique(cnt): return [c for c in 'ACGT' if cnt[c] > 0][0]
def comp_counts(cnt): return {'$': cnt['$'], 'A': cnt['T'], 'T': cnt['A'], 'C': cnt['G'], 'G': cnt['C']}


def acceptable(er, thr): return er - _TOL <= thr  # (double)0.000001f


class Block:
    def __init__(self, ranges, raw, olen, nd, qrev, trev, qcomp, back=None):
        self.ranges = ranges
        self.raw = raw
        self.olen = olen
        self.nd = nd
        self.qrev, self.trev, self.qcomp = qrev, trev, qcomp
        self.elim = False
        self.back = sorted(back or [], key=lambda x: x[0])
        if qcomp:
            self.back = [(p, COMP[b]) for p, b in self.back]
        self.fwd = []

    def copy(self):
        b = Block([list(self.ranges[0]), list(self.ranges[1])], [list(self.raw[0]), list(self.raw[1])], self.olen, self.nd,
                  self.qrev, self.trev, self.qcomp)
        b.back = list(self.back)
        b.fwd = list(self.fwd)
        b.elim = self.elim
        return b

    def ext_bwt(self, bwt, rbwt): return bwt if self.trev else rbwt

    def canon_ext(self, bwt, rbwt):
        c = ext_count(self.ranges[1], self.ext_bwt(bwt, rbwt))
        return comp_counts(c) if self.qcomp else c


def intersecting(a, b): return not (b[0] > a[1] or a[0] > b[1])


def resolve_overlap(A, B, bwt, rbwt):
    if A.olen == B.olen:
        assert A.ranges[0] == B.ranges[0]
        return [A]
    hi, lo = (A, B) if A.olen > B.olen else (B, A)
    out = [hi]
    if lo.ranges[0][0] < hi.ranges[0][0] or lo.ranges[0][1] > hi.ranges[0][1]:
        used = {}
        retained = []
        for j in range(lo.ranges[1][0], lo.ranges[1][1] + 1):
            tracing = [j, j]
            upd = [list(lo.raw[0]), list(lo.raw[1])]
            done = False
            while not done:
                tb = rbwt.b[tracing[0]]
                if tb == '$':
                    upd = update_l(upd, '$', bwt)
                    done = True
                tracing = update_interval(tracing, tb, rbwt)
                upd = update_r(upd, tb, rbwt)
            if upd[0][0] == upd[0][1]:
                found = upd[0][0]
            else:
                base = upd[0][0]
                if base in used:
                    found = used[base]
                    used[base] += 1
                else:
                    found = base
                    used[base] = base + 1
            if not intersecting([found, found], hi.ranges[0]):
                retained.append(([found, found], [j, j]))
        for l0, r0 in retained:
            s = lo.copy()
            s.ranges = [l0, r0]
            out.append(s)
    out.sort(key=lambda b: b.ranges[0][0])
    return out


def remove_submaximal(lst, bwt, rbwt):
    lst.sort(key=lambda b: b.ranges[0][0])
    i = 0
    while i < len(lst):
        if i + 1 >= len(lst):
            break
        a, b = lst[i], lst[i + 1]
        if intersecting(a.ranges[0], b.ranges[0]):
            res = resolve_overlap(a, b, bwt, rbwt)
            del lst[i:i + 2]
            lst.extend(res)
            lst.sort(key=lambda x: x.ranges[0][0])
            i = 0
        else:
            i += 1


def find_blocks_exact(w, bwt, rbwt, flags, min_overlap, ol_list, ct_list, state):
    qrev, trev, qcomp = flags
    l = len(w)
    ranges = init_pair(w[l - 1], bwt, rbwt)
    for i in range(l - 2, 0, -1):
        ranges = update_l(ranges, w[i], bwt)
        olen = l - i
        if olen >= min_overlap:
            probe = update_l(ranges, '$', bwt)
            if valid_iv(probe[1]):
                ol_list.append(Block(probe, ranges, olen, 0, qrev, trev, qcomp))
    ranges = update_l(ranges, w[0], bwt)
    left = ext_count(ranges[0], bwt)
    right = ext_count(ranges[1], rbwt)
    if has_dna(left) or has_dna(right):
        state['sub'] = True
    else:
        probe = update_l(ranges, '$', bwt)
        if valid_pair(probe):
            probe = update_r(probe, '$', rbwt)
            ct_list.append(Block(probe, ranges, l, 0, qrev, trev, qcomp))


def update_ranges_right(lst, canonical, bwt, rbwt):
    out = []
    for b in lst:
        rel = COMP[canonical] if b.qcomp else canonical
        b.ranges = update_r(b.ranges, rel, b.ext_bwt(bwt, rbwt))
        if valid_pair(b.ranges):
            b.fwd.append((len(b.fwd), canonical))
            out.append(b)
    return out


def irreducible_exact(bwt, rbwt, in_list, final):
    if not in_list:
        return
    groups = [[b.copy() for b in in_list]]
    while groups:
        incoming = []
        kept = []
        for cur in groups:
            erase = False
            top = cur[0].olen
            ext = {c: 0 for c in SYM}
            idx = 0
            while idx < len(cur) and cur[idx].olen == top:
                for c, v in cur[idx].canon_ext(bwt, rbwt).items(): ext[c] += v
                idx += 1
            if ext['$'] > 0:
                t = 0
                while t < len(cur) and cur[t].olen == top:
                    assert cur[t].canon_ext(bwt, rbwt)['$'] > 0, 'substring read'
                    br = cur[t].copy()
                    br.ranges = update_r(br.ranges, '$', br.ext_bwt(bwt, rbwt))
                    final.append(br)
                    t += 1
                erase = True
            else:
                while idx < len(cur):
                    for c, v in cur[idx].canon_ext(bwt, rbwt).items(): ext[c] += v
                    idx += 1
                if unique_dna(ext):
                    cur[:] = update_ranges_right(cur, get_unique(ext), bwt, rbwt)
                else:
                    for c in 'ACGT':
                        if ext[c] > 0:
                            br = [b.copy() for b in cur]
                            br = update_ranges_right(br, c, bwt, rbwt)
                            incoming.append(br)
                            erase = True
            if not erase:
                kept.append(cur)
        groups = kept + incoming


def count_diff(a, b, maxpos):
    i = j = c = 0
    while i < len(a) and j < len(b):
        if a[i][0] > maxpos or b[j][0] > maxpos:
            break
        if a[i][0] == b[j][0]:
            if a[i][1] != b[j][1]: c += 1
            i += 1
            j += 1
        elif a[i][0] < b[j][0]:
            c += 1
            i += 1
        else:
            c += 1
            j += 1
    while i < len(a) and a[i][0] <= maxpos:
        c += 1
        i += 1
    while j < len(b) and b[j][0] <= maxpos:
        c += 1
        j += 1
    return c


def block_er(t, o):
    back_max = min(t.olen, o.olen)
    bd = count_diff(t.back, o.back, back_max)
    flen = len(t.fwd)
    fd = count_diff(t.fwd, o.fwd, flen - 1)
    return (bd + fd) / (back_max + flen)


def extend_active(active, terminal, bwt, rbwt):
    res = []
    for blk in active:
        ext = blk.canon_ext(bwt, rbwt)
        if ext['$'] > 0 and len(blk.fwd) > 0:
            br = blk.copy()
            br.ranges = update_r(br.ranges, '$', br.ext_bwt(bwt, rbwt))
            terminal.append(br)
        cur = len(blk.fwd)
        if unique_dna(ext):
            cb = get_unique(ext)
            bb = COMP[cb] if blk.qcomp else cb
            blk.ranges = update_r(blk.ranges, bb, blk.ext_bwt(bwt, rbwt))
            blk.fwd.append((cur, cb))
            res.append(blk)
        else:
            for cb in 'ACGT':
                if ext[cb] == 0: continue
                bb = COMP[cb] if blk.qcomp else cb
                br = blk.copy()
                br.ranges = update_r(br.ranges, bb, br.ext_bwt(bwt, rbwt))
                br.fwd.append((cur, cb))
                res.append(br)
    active[:] = res


def irreducible_inexact(bwt, rbwt, er, active, final):
    if not active:
        return
    all_elim = False
    while active and not all_elim:
        terminal = []
        extend_active(active, terminal, bwt, rbwt)
        for t in terminal:
            all_elim = True
            for a in active:
                if a.elim: continue
                inferred = block_er(t, a)
                if a.olen < t.olen and acceptable(inferred, er):
                    a.elim = True
                else:
                    all_elim = False
            if not t.elim:
                final.append(t)
    active.clear()


def compute_irreducible(bwt, rbwt, exact, er, lst, final):
    lst.sort(key=lambda b: -b.olen)  # python sort is stable like std::list::sort
    if exact:
        irreducible_exact(bwt, rbwt, lst, final)
    else:
        irreducible_inexact(bwt, rbwt, er, lst, final)
    lst.clear()


def overlap_exact(seq, bwt, rbwt, min_overlap, irreducible, both, state):
    sufF, sufR, preF, preR, fc, rcn = [], [], [], [], [], []
    find_blocks_exact(seq, bwt, rbwt, (False, False, False), min_overlap, sufF, fc, state)
    if both:
        find_blocks_exact(comp(seq), rbwt, bwt, (False, True, True), min_overlap, sufR, rcn, state)
        find_blocks_exact(rc(seq), bwt, rbwt, (True, False, True), min_overlap, preF, fc, state)
        find_blocks_exact(rev(seq), rbwt, bwt, (True, True, False), min_overlap, preR, rcn, state)
    sufF += fc; preF += fc; sufR += rcn; preR += rcn
    remove_submaximal(sufF, bwt, rbwt)
    remove_submaximal(preF, bwt, rbwt)
    remove_submaximal(sufR, rbwt, bwt)
    remove_submaximal(preR, rbwt, bwt)
    for lst in (sufF, preF, sufR, preR):
        lst[:] = [b for b in lst if b.olen != len(seq)]
    sufF += sufR
    preF += preR
    out = fc + rcn
    if irreducible:
        compute_irreducible(bwt, rbwt, True, 0.0, sufF, out)
        compute_irreducible(bwt, rbwt, True, 0.0, preF, out)
    else:
        out += sufF + preF
    return out


def seed_params(rl, min_overlap, er):
    import math
    hi = int(er * rl)
    if hi > 0:
        lo = int(er * min_overlap)
        if lo == 0: lo = 1
        srl = int(math.ceil(lo / er))
        sl = srl // (lo + 1)
        if sl > min_overlap: sl = min_overlap
    else:
        sl = min_overlap
    return sl, sl


def find_blocks_inexact(w, bwt, rbwt, flags, min_overlap, er, seed_len, seed_stride, max_seeds, ol_list, ct_list, state):
    qrev, trev, qcomp = flags
    ln = len(w)
    region_left = ln - min_overlap
    asl, ass = seed_len, seed_stride
    if asl == 0:
        asl, ass = seed_params(ln, min_overlap, er)
    max_diff_high = int(er * ln)
    cur = []
    start = ln - asl
    while start >= 0:
        cur.append(dict(left=start, right=start, dr=True, sl=asl, z=0, md=max_diff_high, hist=[], rng=init_pair(w[start], bwt, rbwt)))
        start -= ass
        if max_diff_high == 0: break
    nxt = []
    for s in cur:
        a = dict(s)
        ok = True
        while a['right'] - a['left'] + 1 < a['sl']:
            a['right'] += 1
            a['rng'] = update_r(a['rng'], w[a['right']], rbwt)
            if not valid_iv(a['rng'][1]):
                ok = False
                break
        if ok: nxt.append(a)
    cur, nxt = nxt, []
    working = []
    steps = 0
    fail = False
    while cur:
        if max_seeds != -1 and len(cur) > max_seeds:
            fail = True
            break
        for a in cur:
            if a['right'] == ln - 1:
                err = a['z'] / (a['right'] - a['left'] + 1)
                if a['left'] <= region_left and acceptable(err, er):
                    olen = ln - a['left']
                    probe = update_l(a['rng'], '$', bwt)
                    if valid_iv(probe[1]):
                        working.append(Block(probe, a['rng'], olen, a['z'], qrev, trev, qcomp, a['hist']))
                if a['left'] == 0:
                    le = ext_count(a['rng'][0], bwt)
                    re = ext_count(a['rng'][1], rbwt)
                    if has_dna(le) or has_dna(re): state['sub'] = True
            if a['dr']:
                if a['right'] == ln - 1:
                    a['dr'] = False
                    nxt.append(a)
                else:
                    a['right'] += 1
                    if not a['z'] < a['md']:
                        a['rng'] = update_r(a['rng'], w[a['right']], rbwt)
                        if valid_iv(a['rng'][1]): nxt.append(a)
                    else:
                        for c in 'ACGT':
                            pr = update_r(a['rng'], c, rbwt)
                            if valid_iv(pr[1]):
                                br = dict(a)
                                br['rng'] = pr
                                if c != w[a['right']]:
                                    br['z'] += 1
                                    br['hist'] = a['hist'] + [(ln - a['right'], c)]
                                nxt.append(br)
            else:
                a['left'] -= 1
                if a['left'] >= 0:
                    if not a['z'] < a['md']:
                        a['rng'] = update_l(a['rng'], w[a['left']], bwt)
                        if valid_iv(a['rng'][0]): nxt.append(a)
                    else:
                        for c in 'ACGT':
                            pr = update_l(a['rng'], c, bwt)
                            if valid_iv(pr[0]):
                                br = dict(a)
                                br['rng'] = pr
                                if c != w[a['left']]:
                                    br['z'] += 1
                                    br['hist'] = a['hist'] + [(ln - a['left'], c)]
                                nxt.append(br)
        cur, nxt = nxt, []
        if steps % ass == 0:
            cur = std_sort_seeds(cur)
            uniq = []
            for s in cur:
                if not uniq or uniq[-1]['rng'][0] != s['rng'][0]:
                    uniq.append(s)
            cur = uniq
        steps += 1
    if not fail:
        remove_submaximal(working, bwt, rbwt)
        contained = [b for b in working if b.olen == ln]
        ol_list.extend(b for b in working if b.olen != ln)
        for b in contained:
            # terminateContainedBlocks uses the class members (m_pBWT, m_pRevBWT), not this call's arguments, which are swapped for the target-reverse searches:
            # getExtensionBWT(m_pBWT, m_pRevBWT) = (m_pBWT if targetRev else m_pRevBWT) = this call's second argument in every case (R16-WP16, F1500)
            b.ranges = update_r(b.ranges, '$', rbwt)
        ct_list.extend(contained)
    return not fail


def overlap_inexact(seq, bwt, rbwt, min_overlap, er, irreducible, both, sl, ss, ms, state):
    out, working = [], []
    ok = find_blocks_inexact(seq, bwt, rbwt, (False, False, False), min_overlap, er, sl, ss, ms, working, out, state)
    if ok and both:
        ok = find_blocks_inexact(comp(seq), rbwt, bwt, (False, True, True), min_overlap, er, sl, ss, ms, working, out, state)
    if ok:
        if irreducible: compute_irreducible(bwt, rbwt, False, er, working, out)
        else:
            out += working
            working.clear()
    if ok and both:
        ok = find_blocks_inexact(rc(seq), bwt, rbwt, (True, False, True), min_overlap, er, sl, ss, ms, working, out, state)
        if ok:
            ok = find_blocks_inexact(rev(seq), rbwt, bwt, (True, True, False), min_overlap, er, sl, ss, ms, working, out, state)
        if ok:
            if irreducible: compute_irreducible(bwt, rbwt, False, er, working, out)
            else:
                out += working
                working.clear()
    return out if ok else None


def run(reads, min_overlap, er, irreducible, both, sl=0, ss=0, ms=-1):
    n = len(reads)
    bwt, rbwt = BWT(reads), BWT([rev(r) for r in reads])
    if sl > 0 and ss <= 0: ss = sl
    exact = er <= 0.0001
    strands = 2 if both else 1
    edges, sub, ident, aborted = [], [False] * n, set(), []
    for q in range(n):
        if len(reads[q]) < min_overlap: continue
        state = {'sub': False}
        if exact:
            blocks = overlap_exact(reads[q], bwt, rbwt, min_overlap, irreducible, both, state)
        else:
            blocks = overlap_inexact(reads[q], bwt, rbwt, min_overlap, er, irreducible, both, sl, ss, ms, state)
        if blocks is None:
            aborted.append(q)
            continue
        sub[q] = state['sub']
        for b in blocks:
            prim = rbwt if b.trev else bwt
            if not valid_iv(b.ranges[0]): continue
            for k in range(b.ranges[0][0], b.ranges[0][1] + 1):
                t = prim.rank_read[k]
                if b.olen == len(reads[q]):
                    if t != q: ident.add((q, t))
                    continue
                if t == q or b.olen >= len(reads[t]): continue
                edges.append((q * strands + (1 if b.qrev else 0), t * strands + (1 if b.trev else 0), b.olen))
    edges.sort(key=lambda e: (e[0], e[1], -e[2]))
    ident = sorted(ident)
    contained = [sub[r] or any(p == r and o < r for p, o in ident) for r in range(n)]
    return dict(edges=[list(e) for e in edges], sub=sub, ident=[list(p) for p in ident], contained=contained, aborted=aborted,
                bwt=bwt.text(), rbwt=rbwt.text())


def brute(reads, min_overlap, er, both):
    """Definition: per ordered oriented pair the longest proper overlap with mismatches <= er*L (tolerance as SGA)."""
    strands = 2 if both else 1
    o = []
    for r in reads:
        o.append(r)
        if both: o.append(rc(r))
    out = []
    for i, a in enumerate(o):
        for j, b in enumerate(o):
            if i // strands == j // strands: continue
            for L in range(min(len(a), len(b)) - 1, min_overlap - 1, -1):
                mm = sum(1 for x, y in zip(a[len(a) - L:], b[:L]) if x != y)
                if acceptable(mm / L, er):
                    out.append((i, j, L))
                    break
    return sorted(out)


def mutate(rnd, s, rate):
    return ''.join(rnd.choice('ACGT') if rnd.random() < rate else c for c in s)


def make_reads(rnd, kind):
    glen = rnd.randint(40, 160)
    g = ''.join(rnd.choice('ACGT') for _ in range(glen))
    if kind == 'repeat':
        u = ''.join(rnd.choice('ACGT') for _ in range(rnd.randint(4, 9)))
        g = (u * 40)[:glen] if rnd.random() < 0.3 else g[:glen // 2] + u * 3 + g[glen // 2:]
    k = rnd.randint(3, 14)
    reads = []
    for _ in range(k):
        L = rnd.randint(14, 40)
        L = min(L, len(g))
        s = rnd.randint(0, len(g) - L)
        r = g[s:s + L]
        if rnd.random() < 0.5: r = rc(r)
        reads.append(r)
    return reads


def substring_free(reads, both=True):
    keep = []
    for i, r in enumerate(reads):
        dom = False
        for j, o in enumerate(reads):
            if i == j: continue
            if r in o or (both and rc(r) in o):
                if len(o) > len(r) or (len(o) == len(r) and j < i):
                    dom = True
                    break
        if not dom: keep.append(r)
    return keep


def gen(seed, count):
    rnd = random.Random(seed)
    for case in range(count):
        kind = ['exact_all', 'exact_irr', 'inexact_all', 'inexact_irr', 'index', 'exact_all', 'inexact_all', 'exact_irr'][case % 8]
        if kind == 'index':
            k = rnd.randint(1, 5)
            reads = [''.join(rnd.choice('ACGT') for _ in range(rnd.randint(2, 12))) for _ in range(k)]
            b, rb = BWT(reads), BWT([rev(r) for r in reads])
            pats = []
            for _ in range(6):
                p = ''.join(rnd.choice('ACGT') for _ in range(rnd.randint(1, 4)))
                iv = init_interval(p[-1], b)
                for c in reversed(p[:-1]):
                    if not valid_iv(iv): break
                    iv = update_interval(iv, c, b)
                pats.append([p, iv[0], iv[1]])
            sa = [[rid, off] for (suf, rid, off) in b.rows]
            print(json.dumps(dict(kind='index', reads=reads, bwt=b.text(), rbwt=rb.text(), sa=sa, patterns=pats)))
            continue
        both = rnd.random() < 0.85
        reads = make_reads(rnd, 'repeat' if rnd.random() < 0.25 else 'plain')
        mo = rnd.randint(6, 14)
        if kind.startswith('exact'):
            irr = kind == 'exact_irr'
            if irr: reads = substring_free(reads, both)
            if not reads: continue
            res = run(reads, mo, 0.0, irr, both)
            if not irr and both:
                # the definition check on substring-free sets
                sf = substring_free(reads, both)
                if sf == reads:
                    assert [tuple(e) for e in res['edges']] == brute(reads, mo, 0.0, both), (reads, mo)
            print(json.dumps(dict(kind=kind, reads=reads, minOverlap=mo, errorRate=0.0, irreducible=irr, both=both, seedLength=0, seedStride=0, maxSeeds=-1, **res)))
        else:
            irr = kind == 'inexact_irr'
            er = rnd.choice([0.05, 0.08, 0.1, 0.15])
            reads = [mutate(rnd, r, 0.04) if rnd.random() < 0.5 else r for r in reads]
            if irr: reads = substring_free(reads, both)
            if not reads: continue
            sl = rnd.choice([0, 0, 0, 6, 8])
            ss = rnd.choice([0, 3, sl or 1])
            ms = rnd.choice([-1, -1, -1, 6, 40])
            res = run(reads, mo, er, irr, both, sl, ss, ms)
            print(json.dumps(dict(kind=kind, reads=reads, minOverlap=mo, errorRate=er, irreducible=irr, both=both, seedLength=sl, seedStride=ss, maxSeeds=ms, **res)))


def brute_check(seed, count):
    rnd = random.Random(seed)
    tot = miss = extra = 0
    for _ in range(count):
        reads = substring_free(make_reads(rnd, 'plain'), True)
        reads = [mutate(rnd, r, 0.03) for r in reads]
        er = rnd.choice([0.05, 0.1, 0.15])
        mo = rnd.randint(8, 14)
        res = run(reads, mo, er, False, True)
        got = {tuple(e[:3]) for e in res['edges']}
        want = set(brute(reads, mo, er, True))
        tot += len(want)
        miss += len(want - got)
        extra += len(got - want)
    print(json.dumps(dict(cases=count, brute_edges=tot, missed_by_sga_search=miss, extra=extra)))


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'gen': gen(int(sys.argv[2]), int(sys.argv[3]))
    elif mode == 'brute-check': brute_check(int(sys.argv[2]), int(sys.argv[3]))
