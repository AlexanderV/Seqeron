#!/usr/bin/env python3
"""Independent transcription of SPAdes BayesHammer (ablab/spades v3.15.5, assembler/src/projects/hammer; text read via curl,
nothing compiled or run): main.cpp (iteration loop), kmer_data.cpp (index + FillKMerData), valid_kmer_generator.hpp,
hamcluster.cpp (TauOneKMerHamClusterer), kmer_cluster.cpp (KMerClustering: lMeansClustering / SubClusterSingle / ProcessCluster),
expander.cpp, read_corrector.cpp, hammer_tools.cpp (CorrectAllReads, pairs / unpaired), ireadstream.hpp (determine_offset),
io/reads/read.hpp (trimNsAndBadQuality), configs/hammer/config.info, spades_pipeline/stages/error_correction_stage.py.

Declared single-thread / hash-order deviations (identical in the C# port): k-mer index order = ascending 2-bit order (the reference
order is the minimal-perfect-hash order), reads processed in dataset order on one thread, the canonical strand of the Hamming
clustering is chosen by 2-bit value instead of GetHash, every non-ACGT character is 'N', lower case is upper-cased.

usage: bayeshammer_oracle.py gen OUT.jsonl [N] [seed]
"""
import json
import math
import random
import sys

import numpy as np

K = 21
F32 = np.float32
NT = "ACGT"
DIG = {"A": 0, "C": 1, "G": 2, "T": 3}
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}


def rc(s):
    return "".join(COMP[c] for c in reversed(s))


# config.info defaults (+ pipeline: general_max_iterations = options_storage.ITERATIONS = 1)
DEFAULTS = dict(qvoffset=None, trim_quality=4, filter_singletons=False, singleton_threshold=0.995, nonsingleton_threshold=0.9,
                use_hamming_dist=False, hammer_mode=False, initial_refine=True, use_threshold=True, threshold=0.98,
                expand_max_iterations=25, max_iterations=1, default_quality=40)

# ---- libstdc++ std::sort / std::priority_queue helpers (bits/stl_algo.h, bits/stl_heap.h) ----------------------------------
def std_sort(a, comp):
    n = len(a)
    if n > 1:
        _introsort_loop(a, 0, n, 2 * (n.bit_length() - 1), comp)
        _final_insertion_sort(a, 0, n, comp)


def _introsort_loop(a, first, last, depth, comp):
    while last - first > 16:
        if depth == 0:
            _heap_sort(a, first, last, comp)
            return
        depth -= 1
        cut = _partition_pivot(a, first, last, comp)
        _introsort_loop(a, cut, last, depth, comp)
        last = cut


def _partition_pivot(a, first, last, comp):
    mid = first + (last - first) // 2
    _median_to_first(a, first, first + 1, mid, last - 1, comp)
    return _unguarded_partition(a, first + 1, last, first, comp)


def _median_to_first(a, result, x, y, z, comp):
    if comp(a[x], a[y]):
        if comp(a[y], a[z]):
            a[result], a[y] = a[y], a[result]
        elif comp(a[x], a[z]):
            a[result], a[z] = a[z], a[result]
        else:
            a[result], a[x] = a[x], a[result]
    elif comp(a[x], a[z]):
        a[result], a[x] = a[x], a[result]
    elif comp(a[y], a[z]):
        a[result], a[z] = a[z], a[result]
    else:
        a[result], a[y] = a[y], a[result]


def _unguarded_partition(a, first, last, pivot, comp):
    while True:
        while comp(a[first], a[pivot]):
            first += 1
        last -= 1
        while comp(a[pivot], a[last]):
            last -= 1
        if not first < last:
            return first
        a[first], a[last] = a[last], a[first]
        first += 1


def _final_insertion_sort(a, first, last, comp):
    if last - first > 16:
        _insertion_sort(a, first, first + 16, comp)
        for i in range(first + 16, last):
            _unguarded_linear_insert(a, i, comp)
    else:
        _insertion_sort(a, first, last, comp)


def _insertion_sort(a, first, last, comp):
    for i in range(first + 1, last):
        if comp(a[i], a[first]):
            v = a[i]
            a[first + 1:i + 1] = a[first:i]
            a[first] = v
        else:
            _unguarded_linear_insert(a, i, comp)


def _unguarded_linear_insert(a, last, comp):
    v = a[last]
    nxt = last - 1
    while comp(v, a[nxt]):
        a[last] = a[nxt]
        last = nxt
        nxt -= 1
    a[last] = v


def _heap_sort(a, first, last, comp):
    n = last - first
    if n >= 2:
        parent = (n - 2) // 2
        while True:
            _adjust_heap(a, first, parent, n, a[first + parent], comp)
            if parent == 0:
                break
            parent -= 1
    while last - first > 1:
        last -= 1
        v = a[last]
        a[last] = a[first]
        _adjust_heap(a, first, 0, last - first, v, comp)


def _adjust_heap(a, first, hole, n, value, comp):
    top = hole
    second = hole
    while second < (n - 1) // 2:
        second = 2 * (second + 1)
        if comp(a[first + second], a[first + second - 1]):
            second -= 1
        a[first + hole] = a[first + second]
        hole = second
    if (n & 1) == 0 and second == (n - 2) // 2:
        second = 2 * (second + 1)
        a[first + hole] = a[first + second - 1]
        hole = second - 1
    parent = (hole - 1) // 2
    while hole > top and comp(a[first + parent], value):
        a[first + hole] = a[first + parent]
        hole = parent
        parent = (hole - 1) // 2
    a[first + hole] = value




def _push_heap2(a, hole, top, value, comp):
    parent = (hole - 1) // 2
    while hole > top and comp(a[parent], value):
        a[hole] = a[parent]
        hole = parent
        parent = (hole - 1) // 2
    a[hole] = value


def push_heap2(a, comp):
    _push_heap2(a, len(a) - 1, 0, a[-1], comp)


def _adj_heap2(a, hole, length, value, comp):
    top = hole
    second = hole
    while second < (length - 1) // 2:
        second = 2 * (second + 1)
        if comp(a[second], a[second - 1]):
            second -= 1
        a[hole] = a[second]
        hole = second
    if (length & 1) == 0 and second == (length - 2) // 2:
        second = 2 * (second + 1)
        a[hole] = a[second - 1]
        hole = second - 1
    _push_heap2(a, hole, top, value, comp)


def pop_heap2(a, comp):
    n = len(a)
    if n > 1:
        value = a[n - 1]
        a[n - 1] = a[0]
        _adj_heap2(a, 0, n - 1, value, comp)




# ---- globals: quality tables (main.cpp) --------------------------------------------------------------------------------------
QRP = [0.0] * 256   # quality_rprobs
QP = [0.0] * 256    # quality_probs
QL = [0.0] * 256    # quality_lprobs
QLR = [0.0] * 256   # quality_lrprobs
for _q in range(256):
    QRP[_q] = 0.75 if _q < 3 else math.pow(10.0, -_q / 10.0)
    QP[_q] = 1 - QRP[_q]
    QL[_q] = math.log(QP[_q])
    QLR[_q] = math.log(QRP[_q])
LOG3 = math.log(3)


def is_nucl(c):
    return c in "ACGT"


class Rd:
    def __init__(self, seq, qual):
        self.seq = seq
        self.qual = list(qual)

    def trim(self, thr):
        """Read::trimNsAndBadQuality"""
        n = len(self.seq)
        start = 0
        while start < n and not (self.seq[start] != 'N' and self.qual[start] > thr):
            start += 1
        end = n - 1
        while end > -1 and not (self.seq[end] != 'N' and self.qual[end] > thr):
            end -= 1
        if start >= n or end < 0 or end < start:
            self.seq = ""
            self.qual = []
            return 0
        self.seq = self.seq[start:end + 1]
        self.qual = self.qual[start:end + 1]
        return len(self.seq)


def normalize_seq(s):
    return "".join(c if c in "ACGT" else "N" for c in s.upper())


# ---- ValidKMerGenerator<21> (valid_kmer_generator.hpp) ------------------------------------------------------------------------
def gen_kmers(seq, qual, thr=2):
    """returns [(kmer, gen.pos() after Next, correct_probability)] in iteration order"""
    n = len(seq)

    def gq(p):
        return 2 if p >= n else qual[p]

    pos = 0
    while pos < n:
        if gq(pos) >= thr:
            break
        pos += 1
    end = n
    while end > pos:
        if gq(end - 1) >= thr:
            break
        end -= 1
    out = []
    kmer = None
    cp = 1.0
    first = True
    while True:
        # Next()
        has_more = True
        if pos + K > end:
            has_more = False
        elif first or not is_nucl(seq[pos + K - 1]):
            cp = 1.0
            sh = pos
            i = pos
            while i < n:
                if i == K + sh:
                    break
                cp *= QP[gq(i)]
                if not is_nucl(seq[i]):
                    sh = i + 1
                    cp = 1.0
                i += 1
            if i == K + sh:
                kmer = seq[sh:sh + K]
                pos = sh + 1
            else:
                has_more = False
        else:
            kmer = kmer[1:] + seq[pos + K - 1]
            cp *= QP[gq(pos + K - 1)]
            cp /= QP[gq(pos - 1)]
            pos += 1
        first = False
        if not has_more:
            return out
        out.append((kmer, pos, cp))


# ---- KMerStat ------------------------------------------------------------------------------------------------------------------
class Stat:
    __slots__ = ("count", "tq", "qual", "good")

    def __init__(self):
        self.count = 0
        self.tq = F32(1.0)
        self.qual = [0] * K
        self.good = False


def merge(lhs, q, prob):
    lhs.count += 1
    lhs.tq = F32(lhs.tq * F32(prob))
    for i in range(K):
        lhs.qual[i] = min(63, lhs.qual[i] + (q[i] & 63))


# ---- ConcurrentDSU ------------------------------------------------------------------------------------------------------------
class DSU:
    def __init__(self, n):
        self.par = list(range(n))
        self.size = [1] * n
        self.aux = [0] * n

    def find(self, x):
        r = x
        while self.par[r] != r:
            r = self.par[r]
        while x != r:
            nx = self.par[x]
            self.par[x] = r
            x = nx
        return r

    def unite(self, x, y):
        x = self.find(x)
        y = self.find(y)
        if x == y:
            return
        xs, ys = self.size[x], self.size[y]
        xa, ya = self.aux[x], self.aux[y]
        if xs > ys or (xs == ys and x > y):
            x, y = y, x
            xs, ys = ys, xs
            xa, ya = ya, xa
        self.par[x] = y
        self.aux[x] = xa
        self.size[y] = xs + ys
        self.aux[y] = ya

    def set_size(self, i):
        return self.size[self.find(i)]

    def root_aux(self, i):
        return self.aux[self.find(i)]

    def set_root_aux(self, i, v):
        self.aux[self.find(i)] = v


# ---- one iteration over a flat read list --------------------------------------------------------------------------------------
class Data:
    def __init__(self, kmers):
        self.kmers = kmers                       # ascending 2-bit order (the reference: minimal-perfect-hash order)
        self.index = {k: i for i, k in enumerate(kmers)}
        self.stats = [Stat() for _ in kmers]
        self.extra = []                          # push_back_buffer_: never found by checking_seq_idx

    def idx(self, k):
        return self.index.get(k, -1)

    def stat(self, i):
        return self.stats[i] if i < len(self.kmers) else self.extra[i - len(self.kmers)][1]

    def kmer(self, i):
        return self.kmers[i] if i < len(self.kmers) else self.extra[i - len(self.kmers)][0]

    def size(self):
        return len(self.kmers) + len(self.extra)

    def push_back(self, kmer, st):
        self.extra.append((kmer, st))
        return len(self.kmers) + len(self.extra) - 1


def build_data(reads, o):
    counts = {}
    if o["filter_singletons"]:
        for r in reads:
            rr = Rd(r.seq, r.qual)
            if rr.trim(o["trim_quality"]) < K:
                continue
            for kmer, _, _ in gen_kmers(rr.seq, rr.qual):
                counts[kmer] = counts.get(kmer, 0) + 1
                k2 = rc(kmer)
                counts[k2] = counts.get(k2, 0) + 1
    ks = set()
    for r in reads:
        rr = Rd(r.seq, r.qual)
        if rr.trim(o["trim_quality"]) < K:
            continue
        for kmer, _, _ in gen_kmers(rr.seq, rr.qual):
            if o["filter_singletons"] and not counts[kmer] > 1:
                continue
            ks.add(kmer)
            ks.add(rc(kmer))
    return Data(sorted(ks))


def fill_data(data, reads, o):
    for r in reads:
        rr = Rd(r.seq, r.qual)
        if rr.trim(o["trim_quality"]) < K:
            continue
        for kmer, pos, cp in gen_kmers(rr.seq, rr.qual):
            kq = rr.qual[pos - 1:pos - 1 + K]
            prob = 1 - cp
            i = data.idx(kmer)
            if i != -1:
                merge(data.stats[i], kq, prob)
            k2 = rc(kmer)
            i = data.idx(k2)
            if i != -1:
                merge(data.stats[i], kq[::-1], prob)
    for st in data.stats:
        st.good = False


def hamming_cluster(data):
    n = len(data.kmers)
    uf = DSU(n)
    start = 0
    while start < n:
        end = min(start + 64 * 1024, n)
        for idx in range(start, end):
            kmer = data.kmers[idx]
            kr = rc(kmer)
            if kmer > kr:
                continue
            rckidx = -1
            for k in range(K):
                c = DIG[kmer[k]]
                for nc in range(4):
                    if nc == c:
                        continue
                    cand = kmer[:k] + NT[nc] + kmer[k + 1:]
                    cidx = data.idx(cand)
                    if cidx != -1 and uf.root_aux(idx) != 3 and uf.root_aux(cidx) != 3:
                        uf.unite(idx, cidx)
                        rccidx = data.idx(rc(cand))
                        if rckidx == -1:
                            rckidx = data.idx(kr)
                        uf.unite(rckidx, rccidx)
        for idx in range(start, end):
            if uf.set_size(idx) < 2500:
                continue
            if uf.root_aux(idx) != 3:
                uf.set_root_aux(idx, 3)
        start = end
    classes = {}
    for x in range(n):
        classes.setdefault(uf.find(x), []).append(x)
    return [classes[r] for r in sorted(classes)]


# ---- KMerClustering -----------------------------------------------------------------------------------------------------------
class EK:
    def __init__(self, kmer, st):
        self.s = [DIG[c] for c in kmer]
        self.lp = [0.0] * (4 * K)
        for i in range(K):
            q = st.qual[i]
            for j in range(4):
                self.lp[4 * i + j] = (QLR[q] - LOG3) if j != self.s[i] else QL[q]
        self.count = st.count

    def logL(self, center):
        res = 0.0
        for i in range(K):
            res += self.lp[4 * i + center[i]]
        return res

    def hamdist(self, k, tau=K):
        d = 0
        for i in range(K):
            if self.s[i] != k[i]:
                d += 1
                if d > tau:
                    return d
        return d


def hamdist_seq(x, y):
    return sum(1 for i in range(K) if x[i] != y[i])


def consensus(kmers, mask=None, val=0):
    if mask is None:
        if len(kmers) == 1:
            return list(kmers[0].s)
        sel = list(range(len(kmers)))
    else:
        if len(kmers) == 1:
            return list(kmers[0].s)
        sel = [j for j in range(len(kmers)) if mask[j] == val]
    scores = [0] * (4 * K)
    for j in sel:
        for i in range(K):
            scores[4 * i + kmers[j].s[i]] += kmers[j].count
    res = []
    for i in range(K):
        best = 0
        for b in range(1, 4):
            if scores[4 * i + b] > scores[4 * i + best]:
                best = b
        res.append(best)
    return res


def cluster_bic(centers, indices, kmers):
    bs = len(indices)
    cl = len(centers)
    if bs == 0:
        return -math.inf
    loglik = 0.0
    total = 0
    for i in range(bs):
        loglik += kmers[i].count * kmers[i].logL(centers[indices[i]]["c"])
        total = (total + kmers[i].count) & 0xFFFFFFFF
    nparams = (cl - 1) + cl * K + 2 * cl * K
    return loglik - nparams * math.log(float(total)) / 2.0


def lmeans(l, kmers, indices, centers, o):
    while len(centers) < l:
        centers.append({"c": None, "n": 0})
    del centers[l:]
    if l == 1:
        centers[0]["c"] = consensus(kmers)
        centers[0]["n"] = len(kmers)
        for i in range(len(kmers)):
            indices[i] = 0
        return cluster_bic(centers, indices, kmers)
    total_like = 0.0
    if o["initial_refine"]:
        centers[l - 1]["c"] = list(kmers[l - 1].s)
        for i in range(len(kmers)):
            cidx = indices[i]
            cdist = kmers[i].hamdist(centers[cidx]["c"], K)
            mdist = kmers[i].hamdist(centers[l - 1]["c"], cdist)
            if mdist < cdist:
                indices[i] = l - 1
                cidx = l - 1
            total_like += kmers[i].logL(centers[cidx]["c"])
    else:
        for j in range(l):
            centers[j]["c"] = list(kmers[j].s)
        for i in range(len(kmers)):
            mdist = K
            cidx = 0
            for j in range(l):
                cd = kmers[i].hamdist(centers[j]["c"], mdist)
                if cd < mdist:
                    mdist = cd
                    cidx = j
            indices[i] = cidx
            total_like += kmers[i].logL(centers[cidx]["c"])
    changed = True
    improved = True
    loglike = [0.0] * l
    while changed and improved:
        changed = False
        changed_center = [False] * l
        for j in range(l):
            centers[j]["n"] = 0
        curlik = 0.0
        for i in range(len(kmers)):
            if o["use_hamming_dist"]:
                dists = [kmers[i].hamdist(centers[j]["c"]) for j in range(l)]
                new_ind = dists.index(min(dists))
            else:
                for j in range(l):
                    loglike[j] = kmers[i].logL(centers[j]["c"])
                m = max(loglike)
                new_ind = loglike.index(m)
            curlik += loglike[new_ind]
            if indices[i] != new_ind:
                changed = True
                changed_center[indices[i]] = True
                changed_center[new_ind] = True
                indices[i] = new_ind
            centers[indices[i]]["n"] += 1
        improved = curlik > total_like
        if improved:
            total_like = curlik
        for j in range(l):
            if not changed_center[j]:
                continue
            centers[j]["c"] = consensus(kmers, indices, j)
    for j in range(l):
        centers[j]["c"] = consensus(kmers, indices, j)
    return cluster_bic(centers, indices, kmers)


def subcluster_single(data, block, o, vec, newk):
    orig = len(block)
    if orig == 0:
        return 0
    cntthr = max(10, data.stat(block[0]).count // 10)
    maxcls = sum(1 for b in block if data.stat(b).count > cntthr)
    maxgcnt = 0
    for b in block:
        cq = float(F32(F32(1) - data.stat(b).tq))
        if cq > o["singleton_threshold"] or (o["use_threshold"] and cq > o["threshold"]):
            maxgcnt += 1
    maxcls = min(maxcls, maxgcnt) + 1
    kmers = [EK(data.kmer(b), data.stat(b)) for b in block]
    best_like = -math.inf
    best_centers = []
    indices = [0] * orig
    best_indices = [0] * orig
    max_l = 1 if o["hammer_mode"] else orig
    centers = []
    for l in range(1, max_l + 1):
        cur = lmeans(l, kmers, indices, centers, o)
        if cur > best_like:
            best_like = cur
            best_centers = [dict(c=list(c["c"]), n=c["n"]) for c in centers]
            best_indices = list(indices)
        elif l >= maxcls:
            break
    NO = -1
    cic = [NO] * len(best_centers)
    for i in range(orig):
        if kmers[i].hamdist(best_centers[best_indices[i]]["c"]) == 0:
            cic[best_indices[i]] = i
    found = True
    while found:
        found = False
        for k in range(len(best_centers)):
            if found:
                break
            if best_centers[k]["n"] == 0:
                continue
            if cic[k] != NO:
                continue
            for s in range(len(best_centers)):
                if s == k or cic[s] == NO:
                    continue
                if hamdist_seq(best_centers[k]["c"], best_centers[s]["c"]) == 0:
                    for i in range(orig):
                        if indices[i] == k:
                            indices[i] = s
                            best_centers[s]["n"] += 1
                    best_centers[k]["n"] = 0
                    found = True
                    break
    newkmers = 0
    for k in range(len(best_centers)):
        if best_centers[k]["n"] == 0:
            continue
        v = []
        if best_centers[k]["n"] == 1:
            for i in range(orig):
                if indices[i] == k:
                    v.append(block[i])
                    break
        else:
            for i in range(orig):
                if best_indices[i] == k:
                    if cic[k] == i:
                        v.insert(0, block[i])
                    else:
                        v.append(block[i])
            if cic[k] == NO:
                nk = "".join(NT[d] for d in best_centers[k]["c"])
                ni = data.idx(nk)
                if ni == -1:
                    st = Stat()
                    st.count = 0
                    st.tq = F32(1.0)
                    st.good = True
                    ni = data.push_back(nk, st)
                    newkmers += 1
                v.insert(0, ni)
        vec.append(v)
    newk[0] += newkmers
    return newkmers


def process_cluster(data, cls, o, newk):
    if len(cls) == 1:
        s = data.stat(cls[0])
        if float(F32(F32(1) - s.tq)) > o["singleton_threshold"]:
            s.good = True
        else:
            if o["use_threshold"] and float(F32(F32(1) - s.tq)) > o["threshold"]:
                s.good = True
            else:
                s.good = False
        return
    blocks = []
    subcluster_single(data, cls, o, blocks, newk)
    for cb in blocks:
        if len(cb) == 0:
            continue
        center = data.stat(cb[0])
        cq = float(F32(F32(1) - center.tq))
        clq = 1.0
        if len(cb) > 1:
            for j in range(1, len(cb)):
                clq *= float(data.stat(cb[j]).tq)
            clq = 1 - clq
        if (cq > o["singleton_threshold"] and clq > o["nonsingleton_threshold"]) or o["hammer_mode"]:
            center.good = True
        else:
            if o["use_threshold"] and cq > o["threshold"]:
                center.good = True
            else:
                center.good = False


def count_cmp_sort(data, cls):
    std_sort(cls, lambda a, b: data.stat(a).count > data.stat(b).count)


# ---- Expander --------------------------------------------------------------------------------------------------------------------
def expand(data, reads, o):
    changed = 0
    for r in reads:
        rr = Rd(r.seq, r.qual)
        sz = rr.trim(o["trim_quality"])
        if sz < K:
            continue
        covered = [False] * sz
        kidx = [-1] * sz
        for kmer, pos, cp in gen_kmers(rr.seq, rr.qual):
            idx = data.idx(kmer)
            if idx != -1:
                rp = pos - 1
                kidx[rp] = idx
                if data.stats[idx].good:
                    for j in range(rp, rp + K):
                        covered[j] = True
        if not all(covered):
            continue
        for j in range(sz):
            if kidx[j] == -1:
                continue
            st = data.stats[kidx[j]]
            if not st.good:
                changed += 1
                st.good = True
    return changed


# ---- ReadCorrector -----------------------------------------------------------------------------------------------------------------
class State:
    __slots__ = ("pos", "s", "pen", "last", "cpos")

    def __init__(self, pos, s, pen, last, cpos):
        self.pos, self.s, self.pen, self.last, self.cpos = pos, s, pen, last, cpos


def st_less(a, b):
    return a.pen < b.pen or (a.pen == b.pen and a.pos < b.pos)


def pq_push(h, x):
    h.append(x)
    push_heap2(h, st_less)


def pq_pop(h):
    pop_heap2(h, st_less)
    h.pop()


def flush(corr, cand, size_limit):
    if not cand:
        return
    if len(corr) > size_limit:
        pq_push(corr, cand[0])
    else:
        while cand:
            pq_push(corr, cand[0])
            pq_pop(cand)
    cand.clear()


U16 = 0xFFFF
M64 = (1 << 64) - 1


def correct_read_right(data, seq, qual, right_pos, ctr):
    n = len(seq)
    corr = []
    cand = []
    cpos0 = [U16] * 4
    size_thr = int(100 * math.log2(n - right_pos)) + 1
    pen_thr = -float(n - right_pos) * 15.0 / 100
    pos_thr = 8
    pq_push(corr, State(right_pos, seq, 0.0, seq[right_pos - K + 1:right_pos + 1], list(cpos0)))
    while corr:
        cur = corr[0]
        pq_pop(corr)
        pos = cur.pos + 1
        if pos == n:
            return cur.s
        c = cur.s[pos]
        extended = False
        if is_nucl(c):
            last = cur.last[1:] + c
            idx = data.idx(last)
            if idx != -1:
                kd = data.stats[idx]
                pq_push(cand, State(pos, cur.s, cur.pen - (0.0 if kd.good else (1.0 if qual[pos] >= 20 else 2.0)), last, list(cpos0)))
                if kd.good and qual[pos] >= 20:
                    extended = True
            else:
                pq_push(cand, State(pos, cur.s, cur.pen - (2.0 if qual[pos] >= 20 else 3.0), last, list(cpos0)))
        if extended:
            flush(corr, cand, size_thr)
            continue
        if cur.pen < pen_thr:
            flush(corr, cand, size_thr)
            continue
        if ((pos - cur.cpos[0]) & M64) < pos_thr:
            flush(corr, cand, size_thr)
            continue
        cpos = cur.cpos[1:] + [pos & U16]
        for cc in range(4):
            ncc = NT[cc]
            if c == ncc:
                continue
            last = cur.last[1:] + ncc
            idx = data.idx(last)
            if idx == -1:
                continue
            if data.stats[idx].good:
                corrected = cur.s[:pos] + ncc + cur.s[pos + 1:]
                pen = cur.pen - ((5.0 if qual[pos] >= 20 else 1.0) if is_nucl(c) else 0.0)
                pq_push(cand, State(pos, corrected, pen, last, list(cpos)))
        flush(corr, cand, size_thr)
    ctr["uncorrected"] += n - right_pos
    return seq


def correct_one_read(data, rd, ctr):
    seq, qual = rd.seq, rd.qual
    n = len(seq)
    lleft = lright = M64
    solid = 0
    left = right = 0
    for kmer, pos, cp in gen_kmers(seq, qual):
        rp = pos - 1
        idx = data.idx(kmer)
        if idx != -1 and data.stats[idx].good:
            if rp != ((right - K + 2) & M64):
                left = rp
                right = left + K - 1
            else:
                right += 1
            if right - left + 1 > solid:
                lleft, lright, solid = left, right, right - left + 1
    ctr["total"] += n
    if solid and solid != n:
        newseq = correct_read_right(data, seq, qual, lright, ctr)
        newseq = rc(correct_read_right(data, rc(newseq), qual[::-1], n - 1 - lleft, ctr))
        corrected = sum(1 for i in range(n) if seq[i] != newseq[i])
        if corrected:
            ctr["changed_reads"] += 1
            ctr["changed_nt"] += corrected
        rd.seq = newseq
        return True
    return solid == n


# ---- driver ----------------------------------------------------------------------------------------------------------------------
def determine_offset(quals):
    count = 0
    for q in quals:
        if count >= 10000:
            break
        count += 1
        for ch in q:
            v = ord(ch)
            if v < ord(';'):
                return 33
            if v > ord('K'):
                return 64
    return -1


def hammer(lib, opts):
    """lib = dict(left=[(seq, qual|None)], right=[...], single=[...]); returns dict"""
    o = dict(DEFAULTS)
    o.update(opts or {})
    first_list = lib["left"] if lib.get("left") else lib.get("single", [])
    offset = o["qvoffset"]
    if offset is None:
        qs = [q for _, q in first_list if q is not None]
        if qs:
            offset = determine_offset(qs)
            if offset < 0:
                return {"error": "offset"}
        else:
            offset = 33

    def mk(lst):
        out = []
        for s, q in lst:
            s2 = normalize_seq(s)
            if q is None:
                qq = [o["default_quality"]] * len(s2)
            else:
                qq = [ord(ch) - offset for ch in q]
            out.append(Rd(s2, qq))
        return out

    left, right, single = mk(lib.get("left", [])), mk(lib.get("right", [])), mk(lib.get("single", []))
    stats = {}
    for it in range(o["max_iterations"]):
        flat = left + right + single
        data = build_data(flat, o)
        fill_data(data, flat, o)
        classes = hamming_cluster(data)
        newk = [0]
        for cls in classes:
            cls = list(cls)
            count_cmp_sort(data, cls)
            process_cluster(data, cls, o, newk)
        exp_iters = 0
        for _ in range(o["expand_max_iterations"]):
            ch = expand(data, flat, o)
            exp_iters += 1
            if ch < 10:
                break
        ctr = dict(uncorrected=0, total=0, changed_reads=0, changed_nt=0)
        solid = sum(1 for s in data.stats if s.good)

        def run(lst):
            res = []
            for r in lst:
                rr = Rd(r.seq, r.qual)
                rr.trim(o["trim_quality"])
                if len(rr.seq) >= K:
                    ok = correct_one_read(data, rr, ctr)
                else:
                    ok = False
                res.append((ok, rr))
            return res

        lres, rres = run(left), run(right)
        new_left, new_right, unp = [], [], []
        for i in range(len(lres)):
            lo, lr = lres[i]
            ro, rr_ = rres[i]
            if lo and ro:
                new_left.append(lr)
                new_right.append(rr_)
            else:
                if lo:
                    unp.append(lr)
                if ro:
                    unp.append(rr_)
        sres = [rr for ok, rr in run(single) if ok]
        left, right, single = new_left, new_right, unp + sres
        stats = dict(index_kmers=len(data.kmers), solid_kmers=solid, new_kmers=newk[0], expand_iterations=exp_iters,
                     changed_reads=ctr["changed_reads"], changed_nucleotides=ctr["changed_nt"],
                     uncorrected_nucleotides=ctr["uncorrected"], total_nucleotides=ctr["total"], iterations=it + 1)
        if ctr["changed_reads"] < 1:
            break
    return dict(left=[r.seq for r in left], right=[r.seq for r in right], single=[r.seq for r in single], stats=stats)


# ---- case generator ---------------------------------------------------------------------------------------------------------------
def rand_genome(rng, n, repeat):
    g = [rng.choice(NT) for _ in range(n)]
    if repeat and n > 120:
        L = rng.randint(25, 45)
        a = rng.randint(0, n // 2 - L)
        b = rng.randint(n // 2, n - L)
        g[b:b + L] = g[a:a + L]
    return "".join(g)


def sim_read(rng, genome, rl, err, offset, nrate, lowtail):
    g = len(genome)
    rl = min(rl, g)
    p = rng.randint(0, g - rl)
    s = list(genome[p:p + rl])
    if rng.random() < 0.5:
        s = list(rc("".join(s)))
    q = [rng.randint(28, 40) for _ in range(rl)]
    for i in range(rl):
        if rng.random() < err:
            s[i] = rng.choice([c for c in NT if c != s[i]])
            q[i] = rng.randint(3, 22)
        elif rng.random() < nrate:
            s[i] = 'N'
            q[i] = 2
    if lowtail and rng.random() < 0.3:
        t = rng.randint(1, 6)
        for i in range(rl - t, rl):
            q[i] = rng.randint(2, 4)
    if lowtail and rng.random() < 0.2:
        t = rng.randint(1, 4)
        for i in range(t):
            q[i] = rng.randint(2, 4)
    return "".join(s), q


def qstr(q, offset):
    return "".join(chr(v + offset) for v in q)


def gen_case(rng, idx):
    kind = idx % 13
    g = rng.randint(180, 520)
    genome = rand_genome(rng, g, rng.random() < 0.4)
    cov = rng.choice([6, 10, 14, 20, 30])
    rl = rng.randint(35, 80)
    err = rng.choice([0.0, 0.005, 0.01, 0.02, 0.03])
    offset = rng.choice([33, 33, 33, 64])
    nrate = rng.choice([0.0, 0.0, 0.004])
    nreads = max(4, cov * g // rl)
    use_q = True
    opts = {}
    mode = rng.choice(["single", "paired", "mixed"])
    if kind == 1:
        opts["hammer_mode"] = True
    elif kind == 2:
        opts["filter_singletons"] = True
    elif kind == 3:
        opts["use_hamming_dist"] = True
    elif kind == 4:
        opts["initial_refine"] = False
    elif kind == 5:
        opts["use_threshold"] = False
    elif kind == 6:
        opts["max_iterations"] = 2
    elif kind == 7:
        opts["expand_max_iterations"] = 1
    elif kind == 8:
        opts["singleton_threshold"] = rng.choice([0.9, 0.99, 0.999])
        opts["nonsingleton_threshold"] = rng.choice([0.5, 0.8, 0.95])
        opts["threshold"] = rng.choice([0.9, 0.97, 0.99])
    elif kind == 9:
        use_q = False
    elif kind == 10:
        opts["trim_quality"] = rng.choice([2, 10, 20])
    elif kind == 11:
        opts["default_quality"] = rng.choice([10, 25, 41])
        use_q = False
    elif kind == 12:
        err = max(err, 0.02)
        cov = rng.choice([6, 10])
        nreads = max(4, cov * g // rl)
    if use_q and rng.random() < 0.5:
        opts["qvoffset"] = offset

    def mk(n):
        out = []
        for _ in range(n):
            s, q = sim_read(rng, genome, rl, err, offset, nrate, True)
            out.append((s, qstr(q, offset) if use_q else None))
        return out

    lib = {"left": [], "right": [], "single": []}
    if mode in ("single", "mixed"):
        lib["single"] = mk(nreads if mode == "single" else nreads // 3)
    if mode in ("paired", "mixed"):
        m = nreads // 2 if mode == "paired" else nreads // 3
        for _ in range(m):
            a = sim_read(rng, genome, rl, err, offset, nrate, True)
            b = sim_read(rng, genome, rl, err, offset, nrate, True)
            lib["left"].append((a[0], qstr(a[1], offset) if use_q else None))
            lib["right"].append((b[0], qstr(b[1], offset) if use_q else None))
    # with auto offset the first file must contain a char < ';' (offset 33) or > 'K' (offset 64)
    if use_q and "qvoffset" not in opts:
        if offset == 64:
            pass
        first = lib["left"] if lib["left"] else lib["single"]
        has = any(any((ord(c) < ord(';') if offset == 33 else ord(c) > ord('K')) for c in q) for _, q in first if q)
        if not has:
            opts["qvoffset"] = offset
    if offset == 33 and use_q and "qvoffset" not in opts:
        pass
    return {"id": f"bh{idx:03d}", "lib": lib, "opts": opts}


def special_cases():
    cases = []
    # all-quality-in-ambiguous-range: auto offset fails
    s = "ACGTACGGTTCAGGCATCGATCGGATTACAGGCTTAACG"
    cases.append({"id": "bhE01", "lib": {"left": [], "right": [], "single": [(s, "".join(chr(40 + 33 - 33 + 26) for _ in s))]}, "opts": {}})
    # reads shorter than K and all-N reads
    cases.append({"id": "bhE02", "lib": {"left": [], "right": [], "single": [("ACGTACGT", "IIIIIIII"), ("N" * 30, "I" * 30),
                                                                              ("", "")]}, "opts": {"qvoffset": 33}})
    # lower case and IUPAC characters
    g = "ACGTTGCAAGGCTTAACCGGATATCGCGATTAGCAGCAGGCATCAACTGGATCCA"
    cases.append({"id": "bhE03", "lib": {"left": [], "right": [], "single": [(g.lower(), "I" * len(g))] * 6 + [(g[:30] + "R" + g[31:], "I" * len(g))]},
                  "opts": {"qvoffset": 33}})
    return cases


def run_case(c):
    lib = {k: [tuple(x) for x in v] for k, v in c["lib"].items()}
    return hammer(lib, c["opts"])


def main():
    if len(sys.argv) < 3 or sys.argv[1] != "gen":
        print(__doc__)
        return 2
    out = sys.argv[2]
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 140
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 20261209
    rng = random.Random(seed)
    cases = [gen_case(rng, i) for i in range(n)] + special_cases()
    fired = dict(changed=0, dropped=0, paired_split=0)
    with open(out, "w") as f:
        for c in cases:
            c["expect"] = run_case(c)
            e = c["expect"]
            if "stats" in e:
                if e["stats"]["changed_reads"]:
                    fired["changed"] += 1
                tot = len(c["lib"]["left"]) * 2 + len(c["lib"]["single"])
                if len(e["left"]) * 2 + len(e["single"]) < tot:
                    fired["dropped"] += 1
            f.write(json.dumps(c, separators=(",", ":")) + "\n")
    print(len(cases), "cases", fired)
    return 0


if __name__ == "__main__":
    sys.exit(main())
