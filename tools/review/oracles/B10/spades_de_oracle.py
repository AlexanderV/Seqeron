#!/usr/bin/env python3
"""Independent transcription of the SPAdes `DistanceEstimation` stage (R13-WP1, F1000-F1019; A22-4).

Source (ablab/spades tag v3.15.5 assembler/src, read as text): projects/spades/distance_estimation.cpp (estimate_distance, estimate_scaffolding_distance, RefinePairedInfo, estimate_with_estimator),
common/paired_info/{distance_estimation.{hpp,cpp} (GraphDistanceFinder, DistanceEstimator, AbstractDistanceEstimator::ClusterResult), pair_info_filters.hpp (PairInfoWeightChecker, PairInfoFilter),
pair_info_improver.hpp (PairInfoImprover, ContradictionalRemover, FillMissing, TryToAddPairInfo), split_path_constructor.hpp, smoothing_distance_estimation.{hpp,cpp}, data_divider.hpp, peak_finder.hpp,
weights.hpp (WeightDEWrapper), pair_info_bounds.hpp, paired_info.hpp + paired_info_buffer.hpp (PairedIndex / PairedBufferBase: gap form, conjugate views, Merge, Remove), index_point.hpp (float points),
histogram.hpp}, common/math/xmath.h (ULP-based eq/ls/le/ge, round_to_zero), common/assembly_graph/{paths/path_processor.hpp, paths/path_utils.hpp (GetCommonPathsEnd, GetAllPathsBetweenEdges),
dijkstra/*}, configs/debruijn/{distance_estimation.info, config.info (max_repeat_length 8000), pe_params.info (cluster_info true)}.

The input of the stage is a plain graph (edge sequences: vertex = k-mer, conjugate edge = reverse complement, coverage), the library (insert size mean / deviation, read length, cropped distribution) and the raw paired index
(both orientations, as listed by spades_pairinfo_oracle).  DEDistance / DEWeight / DEVariance are 32-bit floats (struct round trips), math::eq is the 4-ULP comparison of xmath.h.
Incoming edges are listed by conjugate id as graph_core.hpp IncomingEdges does (F3120).
Declared deviations: edge ids are indices of the sorted edge sequences (SPAdes: pointers), the 16 thread chunks of FillMissing are one chunk, amb_de (AmbiguousPairInfoChecker, off in the isolate config) is not transcribed.
"""
import heapq, json, math, os, struct, sys

M_PI = 3.14159265358979323846


def f32(x):
    return struct.unpack('f', struct.pack('f', x))[0]


def _bits(x, fmt, ifmt, size):
    return struct.unpack(ifmt, struct.pack(fmt, x))[0]


def _biased(sam, nbits):
    sign = 1 << (nbits - 1)
    if sam & sign:
        return ((~sam) + 1) & ((1 << nbits) - 1)
    return sign | sam


def eq32(a, b):
    a, b = f32(a), f32(b)
    if a != a or b != b:
        return False
    x = _biased(_bits(a, 'f', 'I', 4), 32)
    y = _biased(_bits(b, 'f', 'I', 4), 32)
    return abs(x - y) <= 4


def eq64(a, b):
    if a != a or b != b:
        return False
    x = _biased(_bits(a, 'd', 'Q', 8), 64)
    y = _biased(_bits(b, 'd', 'Q', 8), 64)
    return abs(x - y) <= 4


def eqlong(a, b):
    """math::eq<long, long>: the bits of the integers read as sign-and-magnitude numbers (the NaN test never fires for the magnitudes used)."""
    x = _biased(a & (2 ** 64 - 1), 64)
    y = _biased(b & (2 ** 64 - 1), 64)
    return abs(x - y) <= 4


def mk(eq):
    def ls(a, b):
        return (not eq(a, b)) and a < b
    return (lambda a, b: eq(a, b)), ls, (lambda a, b: ls(b, a)), (lambda a, b: not ls(b, a)), (lambda a, b: not ls(a, b))


EQ32, LS32, GR32, LE32, GE32 = mk(eq32)
EQ64, LS64, GR64, LE64, GE64 = mk(eq64)
EQL, LSL, GRL, LEL, GEL = mk(eqlong)


def m_floor(t, eps):
    return math.floor(t + eps)


def m_round64(t):
    return m_floor(t + 0.5, 1e-10)


def round_to_zero32(t):
    """math::round_to_zero<float>: (int) round(abs(t)), negated when t < 0 (ULP-wise)."""
    t = f32(t)
    r = int(math.floor(f32(f32(f32(abs(t)) + f32(0.5)) + f32(1e-5))))
    return -r if LS32(t, 0.0) else r


# ---------------------------------------------------------------- the graph
def rc(s):
    return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))


class Graph:
    def __init__(self, k, seqs, covs):
        self.k = k
        self.seq = list(seqs)
        self.cov = list(covs)
        idx = {s: i for i, s in enumerate(self.seq)}
        self.cj = [idx[rc(s)] for s in self.seq]
        self.st = [s[:k] for s in self.seq]
        self.en = [s[-k:] for s in self.seq]
        self.outs, self.ins = {}, {}
        for e in range(len(self.seq)):
            self.outs.setdefault(self.st[e], []).append(e)
            self.ins.setdefault(self.en[e], []).append(e)
        for l in self.ins.values():          # graph_core.hpp IncomingEdges: by conjugate id (F3120)
            l.sort(key=lambda e: self.cj[e])
        verts = sorted(set(self.st) | set(self.en))
        self.vid = {v: i for i, v in enumerate(verts)}

    def length(self, e):
        return len(self.seq[e]) - self.k

    def edges(self):
        return range(len(self.seq))

    def out_edges(self, v):
        return self.outs.get(v, [])

    def in_edges(self, v):
        return self.ins.get(v, [])


# ---------------------------------------------------------------- points and the paired index
def point_plus(a, b):
    """PointT::operator+ (merging two points of one histogram)."""
    left = min(f32(a[0] - a[2]), f32(b[0] - b[2]))
    right = max(f32(a[0] + a[2]), f32(b[0] + b[2]))
    return (f32(f32(left + right) * f32(0.5)), f32(a[1] + b[1]), f32(f32(right - left) * f32(0.5)))


class Hist:
    """Histogram<Point> (flat_set ordered by the ULP-aware d)."""

    def __init__(self):
        self.pts = []

    def _find(self, d):
        for i, p in enumerate(self.pts):
            if EQ32(p[0], d):
                return i
        return -1

    def lower(self, d):
        i = 0
        while i < len(self.pts) and LS32(self.pts[i][0], d):
            i += 1
        return i

    def insert(self, p):
        if self._find(p[0]) >= 0:
            return False
        self.pts.insert(self.lower(p[0]), p)
        return True

    def merge_point(self, p):
        i = self._find(p[0])
        if i < 0:
            self.pts.insert(self.lower(p[0]), p)
            return 1
        self.pts[i] = point_plus(self.pts[i], p)
        return 0

    def merge(self, other_pts):
        if not self.pts:
            for p in other_pts:
                self.insert(p)
            return len(self.pts)
        old = len(self.pts)
        for p in other_pts:
            self.merge_point(p)
        return len(self.pts) - old

    def erase(self, d):
        i = self._find(d)
        if i < 0:
            return 0
        del self.pts[i]
        return 1


class Index:
    """PairedIndex / PairedBuffer: gap points (d - length(e1)), the conjugate pair shares the histogram."""

    def __init__(self, g):
        self.g = g
        self.store = {}
        self.size = 0

    def conj(self, ep):
        return (self.g.cj[ep[1]], self.g.cj[ep[0]])

    def minmax(self, ep):
        c = self.conj(ep)
        return (ep, c) if ep < c else (c, ep)

    def canonical(self, e1, e2):
        return (e1, e2) <= self.conj((e1, e2))

    def selfconj(self, e1, e2):
        return e1 == self.g.cj[e2]

    def _insert_one(self, ep, p):
        created = ep not in self.store
        if created:
            self.store[ep] = Hist()
        return created, self.store[ep].merge_point(p)

    def _insert_hist(self, ep, pts):
        created = ep not in self.store
        if created:
            self.store[ep] = Hist()
        return created, self.store[ep].merge(pts)

    def init(self):
        """PairedIndex::Init (GraphPack::InitRRIndices): every edge gets the point (e, e, d = 0, weight 0)."""
        for e in self.g.edges():
            self.add(e, e, (0.0, 0.0, 0.0))

    def add(self, e1, e2, p):
        gap = f32(p[0] - f32(self.g.length(e1)))
        self._insert_with_conj(e1, e2, (gap, p[1], p[2]))

    def _insert_with_conj(self, e1, e2, p):
        minep, maxep = self.minmax((e1, e2))
        sc = self.selfconj(e1, e2)
        created, added = self._insert_one(minep, p)
        self.size += added if sc else 2 * added
        if created and not sc:
            self.store[maxep] = self.store[minep]
        elif sc:
            self._insert_one(minep, p)

    def merge_from(self, buf):
        for (e1, e2), h in sorted(buf.store.items()):
            ep = (e1, e2)
            if ep > self.conj(ep):
                continue
            self._merge(ep[0], ep[1], h.pts)

    def _merge(self, e1, e2, pts):
        minep, maxep = self.minmax((e1, e2))
        sc = self.selfconj(e1, e2)
        created, added = self._insert_hist(minep, pts)
        self.size += added if sc else 2 * added
        if created and not sc:
            self.store[maxep] = self.store[minep]
        elif sc:
            self._insert_hist(minep, pts)

    def get(self, e1, e2):
        h = self.store.get((e1, e2))
        if h is None:
            return []
        off = f32(self.g.length(e1))
        return [(f32(p[0] + off), p[1], p[2]) for p in h.pts]

    def get_edge(self, e1):
        return [(e2, self.get(e1, e2)) for (a, e2) in sorted(self.store) if a == e1]

    def get_half(self, e1):
        return [(e2, h) for e2, h in self.get_edge(e1) if self.canonical(e1, e2)]

    def pairs(self):
        return sorted(self.store)

    def half_pairs(self):
        return [ep for ep in sorted(self.store) if self.canonical(*ep)]

    def contains(self, e):
        return any(a == e or a == self.g.cj[e] for (a, _) in self.store)

    def remove(self, e1, e2, p):
        gap = f32(p[0] - f32(self.g.length(e1)))
        minep, maxep = self.minmax((e1, e2))
        res = 0
        h = self.store.get(minep)
        if h is not None:
            res = h.erase(gap)
        removed = res if self.selfconj(e1, e2) else 2 * res
        self.size -= removed
        for ep in (maxep, minep):
            h = self.store.get(ep)
            if h is not None and not h.pts:
                del self.store[ep]
        return removed


# ---------------------------------------------------------------- bounded Dijkstra + path processor
class Dijkstra:
    def __init__(self, g, bound, max_vertices):
        self.g, self.bound, self.max_vertices = g, bound, max_vertices
        self.dist = {}
        self.limit_exceeded = False

    def run(self, start):
        g = self.g
        q = [(0, g.vid[start], start)]
        nv = 0
        while q:
            d, _, v = heapq.heappop(q)
            if v in self.dist:
                continue
            self.dist[v] = d
            nv += 1
            if nv > self.max_vertices:
                self.limit_exceeded = True
                continue
            if not (nv < self.max_vertices and d <= self.bound):
                continue
            for e in g.out_edges(v):
                w = g.en[e]
                if w not in self.dist:
                    nd = d + g.length(e)
                    if nd <= self.bound:
                        heapq.heappush(q, (nd, g.vid[w], w))


MAX_CALL_CNT, VERTEX_USAGE_ENABLE_THRESHOLD, MAX_VERTEX_USAGE = 3000, 500, 5


def process_paths(g, start, length_bound, end, min_len, max_len, callback, edge_depth_bound=1 << 62):
    """PathProcessor(g, start, length_bound).Process(end, min_len, max_len, callback): callback(path in forward order)."""
    dj = Dijkstra(g, length_bound, 3000)
    dj.run(start)
    st = dict(curr_len=0, depth=0, calls=0, usage=False)
    rev = []
    cnt = {end: 1}
    if end not in dj.dist or dj.dist[end] > max_len:
        return

    def go(v):
        st['calls'] += 1
        if st['calls'] >= MAX_CALL_CNT:
            return True
        if v == start and st['curr_len'] >= min_len:
            callback(list(reversed(rev)))
        inc = [e for e in g.in_edges(v) if g.st[e] in dj.dist]
        inc.sort(key=lambda e: (dj.dist[g.st[e]], -g.cov[e]))
        for e in inc:
            sv = g.st[e]
            if sv not in dj.dist:
                continue
            if dj.dist[sv] + g.length(e) + st['curr_len'] > max_len:
                continue
            if st['depth'] >= edge_depth_bound:
                continue
            if st['calls'] >= VERTEX_USAGE_ENABLE_THRESHOLD and cnt.get(sv, 0) >= MAX_VERTEX_USAGE:
                st['usage'] = True
                continue
            st['curr_len'] += g.length(e)
            st['depth'] += 1
            rev.append(e)
            cnt[sv] = cnt.get(sv, 0) + 1
            trig = go(sv)
            cnt[g.st[e]] -= 1
            rev.pop()
            st['curr_len'] -= g.length(e)
            st['depth'] -= 1
            if trig:
                return True
        return False
    go(end)


def path_upper_bound(k, insert_size, delta):
    ans = 0. + float(insert_size) + delta - float(k) - 2.
    assert GR64(ans, 0.), 'VERIFY(answer > 0)'
    return int(math.floor(ans))


def path_lower_bound(k, l1, l2, gap, delta):
    ans = 0. + float(gap) + float(k) + 2. - float(l1) - float(l2) - delta
    return int(math.floor(ans)) if GR64(ans, 0.) else 0


class DistFinder:
    def __init__(self, g, insert_size, read_length, delta):
        self.g, self.insert_size, self.delta = g, insert_size, float(delta)
        gap = (insert_size - 2 * read_length) & 0xFFFFFFFF
        self.gap = gap - (1 << 32) if gap >= (1 << 31) else gap

    def fill(self, e1, second):
        g = self.g
        ub = path_upper_bound(g.k, self.insert_size, self.delta)
        for e2 in sorted(second):
            lb = path_lower_bound(g.k, g.length(e1), g.length(e2), self.gap, self.delta)
            lens = set()
            process_paths(g, g.en[e1], ub, g.st[e2], lb, ub, lambda p: lens.add(sum(g.length(x) for x in p)))
            res = [x + g.length(e1) for x in sorted(lens)]
            if e1 == e2:
                res.append(0)
            second[e2] = sorted(res)


# ---------------------------------------------------------------- DistanceEstimator
def estimate_edge_pair(g, ep, hist, raw_forward, max_distance):
    e1, e2 = ep
    first_len, second_len = g.length(e1), g.length(e2)
    min_d, max_d = round_to_zero32(hist[0][0]), round_to_zero32(hist[-1][0])
    forward = [f32(x) for x in raw_forward if min_d - max_distance <= x <= max_d + max_distance]
    if not forward:
        return []
    cur = 0
    weights = [f32(0)] * len(forward)

    def addw(i, w):
        weights[i] = f32(weights[i] + f32(w))
    for (pd, pw, _) in hist:
        if LS32(f32(f32(f32(2) * pd) + f32(second_len)), f32(first_len)):
            continue
        while cur + 1 < len(forward) and forward[cur + 1] < pd:
            cur += 1
        if cur + 1 < len(forward) and LS32(f32(forward[cur + 1] - pd), f32(pd - forward[cur])):
            cur += 1
            if LE32(abs(f32(forward[cur] - pd)), f32(max_distance)):
                addw(cur, pw)
        elif cur + 1 < len(forward) and EQ32(f32(forward[cur + 1] - pd), f32(pd - forward[cur])):
            if LE32(abs(f32(forward[cur] - pd)), f32(max_distance)):
                addw(cur, pw * 0.5)
            cur += 1
            if LE32(abs(f32(forward[cur] - pd)), f32(max_distance)):
                addw(cur, pw * 0.5)
        else:
            if LE32(abs(f32(forward[cur] - pd)), f32(max_distance)):
                addw(cur, pw)
    return [(int(forward[i]), float(weights[i])) for i in range(len(forward)) if GE32(weights[i], 0.0)]


def cluster_result(estimated, linkage):
    out = Hist()
    i = 0
    while i < len(estimated):
        left = i
        w = f32(estimated[i][1])
        while i + 1 < len(estimated) and estimated[i + 1][0] - estimated[i][0] <= linkage:
            i += 1
            w = f32(w + f32(estimated[i][1]))
        center = f32((estimated[left][0] + estimated[i][0]) * 0.5)
        var = f32((estimated[i][0] - estimated[left][0]) * 0.5)
        out.insert((center, w, var))
        i += 1
    return out.pts


def estimate_clustered(g, raw, finder, linkage, max_distance, result):
    buf = Index(g)
    for e1 in g.edges():
        second = {e2: None for e2, _ in raw.get_half(e1)}
        finder.fill(e1, second)
        for e2 in sorted(second):
            hist = raw.get(e1, e2)
            est = estimate_edge_pair(g, (e1, e2), hist, second[e2], max_distance)
            res = cluster_result(est, linkage)
            for p in res:
                buf.add(e1, e2, (p[0], p[1], 0.0))      # PairedInfoBuffer = RawPointTraits: the variance is sliced off
    result.merge_from(buf)


def filter_index(index, threshold):
    """PairInfoFilter(PairInfoWeightChecker(threshold)).Filter; returns (size before, size after)."""
    before = index.size
    for ep in index.pairs():
        bad = [p for p in index.get(*ep) if not GE64(float(p[1]), threshold)]
        for p in bad:
            index.remove(ep[0], ep[1], p)
    return before, index.size


def refine(g, index):
    for ep in index.pairs():
        infos = index.get(*ep)
        if not infos:
            continue
        prev, i = 0, 1
        while i < len(infos):
            it, pv = infos[i], infos[prev]
            if LE32(abs(f32(it[0] - pv[0])), f32(it[2] + pv[2])):
                success = False
                total = pv[1]
                for j in range(i, len(infos)):
                    inner = infos[j]
                    total = f32(total + inner[1])
                    if EQ32(f32(inner[0] + pv[0]), 0.0):
                        success = True
                        var = f32(inner[0] + inner[2])
                        for q in infos[prev:j]:
                            index.remove(ep[0], ep[1], q)
                        index.remove(ep[0], ep[1], inner)
                        index.add(ep[0], ep[1], (0.0, total, var))
                        break
                break
            i += 1


# ---------------------------------------------------------------- PairInfoImprover
def clusters_intersect(p1, p2):
    return LE32(p1[0], f32(f32(p2[0] + p1[2]) + p2[2])) and LE32(p2[0], f32(f32(p1[0] + p2[2]) + p1[2]))


def try_add(index, e1, e2, p):
    for q in index.get(e1, e2):
        if clusters_intersect(q, p):
            return False
    index.add(e1, e2, p)
    return True


def all_paths(g, e1, e2, min_d, max_d):
    paths = []
    process_paths(g, g.en[e1], max_d, g.st[e2], min_d, max_d, lambda p: paths.append(p))
    return paths


def is_consistent(g, e1, e2, p1, p2, max_len):
    if LE32(p1[0], 0.0) or LE32(p2[0], 0.0) or GR32(p1[0], p2[0]):
        return True
    pi_dist = float(f32(p2[0] - p1[0]))
    first_length = g.length(e1)
    var = float(f32(p1[2] + p2[2]))
    if LE64(pi_dist, first_length + var) and LE64(float(first_length), pi_dist + var):
        if g.en[e1] == g.st[e2]:
            return True
        return len(all_paths(g, e1, e2, 0, int(math.ceil(pi_dist - first_length + var)))) > 0
    if GR32(p2[0], f32(p1[0] + f32(first_length))):
        return len(all_paths(g, e1, e2, int(math.floor(pi_dist - first_length - var)), int(math.ceil(pi_dist - first_length + var)))) > 0
    return False


def remove_contradictional(g, index, max_repeat):
    to_remove = Index(g)
    for e in g.edges():
        if g.length(e) >= max_repeat and index.contains(e):
            for e1, h1 in index.get_edge(e):
                for e2, h2 in index.get_edge(e):
                    if e1 == e2:
                        continue
                    for p1 in h1:
                        for p2 in h2:
                            if not is_consistent(g, e1, e2, p1, p2, max_repeat):
                                if LS32(p1[1], p2[1]):
                                    to_remove.add(e, e1, p1)
                                else:
                                    to_remove.add(e, e2, p2)
    cnt = 0
    for ep in to_remove.half_pairs():
        for p in to_remove.get(*ep):
            cnt += index.remove(ep[0], ep[1], p)
    return cnt


def common_path_end(g, e1, e2, min_dist, max_dist, dj):
    assert min_dist >= g.length(e1) and max_dist >= g.length(e1), 'VERIFY(min_dist >= length(e1))'
    res = []
    dist = max_dist - g.length(e1)
    cv = g.st[e2]
    if cv not in dj.dist:
        return res
    cur = dj.dist[cv]
    if cur > dist:
        return res
    suffix = 0
    while cur > 0:
        found, prev = False, None
        for e in g.in_edges(cv):
            if g.st[e] in dj.dist and suffix + g.length(e) + dj.dist[g.st[e]] <= dist:
                if found:
                    return list(reversed(res))
                found, prev = True, e
        if not found:
            return res
        suffix += g.length(prev)
        assert cur >= g.length(prev)
        cur -= g.length(prev)
        cv = g.st[prev]
        res.append(prev)
    return list(reversed(res))


def split_paths(g, cur_edge, index, is_mean, is_var):
    pis = [(cur_edge, e2, p) for e2, h in index.get_edge(cur_edge) for p in h]
    pis.sort(key=lambda x: (-x[2][0], x[1]))
    result = []
    if not pis:
        return result
    used = [False] * len(pis)
    ub = path_upper_bound(g.k, int(is_mean), is_var)
    dj = Dijkstra(g, ub, 3000)
    dj.run(g.en[cur_edge])
    for i in range(len(pis), 0, -1):
        cur = pis[i - 1]
        d, w, var = float(cur[2][0]), cur[2][1], cur[2][2]
        if LE64(d, 0.0) or used[i - 1]:
            continue
        common = common_path_end(g, cur_edge, cur[1], int(d - var), int(d + var), dj)
        sub = []
        if common:
            total = sum(g.length(x) for x in common)
            for x in common:
                cp = (f32(d - float(total)), w, var)
                sub.append((cur_edge, x, cp))
                total -= g.length(x)
                for ind in range(i - 1):
                    q = pis[ind]
                    if q[1] == x and EQ32(q[2][0], cp[0]):
                        used[ind] = True
        sub.append(cur)
        result.append(sub)
    return result


def fill_missing(g, index, is_mean, is_var):
    to_add = Index(g)
    for e in g.edges():
        for path in split_paths(g, e, index, is_mean, is_var):
            for (a, b, p) in path:
                try_add(to_add, a, b, p)
    cnt = 0
    for ep in to_add.half_pairs():
        for p in to_add.get(*ep):
            cnt += 1 if try_add(index, ep[0], ep[1], p) else 0
    return cnt


def improve(g, index, is_mean, is_var, max_repeat):
    stats = []
    for _ in range(2):
        extra = remove_contradictional(g, index, max_repeat)
        missing = fill_missing(g, index, is_mean, is_var)
        stats.append([missing, extra])
    return stats


# ---------------------------------------------------------------- scaffolding index (SmoothingDistanceEstimator)
class WeightWrapper:
    def __init__(self, hist, insert_size):
        self.insert_size = int(insert_size)
        keys = sorted(hist)
        total = sum(hist.values())
        self.left_x = keys[0]
        prev, pv = keys[0], hist[keys[0]]
        self.new = [pv / float(total)]
        for x in keys[1:]:
            y = hist[x]
            tan = (float(y) - float(pv)) / (x - prev)
            for i in range(prev + 1, x + 1):
                self.new.append((float(pv) + tan * (i - prev)) / float(total))
            prev, pv = x, y

    def weight(self, x):
        xx = self.insert_size - self.left_x + x - 1
        if not (0 <= xx < len(self.new)):
            return 0.0
        return 1000. * self.new[xx]


def fft(vect, invert):
    n = len(vect)
    lg = 0
    while (1 << lg) < n:
        lg += 1
    while n < (1 << lg):
        vect.append(0j)
        n += 1

    def rev(num):
        r = 0
        for i in range(lg):
            if num & (1 << i):
                r |= 1 << (lg - 1 - i)
        return r
    for i in range(n):
        if i < rev(i):
            vect[i], vect[rev(i)] = vect[rev(i)], vect[i]
    ln = 2
    while ln < 1 + n:
        ang = 2 * M_PI / float(ln) * (-1 if invert else 1)
        wlen = complex(math.cos(ang), math.sin(ang))
        for i in range(0, n, ln):
            w = complex(1.0, 0.0)
            for j in range(ln >> 1):
                u = vect[i + j]
                v = _cmul(vect[i + j + (ln >> 1)], w)
                vect[i + j] = u + v
                vect[i + j + (ln >> 1)] = u - v
                w = _cmul(w, wlen)
        ln <<= 1
    if invert:
        for i in range(n):
            vect[i] = complex(vect[i].real / float(n), vect[i].imag / float(n))


def _cmul(a, b):
    return complex(a.real * b.real - a.imag * b.imag, a.real * b.imag + a.imag * b.real)


class PeakFinder:
    def __init__(self, xs, ys, delta, percentage):
        self.x, self.y = xs, ys
        self.delta, self.percentage = delta, percentage
        self.size = len(xs)
        self.xl, self.xr = xs[0], xs[-1] + 1
        self.n = self.xr - self.xl
        self.hist = []
        ind = 0
        for i in range(self.n):
            if ind == self.size - 1:
                self.hist.append(complex(float(self.xr), 0.0))
            else:
                self.hist.append(complex(((i + self.xl - xs[ind]) * ys[ind + 1] + ys[ind] * (xs[ind + 1] - i - self.xl)) / float(1 * (xs[ind + 1] - xs[ind])), 0.0))
            if ind < self.size and i == xs[ind + 1] - self.xl:
                ind += 1

    def smooth(self, cutoff):
        n = self.n
        if n == 1:
            self.hist[0] = complex(self.y[0], 0.0)
            return
        np_ = int(float(n) * self.percentage)
        if np_ == 0:
            np_ += 1
        mb = me = 0.0
        for i in range(np_):
            mb += self.hist[i].real
            me += self.hist[n - i - 1].real
        mb /= 1. * float(np_)
        me /= 1. * float(np_)
        self.x1 = float(np_) / 2.
        self.x2 = float(n) - float(np_) / 2.
        self.y1, self.y2 = mb, me

        def base(i):
            return self.y1 + (self.y2 - self.y1) * (float(i) - self.x1) / (self.x2 - self.x1)
        for i in range(n):
            self.hist[i] = complex(self.hist[i].real - base(i), self.hist[i].imag)
        fft(self.hist, False)
        ncrit = int(cutoff)
        for i in range(min(n, ncrit)):
            f = 1. - (float(i) * float(i) * 1.) / float(ncrit * ncrit)
            self.hist[i] = complex(self.hist[i].real * f, self.hist[i].imag * f)
        for i in range(ncrit, len(self.hist)):
            self.hist[i] = 0j
        fft(self.hist, True)
        for i in range(n):
            self.hist[i] = complex(self.hist[i].real + base(i), self.hist[i].imag)

    def _r(self, d):
        return self.hist[d - self.xl].real

    def _is_peak(self, peak):
        im = peak
        for j in range(self.xl, self.xr):
            if LS64(self._r(im), self._r(j)):
                im = j
        return abs(im - peak) <= self.delta

    def peaks(self):
        n = self.xr - self.xl
        was = [False] * n
        peaks = {}
        iteration = 0
        for l in range(n):
            if was[l]:
                continue
            was[l] = True
            index = l + self.xl
            while index < self.xr - 1 and index > self.xl and iteration < 5:
                rd = self._r(index + 1) - self._r(index)
                ld = self._r(index) - self._r(index - 1)
                if GR64(rd, 0.) and GR64(rd, -ld):
                    index += 1
                    if (iteration & 1) == 0:
                        iteration += 1
                elif LE64(ld, 0.):
                    index -= 1
                    if (iteration & 1) == 1:
                        iteration += 1
                else:
                    break
            if index < 0:
                continue
            if self._is_peak(index):
                w = 0.
                lb = self.xl if self.xl > index - 20 else index - 20
                rb = self.xr if self.xr < index + 1 + 20 else index + 1 + 20
                for i in range(lb, rb):
                    w += self.hist[i - self.xl].real
                if index not in peaks:
                    peaks[index] = 100. * w
        return sorted(peaks.items())


def merge_into(what, where, shift):
    if not what:
        return
    sh = [(f32(p[0] + float(shift)), p[1], p[2]) for p in what]
    if not where.pts:
        for p in sh:
            where.insert(p)
        return
    if LS32(where.pts[-1][0], f32(what[0][0] + f32(float(shift)))) or GR32(where.pts[0][0], f32(what[-1][0] + f32(float(shift)))):
        for p in sh:
            where.insert(p)
        return
    for p in sh:
        i = where.lower(p[0])
        if i < len(where.pts) and EQ32(p[0], where.pts[i][0]):
            q = (p[0], f32(p[1] + where.pts[i][1]), p[2])
            where.erase(q[0])
            where.insert(q)
        else:
            where.pts.insert(i, p)


def extend_right(g, raw, first, current, data, shift, max_shift):
    if current == first:
        return
    end = g.en[current]
    if len(g.in_edges(end)) > 1:
        return
    for nxt in g.out_edges(end):
        h = raw.get(first, nxt)
        if -shift < max_shift:
            extend_right(g, raw, first, nxt, data, shift - g.length(current), max_shift)
        merge_into(h, data, shift - g.length(current))


def find_edge_pair_distances(g, ep, raw_hist, ade, wrap):
    fl, sl = g.length(ep[0]), g.length(ep[1])
    data = []
    for p in raw_hist.pts:
        rd = round_to_zero32(p[0])
        if GEL(2 * rd + sl, fl) and rd + 1000 >= fl:
            data.append(p)
    pw = 0.
    for p in data:
        pw += float(p[1])
    if LS64(pw, 3.):
        return []
    # DataDivider::DivideAndSmoothData
    infos, clusters = [], []
    begin = 0
    for i in range(len(data)):
        new = i == len(data) - 1 or GR32(abs(f32(data[i + 1][0] - data[i][0])), f32(ade['threshold']))
        if new:
            lo, hi = round_to_zero32(data[begin][0]), round_to_zero32(data[i][0])
            nb = len(infos)
            for j in range(lo, hi + 1):
                val = 0.
                for k in range(begin, i + 1):
                    val += float(data[k][1]) * wrap.weight(j - round_to_zero32(data[k][0]))
                infos.append((j, f32(val)))
            clusters.append((nb, len(infos)))
            begin = i + 1
    result = []
    for (b, e) in clusters:
        data_length = infos[e - 1][0] - infos[b][0] + 1
        if e - b > ade['minPeakPoints']:
            delta = int(m_round64(float(data_length) * ade['deltaCoeff']))
            pf = PeakFinder([x for x, _ in infos[b:e]], [float(y) for _, y in infos[b:e]], delta, ade['percentage'])
            pf.smooth(ade['cutoff'])
            peaks = pf.peaks()
            if not peaks:
                continue
            im = 0
            for i in range(len(peaks)):
                if LS64(peaks[im][1], peaks[i][1]):
                    im = i
            result.append(peaks[im])
    if not result:
        return []
    im = 0
    for i in range(len(result)):
        if LS64(result[im][1], result[i][1]):
            im = i
    return [r for r in result if r[1] > .5 * result[im][1]]


def estimate_scaffolding(g, raw, finder, linkage, ade, wrap, result):
    buf = Index(g)
    for e1 in g.edges():
        second = {e2: None for e2, _ in raw.get_half(e1)}
        finder.fill(e1, second)
        for e2 in sorted(second):
            est = []
            hist = Hist()
            for p in raw.get(e1, e2):
                hist.insert(p)
            extend_right(g, raw, e1, e2, hist, 0, 1000)
            if not second[e2]:
                est = find_edge_pair_distances(g, (e1, e2), hist, ade, wrap)
            for p in cluster_result(est, linkage):
                buf.add(e1, e2, (p[0], p[1], 0.0))
    result.merge_from(buf)


# ---------------------------------------------------------------- the stage
ADE = dict(threshold=80, rangeCoeff=0.2, deltaCoeff=0.4, percentage=0.01, cutoff=3, minPeakPoints=3, derivativeThreshold=0.2)


def distance_estimation(g, lib, raw_rows, opt=None):
    """lib: dict(mean, deviation, readLength, dist {int: count}); raw_rows: [[e1, e2, d, w]] (both orientations).  Returns dict with the clustered/scaffolding points and the counters."""
    opt = dict(dict(clusteredFilterThreshold=2.0, linkageCoeff=0.0, maxDistanceCoeff=2.0, maxDistanceCoeffScaff=2000.0, maxRepeatLength=8000, scaffolding=True, improve=True), **(opt or {}))
    raw = Index(g)
    for e1, e2, d, w in raw_rows:
        h = raw.store.setdefault((e1, e2), Hist())
        h.insert((f32(d - f32(g.length(e1))), f32(w), 0.0))
    dev = lib['deviation']
    delta = int(dev)
    linkage = int(opt['linkageCoeff'] * dev)
    finder = DistFinder(g, int(m_round64(lib['mean'])), lib['readLength'], delta)
    max_distance = int(opt['maxDistanceCoeff'] * dev)
    out = dict(counters={})
    clustered = Index(g)
    clustered.init()
    estimate_clustered(g, raw, finder, linkage, max_distance, clustered)
    b, a = filter_index(clustered, opt['clusteredFilterThreshold'])
    out['clusteredFilter'] = [b, a]
    refine(g, clustered)
    out['improver'] = improve(g, clustered, lib['mean'], dev, opt['maxRepeatLength']) if opt['improve'] else []
    out['clusteredSize'] = clustered.size
    out['clustered'] = dump(g, clustered)
    if opt['scaffolding'] and lib['dist']:
        scaf = Index(g)
        scaf.init()
        wrap = WeightWrapper({int(k): v for k, v in lib['dist'].items()}, lib['mean'])
        estimate_scaffolding(g, raw, finder, linkage, ADE, wrap, scaf)
        b, a = filter_index(scaf, 0.0)
        out['scaffoldingFilter'] = [b, a]
        out['scaffolding'] = dump(g, scaf)
    return out


def dump(g, index):
    rows = []
    for ep in index.pairs():
        for p in index.get(*ep):
            rows.append([ep[0], ep[1], float(p[0]), float(p[1]), float(p[2])])
    return rows


def case_from_pipeline(g_obj, stats, thr_edges, libs_in, ks):
    """Build the DE input of a pair-info oracle run (spades_pairinfo_oracle.run_case): edges (sorted sequences), coverage, per usable library the estimate and the raw index."""
    seqs = sorted(g_obj.E[e]['seq'] for e in g_obj.E)
    by_seq = {g_obj.E[e]['seq']: e for e in g_obj.E}
    covs = [g_obj.cov(by_seq[s]) for s in seqs]
    return seqs, covs


def gen(seed, n, out, scale=1.0):
    import random
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import spades_pairinfo_oracle as po
    import spades_oracle as so
    sys.setrecursionlimit(100000)
    rng = random.Random(seed)
    rows = []
    while len(rows) < n:
        genome, reads, ks, libs, specs, rl = po.sim_case(rng)
        try:
            contigs, thr, stats, sk, edges = po.run_case(reads, ks, libs)
        except (AssertionError, ZeroDivisionError, ValueError, KeyError):
            continue
        if sk or so.VERIFY_FAIL[0] or not any(s['usable'] for s in stats):
            continue
        g = so.LAST_GRAPH[0]
        seqs, covs = case_from_pipeline(g, stats, edges, libs, ks)
        graph = Graph(g.k, seqs, covs)
        res = []
        for li, st in enumerate(stats):
            if not st['usable']:
                res.append(None)
                continue
            est = st['estimate']
            lib = dict(mean=est['mean'], deviation=est['deviation'], readLength=rl, dist={str(k): v for k, v in est['dist']})
            try:
                out_ = distance_estimation(graph, dict(lib, dist={int(k): v for k, v in lib['dist'].items()}), st['raw'])
            except AssertionError:
                out_ = None
            res.append(dict(lib=lib, raw=st['raw'], expected=out_))
        rows.append(dict(id=len(rows), genome=genome, readLength=rl, specs=specs, ks=ks, libs=libs, k=g.k, edges=seqs, cov=covs, results=res))
    with open(out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r) + '\n')
    nl = sum(1 for r in rows for x in r['results'] if x)
    print('rows', len(rows), 'libs', nl, 'clustered pts', sum(len(x['expected']['clustered']) for r in rows for x in r['results'] if x and x['expected']),
          'scaffolding pts', sum(len(x['expected'].get('scaffolding', [])) for r in rows for x in r['results'] if x and x['expected']))


def synth_case(rng):
    """A random small graph (vertices = k-mers, both strands), a random library and a random raw index; no read simulation, so any topology (loops, gaps, self-conjugate edges, edges of 8000+) is reachable."""
    k = rng.choice([5, 7, 9])
    nv = rng.randint(3, 9)
    verts = []
    while len(verts) < nv:
        v = ''.join(rng.choice('ACGT') for _ in range(k))
        if v != rc(v) and v not in verts and rc(v) not in verts:
            verts.append(v)
    long_edge = rng.random() < 0.25
    seqs = {}

    def add_edge(s, t, ln):
        body = ''.join(rng.choice('ACGT') for _ in range(max(0, ln)))
        seq = s + body + t if ln >= 0 else None
        if ln == 0:
            seq = s + t[:0] + t if False else None
        return seq
    edges = []
    ne = rng.randint(nv, 2 * nv + 2)
    for _ in range(ne):
        a, b = rng.randrange(nv), rng.randrange(nv)
        s = verts[a] if rng.random() < 0.5 else rc(verts[a])
        t = verts[b] if rng.random() < 0.5 else rc(verts[b])
        ln = rng.choice([1, 2, 5, 20, 40, 90, 150, 300, 600, 1200])
        if long_edge and rng.random() < 0.3:
            ln = rng.choice([8000, 8500, 9000])
        body = ''.join(rng.choice('ACGT') for _ in range(ln))
        seq = s + body + t
        edges.append(seq)
    if rng.random() < 0.2:      # a self-conjugate edge s -> rc(s): X + rc(X)
        x = ''.join(rng.choice('ACGT') for _ in range(k + rng.randint(1, 30)))
        edges.append(x + rc(x))
    allseqs = sorted(set(edges) | {rc(e) for e in edges})
    covs = [round(rng.uniform(5, 60), 2) for _ in allseqs]
    idx = {sq: i for i, sq in enumerate(allseqs)}
    covs = [covs[min(i, idx[rc(sq)])] for i, sq in enumerate(allseqs)]       # conjugate edges share the coverage
    g = Graph(k, allseqs, covs)
    mean = rng.choice([200, 250, 300, 500, 800, 1500])
    dev = rng.choice([10.0, 20.0, 35.0, 60.0])
    rl = rng.choice([50, 75, 100])
    dist = {}
    for x in range(int(mean - 4 * dev), int(mean + 4 * dev) + 1):
        dist[x] = max(1, int(200 * math.exp(-((x - mean) ** 2) / (2 * dev * dev))))
    lib = dict(mean=mean + rng.random(), deviation=dev + rng.random(), readLength=rl, dist={str(a): b for a, b in dist.items()})
    raw = Index(g)
    n = len(allseqs)
    for _ in range(rng.randint(5, 40)):
        e1, e2 = rng.randrange(n), rng.randrange(n)
        # a distance near a true path length (follow edges from e1) or a random one
        d = 0
        cur = e1
        tgt = None
        for _step in range(rng.randint(0, 4)):
            outs = g.out_edges(g.en[cur])
            if not outs:
                break
            d += g.length(cur)
            cur = rng.choice(outs)
            tgt = cur
        if tgt is not None and rng.random() < 0.7:
            e2 = tgt
            base = d
        else:
            base = rng.randint(-50, int(mean + 200))
        for _ in range(rng.randint(1, 6)):
            raw.add(e1, e2, (f32(base + rng.randint(-int(2 * dev), int(2 * dev))), float(rng.randint(1, 12)), 0.0))
    rows = []
    for ep in raw.pairs():
        for p in raw.get(*ep):
            rows.append([ep[0], ep[1], int(p[0]), float(p[1])])
    return g, lib, rows


def synth(seed, n, out):
    import random
    sys.setrecursionlimit(100000)
    rng = random.Random(seed)
    with open(out, 'w') as f:
        for i in range(n):
            while True:
                g, lib, rows = synth_case(rng)
                try:
                    exp = distance_estimation(g, dict(lib, dist={int(a): b for a, b in lib['dist'].items()}), rows)
                except AssertionError:
                    continue            # VERIFY of the reference (insert size <= k + 2 + deviation)
                break
            f.write(json.dumps(dict(id=i, k=g.k, edges=g.seq, cov=g.cov, lib=lib, raw=rows, expected=exp)) + '\n')
    print('rows', n)


def row_from_real(r):
    """A spades_paired_real corpus row -> (reads, ks, libs in the pair-info oracle layout)."""
    libs = []
    for l in r['libs']:
        libs.append(dict(insert=l['insert'], sd=l['sd'], orientation=l['orient'], pairs=[[2 * j, 2 * j + 1] for j in l['idx']]))
    return r['reads'], r['ks'], libs


def run_de_on(reads, ks, libs, rl):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import spades_pairinfo_oracle as po
    import spades_oracle as so
    sys.setrecursionlimit(100000)
    contigs, thr, stats, sk, edges = po.run_case(reads, ks, libs)
    g = so.LAST_GRAPH[0]
    seqs, covs = case_from_pipeline(g, stats, edges, libs, ks)
    graph = Graph(g.k, seqs, covs)
    out = []
    for st in stats:
        if not st['usable']:
            continue
        est = st['estimate']
        lib = dict(mean=est['mean'], deviation=est['deviation'], readLength=rl, dist={int(k): v for k, v in est['dist']})
        out.append(distance_estimation(graph, lib, st['raw']))
    return graph, out


def compare_real_rows(path, ids=None):
    """spades_paired_real.py rows (rr mode ...): python DE counters vs the real log."""
    for line in open(path):
        r = json.loads(line)
        if ids is not None and r['id'] not in ids:
            continue
        reads, ks, libs = row_from_real(r)
        graph, outs = run_de_on(reads, ks, libs, r['readLength'])
        log = r['log']
        sizes, imp, ext = [], [], []
        for o in outs:
            sizes.append(o['clusteredFilter'])
            if 'scaffoldingFilter' in o:
                sizes.append(o['scaffoldingFilter'])
            imp += o['improver']
            ext.append(o['clusteredSize'])
        same = [[list(x) for x in log['index_sizes']] == sizes, log['improver'] == imp, log['extender_index'][0::2] == ext]
        print('row', r['id'], 'edges', len(graph.seq), 'OK' if all(same) else 'MISMATCH', same, '' if all(same) else (log['index_sizes'], log['improver'], log['extender_index'], '| model', sizes, imp, ext), flush=True)


def decode_prd(path):
    """Decode a SPAdes clustered paired index save (graph_pack_cl_0.prd / graph_pack_scf_0.prd): varint count of first edges; per first edge a varint id, then (varint second id, varint point count,
    points (float gap, float weight)) up to a 0 id.  Returns [(first id, second id, gap, weight)] of the stored (canonical) half; ids are SPAdes' own edge ids."""
    b = open(path, 'rb').read()
    i = 0

    def varint():
        nonlocal i
        v = sh = 0
        while True:
            c = b[i]
            i += 1
            v |= (c & 0x7f) << sh
            sh += 7
            if not c & 0x80:
                return v
    out = []
    for _ in range(varint()):
        e1 = varint()
        while True:
            e2 = varint()
            if e2 == 0:
                break
            for _ in range(varint()):
                d, w = struct.unpack('<ff', b[i:i + 8])
                i += 8
                out.append((e1, e2, d, w))
    assert i == len(b)
    return out


def real_de_saves(w, ks, libs, reads):
    """spades.py --only-assembler --checkpoints all: the saved clustered / scaffolding indices of the distance_estimation stage (one entry per library)."""
    import subprocess
    args = ['spades.py', '--only-assembler', '--checkpoints', 'all', '-o', 'out', '-k', ','.join(map(str, ks)), '-t', '1', '--disable-gzip-output']
    for li, lib in enumerate(libs):
        f1, f2 = f'{w}/l{li}_1.fa', f'{w}/l{li}_2.fa'
        with open(f1, 'w') as a, open(f2, 'w') as b:
            for j in lib['idx']:
                a.write(f'>p{j}/1\n{reads[2 * j]}\n')
                b.write(f'>p{j}/2\n{reads[2 * j + 1]}\n')
        args += [f'--pe{li + 1}-1', f1, f'--pe{li + 1}-2', f2, f'--pe{li + 1}-{lib["orient"]}']
    subprocess.run(args, cwd=w, capture_output=True, text=True)
    sd = f'{w}/out/K{ks[-1]}/saves/distance_estimation'
    res = dict(cl=[], scf=[])
    for li in range(len(libs)):
        for key in ('cl', 'scf'):
            p = f'{sd}/graph_pack_{key}_{li}.prd'
            res[key].append(decode_prd(p) if os.path.exists(p) else None)
    return res


def gen_long(seed, n, out):
    """Real-binary rows with edges of 8000+ (PairInfoImprover.RemoveContradictional applies): genome a + rep + b + rep + c (9000-9500 bp unique parts, a 120-200 bp repeat), a library of proper pairs
    plus a fraction of chimeric pairs (mates 1500-6000 bp apart) that make the raw paired information of the long edges contradictory.  Rows have the spades_paired_real.py layout (+ saves)."""
    import random, tempfile
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import spades_paired_real as sp
    rng = random.Random(seed)
    rows = []
    while len(rows) < n:
        rl = 100
        a, b, c = (sp.rs(rng, rng.randint(8200, 9500)) for _ in range(3))
        rep = sp.rs(rng, rng.choice([120, 160, 200]))
        genome = a + rep + b + rep + c
        ks = [rng.choice([21, 33])]
        segs = [[0, len(genome)]]
        orient = 'fr'
        mean_ins, sd = rng.choice([300, 400, 500]), rng.choice([20, 40])
        pairs = sp.sim_pairs(rng, genome, segs, rl, mean_ins, sd, 12, rng.choice([0.0, 0.002]), orient, 0)
        extra = []
        for _ in range(rng.choice([30, 80, 200])):
            f0 = rng.randint(0, len(genome) - 6200)
            f1 = f0 + rng.randint(1500, 6000)
            if rng.random() < 0.5:
                extra.append((sp.rs(rng, 0) or [f1 - rl, 1, []], [f0, 1, []]))
            else:
                extra.append(([f0, 0, []], [f1 - rl, 0, []]))
        pairs = pairs + [(x[0], x[1]) for x in extra]
        rng.shuffle(pairs)
        specs, reads = [], []
        for x, y in pairs:
            specs += [x, y]
            reads += [sp.materialize(genome, rl, x), sp.materialize(genome, rl, y)]
        libs = [dict(idx=list(range(len(pairs))), orient=orient, insert=float(mean_ins), sd=float(sd))]
        with tempfile.TemporaryDirectory() as w:
            res = sp.run_real(w, ks, libs, reads)
        if res is None:
            continue
        rows.append(dict(id=len(rows), mode='long', ks=ks, reads=reads, libs=libs, genome=genome, segments=segs, readLength=rl, specs=specs, **res))
    with open(out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r) + '\n')
    print('rows', len(rows))


def pack_real(out, inputs):
    """Compact real-binary rows (spades_paired_real.pack layout + the decoded distance_estimation saves as per-library [gap, weight] lists of the stored half + the final contigs)."""
    n = 0
    with open(out, 'w') as f:
        for item in inputs:
            path, _, ids = item.partition(':')
            want = {int(x) for x in ids.split(',')} if ids else None
            for line in open(path):
                r = json.loads(line)
                if want is not None and r['id'] not in want:
                    continue
                row = dict(id=n, source=os.path.basename(path), mode=r['mode'], ks=r['ks'], genome=r['genome'], readLength=r['readLength'], reads=[sp_[0] * 2 + sp_[1] for sp_ in r['specs']],
                           edits={str(i): sp_[2] for i, sp_ in enumerate(r['specs']) if sp_[2]},
                           libs=[dict(idx=[lo[0], lo[-1] + 1] if lo == list(range(lo[0], lo[-1] + 1)) else lo, orient=l['orient'], insert=l['insert'], sd=l['sd']) for l in r['libs'] for lo in [l['idx']]],
                           beforeRr=r['before_rr'], contigs=r['contigs'], libData=r['lib_data'], log=r['log'],
                           savedClustered=[[[round(g_, 3), round(w_, 3)] for (_, _, g_, w_) in x] if x else None for x in r['saved']['cl']],
                           savedScaffolding=[[[round(g_, 3), round(w_, 3)] for (_, _, g_, w_) in x] if x else None for x in r['saved']['scf']])
                f.write(json.dumps(row, separators=(',', ':')) + '\n')
                n += 1
    print('packed', n)


def add_saves(inp, out):
    """Add the decoded distance_estimation saves (clustered / scaffolding index of every library) of the real binary to spades_paired_real rows."""
    import tempfile
    with open(out, 'w') as f:
        for line in open(inp):
            r = json.loads(line)
            with tempfile.TemporaryDirectory() as w:
                sv = real_de_saves(w, r['ks'], r['libs'], r['reads'])
            r['saved'] = sv
            f.write(json.dumps(r) + '\n')


def compare_real(corpus, limit=None):
    """Run the apt `spades.py --only-assembler` on the reads of every generated case and compare the log counters ('library index size' before/after the filters, 'Paired info stats', 'Creating extender; library index size')."""
    import tempfile
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import spades_paired_real as sp
    ok = bad = 0
    for line in open(corpus):
        r = json.loads(line)
        reads = []
        for i in range(0, len(r['specs']), 2):
            reads += [sp.materialize(r['genome'], r['readLength'], r['specs'][i]), sp.materialize(r['genome'], r['readLength'], r['specs'][i + 1])]
        libs = [dict(idx=[a // 2 for a, b in l['pairs']], orient=l['orientation']) for l in r['libs']]
        with tempfile.TemporaryDirectory() as w:
            real = sp.run_real(w, r['ks'], libs, reads)
        if real is None:
            continue
        log = real['log']
        usable = [x for x in r['results'] if x]
        exp_sizes, exp_imp, exp_ext = [], [], []
        for x in usable:
            e = x['expected']
            exp_sizes.append(tuple(e['clusteredFilter']))
            if 'scaffoldingFilter' in e:
                exp_sizes.append(tuple(e['scaffoldingFilter']))
            exp_imp += e['improver']
            exp_ext.append(e['clusteredSize'])
        got = (log['index_sizes'], log['improver'], log['extender_index'])
        want = ([list(x) for x in exp_sizes], exp_imp, exp_ext)
        same = [list(map(list, got[0])) == want[0], got[1] == want[1], got[2][0::2] == want[2]]
        if all(same):
            ok += 1
        else:
            bad += 1
            print('MISMATCH row', r['id'], 'sizes', same[0], got[0], want[0], '| improver', got[1], want[1], '| ext', got[2], want[2])
    print('rows equal', ok, 'differ', bad)


if __name__ == '__main__':
    if sys.argv[1] == 'genlong':
        gen_long(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    if sys.argv[1] == 'packreal':
        pack_real(sys.argv[2], sys.argv[3:])
    if sys.argv[1] == 'synth':
        synth(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    if sys.argv[1] == 'addsaves':
        add_saves(sys.argv[2], sys.argv[3])
    if sys.argv[1] == 'cmprows':
        compare_real_rows(sys.argv[2], {int(x) for x in sys.argv[3].split(',')} if len(sys.argv) > 3 else None)
    if sys.argv[1] == 'cmp':
        compare_real(sys.argv[2])
    if sys.argv[1] == 'gen':
        gen(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
