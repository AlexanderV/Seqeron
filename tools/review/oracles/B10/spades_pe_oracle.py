#!/usr/bin/env python3
"""Independent transcription of the SPAdes `RepeatResolution` stage (PathExtend / exSPAnder) for paired-end libraries (R14-WP, F1120-F1159; A22-4).

Source (ablab/spades tag v3.15.5 assembler/src, read as text): common/modules/path_extend/{pipeline/launcher.cpp, pipeline/extenders_logic.cpp, pipeline/launch_support.{hpp,cpp}, path_extender.hpp, path_extenders.cpp,
loop_detector.cpp, pe_utils.hpp, extension_chooser.hpp, weight_counter.hpp, ideal_pair_info.hpp, paired_library.hpp, pe_resolver.cpp, overlap_remover.{hpp,cpp}, path_deduplicator.hpp, loop_traverser.{hpp,cpp},
gap_analyzer.{hpp,cpp}, overlap_analysis.hpp, scaffolder2015/path_polisher.{hpp,cpp}}, common/assembly_graph/{paths/bidirectional_path*.{hpp,cpp}, paths/bidirectional_path_io/{bidirectional_path_output,io_support}.*,
paths/path_processor.hpp, dijkstra/*, graph_support/scaff_supplementary.*, components/splitters.hpp}, projects/spades/{repeat_resolving,contig_output_stage}.cpp, ext/src/ssw/{ssw.c,ssw_cpp.cpp},
configs/debruijn/{pe_params.info, config.info}.

Scope: one or several paired-end libraries (`sm_old_pe_2015`: SimpleExtender over the clustered index per library, ScaffoldingPathExtender over the scaffolding index per library, loop-resolving SimpleExtender),
no mate-pair / long-read / contig libraries, no RNA / meta / plasmid modes.  Input: the graph (edge sequences + coverage; vertex = k-mer) and, per library, the clustered and scaffolding index of the
DistanceEstimation oracle (spades_de_oracle.distance_estimation dumps: [e1, e2, d, w, v] rows with both orientations) plus the library estimate.
Declared deviations: edge ids are the indices of the sorted edge sequences (SPAdes: ids of the numbering of the graph), so every tie that SPAdes resolves by id (SortByLength of equal-length paths, canonical edge,
order of the outgoing edges of a vertex) follows this numbering; the flanking-coverage estimate of CombinedLoopEstimator (CoverageLoopEstimator) is not available (the PI estimate of the cycle count stands);
the order of vertices of the LoopTraverser splitter is the order of the k-mers.
"""
import functools, heapq, json, math, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_de_oracle as de  # noqa: E402

f32 = de.f32
GR, GE, LS, LE, EQ = de.GR64, de.GE64, de.LS64, de.LE64, de.EQ64
rc = de.rc
BASIC_N_CNT = 100


def m_round(t):
    return de.m_round64(t)


# ---------------------------------------------------------------- graph
class PGraph:
    """Wraps the DistanceEstimation oracle graph (edges = indices of the sorted sequences, both strands)."""

    def __init__(self, k, seqs, covs, flanks=None):
        self.g = de.Graph(k, seqs, covs)
        self.flank = list(flanks) if flanks is not None else list(covs)   # FlankingCoverage::CoverageOfStart per edge
        self.k = k
        self.seq = self.g.seq
        self.cov = self.g.cov
        self.cj = self.g.cj
        self.st = self.g.st
        self.en = self.g.en
        self.n = len(self.seq)

    def length(self, e):
        return len(self.seq[e]) - self.k

    def coverage(self, e):
        return self.cov[e]

    def int_id(self, e):
        return e + 1

    def outgoing(self, v):
        return self.g.outs.get(v, [])

    def incoming(self, v):
        return self.g.ins.get(v, [])

    def out_count(self, v):
        return len(self.outgoing(v))

    def in_count(self, v):
        return len(self.incoming(v))

    def conj_vertex(self, v):
        return rc(v)

    def canonical_edges(self):
        return [e for e in range(self.n) if e <= self.cj[e]]

    def vertices(self):
        return sorted(set(self.st) | set(self.en))

    def edges_between(self, u, v):
        return [e for e in self.outgoing(u) if self.en[e] == v]


# ---------------------------------------------------------------- gap / path
class Gap:
    __slots__ = ('gap', 'prev', 'cur', 'final', 'seq')

    def __init__(self, gap=0, prev=0, cur=0, final=True, seq=None):
        self.gap, self.prev, self.cur, self.final, self.seq = gap, prev, cur, final, seq

    def conj(self):
        return Gap(self.gap, self.cur, self.prev, self.final, rc(self.seq) if self.seq else None)

    def same(self, o):
        return self.gap == o.gap and self.prev == o.prev and self.cur == o.cur and self.final == o.final

    def overlap_after_trim(self, k):
        return k - self.gap - self.cur - self.prev


INVALID_GAP = -2 ** 31
COV_ESTIMATOR = [True]
_ids = [0]


class Path:
    """BidirectionalPath: edges, gaps (gap0 = 0), cumulative lengths, conjugate partner kept in sync through the listeners."""

    def __init__(self, g):
        self.g = g
        self.edges, self.gaps, self.cum = [], [], []
        self.conj = None
        self.listeners = []
        _ids[0] += 1
        self.id = _ids[0]
        self.weight = 1.0
        self.cycle = -1

    # --- simple operations
    def size(self):
        return len(self.edges)

    def empty(self):
        return not self.edges

    def at(self, i):
        return self.edges[i]

    def back(self):
        return self.edges[-1]

    def front(self):
        return self.edges[0]

    def length(self):
        return self.cum[0] if self.edges else 0

    def length_at(self, i):
        return self.cum[i]

    def shift_length(self, i):
        return self.gaps[i].gap + self.g.length(self.edges[i])

    def is_cycle(self):
        return self.cycle >= 0

    def coverage(self):
        c = 0.0
        for e in self.edges:
            c += self.g.coverage(e) * self.g.length(e)
        return c / self.length()

    def push_back(self, e, gap=None):
        gap = gap or Gap()
        if self.is_cycle():
            assert e == self.edges[self.cycle]
            self.cycle += 1
        self.edges.append(e)
        self.gaps.append(gap)
        ln = self.g.length(e)
        for i in range(len(self.cum)):
            self.cum[i] += ln + gap.gap
        self.cum.append(ln)
        for l in list(self.listeners):
            l.back_added(e, self, gap)

    def push_back_path(self, other, gap=None):
        if other.size() > 0:
            self.push_back(other.at(0), gap)
            for i in range(1, other.size()):
                self.push_back(other.at(i), other.gaps[i])

    def pop_back(self, count=1):
        for _ in range(count):
            if not self.edges:
                return
            e = self.edges[-1]
            ln = self.g.length(e) + self.gaps[-1].gap
            for i in range(len(self.cum)):
                self.cum[i] -= ln
            self.cum.pop()
            self.edges.pop()
            self.gaps.pop()
            for l in list(self.listeners):
                l.back_removed(e, self)
            if self.cycle >= 0:
                self.cycle -= 1

    def clear(self):
        while self.edges:
            self.pop_back()

    def _push_front(self, e, gap):
        if self.is_cycle():
            assert e == self.edges[self.size() - self.cycle - 1]
            self.cycle += 1
        if self.edges:
            self.gaps[0] = gap
        self.edges.insert(0, e)
        self.gaps.insert(0, Gap())
        ln = self.g.length(e)
        if not self.cum:
            self.cum.insert(0, ln)
        else:
            self.cum.insert(0, self.cum[0] + ln + gap.gap)
        for l in list(self.listeners):
            l.front_added(e, self)

    def _pop_front(self):
        e = self.edges[0]
        self.cum.pop(0)
        self.edges.pop(0)
        self.gaps.pop(0)
        if self.edges:
            self.gaps[0] = Gap()
        for l in list(self.listeners):
            l.front_removed(e, self)
        if self.cycle >= 0:
            self.cycle -= 1

    # --- listener interface (a path listens to its conjugate)
    def front_added(self, e, p):
        pass

    def back_added(self, e, p, gap):
        self._push_front(self.g.cj[e], gap.conj())

    def front_removed(self, e, p):
        pass

    def back_removed(self, e, p):
        self._pop_front()

    # --- queries
    def find_first(self, e):
        try:
            return self.edges.index(e)
        except ValueError:
            return -1

    def find_last(self, e):
        for i in range(len(self.edges) - 1, -1, -1):
            if self.edges[i] == e:
                return i
        return -1

    def find_all(self, e):
        return [i for i, x in enumerate(self.edges) if x == e]

    def compare_from(self, frm, sample):
        if frm + sample.size() > self.size():
            return False
        return all(self.edges[frm + i] == sample.edges[i] for i in range(sample.size()))

    def find_first_path(self, sample, frm=0):
        if sample.size() > self.size():
            return -1
        for i in range(frm, self.size() - sample.size() + 1):
            if self.compare_from(i, sample):
                return i
        return -1

    def find_last_path(self, sample):
        if sample.size() > self.size():
            return -1
        for i in range(self.size() - sample.size(), -1, -1):
            if self.compare_from(i, sample):
                return i
        return -1

    def sub_path(self, frm, to=None):
        to = self.size() if to is None else to
        r = Path(self.g)
        if frm < to:
            r.push_back(self.edges[frm], Gap())
            for i in range(frm + 1, to):
                r.push_back(self.edges[i], self.gaps[i])
        return r

    def conjugate_copy(self):
        r = Path(self.g)
        if self.empty():
            return r
        r.push_back(self.g.cj[self.back()])
        for i in range(self.size() - 2, -1, -1):
            r.push_back(self.g.cj[self.edges[i]], self.gaps[i + 1].conj())
        r.cycle = self.cycle
        return r

    def clone(self):
        r = Path(self.g)
        r.edges = list(self.edges)
        r.gaps = [Gap(x.gap, x.prev, x.cur, x.final, x.seq) for x in self.gaps]
        r.cum = list(self.cum)
        r.weight = self.weight
        r.cycle = self.cycle
        return r

    def set_cycle_overlapping(self, new):
        if self.size() < new:
            return False
        for i in range(new):
            if self.edges[i] != self.edges[self.size() - new + i] or not self.gaps[i].same(self.gaps[self.size() - new + i]):
                return False
        self.cycle = new
        if self.conj:
            self.conj.cycle = new
        return True


def link(p, cp):
    p.conj, cp.conj = cp, p
    p.listeners.append(cp)
    cp.listeners.append(p)


class Container:
    def __init__(self):
        self.data = []

    def __len__(self):
        return len(self.data)

    def add(self, p):
        cp = p.conj.clone() if p.conj else p.conjugate_copy()
        self.data.append((p, cp))
        link(p, cp)
        return p, cp

    def create(self, g, edges):
        p = Path(g)
        for e in edges:
            p.push_back(e)
        return self.add(p)

    def sort_by_length(self, desc=True):
        g = self.data[0][0].g if self.data else None

        def lt(a, b):
            p1, p2 = a[0], b[0]
            if p1.empty() or p2.empty() or p1.length() != p2.length():
                return p1.length() > p2.length() if desc else p1.length() < p2.length()
            return g.int_id(p1.front()) < g.int_id(p2.front())

        self.data = sorted(self.data, key=functools.cmp_to_key(lambda a, b: -1 if lt(a, b) else (1 if lt(b, a) else 0)))

    def filter_empty(self):
        self.data = [d for d in self.data if not d[0].empty()]


class CoverMap:
    def __init__(self, g):
        self.g = g
        self.m = {}

    def _add(self, e, p):
        d = self.m.setdefault(e, {})
        d[p.id] = (p, d.get(p.id, (p, 0))[1] + 1)

    def _rem(self, e, p):
        d = self.m.get(e)
        if d is None or p.id not in d:
            return
        pp, c = d[p.id]
        if c > 1:
            d[p.id] = (pp, c - 1)
        else:
            del d[p.id]

    def process(self, p, subscribe):
        if subscribe:
            p.listeners.append(self)
        for e in p.edges:
            self._add(e, p)

    def subscribe_pair(self, pair):
        self.process(pair[0], True)
        self.process(pair[1], True)

    def add_paths(self, container, subscribe=False):
        for p, cp in container.data:
            self.process(p, subscribe)
            self.process(cp, subscribe)

    def back_added(self, e, p, gap):
        self._add(e, p)

    def front_added(self, e, p):
        self._add(e, p)

    def back_removed(self, e, p):
        self._rem(e, p)

    def front_removed(self, e, p):
        self._rem(e, p)

    def covering(self, e):
        return sorted((v[0] for v in self.m.get(e, {}).values()), key=lambda p: p.id)

    def count(self, e, p):
        d = self.m.get(e)
        return d[p.id][1] if d and p.id in d else 0

    def edge_paths(self, e):
        return list(self.m.get(e, {}).values())

    def coverage(self, e):
        return len(self.m.get(e, {}))

    def is_covered_path(self, p):
        return all(self.coverage(e) > 0 for e in p.edges)


def create_path(container, covmap, g, *, edges=None, clone_of=None, path=None):
    if clone_of is not None:
        p = clone_of.clone()
    elif path is not None:
        p = path
    else:
        p = Path(g)
        for e in edges:
            p.push_back(e)
    pair = container.add(p)
    covmap.subscribe_pair(pair)
    return pair[0]


# ---------------------------------------------------------------- loops (pe_utils, loop_detector)
def get_loop_and_exit(g, fwd):
    loop_end, loop_start = g.en[fwd], g.st[fwd]
    if g.out_count(loop_end) != 2 or g.in_count(loop_end) != 1 or g.out_count(loop_start) != 1 or g.in_count(loop_start) != 2:
        return None
    e1, e2 = g.outgoing(loop_end)[0], g.outgoing(loop_end)[1]
    if g.en[e1] == g.en[e2]:
        return None
    if g.en[e1] == g.st[fwd]:
        back, outg = e1, e2
    elif g.en[e2] == g.st[fwd]:
        back, outg = e2, e1
    else:
        return None
    inc = None
    for e in g.incoming(loop_start):
        if e != back:
            inc = e
    return back, outg, inc


class LoopDetector:
    def __init__(self, p, covmap):
        self.p, self.cm = p, covmap

    def edge_in_short_loop(self, e):
        return get_loop_and_exit(self.p.g, e) is not None

    def prev_edge_in_short_loop(self):
        p = self.p
        if p.size() <= 2:
            return False
        g = p.g
        e2, e1 = p.at(p.size() - 1), p.at(p.size() - 2)
        v2 = g.en[e1]
        if g.out_count(v2) == 2 and g.en[e2] == g.st[e1] and g.en[e1] == g.st[e2]:
            return self.edge_in_short_loop(e1)
        return False


# ---------------------------------------------------------------- library, ideal info, weight counter
class Lib:
    def __init__(self, g, est, read_length, index, total_nucl, lib_index):
        self.g = g
        self.k = g.k
        self.read_length = read_length
        self.insert_size = int(est['mean'])
        left, right = int(est['left']), int(est['right'])
        self.is_min = left if left > 0 else 0
        self.is_max = right if right > 0 else 0
        self.is_var = est['deviation']
        self.total_nucl = total_nucl
        self.lib_index = lib_index
        dist = {int(a): b for a, b in est['dist']}
        s = sum(dist.values())
        self.distrib = {}
        for key in sorted(dist):
            if max(self.is_min, 0) <= key <= self.is_max:
                self.distrib[key] = dist[key] / s
        self.not_total_right, self.not_total_left = [0.0], [0.0]
        for i in range(1, read_length - self.k + 1):
            right_ = (i + self.k / 2.0) / read_length
            self.not_total_right.append(self.not_total_right[i - 1] + right_)
            self.not_total_left.append(self.not_total_left[i - 1] + (1 - right_))
        self.index = {}
        self.by_first = {}
        for e1, e2, d, w, v in index:
            self.index.setdefault((e1, e2), []).append((d, w, v))
            self.by_first.setdefault(e1, {}).setdefault(e2, []).append((d, w, v))
        self.cache = {}

    def ideal_reads(self, len1, len2, dist, is_, additive=False):
        k, rs = self.k, self.read_length
        if dist == 0:
            return len1 - is_ + 2 * rs - 2 - k + 1
        if dist < 0:
            len1, len2 = len2, len1
            dist = -dist
        gap_len = dist - len1
        right_long = is_ - rs - 1
        right_short = gap_len + len2 - 1
        left_short = gap_len + k + 1 - rs
        left_long = is_ - rs - len1 - rs + (k + 1)
        right = min(right_long, right_short)
        left = max(left_short, left_long)
        w = float(max(right - left + 1, 0))
        if additive:
            right_e2 = min(gap_len + len2 - rs + k, right_long)
            left_e2 = max(left_long, gap_len)
            right_not_full = max(right - right_e2, 0)
            left_not_full = max(left_e2 - left, 0)
            w = w - self.not_total_right[right_not_full] - self.not_total_left[left_not_full]
        return w if w > 0.0 else 0.0

    def ideal_paired_info(self, e1, e2, dist, additive=False):
        key = (self.g.length(e1), self.g.length(e2), dist, additive)
        r = self.cache.get(key)
        if r is None:
            r = 0.0
            for is_, p in self.distrib.items():
                if p > 0:
                    r += p * float(self.ideal_reads(key[0], key[1], dist, is_, additive))
            self.cache[key] = r
        return r

    def points(self, e1, e2):
        return self.index.get((e1, e2), [])

    def count_paired_info(self, e1, e2, distance):
        weight = 0.0
        for d, w, v in self.points(e1, e2):
            pd = de.round_to_zero32(d)
            dev = int(v)
            if distance - dev <= pd <= distance + dev:
                weight += w
        return weight

    def count_distances(self, e1, e2):
        if e1 == e2:
            return [], []
        dist, w = [], []
        for d, ww, v in self.points(e1, e2):
            dist.append(de.round_to_zero32(d))
            w.append(ww)
        return dist, w

    def find_jump_edges(self, e, min_dist, max_dist, min_len=0):
        res = set()
        for e2, pts in self.by_first.get(e, {}).items():
            if e2 == e or self.g.length(e2) < min_len:
                continue
            for d, w, v in pts:
                if LE(d, float(max_dist)) and GE(d, float(min_dist)):
                    res.add(e2)
        return res


class GlobalIdeal:
    """GlobalCoverageAwareIdealInfoProvider (lib coverage = total nucleotides share of the average coverage)."""

    def __init__(self, g, lib, lib_cov):
        self.g, self.lib, self.lib_cov = g, lib, lib_cov

    def covered_edges(self, path, cand, gap=0):
        out = []
        for i in range(path.size() - 1, -1, -1):
            w = self.lib.ideal_paired_info(path.at(i), cand, path.length_at(i) + gap)
            if GR(w, 0.0):
                out.append((i, w))
        est = max(self.lib_cov, 1.0)
        rl, k = self.lib.read_length, self.g.k
        corr = est / ((float(rl) - float(k)) * 2.0) if rl > k else est
        return [(i, w * corr) for i, w in out]


class PathCoverWeightCounter:
    def __init__(self, g, lib, provider, normalize, single_threshold):
        self.g, self.lib, self.provider, self.norm, self.thr = g, lib, provider, normalize, single_threshold

    def _count_lib(self, path, e, ideal, gap):
        ans = []
        for idx, pi in ideal:
            weight = self.lib.count_paired_info(path.at(idx), e, path.length_at(idx) + gap)
            if self.norm:
                weight /= pi
            if GE(weight, self.thr):
                ans.append((idx, pi))
        return ans

    def count_weight(self, path, e, excluded=frozenset(), gap=0):
        ideal = self.provider.covered_edges(path, e, gap)
        lib_weight = 0.0
        for idx, pi in self._count_lib(path, e, ideal, gap):
            if idx not in excluded:
                lib_weight += pi
        total = 0.0
        for idx, pi in ideal:
            if idx not in excluded:
                total += pi
        return 0.0 if EQ(total, 0.0) else lib_weight / total

    def pair_info_exist(self, path, e, gap=0):
        return {idx for idx, pi in self._count_lib(path, e, self.provider.covered_edges(path, e, gap), gap) if GR(pi, 0.0)}


class ReadCountWeightCounter:
    pass


# ---------------------------------------------------------------- extension choosers
def exclude_trivial(g, path, edges, frm=-1):
    idx = path.size() - 1 if frm == -1 else frm
    if path.size() <= frm:
        return idx
    v = g.en[path.at(idx)]
    while idx >= 0 and g.in_count(v) == 1:
        e = g.incoming(v)[0]
        v = g.st[e]
        edges.add(idx)
        idx -= 1
    return idx


def exclude_trivial_with_bulges(g, path, edges):
    if path.empty():
        return 0
    last = path.size() - 1
    while True:
        last = exclude_trivial(g, path, edges, last)
        bulge = True
        if last >= 0:
            v, u = g.en[path.at(last)], g.st[path.at(last)]
            for e in g.incoming(v):
                if g.st[e] != u:
                    bulge = False
                    break
            if not bulge:
                break
            last -= 1
        if last < 0:
            break
    return last


class SimpleChooser:
    """SimpleExtensionChooser (ExcludingExtensionChooser)."""

    def __init__(self, g, wc, threshold, priority):
        self.g, self.wc, self.threshold, self.prior = g, wc, threshold, priority

    def has_ideal(self, e1, e2, dist):
        return GR(self.wc.lib.ideal_paired_info(e1, e2, dist), 0.0)

    def exclude(self, path, edges):
        to_exclude = set()
        exclude_trivial_with_bulges(self.g, path, to_exclude)
        if len(edges) < 2:
            return to_exclude
        index = path.size() - 1
        while index >= 0:
            if index in to_exclude:
                index -= 1
                continue
            pe = path.at(index)
            for e in edges:
                if not self.has_ideal(pe, e, path.length_at(index)):
                    to_exclude.add(index)
            index -= 1
        cnt = {}
        for e in edges:
            for x in self.wc.pair_info_exist(path, e):
                cnt[x] = cnt.get(x, 0) + 1
        for x, c in cnt.items():
            if c == len(edges):
                to_exclude.add(x)
        return to_exclude

    def filter(self, path, edges):
        if not edges:
            return edges
        to_exclude = self.exclude(path, edges)
        weights = []  # multimap: ascending by weight, insertion order among equals
        for e in edges:
            w = self.wc.count_weight(path, e, to_exclude)
            pos = len(weights)
            while pos > 0 and weights[pos - 1][0] > w:
                pos -= 1
            weights.insert(pos, (w, e))
        max_w = weights[-1][0]
        top = [e for w, e in weights if not (w < max_w / self.prior)]
        return top if GE(max_w, self.threshold) else []

    weight_counter_based = True


class ScaffoldingChooser:
    """ScaffoldingExtensionChooser over the scaffolding index (ReadCountWeightCounter only provides the library)."""

    def __init__(self, g, lib, cl_threshold, is_scatter_coeff, relative_cutoff=0.0):
        self.g, self.lib, self.cl_threshold, self.scatter, self.relative_cutoff = g, lib, cl_threshold, is_scatter_coeff, relative_cutoff

    weight_counter_based = False

    def is_tip(self, e):
        return self.g.in_count(self.g.st[e]) == 0

    def candidates(self, path):
        lib = self.lib
        jumping = set()
        is_scatter = int(m_round(lib.is_var * self.scatter))
        i = path.size() - 1
        while i >= 0 and path.length_at(i) - self.g.length(path.at(i)) <= lib.is_max:
            jump = lib.find_jump_edges(path.at(i), max(0, path.length_at(i) - is_scatter), int(path.length_at(i) + lib.is_max + is_scatter), 0)
            for e in jump:
                if self.is_tip(e):
                    jumping.add(e)
            i -= 1
        return jumping

    def has_ideal_path(self, path, e, gap):
        for i in range(path.size() - 1, -1, -1):
            if GR(self.lib.ideal_paired_info(path.at(i), e, gap + path.length_at(i)), 0.0):
                return True
        return False

    def count_ideal(self, path, edge, gap):
        s = 0.0
        for i in range(path.size() - 1, -1, -1):
            s += self.lib.ideal_paired_info(path.at(i), edge, path.length_at(i) + gap)
        avg_cov = (self.g.coverage(path.back()) + self.g.coverage(edge)) / 2.0
        corr = avg_cov / ((float(self.lib.read_length) - float(self.g.k)) * 2)
        return s * corr

    def best_fitted(self, path, cands):
        result = []
        for e in sorted(cands):
            hist = []
            for j in range(path.size()):
                dist, w = self.lib.count_distances(path.at(j), e)
                for dd, ww in zip(dist, w):
                    if GE(ww, 0.0):
                        hist.append((dd - path.length_at(j), ww))
            s = 0.0
            for _, w in hist:
                s += w
            if LS(s, self.cl_threshold):
                continue
            dist_, sm = 0.0, 0.0
            for d, w in hist:
                dist_ += d * w
                sm += w
            gap = int(m_round(dist_ / sm))
            if GR(self.relative_cutoff, 0.0):
                iw = self.count_ideal(path, e, gap)
                if LS(s / iw, self.relative_cutoff):
                    continue
            if self.has_ideal_path(path, e, gap):
                result.append((e, gap))
        return result

    def filter(self, path, sources):
        if not sources:
            return []
        cands = self.candidates(path)
        for e in path.edges:
            cands.discard(e)
        return self.best_fitted(path, cands)


def _mean_nan(dist_, sm):
    # (int) round(nan) in C++ is undefined; with a positive cl threshold (0 here) an empty histogram is skipped earlier, with cl_threshold == 0 the point list is non-empty
    raise AssertionError('empty histogram')


# ---------------------------------------------------------------- gap analyzers (gap_analyzer.cpp)
class HammingGapAnalyzer:
    MIN_OVERLAP_COEFF = 0.05

    def __init__(self, g, min_gap_score, short_overlap, basic_overlap_length):
        self.g, self.min_gap_score, self.short, self.basic = g, min_gap_score, short_overlap, basic_overlap_length

    def fix_gap(self, left, right, est):
        g = self.g
        max_overlap = self.basic
        if est < 0:
            max_overlap -= est
        max_overlap = min(max_overlap, g.k + min(g.length(left), g.length(right)))
        best = self.min_gap_score
        fixed = INVALID_GAP
        min_overlap = 1
        if est < 0:
            min_overlap = max(min_overlap, int(m_round(self.MIN_OVERLAP_COEFF * float(-est))))
        ls, rs = g.seq[left], g.seq[right]
        l = max_overlap
        while l >= min_overlap:
            a, b = ls[g.length(left) + g.k - l:], rs[:l]
            score = 1.0 - float(sum(1 for x, y in zip(a, b) if x != y)) / float(l)
            if GR(score, best):
                best = score
                fixed = -l
            if l == self.short and fixed != INVALID_GAP:
                break
            l -= 1
        if fixed != INVALID_GAP:
            return (fixed, 0, 0)
        return None


class LAGapAnalyzer:
    IDENTITY_RATIO, ESTIMATED_GAP_MULTIPLIER, GAP_ADDITIONAL = 0.9, 2.0, 30

    def __init__(self, g, min_la_length, flank_mult, flank_add):
        self.g, self.min_la, self.flank_mult, self.flank_add = g, min_la_length, flank_mult, flank_add

    def fix_gap(self, left, right, est):
        import spades_ssw_oracle as ssw
        g = self.g
        est_overlap = abs(est) if est < 0 else 0
        flank = int(m_round(float(est_overlap) * self.ESTIMATED_GAP_MULTIPLIER)) + self.GAP_ADDITIONAL
        s1, s2 = g.seq[left], g.seq[right]
        start1 = 0 if flank > len(s1) else len(s1) - flank
        end2 = len(s2) if flank > len(s2) else flank
        al = ssw.align(s1[start1:], s2[:end2])
        if al is None:
            size = 0
            r1 = r2 = (0, 0)
            match = 0
        else:
            r1 = (al['query_begin'] + start1, al['query_end'] + 1 + start1)
            r2 = (al['ref_begin'], al['ref_end'] + 1)
            match = al['matches']
            size = max(r1[1] - r1[0], r2[1] - r2[0])
        if size < self.min_la:
            return None
        max_flank = max(r2[0], g.length(left) + g.k - r1[1])
        if int(m_round(float(max_flank) * self.flank_mult)) + self.flank_add > size:
            return None
        identity = 0.0 if match == 0 else float(match) / float(size)
        if LS(identity, self.IDENTITY_RATIO):
            return None
        if r1[1] <= g.k or r2[0] >= g.length(right):
            return None
        return (-(r2[1] - r2[0]), g.length(left) + g.k - r1[1], r2[0])


class CompositeGapAnalyzer:
    def __init__(self, g, joiners, may_overlap, must_overlap, artificial_gap):
        self.g, self.joiners, self.may, self.must, self.artificial = g, joiners, may_overlap, must_overlap, artificial_gap

    def fix_gap(self, left, right, est):
        if est > self.may:
            return (est, 0, 0)
        for j in self.joiners:
            r = j.fix_gap(left, right, est)
            if r is not None:
                return r
        if est < self.must:
            return None
        return (max(est, self.artificial), 0, 0)


def make_gap_analyzer(g, is_var, read_length, la=True, hamming=True):
    joiners = ([LAGapAnalyzer(g, 10, 0.5, 5)] if la else []) + ([HammingGapAnalyzer(g, 0.7, 6, int(2.0) * read_length)] if hamming else [])
    return CompositeGapAnalyzer(g, joiners, int(m_round(1.0 * is_var)), int(m_round(-3.0 * is_var)), 10)


# ---------------------------------------------------------------- loop resolution
class CoverageLoopEstimator:
    """CoverageLoopEstimator: the cycle count from the coverage of the loop edges relative to the flanking coverage of the incoming and the exit edge."""

    def __init__(self, g):
        self.g = g

    def estimate(self, path, back_edge, exit_edge):
        g = self.g
        assert path.size() > 1
        fwd = path.back()
        incoming = path.at(path.size() - 2)
        in_cov = g.flank[g.cj[incoming]]       # GetOutCov(incoming) = CoverageOfStart(conj(incoming))
        out_cov = g.flank[exit_edge]           # GetInCov(exit)
        avg = (in_cov + out_cov) / 2.0
        if avg == 0.0:
            return 1                            # division by zero in the reference (inf / nan cast to size_t is undefined): the paired-info count stands
        fwd_count = m_round(g.coverage(fwd) / avg)
        back_count = m_round(g.coverage(back_edge) / avg)
        return int(m_round(max(0.0, min(fwd_count - 1.0, back_count))))


class PairedInfoLoopEstimator:
    def __init__(self, g, wc, thr):
        self.g, self.wc, self.thr = g, wc, thr
        self.cov = CoverageLoopEstimator(g)

    def estimate(self, path, back_edge, exit_edge):
        """CombinedLoopEstimator: the paired-info count, a single cycle is verified by the coverage."""
        result = self.pi_estimate(path, back_edge, exit_edge)
        if COV_ESTIMATOR[0] and result == 1 and self.cov.estimate(path, back_edge, exit_edge) > 1:
            result = 2
        return result

    def pi_estimate(self, path, back_edge, exit_edge):
        assert path.size() > 1
        fwd = path.back()
        result = 0
        w = self.wc.count_weight(path, back_edge)
        if GR(w, self.thr):
            if self._no_self_pi(back_edge, fwd):
                result = 1
            else:
                result = 2
        return result

    def _no_self_pi(self, back_edge, fwd):
        is_ = self.wc.lib.is_max
        forward_len = self.g.length(fwd)
        exists = True
        cycle = Path(self.g)
        cycle.push_back(back_edge)
        while cycle.length() < is_ + self.g.length(back_edge):
            w = self.wc.count_weight(cycle, back_edge, frozenset(), forward_len)
            if GR(w, self.thr):
                exists = False
                break
            cycle.push_back(back_edge, Gap(forward_len))
        return exists


class ShortLoopResolver:
    def __init__(self, g, estimator):
        self.g, self.est = g, estimator

    def resolve(self, path):
        if path.size() >= 1:
            r = get_loop_and_exit(self.g, path.back())
            if r:
                self.make_best_choice(path, *r)

    def undo_cycles(self, p, back, loop_incoming):
        if p.size() <= 2:
            return
        fwd = p.back()
        start = p.size()
        while start > 2:
            if p.at(start - 1) == fwd and p.at(start - 2) == back:
                start -= 2
            else:
                break
        if p.at(start - 1) == fwd:
            p.pop_back(p.size() - start)
        elif start != p.size():
            gap = p.gaps[start]
            p.pop_back(p.size() - start)
            if p.back() != loop_incoming:
                p.push_back(loop_incoming, Gap(max(0, gap.gap - self.g.length(loop_incoming) - self.g.length(fwd)), gap.prev, 0))
            p.push_back(fwd)

    def make_best_choice(self, path, back, loop_outgoing, loop_incoming):
        fwd = path.back()
        self.undo_cycles(path, back, loop_incoming)
        count = self.est.estimate(path, back, loop_outgoing)
        if count > 0:
            path.push_back(back)
            if count == 1:
                path.push_back(fwd)
                path.push_back(loop_outgoing)
            else:
                overlapping = max(self.g.k - self.g.length(fwd), 0)
                path.push_back(loop_outgoing, Gap(self.g.k + BASIC_N_CNT - overlapping, 0, overlapping))
        else:
            path.push_back(loop_outgoing)


class ISLoopDetector:
    def __init__(self, g, is_):
        self.g = g
        self.cm = CoverMap(g)
        self.storage = Container()
        self.min_cycle_len = is_

    def check_cycled_non_is(self, path):
        if path.size() <= 2:
            return False
        last = path.sub_path(path.size() - 2)
        pos = path.find_first_path(last)
        assert pos >= 0
        return pos != path.size() - 2

    def find_pos_is(self, path):
        i = path.size() - 1
        while i >= 0 and path.length_at(i) < self.min_cycle_len:
            i -= 1
        return i

    def find_cycle_start(self, path):
        i = self.find_pos_is(path)
        if i < 0:
            return -1
        last = path.sub_path(i)
        pos = path.find_first_path(last)
        if pos == i:
            pos = -1
        return pos

    def remove_cycle(self, path):
        pos = self.find_cycle_start(path)
        if pos == -1:
            return -1
        last = self.find_pos_is(path)
        assert last > pos
        path.pop_back(path.size() - last)
        return pos

    def in_existing_loop(self, path):
        for cycle, cnt in self.cm.edge_paths(path.back()):
            pos = path.find_last_path(cycle)
            if pos == -1:
                continue
            start = pos + cycle.size()
            only = True
            last = start
            i = start
            while i < path.size() - cycle.size():
                if not path.compare_from(i, cycle):
                    only = False
                    break
                last = i + cycle.size()
                i += cycle.size()
            only = only and cycle.compare_from(0, path.sub_path(last))
            if only:
                return True
        return False

    def add_cycled(self, path, pos):
        if pos >= path.size():
            return
        pair = self.storage.add(path.sub_path(pos))
        self.cm.subscribe_pair(pair)


# ---------------------------------------------------------------- extenders
class LoopDetectingExtender:
    def __init__(self, g, covmap, investigate_short_loops, is_):
        self.g, self.cm = g, covmap
        self.used = None                      # UsedUniqueStorage (shared by the extenders of one launch)
        self.investigate = investigate_short_loops
        self.detector = ISLoopDetector(g, is_)

    def try_use_edge(self, path, e, gap):
        """LoopDetectingPathExtender::TryUseEdge -> UsedUniqueStorage::TryUseEdge."""
        if self.used is not None:
            return self.used.try_use_edge(path, e, gap)
        path.push_back(e, gap)
        return True

    def detect_cycle(self, path):
        if self.detector.find_cycle_start(path) != -1:
            loop_pos = self.detector.remove_cycle(path)
            if loop_pos != -1:
                self.detector.add_cycled(path, loop_pos)
                return True
        return False

    def try_two_loops(self, path):
        g = self.g
        last = path.back()
        last_v, first_v = g.en[last], g.st[last]
        between = g.edges_between(last_v, first_v)
        if len(between) != 2 or g.out_count(last_v) != 2 or g.in_count(first_v) != 2 or g.in_count(last_v) != 1 or g.out_count(first_v) != 1:
            return False
        if path.size() >= 3 and path.at(path.size() - 3) == last:
            if path.size() >= 5 and path.front() == last:
                path.conj.pop_back()
            return False
        if g.coverage(between[0]) > 1.3 * g.coverage(between[1]) or g.coverage(between[1]) > 1.3 * g.coverage(between[0]):
            return False
        if path.size() == 1:
            path.push_back(between[0])
            path.push_back(last)
            path.push_back(between[1])
        else:
            path.push_back(between[1] if between[0] == path.at(path.size() - 2) else between[0])
            path.push_back(last)
        return True

    def can_investigate(self):
        return False

    def grow_step(self, path):
        if path.is_cycle() or self.detector.in_existing_loop(path) or self.detect_cycle(path):
            return False
        if self.try_two_loops(path):
            return True
        grown = self.simple_step(path)
        if self.detect_cycle(path):
            return False
        att = self.try_short_loop(path)
        if att is not None:
            return att
        return grown

    def try_short_loop(self, path):
        ld = LoopDetector(path, self.cm)
        if not path.empty() and self.investigate and self.can_investigate():
            if ld.edge_in_short_loop(path.back()):
                return self.resolve_short_loop(path)
            if ld.prev_edge_in_short_loop():
                path.pop_back()
                return self.resolve_short_loop(path)
        return None


class SimpleExtender(LoopDetectingExtender):
    def __init__(self, g, covmap, chooser, investigate_short_loops, is_, weight_threshold):
        super().__init__(g, covmap, investigate_short_loops, is_)
        self.chooser = chooser
        self.loop_resolver = ShortLoopResolver(g, PairedInfoLoopEstimator(g, chooser.wc, weight_threshold))

    def can_investigate(self):
        return self.chooser.weight_counter_based

    def resolve_short_loop(self, path):
        if self.chooser.weight_counter_based:
            ld = LoopDetector(path, self.cm)
            init_len = path.length()
            result = False
            while path.size() >= 1 and ld.edge_in_short_loop(path.back()):
                self.loop_resolver.resolve(path)
                if init_len == path.length():
                    return result
                result = True
                init_len = path.length()
            return True
        return False

    def simple_step(self, path):
        g = self.g
        if path.size() == 0:
            return False
        cands = [(e, 0) for e in g.outgoing(g.en[path.back()])]
        ld = LoopDetector(path, self.cm)
        if len(cands) == 1:
            if not self.investigate and (ld.edge_in_short_loop(path.back()) or ld.edge_in_short_loop(cands[-1][0])) and self.chooser.weight_counter_based:
                return False
        cands = [(e, d) for e, d in [(x, 0) for x in self.chooser.filter(path, [c[0] for c in cands])]]
        if len(cands) != 1:
            return False
        if not self.investigate and (ld.edge_in_short_loop(path.back()) or ld.edge_in_short_loop(cands[-1][0])) and self.chooser.weight_counter_based:
            return False
        return self.try_use_edge(path, cands[-1][0], Gap(cands[-1][1]))


class ScaffoldingExtender(LoopDetectingExtender):
    def __init__(self, g, covmap, chooser, gap_analyzer, is_, investigate_short_loops, avoid_rc, check_sink=True):
        super().__init__(g, covmap, investigate_short_loops, is_)
        self.chooser, self.gap_analyzer, self.avoid_rc, self.check_sink = chooser, gap_analyzer, avoid_rc, check_sink
        self.sources = [e for e in range(g.n) if g.in_count(g.st[e]) == 0]

    def can_investigate(self):
        return False

    def resolve_short_loop(self, path):
        return False

    def is_sink(self, e):
        return self.g.out_count(self.g.en[e]) == 0

    def simple_step(self, path):
        g = self.g
        if path.size() < 1 or (self.check_sink and not self.is_sink(path.back())):
            return False
        cands = self.chooser.filter(path, self.sources)
        if len(cands) != 1:
            return False
        e, d = cands[-1]
        if e == path.back() or (self.avoid_rc and e == g.cj[path.back()]):
            return False
        tmp = path.clone()
        tmp.push_back(e)
        if self.detector.check_cycled_non_is(tmp):
            return False
        if self.check_sink:
            fixed = self.gap_analyzer.fix_gap(path.back(), e, d - g.k)
            if fixed is None:
                return False
            est, ltrim, rtrim = fixed
            gap = Gap(est + g.k - ltrim - rtrim, ltrim, rtrim, False)
        else:
            assert d > g.k                       # "Gap joiners off": VERIFY(candidates.back().d_ > int(g_.k()))
            gap = Gap(d, 0, 0, False)
        if gap.overlap_after_trim(g.k) > 0:
            gap.cur += gap.overlap_after_trim(g.k)
        return self.try_use_edge(path, e, gap)


class Composite:
    def __init__(self, g, covmap, extenders, used=None):
        self.g, self.cm, self.extenders, self.used = g, covmap, extenders, used

    def grow_step(self, path):
        for ex in self.extenders:
            if ex.grow_step(path):
                return True
        return False

    def grow_path(self, path):
        while self.grow_step(path):
            pass

    def grow_all(self, seeds, result):
        for p, cp in seeds.data:
            if self.used is not None and self.used.check_enabled():      # "In 2015 modes do not use a seed already used in paths"
                was_used = False
                for eid in p.edges:
                    if self.used.is_used_and_unique_by_path(eid, p.id):
                        was_used = True
                        break
                    self.used.insert(eid, p.id)
                if was_used:
                    continue
            if not self.cm.is_covered_path(p):
                path = create_path(result, self.cm, self.g, clone_of=p)
                count = 0
                while True:
                    cur = path.length()
                    count += 1
                    self.grow_path(path)
                    self.grow_path(path.conj)
                    if not (count < 10 and path.length() != cur):
                        break
        result.filter_empty()


# ---------------------------------------------------------------- resolver: dedup, overlaps, uncovered, seeds
class Range:
    def __init__(self, s, e):
        self.start, self.end = s, e

    def size(self):
        return self.end - self.start


class OverlapHelper:
    def __init__(self, g, cm, min_edge_len, max_diff):
        self.g, self.cm, self.min_edge_len, self.max_diff = g, cm, min_edge_len, max_diff
        self.try_extend = max_diff > 0

    def _to_end(self, p, pos):
        if pos < p.size() and p.gaps[pos].gap + p.length_at(pos) <= self.max_diff:
            return p.size()
        return pos

    def _to_start(self, p, pos):
        if pos > 0 and p.length() - p.length_at(pos) <= self.max_diff:
            return 0
        return pos

    def compare_paths(self, p1, p2, start2):
        md = self.max_diff
        shift1 = 0
        start1 = 0
        end1, end2 = start1, start2
        for i in range(start1, p1.size()):
            if abs(shift1) > md:
                break
            match = False
            j = end2
            shift2 = 0
            while j < p2.size():
                if end1 == 0:
                    if j > start2:
                        break
                if abs(shift2) > md:
                    break
                if p1.at(i) == p2.at(j) and (end1 == 0 or abs(shift1 + p1.gaps[i].gap - shift2 - p2.gaps[j].gap) <= md):
                    match = True
                    break
                else:
                    shift2 += p2.shift_length(j)
                j += 1
            if match:
                end1, end2 = i + 1, j + 1
                shift1 = 0
            else:
                shift1 += p1.shift_length(i)
        if self.try_extend and end1 > 0:
            end1 = self._to_end(p1, end1)
            end2 = self._to_end(p2, end2)
            start2 = self._to_start(p2, start2)
        return Range(start1, end1), Range(start2, end2)

    def is_subpath(self, path, other):
        for j in range(other.size()):
            r1, r2 = self.compare_paths(path, other, j)
            if r1.end == path.size():
                return True
        return False

    def find_overlap(self, p1, p2, end_start_only):
        max_overlap = 0
        matching = (Range(0, 0), Range(0, 0))
        for j in range(p2.size()):
            r1, r2 = self.compare_paths(p1, p2, j)
            assert r1.start == 0
            if end_start_only and r2.end != p2.size():
                continue
            ov = r1.size()
            if ov > max_overlap or (ov == max_overlap and r2.end == p2.size()):
                max_overlap = ov
                matching = (r1, r2)
        return matching

    def candidates(self, path):
        cands = {}
        cum = 0
        for i in range(path.size()):
            if cum > self.max_diff:
                break
            e = path.at(i)
            if self.g.length(e) >= self.min_edge_len:
                for p in self.cm.covering(e):
                    cands[p.id] = p
                cum += path.shift_length(i)
        return [cands[k] for k in sorted(cands)]


def deduplicate(g, paths, cm, min_edge_len, max_diff, equal_only=False):
    helper = OverlapHelper(g, cm, min_edge_len, max_diff)
    for p, cp in paths.data:
        redundant = False
        for c in helper.candidates(p):
            if c.id == p.id or c.id == p.conj.id:
                continue
            if helper.is_subpath(p, c):
                redundant = True
                break
        if redundant:
            p.clear()
    paths.filter_empty()


def analyze_overlaps(helper, splits, path, other, end_start_only, retain_one_copy):
    r1, r2 = helper.find_overlap(path, other, end_start_only)
    overlap = r1.size()
    if overlap == 0:
        return 0

    def already(p, pos):
        return pos in splits.get(p.id, set())

    def already_range(p, s, e):
        if s == 0 and already(p, e):
            return True
        if e == p.size() and already(p.conj, p.size() - s):
            return True
        return False

    if retain_one_copy and already_range(other, r2.start, r2.end) and other.id != path.conj.id and other.id != path.id:
        return 0
    if other.id == path.id:
        if overlap == path.size():
            return 0
        overlap = min(overlap, r2.start)
    if other.id == path.conj.id:
        overlap = min(overlap, other.size() - r2.end)
    return overlap


def mark_overlaps(g, paths, cm, min_edge_len, max_diff, end_start_only, retain_one_copy):
    helper = OverlapHelper(g, cm, min_edge_len, max_diff)
    splits = {}

    def inner(esonly, retain):
        for p, cp in paths.data:
            if p.size() == 0:
                continue
            if p.is_cycle():
                ov = p.cycle
                if ov > 0:
                    splits.setdefault(p.id, set()).add(ov)
            else:
                for pp in (p, cp):
                    poss = set()
                    for c in helper.candidates(pp):
                        ov = analyze_overlaps(helper, splits, pp, c, esonly, retain)
                        if ov > 0:
                            poss.add(ov)
                    if poss:
                        splits.setdefault(pp.id, set()).update(poss)

    inner(True, False)
    if not end_start_only:
        inner(False, retain_one_copy)
    return splits


def split_paths(g, paths, cm, splits):
    tmp = [(p, cp) for p, cp in paths.data]
    for p, cp in tmp:
        path_splits = set()
        for pos in splits.get(cp.id, set()):
            path_splits.add(cp.size() - pos)
        path_splits |= splits.get(p.id, set())
        start = 0
        for sp in sorted(path_splits):
            if sp == 0:
                continue
            if sp == p.size():
                break
            create_path(paths, cm, g, path=p.sub_path(start, sp))
            start = sp
        p.conj.pop_back(start)


def remove_overlaps(g, paths, cm, min_edge_len, max_diff, end_start_only, cut_all):
    if not cut_all:
        paths.sort_by_length(False)
    splits = mark_overlaps(g, paths, cm, min_edge_len, max_diff, end_start_only, not cut_all)
    split_paths(g, paths, cm, splits)
    deduplicate(g, paths, cm, min_edge_len, max_diff)


def in_two_edge_cycle(g, e):
    v = g.en[e]
    if g.out_count(v) >= 1 and (g.length(e) < 1000 or g.out_count(v) > 1):
        for e1 in g.outgoing(v):
            if g.st[e] == g.en[e1]:
                return True
    return False


def make_simple_seeds(g):
    seeds = Container()
    for e in g.canonical_edges():
        if g.int_id(e) <= 0 or in_two_edge_cycle(g, e):
            continue
        seeds.create(g, [e])
    return seeds


def add_uncovered(g, paths, cm):
    for e in g.canonical_edges():
        if cm.coverage(e) > 0:
            continue
        create_path(paths, cm, g, edges=[e])


def ends_with_interstrand_bulge(path):
    if path.empty():
        return False
    g = path.g
    e = path.back()
    v1, v2 = g.st[e], g.en[e]
    return v2 == g.conj_vertex(v1) and e != g.cj[e] and g.out_count(v1) == 2 and g.in_count(v1) == 1


def filter_interstrand_bulges(paths):
    for p, cp in paths.data:
        if ends_with_interstrand_bulge(p):
            p.pop_back()
        if ends_with_interstrand_bulge(cp):
            cp.pop_back()


# ---------------------------------------------------------------- loop traverser
def short_edge_component(g, v, bound):
    """ShortEdgeDijkstra: vertices reachable through edges of length <= bound (both directions); returns the processed vertices (distance 0)."""
    dist, processed = {}, set()
    heap = [(0, v)]
    while heap:
        d, x = heapq.heappop(heap)
        if x in dist:
            continue
        dist[x] = d
        if d != 0:
            continue
        processed.add(x)
        for e in g.outgoing(x) + g.incoming(x):
            y = g.en[e] if g.st[e] == x else g.st[e]
            if y == x and g.en[e] == x:
                pass
            # UnorientedNeighbourIterator: outgoing edges (neighbour = end) then incoming edges (neighbour = start)
        for e in g.outgoing(x):
            y = g.en[e]
            if y not in dist:
                heapq.heappush(heap, (d + (0 if g.length(e) <= bound else 1), y))
        for e in g.incoming(x):
            y = g.st[e]
            if y not in dist:
                heapq.heappush(heap, (d + (0 if g.length(e) <= bound else 1), y))
    return processed


def bounded_dijkstra_path(g, start, target, bound, max_vertices):
    """CreateBoundedDijkstra(collect_traceback) + GetShortestPathTo: the prev map is overwritten on every pop (as in the reference)."""
    vid = {v: i for i, v in enumerate(g.vertices())}
    dist, prev = {}, {start: (None, None)}
    heap = [(0, vid[start], start, None, None)]
    count = 0
    while heap:
        d, _, x, pv, pe = heapq.heappop(heap)
        prev[x] = (pv, pe)
        if x in dist:
            continue
        dist[x] = d
        count += 1
        if count > max_vertices or not (count < max_vertices and d <= bound):
            continue
        for e in g.outgoing(x):
            y = g.en[e]
            if y in dist:
                continue
            nd = d + g.length(e)
            if nd <= bound:
                heapq.heappush(heap, (nd, vid[y], y, x, e))
    if target not in prev:
        return []
    path = []
    cur = target
    pv, e = prev[cur]
    while pv is not None:
        if g.st[e] == pv:
            path.insert(0, e)
        else:
            path.append(e)
        cur = pv
        pv, e = prev[cur]
    return path


class LoopTraverser:
    def __init__(self, g, cm, long_edge_limit, component_size_limit, shortest_path_limit):
        self.g, self.cm, self.long_limit, self.comp_limit, self.sp_limit = g, cm, long_edge_limit, component_size_limit, shortest_path_limit

    def induced_edges(self, comp):
        return [e for e in range(self.g.n) if self.g.st[e] in comp and self.g.en[e] in comp]

    def find_start(self, comp):
        res = None
        for v in sorted(comp):
            for e in self.g.incoming(v):
                if self.g.st[e] not in comp:
                    if res is not None:
                        return None
                    res = e
        return res

    def find_finish(self, comp):
        res = None
        for v in sorted(comp):
            for e in self.g.outgoing(v):
                if self.g.en[e] not in comp:
                    if res is not None:
                        return None
                    res = e
        return res

    def end_inside(self, edges, comp):
        g = self.g
        if g.st[edges[0]] not in comp:
            return False
        return all(g.en[e] in comp for e in edges)

    def end_inside_path(self, path, entrance, comp, conjugate=False):
        g = self.g
        i = path.find_last(entrance)
        assert i != -1
        if i == path.size() - 1:
            v = g.en[path.back()]
            return (g.conj_vertex(v) if conjugate else v) in comp
        sub = path.sub_path(i + 1)
        if conjugate:
            sub = sub.conjugate_copy()
        return self.end_inside(sub.edges, comp)

    def common_end_size(self, sp, ep):
        if ep.empty():
            return 0
        for it1 in sp.find_all(ep.front()):
            it2 = 0
            while it2 < ep.size() and sp.at(it1) == ep.at(it2):
                it1 += 1
                it2 += 1
                if it1 == sp.size():
                    return it2
        return 0

    def traverse_loop(self, start, end, comp):
        g = self.g
        scp, ecp = self.cm.covering(start), self.cm.covering(end)
        for p in scp:
            if p.find_all(end):
                return False
        if len(scp) < 1 or len(ecp) < 1:
            return False
        if len(scp) > 1 or len(ecp) > 1:
            return False
        sp, ep = scp[0], ecp[0]
        if sp.id == ep.conj.id:
            return False
        if not self.end_inside_path(sp, start, comp) or not self.end_inside_path(ep.conj, g.cj[end], comp, True):
            return False
        common = self.common_end_size(sp, ep)
        if common == 0 and not sp.empty() and not ep.empty():
            last_v, first_v = g.en[sp.back()], g.st[ep.front()]
            if first_v != last_v:
                path = bounded_dijkstra_path(g, last_v, first_v, self.sp_limit, 3000)
                if not path:
                    return False
                if not self.end_inside(path, comp):
                    return False
        sp.push_back_path(ep.sub_path(common), Gap(g.k + BASIC_N_CNT))
        ep.clear()
        return True

    def traverse_all(self):
        g = self.g
        traversed = 0
        relaxed = set()
        for v in g.vertices():
            if v in relaxed:
                continue
            comp = short_edge_component(g, v, self.long_limit)
            relaxed |= comp
            relaxed.add(v)
            if len(comp) > self.comp_limit:
                continue
            edges = self.induced_edges(comp)
            if any(g.length(e) > self.long_limit for e in edges):
                continue
            if any(g.in_count(g.st[e]) == 0 or g.out_count(g.en[e]) == 0 for e in edges):
                continue
            start, finish = self.find_start(comp), self.find_finish(comp)
            if start is None or finish is None:
                continue
            if self.traverse_loop(start, finish, comp):
                traversed += 1
        return traversed


# ---------------------------------------------------------------- polisher (DijkstraGapCloser)
def process_paths(g, min_len, max_len, start, end, vertex_limit=3000):
    """omnigraph::ProcessPaths: returns (error code, [paths in forward order])."""
    dj = de.Dijkstra.__new__(de.Dijkstra) if False else None
    vid = {v: i for i, v in enumerate(g.vertices())}
    dist = {}
    heap = [(0, vid[start], start)]
    count = 0
    exceeded = False
    while heap:
        d, _, x = heapq.heappop(heap)
        if x in dist:
            continue
        dist[x] = d
        count += 1
        if count > vertex_limit:
            exceeded = True
            continue
        if not (count < vertex_limit and d <= max_len):
            continue
        for e in g.outgoing(x):
            y = g.en[e]
            if y in dist:
                continue
            nd = d + g.length(e)
            if nd <= max_len:
                heapq.heappush(heap, (nd, vid[y], y))
    code = 2 if exceeded else 0
    results = []
    if end not in dist or dist[end] > max_len:
        return code, results
    rev = []
    counts = {end: 1}
    state = {'len': 0, 'calls': 0, 'usage': False}

    def go(v):
        state['calls'] += 1
        if state['calls'] >= 3000:
            return True
        if v == start and state['len'] >= min_len:
            results.append(list(reversed(rev)))
        inc = [e for e in g.incoming(v) if g.st[e] in dist]
        inc.sort(key=functools.cmp_to_key(lambda a, b: (dist[g.st[a]] - dist[g.st[b]]) if dist[g.st[a]] != dist[g.st[b]] else (-1 if g.coverage(a) > g.coverage(b) else (1 if g.coverage(b) > g.coverage(a) else 0))))
        for e in inc:
            sv = g.st[e]
            if dist[sv] + g.length(e) + state['len'] > max_len:
                continue
            if state['calls'] >= 500 and counts.get(sv, 0) >= 5:
                state['usage'] = True
                continue
            state['len'] += g.length(e)
            rev.append(e)
            counts[sv] = counts.get(sv, 0) + 1
            trig = go(sv)
            counts[sv] -= 1
            rev.pop()
            state['len'] -= g.length(e)
            if trig:
                return True
        return False

    trig = go(end)
    return code | int(trig or state['usage']), results


class DijkstraGapCloser:
    def __init__(self, g, max_path_len):
        self.g, self.max_len, self.min_gap = g, max_path_len, g.k + 10

    def cum_len(self, path):
        return sum(self.g.length(e) for e in path)

    def close_gap(self, target, orig, result):
        g = self.g
        code, paths = process_paths(g, 0, self.max_len, g.en[result.back()], g.st[target])
        if not paths or code != 0:
            return orig
        if len(paths) > 1:
            gap = self.fill_multiple(paths, result)
            if gap is None:
                gap = self.fill_bridge(orig, paths, result)
            return gap
        for e in paths[0]:
            result.push_back(e)
        return Gap(0)

    def lcp(self, paths):
        index, min_size = 0, min(len(p) for p in paths)
        all_equal = True
        while index < min_size and all_equal:
            for i in range(1, len(paths)):
                if paths[0][index] != paths[i][index]:
                    all_equal = False
                    break
            if all_equal:
                index += 1
        return paths[0][:index]

    def fill_multiple(self, paths, result):
        left = self.lcp(paths)
        for e in left:
            result.push_back(e)
        if left:
            return Gap(max(self.min_gap, min(self.cum_len(p) for p in paths) - self.cum_len(left)), 0, 0, False)
        return None

    def fill_bridge(self, orig, paths, result):
        g = self.g
        counts = {}
        for p in paths:
            for e in set(p):
                if g.length(e) >= 300:
                    counts[e] = counts.get(e, 0) + 1
        bridges = [e for e in sorted(counts) if counts[e] == len(paths)]
        if not bridges:
            return orig
        bridges.sort(key=lambda e: -g.length(e))
        bridge = bridges[0]
        assert orig.gap >= 0 and orig.prev == 0 and orig.cur == 0
        before = after = orig.gap
        for p in paths:
            cb = 0
            for e in p:
                if e == bridge:
                    break
                cb += g.length(e)
            ca = self.cum_len(p) - cb - g.length(bridge)
            after = min(ca, after)
            before = min(cb, before)
        after = max(after, self.min_gap)
        before = max(before, self.min_gap)
        result.push_back(bridge, Gap(before, 0, 0, False))
        return Gap(after, 0, 0, False)

    def close_gaps(self, path):
        g = self.g

        def bad(i):
            return g.en[path.at(i - 1)] != g.st[path.at(i)] and not path.gaps[i].final

        if not any(bad(i) for i in range(1, path.size())):
            return path.clone()
        res = Path(g)
        res.push_back(path.at(0))
        for i in range(1, path.size()):
            if not bad(i):
                res.push_back(path.at(i), path.gaps[i])
            else:
                ng = self.close_gap(path.at(i), path.gaps[i], res)
                res.push_back(path.at(i), ng)
        return res


def polish_paths(g, paths, closers):
    result = Container()
    for p, cp in paths.data:
        path = polish(p, closers)
        conj = polish(path.conjugate_copy(), closers)
        re = conj.conjugate_copy()
        result.data.append((re, conj))
        link(re, conj)
    return result


def polish(init, closers):
    path = init.clone()
    if init.empty():
        return path
    prev_len = path.size()
    changed = True
    count = 0
    while changed:
        changed = False
        for gc in closers:
            path = gc.close_gaps(path)
            if path.size() != prev_len:
                changed = True
                prev_len = path.size()
                break
        count += 1
        if count > 5:
            break
    return path


# ---------------------------------------------------------------- output
def make_sequence(g, path):
    k = g.k
    if path.size() == 1 and ends_with_interstrand_bulge(path):
        return g.seq[path.back()][k:g.length(path.back())]
    if path.empty():
        return ''
    ans = g.seq[path.at(0)][:k]
    for i in range(path.size()):
        gap = path.gaps[i]
        ans = ans[:len(ans) - gap.prev] if gap.prev <= len(ans) else ans[:0]
        oat = gap.overlap_after_trim(k)
        if oat < 0:
            ans += 'N' * abs(oat)
            oat = 0
        ans += g.seq[path.at(i)][gap.cur + oat:]
    return ans


def break_scaffolds(g, paths, min_overlap):
    res = Container()
    for p, cp in paths.data:
        i = 0
        while i < p.size():
            q = Path(g)
            q.push_back(p.at(i))
            res.add(q)
            i += 1
            while i < p.size() and (p.gaps[i].overlap_after_trim(g.k) >= min_overlap or p.gaps[i].seq):
                q.push_back(p.at(i), p.gaps[i])
                i += 1
    res.sort_by_length()
    return res


# ---------------------------------------------------------------- the launcher
# ---------------------------------------------------------------- mate-pair libraries (R15c: sm_old_pe_2015 with --hqmp)
# Source: ablab/spades v3.15.5 common/assembly_graph/graph_support/{scaff_supplementary.{hpp,cpp},coverage_uniformity_analyzer.cpp},
# common/modules/path_extend/{pipeline/{launcher.cpp,extenders_logic.cpp,launch_support.{hpp,cpp}},scaffolder2015/{extension_chooser2015.{hpp,cpp},connection_condition2015.{hpp,cpp},path_polisher.{hpp,cpp}},path_extenders.cpp}.
class UniqueStorage:
    def __init__(self):
        self.edges = set()
        self.min_length = 0

    def is_unique(self, e):
        return e in self.edges

    def empty(self):
        return not self.edges


def median_coverage(g, bound):
    """CoverageUniformityAnalyzer::CountMedianCoverage"""
    cov, total = [], 0
    for e in range(g.n):
        if g.length(e) > bound:
            cov.append((g.cov[e], g.length(e)))
            total += g.length(e)
    if total == 0:
        return -1.0
    cov.sort()
    i = cur = 0
    while cur < total // 2 and i < len(cov):
        cur += cov[i][1]
        i += 1
    return cov[i - 1][0]


def uniformity_fraction(g, bound, variation, median):
    near = far = 0
    for e in range(g.n):
        if g.length(e) > bound:
            if g.cov[e] < median * (1 + variation) and g.cov[e] > median * (1 - variation):
                near += g.length(e)
            else:
                far += g.length(e)
    return 0 if near + far == 0 else near / (near + far)


def fill_unique_storage(g, cutoff, variation):
    """ScaffoldingUniqueEdgeAnalyzer(gp, cutoff, variation) + FillUniqueEdgeStorage; SetCoverageBasedCutoff reads coverages[i] (past the end = undefined in the reference: the last one)."""
    cov, total = [], 0
    for e in range(g.n):
        if g.length(e) > cutoff:
            cov.append((g.cov[e], g.length(e)))
            total += g.length(e)
    median = float('nan')
    if total:
        cov.sort()
        i = cur = 0
        while cur < total // 2 and i < len(cov):
            cur += cov[i][1]
            i += 1
        median = cov[min(i, len(cov) - 1)][0]
    st = UniqueStorage()
    st.min_length = cutoff
    for e in range(g.n):
        if g.length(e) >= cutoff and g.cov[e] > median * (1 - variation) and g.cov[e] < median * (1 + variation):
            st.edges.add(e)
    return st


class UsedUnique:
    def __init__(self, unique, g):
        self.unique, self.g = unique, g
        self.used = set()
        self.by_path = {}

    def check_enabled(self):
        return not self.unique.empty()

    def insert(self, e, pid):
        if not self.unique.is_unique(e):
            return
        self.used.add(e)
        self.used.add(self.g.cj[e])
        self.by_path.setdefault(pid, set()).update([e, self.g.cj[e]])

    def is_used_by_path(self, e, pid):
        return e in self.by_path.get(pid, ())

    def is_used_and_unique(self, e):
        return self.unique.is_unique(e) and e in self.used

    def is_used_and_unique_by_path(self, e, pid):
        return self.unique.is_unique(e) and self.is_used_by_path(e, pid)

    def try_use_edge(self, path, e, gap):
        if self.check_enabled():
            if self.is_used_and_unique(e):
                if self.is_used_by_path(e, path.id):
                    path.set_cycle_overlapping(path.edges.index(e) if e in path.edges else -1)       # FindFirst: -1 when absent (the conjugate edge was inserted too)
                return False
            self.insert(e, path.id)
        path.push_back(e, gap)
        return True


class MPConnection:
    """PairedLibConnectionCondition(graph, lib, lib_index, 0)"""

    def __init__(self, g, lib):
        self.g, self.lib = g, lib
        self.left = lib.is_max
        self.right = max(5 * int(lib.is_var), lib.is_max)

    def weight(self, e1, e2):
        ln = self.g.length(e1)
        return sum(w for d, w, v in self.lib.points(e1, e2) if ln - self.left <= de.round_to_zero32(d) <= ln + self.right)

    def connected_with(self, e, storage):
        ln = self.g.length(e)
        res = {}
        for edge in sorted(self.lib.find_jump_edges(e, ln - self.left, ln + self.right)):
            w = self.weight(e, edge)
            if edge != e and edge != self.g.cj[e] and GE(w, 0.0) and storage.is_unique(edge):
                res[edge] = w
        return res

    def median_gap(self, e1, e2):
        dist, w = self.lib.count_distances(e1, e2)
        ln = self.g.length(e1)
        h = [(0, 0.0)] * len(dist)                       # std::vector<pair<int,double>> h(distances.size()) then emplace_back
        for d, ww in zip(dist, w):
            if ln - self.left <= d <= ln + self.right:
                h.append((d, ww))
        h.sort()
        total = sum(x[1] for x in h)
        s2, i = 0.0, 0
        while i < len(h):
            s2 += h[i][1]
            if s2 * 2 > total:
                break
            i += 1
        if not h:
            return 0
        return h[min(i, len(h) - 1)][0] - ln


class GraphConnection:
    """AssemblyGraphConnectionCondition: unique edges that start at a vertex reached within max_len from the end of e"""

    def __init__(self, g, max_len, unique):
        self.g, self.max_len, self.interesting = g, max_len, set(unique.edges)
        self.cache = {}

    def connected_with(self, e):
        if e in self.cache:
            return self.cache[e]
        g = self.g
        res = set(x for x in g.outgoing(g.en[e]) if x in self.interesting)
        dist = {}
        heap = [(0, g.en[e])]
        while heap:
            d, v = heapq.heappop(heap)
            if v in dist:
                continue
            dist[v] = d
            for x in g.outgoing(v):
                nd = d + g.length(x)
                if nd <= self.max_len and g.en[x] not in dist:
                    heapq.heappush(heap, (nd, g.en[x]))
        for v, d in dist.items():
            if d < self.max_len:
                for x in g.outgoing(v):
                    if x in self.interesting:
                        res.add(x)
        self.cache[e] = res
        return res


class ExtensionChooser2015:
    weight_counter_based = False

    def __init__(self, g, conn, unique, relative, use_graph):
        self.g, self.conn, self.unique, self.relative, self.use_graph = g, conn, unique, relative, use_graph
        self.graph_cond = GraphConnection(g, 2 * unique.min_length, unique)

    def next_unique(self, frm):
        assert self.unique.is_unique(frm)
        to_sort = []
        for e, s in sorted(self.conn.connected_with(frm, self.unique).items()):
            if s < 2:
                continue
            gap = self.conn.median_gap(frm, e)
            if self.use_graph and e in self.graph_cond.connected_with(frm):
                s *= 2
            to_sort.append((s, e, gap))
        to_sort.sort(reverse=True)
        result = []
        for j, (s, e, gap) in enumerate(to_sort):
            if j == 0 or s * self.relative > to_sort[j - 1][0]:
                result.append([e, gap])
            else:
                break
        return result

    def filter(self, path, edges):
        g = self.g
        pos = -1
        for i in range(path.size() - 1, -1, -1):
            if self.unique.is_unique(path.at(i)):
                pos = i
                break
        if pos < 0:
            return []
        last = path.at(pos)
        result = self.next_unique(last)
        if len(result) == 1:
            result[0][1] -= path.length_at(pos) - g.length(last)
            back = self.next_unique(g.cj[result[0][0]])
            if len(back) != 1 or g.cj[back[0][0]] != last:
                result = []
        for r in result:
            if r[1] < 10 + g.k:
                r[1] = 10 + g.k
        return [tuple(r) for r in result]


class MatePairGapCloser(DijkstraGapCloser):
    WEIGHT_PRIORITY = 5

    def __init__(self, g, max_path_len, lib, unique):
        super().__init__(g, max_path_len)
        self.lib, self.unique = lib, unique

    def find_next(self, path, present, last_v, target):
        g = self.g
        cand = {}
        for e in g.outgoing(last_v):
            if e in present:
                cand.setdefault(e, 0.0)
        if len(cand) <= 1:
            if not cand or next(iter(cand)) == target:
                return None
            return next(iter(cand))
        i = path.size() - 1
        while i >= 0 and not self.unique.is_unique(path.at(i)):
            i -= 1
        if i < 0:
            return None
        last_unique = path.at(i)
        for e in sorted(cand):
            _, w = self.lib.count_distances(last_unique, e)
            cand[e] = sum(w) / g.length(e)
        ordered = sorted(sorted(cand.items()), key=lambda kv: -kv[1])
        if ordered[0][1] > ordered[1][1] * self.WEIGHT_PRIORITY and ordered[0][0] != target:
            return ordered[0][0]
        return None

    def close_gap(self, target, orig, path):
        g = self.g
        target_v = g.st[target]
        if orig.gap <= self.min_gap or orig.prev > 0:
            return orig
        addition = []
        last_e = path.back()
        last_v = g.en[last_e]
        code, paths = process_paths(g, 0, self.max_len, last_v, target_v)
        if code != 0:
            return orig
        present = set(e for p in paths for e in p)
        total = 0
        while last_e is not None:
            last_e = self.find_next(path, present, last_v, target)
            if last_e is not None:
                last_v = g.en[last_e]
                addition.append(last_e)
                total += g.length(last_e)
            if total > self.max_len:
                return orig
        ln = sum(g.length(e) for e in addition)
        gap = Gap(orig.gap - ln, 0, 0, False)
        if gap.gap < self.min_gap and addition:
            gap = Gap(self.min_gap, 0, 0, False) if g.en[addition[-1]] != target_v else Gap(0, 0, 0, False)
        for e in addition:
            path.push_back(e)
        return gap


def launch(case, opts=None):
    """case: dict(k, seqs, covs, libs=[dict(est, readLength, nucl, clustered, scaffolding)]).  Returns dict(paths=[[edges, gaps]], contigs=[...], scaffolds=[...])."""
    opts = dict(dict(scaffolding=True, loop_traversal=True, overlap_removal=True, avoid_rc=True, max_polisher_gap=None, la=True, hamming=True, loop_extender=True, cov_estimator=True, dedupe_diff=True), **(opts or {}))
    _ids[0] = 0
    COV_ESTIMATOR[0] = opts['cov_estimator']
    g = PGraph(case['k'], case['seqs'], case['covs'], case.get('flanks'))
    libs = []
    total_nucl = sum(l['nucl'] for l in case['libs']) + sum(l['nucl'] for l in case.get('mp', []))      # TotalNuclsInGraph: every graph-constructable library (paired-end and hq-mate-pairs)
    cov_sum = sum(g.cov[e] * g.length(e) for e in range(g.n))
    len_sum = sum(g.length(e) for e in range(g.n))
    avg_cov = cov_sum / len_sum
    for li, l in enumerate(case['libs']):
        libs.append((l, Lib(g, l['est'], l['readLength'], l['clustered'], l['nucl'], li), Lib(g, l['est'], l['readLength'], l['scaffolding'], l['nucl'], li)))
    mp_libs = []                       # (raw lib used by the gap closer, lib chosen by MakeMatePairScaffoldingExtender)
    for ml in case.get('mp', []):
        est = ml['est'] or dict(mean=0.0, deviation=0.0, left=0, right=0, dist=[])
        pts = [(e1, e2, d, w, 0.0) for e1, e2, d, w in ml['raw']]
        raw_lib = Lib(g, est, ml['readLength'], pts, ml['nucl'], 0)
        # "paired_indices[lib_index].size() > clustered_indices[lib_index].size()": the clustered index of a mate-pair library holds one (e, e, 0) point per edge
        chosen = raw_lib if len(pts) > g.n else Lib(g, est, ml['readLength'], [], ml['nucl'], 0)
        mp_libs.append((raw_lib, chosen))
    max_is = max([lib.is_max for _, lib, _ in libs] + [r.is_max for r, _ in mp_libs], default=0)
    max_path_diff = max_is if opts['dedupe_diff'] else 0
    seeds = make_simple_seeds(g)
    seeds.sort_by_length()
    cm = CoverMap(g)
    basic, scaff, loops = [], [], []
    for l, clus, scf in libs:
        lib_cov = clus.total_nucl / total_nucl * avg_cov
        provider = GlobalIdeal(g, clus, lib_cov)
        wc = PathCoverWeightCounter(g, clus, provider, True, 0.1)
        ch = SimpleChooser(g, wc, 0.5, 1.5)
        basic.append(SimpleExtender(g, cm, ch, False, clus.is_max, 0.5))
        if opts['scaffolding']:
            sch = ScaffoldingChooser(g, scf, 0.0, 3.0)
            scaff.append(ScaffoldingExtender(g, cm, sch, make_gap_analyzer(g, scf.is_var, case['readLengthMax'], opts['la'], opts['hamming']), scf.is_max, False, opts['avoid_rc']))
        lp = PathCoverWeightCounter(g, clus, GlobalIdeal(g, clus, lib_cov), True, 0.1)
        loops.append(SimpleExtender(g, cm, SimpleChooser(g, lp, 0.5, 1.5), True, clus.is_max, 0.5))
    main_storage = UniqueStorage()
    mate = []
    if mp_libs:
        min_unique = opts.get('unique_upper', 2000)
        variation = opts.get('unique_variation', 0.5)
        if opts.get('uniqueness_analyser', True):
            max_mp_is = max((int(ml['est']['mean']) if ml['est'] else 0) for ml in case['mp'])
            min_unique = max(min_unique, max_mp_is)
            med = median_coverage(g, min_unique)
            if not GR(uniformity_fraction(g, min_unique, variation, med), 0.8):
                variation = opts.get('nonuniform_variation', 50)
        main_storage = fill_unique_storage(g, min_unique, variation)
        step, lower = opts.get('unique_step', 300), max(opts.get('unique_lower', 500), opts.get('unique_step', 300))
        extra = []
        cur = min_unique - step
        while cur > lower:
            extra.append(fill_unique_storage(g, cur, variation))
            cur -= step
        if min_unique > lower:
            extra.append(fill_unique_storage(g, lower, variation))
        use_graph = len(g.g.vid) <= opts.get('graph_connectivity_max', 200000)
        for st in [main_storage] + extra:
            for raw_lib, chosen in mp_libs:
                ch = ExtensionChooser2015(g, MPConnection(g, chosen), st, opts.get('relative_weight_cutoff', 2.0), use_graph)
                mate.append(ScaffoldingExtender(g, cm, ch, None, chosen.is_max, False, opts['avoid_rc'], False))
    used = UsedUnique(main_storage, g)
    for ex in basic + scaff + loops + mate:
        ex.used = used
    comp = Composite(g, cm, basic + scaff + (loops if opts['loop_extender'] else []) + mate, used)
    paths = Container()
    comp.grow_all(seeds, paths)
    trace = opts.get('trace')

    def snap(name, c):
        if trace is not None:
            trace[name] = [[list(p.edges), [x.gap for x in p.gaps]] for p, cp in c.data]
    snap('raw_paths', paths)

    def finalize(paths, cm):
        deduplicate(g, paths, cm, 0, max_path_diff)
        if opts['overlap_removal']:
            remove_overlaps(g, paths, cm, 0, max_path_diff, False, False)
        if opts['avoid_rc']:
            filter_interstrand_bulges(paths)
        add_uncovered(g, paths, cm)
        paths.sort_by_length()

    finalize(paths, cm)
    snap('before_path_polishing', paths)
    polisher_gap = opts['max_polisher_gap'] if opts['max_polisher_gap'] is not None else max_is
    closers = [DijkstraGapCloser(g, polisher_gap)] + [MatePairGapCloser(g, polisher_gap, raw_lib, main_storage) for raw_lib, _ in mp_libs]
    contig_paths = polish_paths(g, paths, closers)
    contig_paths.sort_by_length()
    snap('polished_paths', contig_paths)
    pm = CoverMap(g)
    pm.add_paths(contig_paths, True)
    if opts['loop_traversal']:
        LoopTraverser(g, pm, 1000, 10, 1000).traverse_all()
        contig_paths.sort_by_length()
    snap('loop_traversed', contig_paths)
    finalize(contig_paths, pm)
    snap('overlap_removed', contig_paths)
    # contigs.fasta: broken scaffolds (break_gaps), deduplicated, sorted
    broken = break_scaffolds(g, contig_paths, 0)
    bm = CoverMap(g)
    bm.add_paths(broken, True)
    deduplicate(g, broken, bm, 0, 0)
    broken.filter_empty()
    broken.sort_by_length()
    contigs = [make_sequence(g, p) for p, cp in broken.data if p.length() > 0]
    contigs = [s for s in contigs if len(s) >= g.k]
    scaffolds = [make_sequence(g, p) for p, cp in contig_paths.data if p.length() > 0]
    scaffolds = [s for s in scaffolds if len(s) >= g.k]
    return dict(contigs=contigs, scaffolds=scaffolds, paths=[[list(p.edges), [x.gap for x in p.gaps]] for p, cp in contig_paths.data if p.length() > 0 and len(make_sequence(g, p)) >= g.k])


def canon(s):
    r = rc(s) if 'N' not in s else s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
    return min(s, r)


def case_from_cache(path):
    d = json.load(open(path))
    libs = []
    for out, li in zip(d['outs'], d['libs']):
        est = li['est']
        libs.append(dict(est=est, readLength=100, nucl=li['nucl'], clustered=out['clustered'], scaffolding=out['scaffolding']))
    return dict(k=d['k'], seqs=d['seqs'], covs=d['covs'], flanks=d.get('flanks'), libs=libs, readLengthMax=100)


def synth_case(r):
    """A row of spades_r13_de_synth_oracle.jsonl (random graph + library + raw index + the DistanceEstimation oracle's clustered / scaffolding index) as a PathExtend case (quantiles = mean -/+ 1.28 deviation)."""
    lib = r['lib']
    m, d = lib['mean'], lib['deviation']
    est = dict(mean=m, deviation=d, left=int(m - 1.28 * d), right=int(m + 1.28 * d), dist=[[int(k), v] for k, v in lib['dist'].items()])
    n = len(r['cov'])
    flanks = [round(c * (0.6 + 0.8 * ((i * 37) % 11) / 10.0), 3) for i, c in enumerate(r['cov'])]
    return dict(k=int(r['k']), seqs=r['edges'], covs=r['cov'], flanks=flanks, readLengthMax=lib['readLength'],
                libs=[dict(est=est, readLength=lib['readLength'], nucl=100000, clustered=r['expected']['clustered'], scaffolding=r['expected'].get('scaffolding', []))])


def synth(outp, corpus):
    """`synth OUT.jsonl spades_r13_de_synth_oracle.jsonl.gz`: PathExtend oracle rows over the random graphs of the DistanceEstimation oracle corpus."""
    import gzip
    rows = [json.loads(l) for l in (gzip.open(corpus, 'rt') if corpus.endswith('.gz') else open(corpus))]
    with open(outp, 'w') as f:
        for r in rows:
            case = synth_case(r)
            res = launch(case)
            f.write(json.dumps(dict(id=int(r['id']), case=case, expected=res), separators=(',', ':')) + '\n')
    print('rows', len(rows))


def synth_mp_case(rng):
    """A random graph with long (unique-candidate) edges, a paired-end library (random raw index clustered by the DistanceEstimation oracle) and one or two hq-mate-pair libraries with a random raw index."""
    k = rng.choice([5, 7, 9])
    nv = rng.randint(4, 10)
    verts = []
    while len(verts) < nv:
        v = ''.join(rng.choice('ACGT') for _ in range(k))
        if v != rc(v) and v not in verts and rc(v) not in verts:
            verts.append(v)
    edges = []
    base = rng.uniform(15, 60)
    covs = {}
    for _ in range(rng.randint(nv, 2 * nv + 2)):
        a, b = rng.randrange(nv), rng.randrange(nv)
        s = verts[a] if rng.random() < 0.5 else rc(verts[a])
        t = verts[b] if rng.random() < 0.5 else rc(verts[b])
        ln = rng.choice([5, 20, 90, 300, 600, 1200, 2500, 3200, 4200, 6000, 4200, 6000])
        seq = s + ''.join(rng.choice('ACGT') for _ in range(ln)) + t
        edges.append(seq)
        covs[seq] = round(base * rng.choice([1, 1, 1, 1, 0.9, 1.1, 0.4, 2.2, 1.3]), 2)
    allseqs = sorted(set(edges) | {rc(e) for e in edges})
    cv = [covs.get(sq, covs.get(rc(sq), base)) for sq in allseqs]
    g = de.Graph(k, allseqs, cv)
    n = len(allseqs)
    # paired-end library: as the DistanceEstimation oracle
    mean = rng.choice([200, 250, 300, 500])
    dev = rng.choice([10.0, 20.0, 35.0])
    rl = rng.choice([75, 100])
    dist = {x: max(1, int(200 * math.exp(-((x - mean) ** 2) / (2 * dev * dev)))) for x in range(int(mean - 4 * dev), int(mean + 4 * dev) + 1)}
    lib = dict(mean=mean + rng.random(), deviation=dev + rng.random(), readLength=rl, dist={str(a): b for a, b in dist.items()})
    raw = de.Index(g)
    for _ in range(rng.randint(5, 40)):
        e1, e2 = rng.randrange(n), rng.randrange(n)
        d, cur, tgt = 0, e1, None
        for _step in range(rng.randint(0, 4)):
            outs = g.out_edges(g.en[cur])
            if not outs:
                break
            d += g.length(cur)
            cur = rng.choice(outs)
            tgt = cur
        if tgt is not None and rng.random() < 0.7:
            e2, b0 = tgt, d
        else:
            b0 = rng.randint(-50, int(mean + 200))
        for _ in range(rng.randint(1, 6)):
            raw.add(e1, e2, (de.f32(b0 + rng.randint(-int(2 * dev), int(2 * dev))), float(rng.randint(1, 12)), 0.0))
    rows = [[ep[0], ep[1], int(p[0]), float(p[1])] for ep in raw.pairs() for p in raw.get(*ep)]
    exp = de.distance_estimation(g, dict(lib, dist={int(a): b for a, b in lib['dist'].items()}), rows)
    est = dict(mean=lib['mean'], deviation=lib['deviation'], left=int(lib['mean'] - 1.28 * lib['deviation']), right=int(lib['mean'] + 1.28 * lib['deviation']),
               dist=[[int(a), b] for a, b in dist.items()])
    flanks = [round(c * (0.6 + 0.8 * ((i * 37) % 11) / 10.0), 3) for i, c in enumerate(cv)]
    mps = []
    for _ in range(rng.choice([1, 1, 2])):
        mmean = rng.choice([1500, 2500, 3000, 3500, 5000])
        mdev = rng.choice([100.0, 150.0, 250.0])
        mraw = de.Index(g)
        for _ in range(rng.randint(8, 60)):
            e1 = rng.randrange(n)
            d, cur, tgt = 0, e1, None
            for _step in range(rng.randint(0, 3)):
                outs = g.out_edges(g.en[cur])
                if not outs:
                    break
                d += g.length(cur)
                cur = rng.choice(outs)
                tgt = cur
            if tgt is not None and rng.random() < 0.5:
                e2, b0 = tgt, d + rng.randint(-100, 300)
            else:
                e2 = rng.randrange(n)
                b0 = g.length(e1) + rng.randint(-200, int(mmean * 0.8))
            for _ in range(rng.randint(2, 9)):
                mraw.add(e1, e2, (de.f32(b0 + rng.randint(-int(mdev), int(mdev))), float(rng.randint(1, 4)), 0.0))
        mrows = [[ep[0], ep[1], int(p[0]), float(p[1])] for ep in mraw.pairs() for p in mraw.get(*ep)]
        mdist = {x: max(1, int(100 * math.exp(-((x - mmean) ** 2) / (2 * mdev * mdev)))) for x in range(int(mmean - 4 * mdev), int(mmean + 4 * mdev) + 1)}
        usable = rng.random() > 0.1
        mps.append(dict(est=dict(mean=mmean + rng.random(), deviation=mdev + rng.random(), left=int(mmean - 1.28 * mdev), right=int(mmean + 1.28 * mdev), dist=[[int(a), b] for a, b in mdist.items()]) if usable else None,
                        readLength=rl, nucl=60000, raw=mrows if usable else []))
    return dict(k=k, seqs=allseqs, covs=cv, flanks=flanks, readLengthMax=rl,
                libs=[dict(est=est, readLength=rl, nucl=100000, clustered=exp['clustered'], scaffolding=exp.get('scaffolding', []))], mp=mps)


def synth_mp(seed, n, outp):
    import random
    sys.setrecursionlimit(100000)
    rng = random.Random(seed)
    stats = dict(rows=0, unique=0, mp_paths=0)
    with open(outp, 'w') as f:
        i = 0
        while i < n:
            try:
                case = synth_mp_case(rng)
                res = launch(case)
            except AssertionError:
                continue
            f.write(json.dumps(dict(id=i, case=case, expected=res), separators=(',', ':')) + '\n')
            i += 1
    print('rows', n)


def pack(outp, inputs):
    """`pack OUT.jsonl IN.jsonl:ids[@mode] ...`: compact corpus rows of spades_paired_real-style generated rows that also carry the real `scaffolds.fasta` (reads are re-materialised from genome + reads (start * 2 + strand) + edits)."""
    n = 0
    with open(outp, 'w') as f:
        for item in inputs:
            path, _, ids = item.partition(':')
            want = {int(x) for x in ids.split(',')} if ids else None
            for line in open(path):
                r = json.loads(line)
                if want is not None and r['id'] not in want:
                    continue
                row = dict(id=n, source=os.path.basename(path), mode=r['mode'], ks=r['ks'], genome=r['genome'], readLength=r['readLength'], reads=[sp[0] * 2 + sp[1] for sp in r['specs']],
                           edits={str(i): sp[2] for i, sp in enumerate(r['specs']) if sp[2]},
                           libs=[dict(idx=[l['idx'][0], l['idx'][-1] + 1] if l['idx'] == list(range(l['idx'][0], l['idx'][-1] + 1)) else l['idx'], orient=l['orient'], insert=l['insert'], sd=l['sd']) for l in r['libs']],
                           beforeRr=r['before_rr'], contigs=r['contigs'], scaffolds=r['scaffolds'], edgeOrder=r.get('edge_order'), libData=r['lib_data'], log=r['log'])
                f.write(json.dumps(row, separators=(',', ':')) + '\n')
                n += 1
    print('packed', n)


if __name__ == '__main__':
    import gzip
    if sys.argv[1] == 'pack':
        pack(sys.argv[2], sys.argv[3:])
        sys.exit(0)
    if sys.argv[1] == 'synth':
        synth(sys.argv[2], sys.argv[3])
        sys.exit(0)
    if sys.argv[1] == 'synth_mp':
        synth_mp(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
        sys.exit(0)
    corp = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..', 'tests', 'Seqeron', 'Seqeron.Genomics.Tests', 'TestData', 'Assembly', 'spades_r13_de_real.jsonl.gz')
    rows = [json.loads(l) for l in gzip.open(corp, 'rt')]
    cache = sys.argv[1]
    ids = [int(x) for x in sys.argv[2:]] if len(sys.argv) > 2 else range(len(rows))
    ok = 0
    for i in ids:
        r = rows[i]
        case = case_from_cache(os.path.join(cache, f'{i}.json'))
        for l in case['libs']:
            l['readLength'] = r['readLength']
        res = launch(case)
        got = sorted(canon(s) for s in res['contigs'])
        want = sorted(canon(s) for s in r['contigs'])
        same = got == want
        ok += same
        print(i, r['mode'], 'OK' if same else 'DIFF', len(got), len(want), sorted(len(x) for x in got) if not same else '', sorted(len(x) for x in want) if not same else '')
    print('equal', ok, 'of', len(list(ids)))
