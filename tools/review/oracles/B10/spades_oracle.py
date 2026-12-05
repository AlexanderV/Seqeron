"""Oracle for ASSEMBLY-DBG-001 R4-WP9c (A21-32) + R5-WP2 (F670-F679): SPAdes k-iteration + graph simplification (AssembleDeBruijnSpades).

Independent transcription (edge-object graph over k-mer-string vertices, dictionary adjacency; the C# uses integer vertex
ids and arrays) of the SPAdes source read as text (ablab/spades tag v3.15.5, `assembler/src/...`; the current `main`
`src/...` copies of the same files were diffed and carry the same defaults):
  configs/debruijn/simplification.info          tc / br / ec / init_clean / ier defaults, br.parallel true, buff_*
  common/stages/simplification.cpp              GraphSimplifier::{InitialCleaning, SimplifyGraph, PostSimplification}
  common/stages/genomic_info_filler.cpp         ec_bound / estimated_mean / trusted_bound from the coverage model (spades_covmodel_oracle.fit)
  common/stages/construction.cpp                trusted contigs (not counted in coverage); coverage histogram (kmer_per_record = 2)
  common/stages/simplification_pipeline/graph_simplification.hpp   ConditionParser, TipClipperInstance, ECRemoverInstance,
                                                BRInstance (parallel flag), ParseBRConfig, IsolatedEdgeRemoverInstance
  common/modules/simplification/{tip_clipper,bulge_remover,erroneous_connection_remover}.hpp
                                                TipCondition, RelativeCoverageTipCondition, AlternativesAnalyzer, BulgeGluer,
                                                BulgeRemover, ParallelBulgeRemover (FillEdgeBuffer, FindBulges, MergeBuffers,
                                                RetainIndependentBulges, ProcessBulges), SelfConjugateDisruptor
  common/assembly_graph/paths/path_processor.hpp, paths/path_finders.hpp (UniquePathFinder)
  common/assembly_graph/graph_support/{parallel_processing,graph_processing_algorithm,edge_removal,basic_edge_conditions}.hpp
  common/assembly_graph/core/{observable_graph,graph_iterators,coverage,debruijn_data}.hpp   event order of MergePath / GlueEdges / SplitEdge,
                                                SmartSetIterator, SplitData / HandleSplit
  common/adt/queue_iterator.hpp                 DynamicQueueIteratorKey: ordered by (priority at insertion, id); new edges inserted at once
  spades_pipeline/stages/spades_iteration_stage.py                  K iteration: previous K `simplified_contigs` -> `additional_contigs`
Implementation-defined orders of the reference (std::sort tie order, hash order, edge ids) are fixed to (key, edge id); the edge ids
of the initial graph are assigned by sorted sequence.

`python3 spades_oracle.py gen <seed> <n> <out.jsonl>` writes one row per case.
"""
import json
import math
import random
import sys

COMP = str.maketrans('ACGT', 'TGCA')
FLANK_RANGE = 55                # flanking_range of config.info
EPS = 1e-10


def rc(s):
    return s.translate(COMP)[::-1]


def sround(x):          # math::round = floor(t + 0.5), floor(t) = std::floor(t + eps)
    return math.floor(x + 0.5 + EPS)


def le(a, b):
    return not (a - b > EPS)


def ge(a, b):
    return not (b - a > EPS)


def gr(a, b):
    return a - b > EPS


def max_tip_length(rl, k, coeff):                    # LengthThresholdFinder::MaxTipLength
    return max(sround(min(k, rl // 2) * coeff), rl)


def max_bulge_length(k, coeff, additive):            # MaxBulgeLength
    return max(sround(k * coeff), k + additive)


def edit_distance(a, b):
    """sequence/levenshtein.hpp edit_distance: Levenshtein + transposition step 6A."""
    n, m = len(a), len(b)
    if n == 0:
        return m
    if m == 0:
        return n
    d = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        d[i][0] = i
    for j in range(m + 1):
        d[0][j] = j
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            cell = min(d[i - 1][j] + 1, d[i][j - 1] + 1, d[i - 1][j - 1] + (0 if a[i - 1] == b[j - 1] else 1))
            if i > 2 and j > 2:
                tr = d[i - 2][j - 2] + 1 + (1 if a[i - 2] != b[j - 1] else 0) + (1 if a[i - 1] != b[j - 2] else 0)
                cell = min(cell, tr)
            d[i][j] = cell
    return d[n][m]


def rel_alignment(a, b):
    """bulge_utils.hpp RelAlignmentOfSequences (AlignmentOfSequencesByParts: 10000-base pieces when both are longer)."""
    mx = 10000
    if min(len(a), len(b)) > mx:
        full = len(a) // mx
        sh2 = int(mx / len(a) * len(b))
        dist = sum(edit_distance(a[mx * i:mx * (i + 1)], b[sh2 * i:sh2 * (i + 1)]) for i in range(full))
        if len(a) % mx:
            dist += edit_distance(a[mx * full:], b[sh2 * full:])
    else:
        dist = edit_distance(a, b)
    return dist / min(len(a), len(b))


class Q:
    """SmartSetIterator over edges: ordered by (priority at insertion, id)."""

    def __init__(self, g, prio, add_new, canon, cond=None):
        self.g, self.prio, self.add_new, self.canon, self.cond = g, prio, add_new, canon, cond
        self.items = {}

    def push(self, e):
        if (not self.canon or e <= self.g.conj(e)) and (self.cond is None or self.cond(e)) and e not in self.items:
            self.items[e] = self.prio(e)

    def erase(self, e):
        self.items.pop(e, None)

    def empty(self):
        return not self.items

    def top(self):
        return min(self.items, key=lambda x: (self.items[x], x))


class Graph:
    def __init__(self, k):
        self.k = k
        self.E = {}
        self.nid = 0
        self.out = {}
        self.inc = {}
        self.queues = []

    # ---- accessors
    def length(self, e): return len(self.E[e]['seq']) - self.k
    def cov(self, e): return self.E[e]['raw'] / self.length(e)
    def conj(self, e): return self.E[e]['conj']
    def st(self, e): return self.E[e]['s']
    def en(self, e): return self.E[e]['e']
    def outs(self, v): return sorted(self.out.get(v, ()))
    def ins(self, v): return sorted(self.inc.get(v, ()))
    def related(self, a, b): return a == b or a == rc(b)

    # ---- raw graph edits (no events)
    def _link(self, e):
        d = self.E[e]
        self.out.setdefault(d['s'], set()).add(e)
        self.inc.setdefault(d['e'], set()).add(e)

    def _unlink(self, e):
        d = self.E.pop(e)
        self.out[d['s']].discard(e)
        self.inc[d['e']].discard(e)

    def add_pair(self, vs, ve, seq, raw, fa=0, fb=0):
        a = self.nid
        if seq == rc(seq):
            self.nid += 1
            self.E[a] = dict(s=vs, e=ve, seq=seq, raw=raw, conj=a, fl=fa)
            self._link(a)
        else:
            b = a + 1
            self.nid += 2
            self.E[a] = dict(s=vs, e=ve, seq=seq, raw=raw, conj=b, fl=fa)
            self.E[b] = dict(s=rc(ve), e=rc(vs), seq=rc(seq), raw=raw, conj=a, fl=fb)
            self._link(a)
            self._link(b)
        return a

    # ---- events
    def fire_add(self, e):
        c = self.conj(e)
        for q in self.queues:
            if q.add_new:
                q.push(e)
                if c != e:
                    q.push(c)

    def fire_delete(self, e):
        c = self.conj(e)
        for q in self.queues:
            q.erase(e)
            q.erase(c)

    def unlink_pair(self, e):
        c = self.conj(e)
        self._unlink(e)
        if c != e:
            self._unlink(c)

    def delete_now(self, e):
        self.fire_delete(e)
        self.unlink_pair(e)

    # ---- compression (MergePath: new edge added, old announced deleted, new announced added, old removed)
    def can_compress(self, v):
        o, i = self.outs(v), self.ins(v)
        if len(o) != 1 or len(i) != 1 or o[0] == i[0]:
            return False
        if self.en(o[0]) == rc(v) and self.st(i[0]) == rc(v):
            return False
        return True

    def compress(self, v):
        if not self.can_compress(v):
            return
        e1, e2 = self.ins(v)[0], self.outs(v)[0]
        if self.conj(e1) == e1 or self.conj(e2) == e2 or self.conj(e1) == e2:
            return
        self.merge(e1, e2)

    def flank_cov(self, e):                 # FlankingCoverage::CoverageOfStart
        return self.E[e]['fl'] / min(self.length(e), FLANK_RANGE)

    def merge_flank(self, olds):            # FlankingCoverage::HandleMerge
        left, acc = FLANK_RANGE, 0
        for e in olds:
            if left >= self.length(e):
                acc += self.E[e]['fl']
                left -= self.length(e)
            else:
                if left != 0:
                    acc += sround(self.flank_cov(e) * left)
                break
        return acc

    def merge(self, e1, e2):
        k = self.k
        d1, d2 = self.E[e1], self.E[e2]
        fa = self.merge_flank([e1, e2])
        fb = self.merge_flank([self.conj(e2), self.conj(e1)])
        n = self.add_pair(d1['s'], d2['e'], d1['seq'] + d2['seq'][k:], d1['raw'] + d2['raw'], fa, fb)
        self.fire_delete(e1)
        self.fire_delete(e2)
        self.fire_add(n)
        self.unlink_pair(e1)
        self.unlink_pair(e2)

    def remove_isolated_or_compress(self, v):
        if not self.out.get(v) and not self.inc.get(v):
            return
        self.compress(v)

    def delete_edge(self, e):           # EdgeRemover::DeleteEdge
        s, t = self.st(e), self.en(e)
        self.delete_now(e)
        if not self.related(s, t):
            self.remove_isolated_or_compress(t)
        self.remove_isolated_or_compress(s)

    # ---- SelfConjugateDisruptor
    def split_sc(self, e, p):
        d = self.E[e]
        avg = self.cov(e)
        seq, k = d['seq'], self.k
        sv = seq[p:p + k]
        s1 = seq[:p + k]
        s2 = seq[p:len(seq) - p]
        l2 = len(s2) - k
        a = self.add_pair(d['s'], sv, s1, max(1, sround(avg * p)), sround(self.flank_cov(e) * min(p, FLANK_RANGE)),
                          sround(avg * min(p, FLANK_RANGE)))
        b = self.add_pair(sv, rc(sv), s2, max(1, sround(avg * l2)), sround(avg * min(l2, FLANK_RANGE)))
        self.fire_delete(e)
        self.fire_add(a)
        self.fire_add(b)
        self.unlink_pair(e)
        return b

    def split_edge(self, e, p):
        """ObservableGraph::SplitEdge of an ordinary edge at position p; returns (first, second)."""
        d = self.E[e]
        avg = self.cov(e)
        n = self.length(e)
        seq, k = d['seq'], self.k
        sv = seq[p:p + k]
        l2 = n - p
        fs, fe = d['fl'], self.E[self.conj(e)]['fl']
        a = self.add_pair(d['s'], sv, seq[:p + k], max(1, sround(avg * p)),
                          sround(fs / min(n, FLANK_RANGE) * min(p, FLANK_RANGE)), sround(avg * min(p, FLANK_RANGE)))
        b = self.add_pair(sv, d['e'], seq[p:], max(1, sround(avg * l2)),
                          sround(avg * min(l2, FLANK_RANGE)), sround(fe / min(n, FLANK_RANGE) * min(l2, FLANK_RANGE)))
        self.fire_delete(e)
        self.fire_add(a)
        self.fire_add(b)
        self.unlink_pair(e)
        return a, b

    def disconnect(self, e, trim, compress=True):
        """EdgeDisconnector::operator()."""
        if self.length(e) <= trim or (e == self.conj(e) and self.length(e) <= 2 * trim):
            s, t = self.st(e), self.en(e)
            if compress:
                self.delete_edge(e)
            else:
                self.delete_now(e)
                if not self.related(s, t):
                    self.remove_isolated_or_compress(t)
            return None
        first, second = self.split_edge(e, trim)
        if compress:
            self.delete_edge(first)
        else:
            self.delete_now(first)
        return second

    def disrupt_self_conjugate(self, max_repeat):
        q = Q(self, lambda e: 0.0, True, True)
        self.queues.append(q)
        for e in sorted(self.E):
            q.push(e)
        while not q.empty():
            e = q.top()
            q.erase(e)
            if e != self.conj(e):
                continue
            elen = self.length(e)
            cum, was, cur = elen, set(), e
            while len(self.ins(self.st(cur))) == 1:
                cur = self.ins(self.st(cur))[0]
                if cur in was:
                    break
                was.add(cur)
                cum += self.length(cur)
            induced = cum - elen // 2
            if induced > max_repeat or len(self.outs(self.en(e))) == 0:
                to_del = e
                if elen > 1:
                    to_del = self.split_sc(e, elen // 2)
                self.delete_edge(to_del)
        self.queues.remove(q)


# ------------------------------------------------------------------ construction
def early_tip_clip(cnt, k, bound):
    """EarlyTipClipperProcessor (early_simplification.hpp) on the extension index of the (k+1)-mers `cnt` (canonical keys).
    One mask per canonical k-mer; the traversal order (hash order in SPAdes) is fixed to sorted canonical k-mers, forward strand first."""
    comp = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
    outm, inm = {}, {}

    def add(x):
        outm.setdefault(x[:k], set()).add(x[k])
        inm.setdefault(x[1:], set()).add(x[0])
    for w in cnt:
        add(w)
        add(rc(w))
    verts = sorted(set(min(v, rc(v)) for v in list(outm) + list(inm)))

    def o(v): return outm.get(v, set())
    def i_(v): return inm.get(v, set())

    def isolate(v):
        for x in (v, rc(v)):
            outm[x] = set()
            inm[x] = set()

    def del_out(v, c):                       # one link = two views
        o(v).discard(c)
        i_(rc(v)).discard(comp[c])

    def find_forward(kh):
        tip = []
        while len(tip) < bound and len(i_(kh)) == 1 and len(o(kh)) == 1:
            tip.append(kh)
            kh = kh[1:] + next(iter(o(kh)))
        tip.append(kh)
        if len(i_(kh)) != 1 or len(o(kh)) != 0:
            tip = []
        return tip
    tipped = []
    for v in verts:
        for s in (v, rc(v)):
            if len(o(s)) >= 2:
                tips = []
                for c in 'ACGT':
                    tips.append(find_forward(s[1:] + c) if c in o(s) else [])
                mx = max([len(t) if t else 10 ** 18 for t, c in zip(tips, 'ACGT') if c in o(s)] + [0])
                removed = 0
                for t in tips:
                    if len(t) < mx:
                        for x in t:
                            isolate(x)
                        removed += len(t)
                if removed:
                    tipped.append(s)
    for s in tipped:
        for c in sorted(o(s)):
            nxt = s[1:] + c
            if s[0] not in i_(nxt):
                del_out(s, c)
    out = {}
    for w, c in cnt.items():
        if w[k] in o(w[:k]) and w[0] in i_(w[1:]):
            out[w] = c
    return out


def build_graph(k, counts, trusted, early=None):
    """counts: canonical (k+1)-mer -> read count; trusted: contigs whose (k+1)-mers are added with count 0."""
    cnt = dict(counts)
    for c in trusted:
        for i in range(len(c) - k):
            w = c[i:i + k + 1]
            cw = min(w, rc(w))
            cnt.setdefault(cw, 0)
    if early is not None:
        cnt = early_tip_clip(cnt, k, early)
    outs, ins = {}, {}
    for w in cnt:
        for x in (w, rc(w)):
            outs.setdefault(x[:k], set()).add(x[1:])
            ins.setdefault(x[1:], set()).add(x[:k])
    verts = set(outs) | set(ins)

    def is_node(v):
        return len(ins.get(v, ())) != 1 or len(outs.get(v, ())) != 1

    def c_of(w): return cnt[min(w, rc(w))]
    raw_edges = {}          # seq -> (vs, ve, raw)
    visited = set()
    for v in sorted(verts):
        if not is_node(v):
            continue
        for nxt in sorted(outs.get(v, ())):
            seq = v + nxt[-1]
            raw = c_of(v + nxt[-1])
            cl = [raw]
            visited.add((v, nxt))
            cur = nxt
            while not is_node(cur):
                (n2,) = tuple(outs[cur])
                visited.add((cur, n2))
                seq += n2[-1]
                raw += c_of(cur + n2[-1])
                cl.append(c_of(cur + n2[-1]))
                cur = n2
            raw_edges[seq] = (v, cur, raw, cl)
    skipped_cycle = False
    for v in sorted(verts):
        for nxt in sorted(outs.get(v, ())):
            if (v, nxt) in visited:
                continue
            # isolated cycle through (v, nxt)
            cyc = [v]
            cur = v
            nx = nxt
            arcs = []
            while True:
                arcs.append((cur, nx))
                cur = nx
                if cur == v:
                    break
                cyc.append(cur)
                (nx,) = tuple(outs[cur])
            others = set(rc(x) for x in cyc)
            if others & set(cyc):
                skipped_cycle = True
                for a in arcs:
                    visited.add(a)
                continue
            start = min(min(cyc), min(others))
            if start in cyc:
                first, ring = start, cyc
            else:
                first, ring = rc(start), cyc
                # start of this cycle is rc of the chosen vertex in the other cycle
            # rotate ring to begin at `first`
            idx = ring.index(first)
            rot = ring[idx:] + ring[:idx]
            seq = rot[0]
            raw = 0
            cl = []
            for i in range(len(rot)):
                nxk = rot[(i + 1) % len(rot)]
                seq += nxk[-1]
                raw += c_of(rot[i] + nxk[-1])
                cl.append(c_of(rot[i] + nxk[-1]))
            raw_edges[seq] = (first, first, raw, cl)
            raw_edges[rc(seq)] = (rc(first), rc(first), raw, cl[::-1])
            for a in arcs:
                visited.add(a)
            for i in range(len(rot)):
                visited.add((rot[i], rot[(i + 1) % len(rot)]))
            # the reverse-complement cycle: mark visited
            rrot = [rc(x) for x in rot]
            for i in range(len(rrot)):
                visited.add((rrot[(i + 1) % len(rrot)], rrot[i]))
    g = Graph(k)
    done = set()
    for seq in sorted(raw_edges):
        if seq in done:
            continue
        vs, ve, raw, _cl = raw_edges[seq]
        r = rc(seq)
        done.add(seq)
        done.add(r)
        a = min(seq, r)
        vs2, ve2, raw2, cl2 = raw_edges[a]
        cl3 = raw_edges[rc(a)][3]
        g.add_pair(vs2, ve2, a, raw2, sum(cl2[:FLANK_RANGE]), sum(cl3[:FLANK_RANGE]))
    return g, skipped_cycle


# ------------------------------------------------------------------ persistent algorithms
STATS = {}


def has_alt(g, e):
    return len(g.outs(g.st(e))) > 1 and len(g.ins(g.en(e))) > 1


def is_tip_vertex(g, v):
    return len(g.ins(v)) + len(g.outs(v)) == 1


def is_isolated(g, e):
    return is_tip_vertex(g, g.st(e)) and is_tip_vertex(g, g.en(e))


def tip_condition(g, e):
    s, t = g.st(e), g.en(e)
    return (is_tip_vertex(g, t) or is_tip_vertex(g, s)) and len(g.outs(s)) + len(g.ins(t)) > 2


def rel_cov_tip(g, e, rel):
    s, t = g.st(e), g.en(e)
    best = 0.0
    for x in g.outs(s) + g.ins(t):
        if x != e and g.st(x) != g.en(x):
            best = max(best, g.cov(x))
    return le(g.cov(e), rel * (best + 1))


class PAlgo:
    def __init__(self, g):
        self.g = g
        self.q = Q(g, self.key, True, True, self.add_cond)
        self.attached = False

    def interesting(self, e): raise NotImplementedError
    def add_cond(self, e): return True
    def prepare(self, progress): pass
    def proceed(self, e): return True
    def process(self, e): raise NotImplementedError
    def key(self, e): return e

    def begin(self, primary):
        g = self.g
        if not self.attached:
            self.attached = True
            g.queues.append(self.q)
            primary = True
        if primary:
            self.q.items.clear()
            for e in sorted(g.E):
                if e <= g.conj(e) and self.interesting(e):
                    self.q.push(e)

    def run(self, primary=False, progress=1.0):
        self.begin(primary)
        self.prepare(progress)
        trig = 0
        while not self.q.empty():
            e = self.q.top()
            if not self.proceed(e):
                break
            self.q.erase(e)
            if self.process(e):
                trig += 1
        STATS[type(self).__name__] = STATS.get(type(self).__name__, 0) + trig
        return trig

    def detach(self):
        self.attached = False
        if self.q in self.g.queues:
            self.g.queues.remove(self.q)


class TipClipper(PAlgo):
    def __init__(self, g, conj_list):
        super().__init__(g)
        self.conds = conj_list      # list of (maxLen, maxCov, relCov or None)

    def cond(self, e):
        g = self.g
        if not tip_condition(g, e):
            return False
        for (ml, mc, rel) in self.conds:
            if g.length(e) <= ml and le(g.cov(e), mc) and (rel is None or rel_cov_tip(g, e, rel)):
                return True
        return False

    def interesting(self, e): return self.cond(e)
    def key(self, e): return self.g.length(e)

    def process(self, e):
        if self.cond(e):
            self.g.delete_edge(e)
            return True
        return False


class ECRemover(PAlgo):
    """LowCoverageEdgeRemovingAlgorithm: length bound + coverage bound (iterative if `iterative`), alternatives required."""

    def __init__(self, g, max_len, bound, iterative):
        super().__init__(g)
        self.max_len, self.bound, self.iterative = max_len, bound, iterative
        self.cur = bound

    def prepare(self, progress):
        self.cur = self.bound * progress if self.iterative else self.bound

    def cond(self, e, b):
        g = self.g
        return has_alt(g, e) and g.length(e) <= self.max_len and le(g.cov(e), b)

    def interesting(self, e): return self.cond(e, self.bound)
    def key(self, e): return self.g.cov(e)
    def proceed(self, e): return le(self.g.cov(e), self.cur)

    def process(self, e):
        if self.cond(e, self.cur):
            self.g.delete_edge(e)
            return True
        return False


class BulgeRemover(PAlgo):
    def __init__(self, g, cfg, k):
        super().__init__(g)
        self.max_len = max_bulge_length(k, cfg['br_len_coeff'], cfg['br_add'])
        self.max_cov = cfg['br_max_cov']
        self.rel = cfg['br_rel']
        self.max_delta = cfg['br_delta']
        self.rel_delta = cfg['br_rel_delta']
        self.max_edges = cfg['br_max_edges']
        self.dij_limit = cfg['br_dij']
        self.min_identity = cfg.get('br_min_identity', 0.0)

    def necessary(self, e):
        g = self.g
        return has_alt(g, e) and g.length(e) <= self.max_len and le(g.cov(e), self.max_cov)

    def interesting(self, e): return self.necessary(e)
    def key(self, e): return self.g.cov(e)

    # ---- PathProcessor
    def bounded_dijkstra(self, start, bound):
        import heapq
        g = self.g
        dist = {start: 0}
        settled = set()
        heap = [(0, start)]
        counted = {}
        while heap:
            d, v = heapq.heappop(heap)
            if v in settled:
                continue
            if len(settled) >= self.dij_limit:
                break
            settled.add(v)
            counted[v] = d
            for e in g.outs(v):
                nd = d + g.length(e)
                if nd > bound:
                    continue
                w = g.en(e)
                if w not in dist or nd < dist[w]:
                    dist[w] = nd
                    heapq.heappush(heap, (nd, w))
        return counted

    def find_best_path(self, e):
        g = self.g
        start, end = g.st(e), g.en(e)
        ln = g.length(e)
        delta = max(self.max_delta, math.floor(self.rel_delta * ln + EPS))
        max_len = ln + delta
        min_len = ln - delta if ln > delta else 0
        dist = self.bounded_dijkstra(start, max_len)
        best = {'cov': -1.0, 'path': []}
        state = {'calls': 0, 'cur_len': 0, 'depth': 0, 'usage': {end: 1}, 'rev': []}
        MAXC, USAGE_T, MAXU = 3000, 500, 5

        def simple(path):
            if e == g.conj(e):
                return False
            for x in path:
                if x == e or e == g.conj(x):
                    return False
            for i, x in enumerate(path):
                if x == g.conj(x):
                    return False
                for y in path[i + 1:]:
                    if x == y or x == g.conj(y):
                        return False
            return True

        def handle(rev):
            path = list(reversed(rev))
            tot = sum(g.length(x) for x in path)
            pc = sum(g.E[x]['raw'] for x in path) / tot
            if e in path:
                return
            if pc > best['cov'] and simple(path):
                best['cov'] = pc
                best['path'] = path

        def go(v):
            state['calls'] += 1
            if state['calls'] >= MAXC:
                return True
            if v == start and state['cur_len'] >= min_len:
                handle(list(state['rev']))
            inc = [x for x in g.ins(v) if g.st(x) in dist]
            inc.sort(key=lambda x: (dist[g.st(x)], -g.cov(x), x))
            for x in inc:
                sv = g.st(x)
                if dist[sv] + g.length(x) + state['cur_len'] > max_len:
                    continue
                if state['depth'] >= self.max_edges:
                    continue
                if state['calls'] >= USAGE_T and state['usage'].get(sv, 0) >= MAXU:
                    continue
                state['cur_len'] += g.length(x)
                state['depth'] += 1
                state['rev'].append(x)
                state['usage'][sv] = state['usage'].get(sv, 0) + 1
                lim = go(sv)
                state['usage'][sv] -= 1
                state['rev'].pop()
                state['depth'] -= 1
                state['cur_len'] -= g.length(x)
                if lim:
                    return True
            return False

        if end in dist and dist[end] <= max_len:
            go(end)
        return best['cov'], best['path']

    def analyze(self, e):
        g = self.g
        if g.length(e) > self.max_len or gr(g.cov(e), self.max_cov):
            return []
        pc, path = self.find_best_path(e)
        if gr(pc, 0.0) and ge(pc * self.rel, g.cov(e)) and self.identity_ok(e, path):
            return path
        return []

    def identity_ok(self, e, path):
        if abs(self.min_identity) <= EPS:
            return True
        g = self.g
        seq2 = g.E[path[0]]['seq'] + ''.join(g.E[x]['seq'][g.k:] for x in path[1:])
        ident = max(0.0, 1 - rel_alignment(g.E[e]['seq'], seq2))
        return ge(ident, self.min_identity)

    def glue(self, e, path):
        g = self.g
        start, end = g.st(e), g.en(e)
        up = sum(g.length(x) for x in path)
        low = g.length(e)

        def pos(p):
            if low == 1:
                return 1
            return (2 * p * low + up) // (2 * up)
        prefix = 0
        prev = 0
        rem_raw, rem_len = g.E[e]['raw'], low
        rem_fs, rem_fe = g.E[e]['fl'], g.E[g.conj(e)]['fl']
        pending_glue = []
        for x in path:
            prefix += g.length(x)
            p = pos(prefix)
            if p > prev:
                part = p - prev
                if part != rem_len:
                    avg = rem_raw / rem_len
                    r1 = max(1, sround(avg * part))
                    r2 = max(1, sround(avg * (rem_len - part)))
                    nn = rem_len
                    fs1 = sround(rem_fs / min(nn, FLANK_RANGE) * min(part, FLANK_RANGE))
                    fe1 = sround(avg * min(part, FLANK_RANGE))
                    fs2 = sround(avg * min(nn - part, FLANK_RANGE))
                    fe2 = sround(rem_fe / min(nn, FLANK_RANGE) * min(nn - part, FLANK_RANGE))
                    pending_glue.append((x, r1, fs1, fe1))
                    rem_raw, rem_len, rem_fs, rem_fe = r2, rem_len - part, fs2, fe2
                else:
                    pending_glue.append((x, rem_raw, rem_fs, rem_fe))
                    rem_raw, rem_len = 0, 0
            prev = p
        assert prev == low
        g.delete_now(e)
        for x, r, fs, fe in pending_glue:   # GlueEdges: new edge added, old announced deleted, new announced added, old removed
            d = g.E[x]
            n = g.add_pair(d['s'], d['e'], d['seq'], d['raw'] + r, d['fl'] + fs, g.E[g.conj(x)]['fl'] + fe)
            g.fire_delete(x)
            g.fire_add(n)
            g.unlink_pair(x)
        if not g.related(start, end):
            g.compress(start)
        g.compress(end)

    def process(self, e):
        g = self.g
        if not has_alt(g, e):
            return False
        path = self.analyze(e)
        if path:
            self.glue(e, path)
            return True
        return False


class ParallelBulgeRemover(BulgeRemover):
    def __init__(self, g, cfg, k, opt):
        super().__init__(g, cfg, k)
        self.opt = opt

    def add_cond(self, e): return self.necessary(e)

    def fill_buffer(self, buf):
        o = self.opt
        max_cov = -1e300
        while not self.q.empty() and len(buf) < o['bufSize']:
            e = self.q.top()
            c = self.g.cov(e)
            if not buf:
                max_cov = c + max(o['bufCovDiff'], o['bufCovRelDiff'] * c)
            if gr(c, max_cov):
                break
            buf.append(e)
            self.q.erase(e)
        return not self.q.empty()      # False = exhausted

    def basic_process(self, sq):
        trig = 0
        while not sq.empty():
            e = sq.top()
            sq.erase(e)
            alt = self.analyze(e)
            if alt:
                self.glue(e, alt)
                trig += 1
        return trig

    def run(self, primary=False, progress=1.0):
        g, o = self.g, self.opt
        self.begin(primary)
        total = 0
        proceed = True
        while proceed:
            buf = []
            proceed = self.fill_buffer(buf)
            if len(buf) < o['smallBuf']:
                sq = Q(g, g.cov, False, False)
                g.queues.append(sq)
                for e in buf:
                    sq.push(e)
                inner = self.basic_process(sq)
                g.queues.remove(sq)
            else:
                infos = []
                for i, e in enumerate(buf):
                    alt = self.analyze(e)
                    if alt:
                        infos.append((i, e, alt))
                infos.sort(key=lambda t: t[0])
                inter = Q(g, g.cov, False, False)
                g.queues.append(inter)
                involved = set()
                indep = []
                for (i, e, alt) in infos:
                    if e in involved or any(x in involved for x in alt):
                        inter.push(e)
                    else:
                        for x in [e] + alt:
                            involved.add(x)
                            involved.add(g.conj(x))
                        indep.append((e, alt))
                inner = 0
                for (e, alt) in indep:
                    inner += 1
                    if e in g.E and all(x in g.E for x in alt):
                        self.glue(e, alt)
                inner += self.basic_process(inter)
                g.queues.remove(inter)
            proceed = proceed or inner > 0
            total += inner
        STATS['ParallelBulgeRemover'] = STATS.get('ParallelBulgeRemover', 0) + total
        return total


class RelativeEC(PAlgo):
    """RelativeECRemoverInstance: ParallelEdgeRemovingAlgorithm(And(RelativeCoverageECCondition, And(alternatives, length <= max)))."""

    def __init__(self, g, max_len, ratio):
        super().__init__(g)
        self.max_len, self.ratio = max_len, ratio

    def locality(self, e):
        g = self.g
        s, t = g.st(e), g.en(e)
        tot = float(len(g.outs(s)) + len(g.ins(t)) - 2)
        sm = 0.0
        for x in g.outs(s) + g.ins(t):
            if x != e and g.st(x) != g.en(x):
                sm += g.cov(x)
        return sm / tot if tot else float('nan')

    def cond(self, e):
        g = self.g
        return le(g.cov(e), self.ratio * (self.locality(e) + 1)) and has_alt(g, e) and g.length(e) <= self.max_len

    def interesting(self, e): return self.cond(e)

    def process(self, e):
        if self.cond(e):
            self.g.delete_edge(e)
            return True
        return False


def ls(a, b):
    return gr(b, a)


def multiplicity_count(g, e, start, uniq_len, max_depth=8):
    """MultiplicityCounter::count(e, start); None = size_t(-1)."""
    res = [0, 0]                                 # first = incoming long edges, second = outgoing long edges
    was = set()

    def search(a, depth):
        if depth > max_depth:
            return False
        if a in was:
            return True
        was.add(a)
        if not g.outs(a) or not g.ins(a):
            return False
        for x in g.outs(a):
            if x == e:
                if a != start:
                    return False
            elif g.length(x) >= uniq_len:
                res[1] += 1
            elif not search(g.en(x), depth + 1):
                return False
        for x in g.ins(a):
            if x == e:
                if a != start:
                    return False
            elif g.length(x) >= uniq_len:
                res[0] += 1
            elif not search(g.st(x), depth + 1):
                return False
        return True
    if not search(start, 0):
        return None
    if g.st(e) == start:
        return None if res[0] < res[1] else res[0] - res[1]
    return None if res[0] > res[1] else res[1] - res[0]


def hidden_ec_suspicious(g, v, uniq_len):
    if len(g.ins(v)) != 1 or len(g.outs(v)) != 2:
        return False
    e = g.ins(v)[0]
    o = g.outs(g.en(e))
    c = multiplicity_count(g, e, g.st(e), uniq_len)
    return (g.conj(o[0]) == o[1] and c is not None and c <= 1) or g.length(e) >= uniq_len


def hidden_ec_pass(g, ec_bound, opt):
    """HiddenECRemover::Run (not tracking): suspicious vertices in vertex order (here: ordinal vertex string), re-checked when processed."""
    unrel = opt['hecUnreliability'] * ec_bound
    STATS['HiddenEC'] = STATS.get('HiddenEC', 0)
    trim = g.k + 1
    cand = sorted(v for v in set(list(g.out) + list(g.inc)) if hidden_ec_suspicious(g, v, opt['hecUniqueness']))
    trig = 0
    for v in cand:
        if not hidden_ec_suspicious(g, v, opt['hecUniqueness']):
            continue
        edges = g.outs(v)
        if gr(g.flank_cov(edges[0]), g.flank_cov(edges[-1])):
            edges = edges[::-1]
        c1, c2 = g.flank_cov(edges[0]), g.flank_cov(edges[-1])
        if ls(c2, unrel):
            while g.outs(v):
                g.disconnect(g.outs(v)[0], trim, False)
            trig += 1
            STATS['HiddenEC'] = STATS.get('HiddenEC', 0) + 1
        elif ls(c1 * opt['hecRelative'], c2) and ls(c1, ec_bound):
            g.disconnect(edges[0], trim, True)
            trig += 1
            STATS['HiddenEC'] = STATS.get('HiddenEC', 0) + 1
    return trig


class OneShot(PAlgo):
    """ParallelEdgeRemovingAlgorithm: remove while the predicate holds (priority = id unless `keyf`)."""

    def __init__(self, g, pred, keyf=None):
        super().__init__(g)
        self.pred = pred
        self.keyf = keyf

    def interesting(self, e): return self.pred(e)
    def key(self, e): return self.keyf(e) if self.keyf else e

    def process(self, e):
        if self.pred(e):
            self.g.delete_edge(e)
            return True
        return False


def looped(fn, min_it, max_it, all_primary, first_primary):
    changed = True
    i = 0
    while i < max_it and (changed or i < min_it):
        changed = fn(all_primary or (first_primary and i == 0), 1.0) > 0
        i += 1


def simplify(g, k, rl, main_iter, ec_bound, mean_cov, trusted, cfg0, opt):
    cfg = cfg0
    track = []

    def T(a):
        track.append(a)
        return a

    def detach_all():
        for a in track:
            a.detach()
        track.clear()
    initial = cfg['init_clean'] and not (cfg['init_early_only'] and main_iter) and (cfg['init_activation'] < 0 or mean_cov >= cfg['init_activation'])
    if cfg['init_clean']:
        T(OneShot(g, lambda e: g.conj(e) == e and g.length(e) <= k + 100 and le(g.cov(e), 1.0))).run(True)
        if initial:
            T(TipClipper(g, [(max_tip_length(rl, k, 3.5), ec_bound, None)])).run(True)
            T(ECRemover(g, k + 10, 2.0, False)).run(True)
            if cfg['init_ier']:
                ml = max(rl, 0)
                T(OneShot(g, lambda e: is_isolated(g, e) and (g.length(e) <= ml or (g.length(e) <= 0 and le(g.cov(e), 0))))).run(True)
    detach_all()

    def mk_br():
        cfg = dict(cfg0, br_min_identity=opt.get('minIdentity', 0.0))
        return ParallelBulgeRemover(g, cfg, k, opt) if opt['parallel'] else BulgeRemover(g, cfg, k)
    tcs = [(max_tip_length(rl, k, 3.5), 1000000, 2.0), (max_tip_length(rl, k, 10.0), ec_bound, None)]
    tc, br = T(TipClipper(g, tcs)), T(mk_br())
    ec = T(ECRemover(g, 2 * max_tip_length(rl, k, 5.0) - 1, ec_bound, True))

    def composite(primary, progress):
        return tc.run(primary, progress) + br.run(primary, progress) + ec.run(primary, progress)
    for i in range(10):
        composite(i == 0, (i + 1) / 10.0)
    looped(composite, 1, 10, False, True)
    for v in sorted(set(list(g.out) + list(g.inc))):
        g.compress(v)
    detach_all()
    # PostSimplification
    rce = [T(RelativeEC(g, opt['rcecMaxLength'], opt['rcecRatio']))] if opt['rcec'] else []
    tc2, br2 = T(TipClipper(g, tcs)), T(mk_br())
    plain = dict(DEFAULT_CFG, br_min_identity=opt.get('minIdentity', 0.0))      # final_br / subspecies_br: own config blocks (defaults even under --careful)

    def mk_plain_br():
        return ParallelBulgeRemover(g, plain, k, opt) if opt['parallel'] else BulgeRemover(g, plain, k)
    extra = []
    if opt.get('finalBr'):
        extra.append(T(mk_plain_br()))
    if opt.get('subspeciesBr'):
        extra.append(T(mk_plain_br()))
    if opt.get('lcer') and rl > k:
        thr = opt['lcerThreshold'] * (rl - k) / rl
        extra.append(T(OneShot(g, lambda e: le(g.cov(e), thr), g.cov)))

    def post(primary, progress):
        return (sum(a.run(primary, progress) for a in rce) + tc2.run(primary, progress) + br2.run(primary, progress)
                + sum(a.run(primary, progress) for a in extra))
    looped(post, 1, 1, True, True)
    looped(post, 1, 9, False, True)
    detach_all()
    if opt.get('hec'):
        looped(lambda primary, progress: hidden_ec_pass(g, ec_bound, opt), 1, 10 ** 9, False, True)
    if opt['disruptSc']:
        g.disrupt_self_conjugate(opt['maxRepeat'])
    ml = max(rl, 150)
    T(OneShot(g, lambda e: is_isolated(g, e) and (g.length(e) <= ml or (g.length(e) <= 0 and le(g.cov(e), 2.0))))).run()
    if gr(trusted, 0.0):
        T(OneShot(g, lambda e: le(g.cov(e), trusted), g.cov)).run()
    detach_all()


DEFAULT_CFG = dict(br_len_coeff=3.0, br_add=100, br_max_cov=1000.0, br_rel=1.1, br_delta=3,
                   br_rel_delta=0.1, br_max_edges=1000, br_dij=3000,
                   init_clean=True, init_early_only=False, init_activation=10.0, init_ier=True)
CAREFUL_CFG = dict(DEFAULT_CFG, br_rel=0.5, init_early_only=True, init_activation=-1.0, init_ier=False)
DEFAULT_OPT = dict(parallel=True, bufSize=10000, bufCovDiff=2.0, bufCovRelDiff=0.2, smallBuf=1000, disruptSc=True, maxRepeat=8000,
                   useCovThr=False, covThr=10.0, rcec=False, rcecMaxLength=30, rcecRatio=0.5, earlyTc=False, earlyTcBound=None, minIdentity=0.0,
                   hec=False, hecUniqueness=1500, hecUnreliability=4.0, hecRelative=5.0,
                   finalBr=False, subspeciesBr=False, lcer=False, lcerThreshold=0.0)


def count_kp1(reads, k):
    cnt = {}
    for r in reads:
        for i in range(len(r) - k):
            w = r[i:i + k + 1]
            c = min(w, rc(w))
            cnt[c] = cnt.get(c, 0) + 1
    return cnt


def hist_of(cnt):
    h = []
    for c in cnt.values():
        while len(h) < c:
            h.append(0)
        h[c - 1] += 2
    return h


def model_bounds(fit_fn, cnt, opt, k, rl, arl):
    """GenomicInfoFiller: (ec_bound, estimated_mean, trusted_bound); fit_fn = spades_covmodel_oracle.fit (None = not fitted)."""
    r = fit_fn(hist_of(cnt))
    if r is None or r == 'failure':
        return 0.0, 0.0, 0.0
    trusted = 0.0
    if opt['useCovThr']:
        a = arl if gr(arl, k) else rl
        coef = (a - k) / a
        trusted = float(r['low']) if (r['converged'] and opt['covThr'] == 0.0) else opt['covThr'] * coef
    return r['ecBound'], r['estimatedMean'], trusted


def spades(reads, ks, ec_bound=None, mean_cov=None, careful=False, opt=None, fit_fn=None):
    cfg = CAREFUL_CFG if careful else DEFAULT_CFG
    opt = opt or DEFAULT_OPT
    rl = max((len(r) for r in reads), default=0)
    arl = sum(len(r) for r in reads) / len(reads) if reads else 0.0
    contigs = []
    skipped = False
    for idx, k in enumerate(ks):
        counts = count_kp1(reads, k)
        eb, mc, tr = (ec_bound or 0.0), (mean_cov or 0.0), 0.0
        if ec_bound is None or mean_cov is None or opt['useCovThr']:
            m_eb, m_mc, tr = model_bounds(fit_fn, counts, opt, k, rl, arl)
            if ec_bound is None:
                eb = m_eb
            if mean_cov is None:
                mc = m_mc
        early = None
        if opt.get('earlyTc'):
            early = opt['earlyTcBound'] if opt.get('earlyTcBound') is not None else rl - k
        g, sk = build_graph(k, counts, contigs, early)
        skipped |= sk
        simplify(g, k, rl, idx == len(ks) - 1, eb, mc, tr, cfg, opt)
        contigs = sorted(g.E[e]['seq'] for e in g.E if e <= g.conj(e))
    return sorted(min(c, rc(c)) for c in contigs), skipped


# ------------------------------------------------------------------ cases
def n50(cs):
    ls = sorted((len(c) for c in cs), reverse=True)
    tot = sum(ls)
    acc = 0
    for l in ls:
        acc += l
        if acc * 2 >= tot:
            return l
    return 0


def palin(rng, h):
    half = ''.join(rng.choice('ACGT') for _ in range(h))
    return half + rc(half)


def sim_case(rng, big=False, extras=False, hec=False):
    glen = rng.randint(6000, 9000) if big else rng.randint(220, 420)
    genome = ''.join(rng.choice('ACGT') for _ in range(glen))
    if rng.random() < 0.6:                         # repeat
        rl = rng.randint(14, 30)
        a = rng.randint(0, glen // 2 - rl)
        b = rng.randint(glen // 2, glen - rl)
        genome = genome[:b] + genome[a:a + rl] + genome[b + rl:]
    if (not big) and rng.random() < (0.75 if extras else 0.35):          # reverse-complement palindrome (self-conjugate edges)
        pal = palin(rng, rng.randint(9, 34))
        at = rng.randint(0, len(genome) - 1)
        genome = genome[:at] + pal + genome[at:]
        glen = len(genome)
    if hec and rng.random() < 0.8:                  # inverted repeat v T rc(v): vertex v with two conjugate out edges
        v = ''.join(rng.choice('ACGT') for _ in range(rng.randint(18, 45)))
        t = ''.join(rng.choice('ACGT') for _ in range(rng.randint(0, 70)))
        a = ''.join(rng.choice('ACGT') for _ in range(rng.randint(30, 90)))
        b = ''.join(rng.choice('ACGT') for _ in range(rng.randint(30, 90)))
        genome = a + v + t + rc(v) + b
        glen = len(genome)
    rlen = rng.choice([40, 50, 60])
    cov = 25 if big else rng.choice([12, 16, 22, 30])
    err = 0.02 if big else rng.choice([0.0, 0.004, 0.01, 0.02])
    uneven = (not big) and rng.random() < 0.4
    nreads = max(8, int(cov * glen / rlen))
    reads = []
    segw = [rng.uniform(0.3, 1.0) if uneven else 1.0 for _ in range(4)]
    for _ in range(nreads):
        while True:
            p = rng.randint(0, glen - rlen)
            if rng.random() < segw[min(3, p * 4 // glen)]:
                break
        r = genome[p:p + rlen]
        if rng.random() < 0.5:
            r = rc(r)
        if err:
            r = ''.join(rng.choice('ACGT'.replace(ch, '')) if rng.random() < err else ch for ch in r)
        reads.append(r)
    kopt = [[21]] if big else [[15], [21], [11, 17], [15, 23], [11, 17, 25], [15, 21, 31], [19, 29]]
    ks = rng.choice(kopt)
    ks = [k for k in ks if k < rlen] or [11]
    if big:
        ecb, mean = 0.0, 0.0
    else:
        ecb = rng.choice([None, None, 0.0, 2.0, 3.0, 5.0])
        mean = rng.choice([None, 0.0, 0.0, float(cov)])
    careful = rng.random() < 0.1
    opt = dict(DEFAULT_OPT)
    if hec:
        ecb = rng.choice([2.0, 3.0, 5.0, 8.0, 12.0])
        mean = rng.choice([0.0, float(cov)])
        opt['hec'] = True
        opt['hecUniqueness'] = rng.choice([1500, 1500, 30, 80])
        opt['hecUnreliability'] = rng.choice([4.0, 4.0, 8.0, 1.0])
        opt['hecRelative'] = rng.choice([5.0, 1.5, 20.0])
        opt['disruptSc'] = rng.random() < 0.8
        opt['maxRepeat'] = rng.choice([8, 8000])
        opt['parallel'] = rng.random() < 0.6
        opt['smallBuf'] = rng.choice([2, 1000])
        return genome, reads, ks, ecb, mean, careful, opt
    if extras:
        ecb = rng.choice([0.0, 2.0, 3.0, 5.0])
        mean = rng.choice([0.0, float(cov)])
        opt['disruptSc'] = rng.random() < 0.8
        opt['maxRepeat'] = rng.choice([0, 8, 20, 8000])
        opt['rcec'] = rng.random() < 0.5
        opt['rcecMaxLength'] = rng.choice([30, 100, 500])
        opt['rcecRatio'] = rng.choice([0.5, 1.0, 2.0, 4.0])
        opt['earlyTc'] = rng.random() < 0.6
        opt['earlyTcBound'] = rng.choice([None, None, 3, 8, 20])
        opt['minIdentity'] = rng.choice([0.0, 0.0, 0.9, 0.99, 0.999])
        opt['finalBr'] = rng.random() < 0.4
        opt['subspeciesBr'] = rng.random() < 0.3
        opt['lcer'] = rng.random() < 0.4
        opt['lcerThreshold'] = rng.choice([0.5, 2.0, 8.0, 20.0, 50.0])
        opt['parallel'] = rng.random() < 0.7
        opt['smallBuf'] = rng.choice([1, 3, 1000])
        return genome, reads, ks, ecb, mean, careful, opt
    if not big and rng.random() < 0.55:
        opt['parallel'] = rng.random() < 0.8
        opt['smallBuf'] = rng.choice([1, 2, 3, 5, 1000])
        opt['bufSize'] = rng.choice([1, 2, 3, 5, 10, 50, 10000])
        opt['bufCovDiff'] = rng.choice([0.0, 0.5, 2.0])
        opt['bufCovRelDiff'] = rng.choice([0.0, 0.2])
        opt['disruptSc'] = rng.random() < 0.85
        opt['maxRepeat'] = rng.choice([0, 12, 8000, 8000])
        if rng.random() < 0.2:
            opt['useCovThr'] = True
            opt['covThr'] = rng.choice([0.0, 2.0, 5.0])
    return genome, reads, ks, ecb, mean, careful, opt


FIRED = {}


def gen(seed, n, out, nbig=0, extras=False, hec=False):
    import spades_covmodel_oracle as cm
    rng = random.Random(seed)
    rows = []
    total = n + nbig
    while len(rows) < total:
        big = len(rows) >= n
        genome, reads, ks, ecb, mean, careful, opt = sim_case(rng, big, extras, hec)
        if big:
            opt = dict(DEFAULT_OPT)
        STATS.clear()
        exp, sk = spades(reads, ks, ecb, mean, careful, opt, cm.fit)
        if sk:
            continue
        for kk, vv in STATS.items():
            FIRED[kk] = FIRED.get(kk, 0) + (1 if vv else 0)
        single, _ = spades(reads, [ks[0]], ecb, mean, careful, opt, cm.fit)
        sub = all(c in genome or rc(c) in genome for c in exp)
        rows.append(dict(id=len(rows), genome=genome if not big else '', reads=reads, ks=ks, ecBound=ecb, meanCoverage=mean, careful=careful,
                         options=opt, expected=exp, substrings=sub, n50=n50(exp), n50Single=n50(single)))
    with open(out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r) + '\n')
    print('cases where each algorithm triggered:', FIRED)
    print('rows', len(rows), 'substring-ok', sum(r['substrings'] for r in rows),
          'n50>=single', sum(r['n50'] >= r['n50Single'] for r in rows))


if __name__ == '__main__':
    if sys.argv[1] == 'gen':
        gen(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], int(sys.argv[5]) if len(sys.argv) > 5 else 0, len(sys.argv) > 6, len(sys.argv) > 7)
