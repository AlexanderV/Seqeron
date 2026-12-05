"""Oracle for ASSEMBLY-DBG-001 R4-WP9c (A21-32): SPAdes k-iteration + graph simplification (AssembleDeBruijnSpades).

Independent transcription (edge-object graph over k-mer-string vertices, dictionary adjacency; the C# uses integer vertex
ids and arrays) of the SPAdes source read as text (ablab/spades tag v3.15.5, `assembler/src/...`; the current `main`
`src/...` copies of the same files were diffed and carry the same defaults):
  configs/debruijn/simplification.info          tc / br / ec / init_clean / ier defaults
  common/stages/simplification.cpp              GraphSimplifier::{InitialCleaning, SimplifyGraph, PostSimplification}
  common/stages/simplification_pipeline/graph_simplification.hpp   ConditionParser, TipClipperInstance, ECRemoverInstance,
                                                BRInstance, ParseBRConfig, IsolatedEdgeRemoverInstance
  common/stages/simplification_pipeline/simplification_settings.hpp LengthThresholdFinder
  common/modules/simplification/{tip_clipper,bulge_remover}.hpp     TipCondition, RelativeCoverageTipCondition,
                                                AlternativesAnalyzer, BulgeGluer, BulgeRemover
  common/assembly_graph/paths/path_processor.hpp                    PathProcessor (bounded Dijkstra + reverse DFS)
  common/assembly_graph/graph_support/{parallel_processing,graph_processing_algorithm,edge_removal,basic_edge_conditions}.hpp
                                                PersistentProcessingAlgorithm, LoopedRun, IterativeThresholdsRun, EdgeRemover
  common/assembly_graph/core/{observable_graph,coverage,graph_core}.hpp   MergePath, GlueEdges, CanCompressVertex, CoverageIndex
  common/sequence/sequence_tools.hpp                                EnsureEndsPositionAligner
  common/stages/construction.cpp                                    trusted contigs / additional contigs stream (not counted in coverage)
  spades_pipeline/stages/spades_iteration_stage.py                  K iteration: previous K `simplified_contigs` -> `additional_contigs`
Implementation-defined orders of the reference (std::sort tie order, SmartSet insertion order, hash order) are fixed to
(key, edge id); the edge ids of the initial graph are assigned by sorted sequence.

`python3 spades_oracle.py gen <seed> <n> <out.jsonl>` writes one row per case.
"""
import json
import math
import random
import sys

COMP = str.maketrans('ACGT', 'TGCA')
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


class Graph:
    def __init__(self, k):
        self.k = k
        self.E = {}
        self.nid = 0
        self.out = {}
        self.inc = {}
        self.algos = []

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

    def add_pair(self, vs, ve, seq, raw):
        a = self.nid
        if seq == rc(seq):
            self.nid += 1
            self.E[a] = dict(s=vs, e=ve, seq=seq, raw=raw, conj=a)
            self._link(a)
        else:
            b = a + 1
            self.nid += 2
            self.E[a] = dict(s=vs, e=ve, seq=seq, raw=raw, conj=b)
            self.E[b] = dict(s=rc(ve), e=rc(vs), seq=rc(seq), raw=raw, conj=a)
            self._link(a)
            self._link(b)
        return a

    # ---- events
    def fire_add(self, e):
        for al in self.algos:
            if e <= self.conj(e):
                al.pending.add(e)

    def fire_delete(self, e, c):
        for al in self.algos:
            al.pending.discard(e)
            al.pending.discard(c)

    def hidden_delete(self, e):
        c = self.conj(e)
        self.fire_delete(e, c)
        self._unlink(e)
        if c != e:
            self._unlink(c)

    # ---- compression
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

    def merge(self, e1, e2):
        k = self.k
        d1, d2 = self.E[e1], self.E[e2]
        seq = d1['seq'] + d2['seq'][k:]
        raw = d1['raw'] + d2['raw']
        vs, ve = d1['s'], d2['e']
        for x in (e1, e2):
            self.hidden_delete(x)
        n = self.add_pair(vs, ve, seq, raw)
        self.fire_add(n)

    def remove_isolated_or_compress(self, v):
        if not self.out.get(v) and not self.inc.get(v):
            return
        self.compress(v)

    def delete_edge(self, e):           # EdgeRemover::DeleteEdge
        s, t = self.st(e), self.en(e)
        self.hidden_delete(e)
        if not self.related(s, t):
            self.remove_isolated_or_compress(t)
        self.remove_isolated_or_compress(s)


# ------------------------------------------------------------------ construction
def build_graph(k, counts, trusted):
    """counts: canonical (k+1)-mer -> read count; trusted: contigs whose (k+1)-mers are added with count 0."""
    cnt = dict(counts)
    for c in trusted:
        for i in range(len(c) - k):
            w = c[i:i + k + 1]
            cw = min(w, rc(w))
            cnt.setdefault(cw, 0)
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
            visited.add((v, nxt))
            cur = nxt
            while not is_node(cur):
                (n2,) = tuple(outs[cur])
                visited.add((cur, n2))
                seq += n2[-1]
                raw += c_of(cur + n2[-1])
                cur = n2
            raw_edges[seq] = (v, cur, raw)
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
            for i in range(len(rot)):
                nxk = rot[(i + 1) % len(rot)]
                seq += nxk[-1]
                raw += c_of(rot[i] + nxk[-1])
            raw_edges[seq] = (first, first, raw)
            raw_edges[rc(seq)] = (rc(first), rc(first), raw)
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
        vs, ve, raw = raw_edges[seq]
        r = rc(seq)
        done.add(seq)
        done.add(r)
        a = min(seq, r)
        vs2, ve2, raw2 = raw_edges[a]
        g.add_pair(vs2, ve2, a, raw2)
    return g, skipped_cycle


# ------------------------------------------------------------------ persistent algorithms
STATS = {}


class PAlgo:
    canonical = True

    def __init__(self, g):
        self.g = g
        self.pending = set()
        self.attached = False

    def interesting(self, e): raise NotImplementedError
    def prepare(self, progress): pass
    def proceed(self, e): return True
    def process(self, e): raise NotImplementedError
    def key(self, e): return e

    def run(self, primary=False, progress=1.0):
        g = self.g
        if not self.attached:
            self.attached = True
            g.algos.append(self)
            primary = True
        if primary:
            self.pending = set(e for e in sorted(g.E) if e <= g.conj(e) and self.interesting(e))
        self.prepare(progress)
        trig = 0
        last = None
        while True:
            best = None
            for e in self.pending:
                kv = (self.key(e), e)
                if last is not None and not (kv > last):
                    continue
                if best is None or kv < best:
                    best = kv
            if best is None:
                break
            e = best[1]
            if not self.proceed(e):
                break
            self.pending.discard(e)
            last = best
            if self.process(e):
                trig += 1
        STATS[type(self).__name__] = STATS.get(type(self).__name__, 0) + trig
        return trig


def has_alt(g, e):
    return len(g.outs(g.st(e))) > 1 and len(g.ins(g.en(e))) > 1


def is_tip_vertex(g, v):
    return len(g.ins(v)) + len(g.outs(v)) == 1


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

    def interesting(self, e):
        g = self.g
        return has_alt(g, e) and g.length(e) <= self.max_len and le(g.cov(e), self.max_cov)

    def key(self, e): return self.g.cov(e)

    # ---- PathProcessor
    def bounded_dijkstra(self, start, bound):
        g = self.g
        dist = {start: 0}
        settled = set()
        heap = [(0, start)]
        import heapq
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
                # CanGo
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
        if gr(pc, 0.0):
            if ge(pc * self.rel, g.cov(e)):
                # SimplePathCondition was already applied by the chooser
                return path
        return []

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
                    pending_glue.append((x, r1))
                    rem_raw, rem_len = r2, rem_len - part
                else:
                    pending_glue.append((x, rem_raw))
                    rem_raw, rem_len = 0, 0
            prev = p
        assert prev == low
        g.hidden_delete(e)
        for x, r in pending_glue:
            d = g.E[x]
            vs, ve, seq, raw = d['s'], d['e'], d['seq'], d['raw']
            g.hidden_delete(x)
            n = g.add_pair(vs, ve, seq, raw + r)
            g.fire_add(n)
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


class OneShot(PAlgo):
    """ParallelEdgeRemovingAlgorithm without priority (identity: by id)."""

    def __init__(self, g, pred):
        super().__init__(g)
        self.pred = pred

    def interesting(self, e): return self.pred(e)

    def process(self, e):
        if self.pred(e):
            self.g.delete_edge(e)
            return True
        return False


def simplify(g, k, rl, main_iter, ec_bound, mean_cov, cfg):
    # init_clean (RawSimplification::InitialCleaning)
    initial = cfg['init_clean'] and not (cfg['init_early_only'] and main_iter) and (cfg['init_activation'] < 0 or mean_cov >= cfg['init_activation'])
    if cfg['init_clean']:
        OneShot(g, lambda e: g.conj(e) == e and g.length(e) <= k + 100 and le(g.cov(e), 1.0)).run(True)
        if initial:
            conds = [(max_tip_length(rl, k, 3.5), ec_bound, None)]
            TipClipper(g, conds).run(True)
            ECRemover(g, k + 10, 2.0, False).run(True)
            if cfg['init_ier']:
                ml = max(rl, 0)
                OneShot(g, lambda e: is_isolated(g, e) and (g.length(e) <= ml or (g.length(e) <= 0 and le(g.cov(e), 0)))).run(True)
    # SimplifyGraph
    tc = TipClipper(g, [(max_tip_length(rl, k, 3.5), 1000000, 2.0), (max_tip_length(rl, k, 10.0), ec_bound, None)])
    br = BulgeRemover(g, cfg, k)
    ec = ECRemover(g, 2 * max_tip_length(rl, k, 5.0) - 1, ec_bound, True)
    algos = [tc]
    if cfg['br_enabled']:
        algos.append(br)
    algos.append(ec)

    def composite(primary, progress):
        t = 0
        for a in algos:
            t += a.run(primary, progress)
        return t
    for i in range(10):
        composite(i == 0, (i + 1) / 10.0)
    changed = True
    i = 0
    while i < 10 and (changed or i < 1):
        changed = composite(i == 0, 1.0) > 0
        i += 1
    # CompressAllVertices
    for v in sorted(set(list(g.out) + list(g.inc))):
        g.compress(v)
    # PostSimplification: isolated edge remover (cfg::get().simp.ier)
    ml = max(rl, 150)
    OneShot(g, lambda e: is_isolated(g, e) and (g.length(e) <= ml or (g.length(e) <= 0 and le(g.cov(e), 2.0)))).run()
    for a in list(g.algos):
        a.attached = False
    g.algos = []


def is_isolated(g, e):
    return is_tip_vertex(g, g.st(e)) and is_tip_vertex(g, g.en(e))


DEFAULT_CFG = dict(br_enabled=True, br_len_coeff=3.0, br_add=100, br_max_cov=1000.0, br_rel=1.1, br_delta=3,
                   br_rel_delta=0.1, br_max_edges=1000, br_dij=3000,
                   init_clean=True, init_early_only=False, init_activation=10.0, init_ier=True)
CAREFUL_CFG = dict(DEFAULT_CFG, br_rel=0.5, init_early_only=True, init_activation=-1.0, init_ier=False)


def count_kp1(reads, k):
    cnt = {}
    for r in reads:
        for i in range(len(r) - k):
            w = r[i:i + k + 1]
            c = min(w, rc(w))
            cnt[c] = cnt.get(c, 0) + 1
    return cnt


def spades(reads, ks, ec_bound=0.0, mean_cov=0.0, careful=False):
    cfg = CAREFUL_CFG if careful else DEFAULT_CFG
    rl = max((len(r) for r in reads), default=0)
    contigs = []
    skipped = False
    for idx, k in enumerate(ks):
        counts = count_kp1(reads, k)
        g, sk = build_graph(k, counts, contigs)
        skipped |= sk
        simplify(g, k, rl, idx == len(ks) - 1, ec_bound, mean_cov, cfg)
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


def sim_case(rng):
    glen = rng.randint(220, 420)
    genome = ''.join(rng.choice('ACGT') for _ in range(glen))
    if rng.random() < 0.6:                         # repeat
        rl = rng.randint(14, 30)
        a = rng.randint(0, glen // 2 - rl)
        b = rng.randint(glen // 2, glen - rl)
        genome = genome[:b] + genome[a:a + rl] + genome[b + rl:]
    rlen = rng.choice([40, 50, 60])
    cov = rng.choice([12, 16, 22, 30])
    err = rng.choice([0.0, 0.004, 0.01, 0.02])
    uneven = rng.random() < 0.4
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
    kopt = [[15], [21], [11, 17], [15, 23], [11, 17, 25], [15, 21, 31], [19, 29]]
    ks = rng.choice(kopt)
    ks = [k for k in ks if k < rlen] or [11]
    ecb = rng.choice([0.0, 2.0, 3.0, 5.0])
    mean = rng.choice([0.0, 0.0, float(cov)])
    careful = rng.random() < 0.1
    return genome, reads, ks, ecb, mean, careful


FIRED = {}


def gen(seed, n, out):
    rng = random.Random(seed)
    rows = []
    while len(rows) < n:
        genome, reads, ks, ecb, mean, careful = sim_case(rng)
        STATS.clear()
        exp, sk = spades(reads, ks, ecb, mean, careful)
        if sk:
            continue
        for kk, vv in STATS.items():
            FIRED[kk] = FIRED.get(kk, 0) + (1 if vv else 0)
        single, _ = spades(reads, [ks[0]], ecb, mean, careful)
        sub = all(c in genome or rc(c) in genome for c in exp)
        rows.append(dict(id=len(rows), genome=genome, reads=reads, ks=ks, ecBound=ecb, meanCoverage=mean, careful=careful,
                         expected=exp, substrings=sub, n50=n50(exp), n50Single=n50(single)))
    with open(out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r) + '\n')
    print('cases where each algorithm triggered:', FIRED)
    print('rows', len(rows), 'substring-ok', sum(r['substrings'] for r in rows),
          'n50>=single', sum(r['n50'] >= r['n50Single'] for r in rows))


if __name__ == '__main__':
    if sys.argv[1] == 'gen':
        gen(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
