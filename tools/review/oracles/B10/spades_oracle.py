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
Implementation-defined orders of the reference (std::sort tie order, hash order, edge ids) are fixed to (key, edge id).

R15a (F1220-F1229): the edge ids of the initial graph are those of spades-core 3.15.5 (`EDGE_ORDER = 'index'`, default): junction k-mers in the order of the k-mer index
(spades_edgeid_oracle.key: XXH3-64 bucket of `10 * threads` segments, then the packed words), the outgoing edges of the stored k-mer then of its reverse complement, a path
is kept when !(s < !s), perfect loops last, edge i has id 2*i, new edges take ids from the ReclaimingIdDistributor (graph.init_ids / _alloc); the early tip clipper visits the
k-mers in the same order, and it is built per k only with `early_tc.enable && !gap_closer_enable` (construction.cpp), with or without a paired library.
`SPADES_EDGE_ORDER=sorted` restores the earlier numbering (pairs by sorted sequence, ids counting up): with it `regen` reproduces the committed corpora of R4-R9 byte for byte.
`python3 spades_oracle.py regen KIND OLD.jsonl[.gz] OUT.jsonl` (KIND = plain | mm | topo | red | ctc | cbr | rcc | mfec | r9) recomputes every expected value for the cases of an earlier corpus.

R7-WP1 (F700-F709) adds, transcribed from the same tag: common/modules/simplification/mf_ec_remover.hpp (FlowGraph, BFS, MaxFlowFinder, TopSorter,
ReverseDFSComponentFinder, MaxFlowECRemover), relative_coverage_remover.hpp (Component, RelativeCoverageHelper, LongestPathFinder, ComponentChecker,
InnerComponentSearcher, RelativeCovComponentFinder, RelativeCoverageComponentRemover), complex_bulge_remover.hpp (LocalizedComponent, SkeletonTree,
ComponentColoring, SkeletonTreeFinder, ComponentProjector, LocalizedComponentFinder, CandidateFinder, ComplexBulgeRemover), dominated_set_finder.hpp,
sequence/range.hpp, assembly_graph/dijkstra/{dijkstra_algorithm,length_calculator,vertex_process_checker}.hpp (the short-edge Dijkstra of LongEdgesExclusiveSplitter),
components/splitters.hpp (RangeIterator / NeighbourhoodFindingSplitter), core/observable_graph.hpp (GlueEdges, SplitEdge event order), core/coverage.hpp and
graph_support/detail_coverage.hpp (HandleGlue / FlankingCoverage::LocalCoverage), adt/queue_iterator.hpp (DynamicQueueIteratorBase current-element rules),
stages/simplification.cpp (positions: mfec = last member of FinalRemoveErroneousEdges, rcc after rcec, cbr after complex tc), configs simplification.info / careful_mode.info.
Declared deviations: vertex ids (the std::set / std::map order of vertices, the reclaiming id distributor) are the sorted vertex strings; edge ids as in the rest of the oracle;
CompressVertex of the graph merges exactly the two edges (ObservableGraph::CompressVertex), the Compressor's longest-path merge (only used for the revert of a failed
split, unreachable because SplitComponent cannot fail) is the same pairwise merge.

R9-WP3 (F780-F789) adds the paired mode (`gen9 <seed> <n> <out.jsonl>`), transcribed from the v3.15.5 text of projects/spades/gap_closer.{cpp,hpp}
(GapCloserPairedIndexFiller::{PrepareTipMap, ProcessPairedRead}, GapCloser::{ProcessPair, HandleSimpleCase, CloseShortGaps}), projects/spades/pipeline.cpp
(AddSimplificationStages: early_gapcloser before RawSimplification / before Simplification, late_gapcloser after Simplification), stages/construction.cpp
(early tip clipper only with !gap_closer_enable), stages/simplification.cpp (RawSimplification = InitialCleaning, Simplification = SimplifyGraph + CompressAllVertices),
modules/alignment/{sequence_mapper,sequence_mapper_notifier}.hpp|cpp (BasicSequenceMapper over the tip-area index, paired read mapping),
assembly_graph/index/{edge_position_index,edge_info_updater}.hpp (canonical (k+1)-mer index, conjugate lookup), paired_info/{paired_info,paired_info_buffer,
concurrent_pair_info_buffer}.hpp (symmetric storage with conjugate views, self-conjugate pairs counted twice, sorted inner map), io/reads/orientation.hpp (GetRCFlags),
configs/debruijn/config.info (gap_closer block, gap_closer_enable, avoid_rc_connections). Declared deviations: the order of the tip map when an edge lies in the area of
two tips (the reference merges OpenMP thread maps) is the ascending edge id, the index of a palindromic (k+1)-mer lying on two edges keeps the lowest edge id.

`python3 spades_oracle.py gen <seed> <n> <out.jsonl>` writes one row per case.
"""
import ctypes
import json
import math
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_edgeid_oracle as eo  # XXH3-64 and the verified k-mer index order (F1160)

# Numbering of the initial edges: 'index' = spades-core 3.15.5 (the k-mer index order, the larger strand first, id 2*i, ReclaimingIdDistributor, F1160-F1169);
# 'sorted' = the numbering of the earlier port (pairs by sorted sequence, the smaller strand first, ids counting up), kept to regenerate the old corpora.
EDGE_ORDER = [os.environ.get('SPADES_EDGE_ORDER', 'index')]      # env SPADES_EDGE_ORDER=sorted regenerates the earlier corpora
SEGMENTS = [int(os.environ.get('SPADES_SEGMENTS', '10'))]                  # 10 * threads of the k-mer index (spades.py -t 1)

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
        self.free = None        # ReclaimingIdDistributor free map (index numbering only)
        self.last_alloc = 0
        self.vid = {}           # vertex -> reference id (each strand is a vertex of its own); used only when vfree is set
        self.vfree = None       # the vertex ReclaimingIdDistributor
        self.vlast = 0
        self.out = {}
        self.inc = {}
        self.queues = []
        self.vqueues = []       # vertex iterators (add_new): the split vertex and its conjugate are pushed on SplitEdge
        self.handlers = []      # GraphActionHandler objects of the complex bulge remover (split / glue / vertex deletion)
        self.kmap = {}          # KmerMapper: literal (k+1)-mer -> (k+1)-mer, written only by handle_glue

    # ---- KmerMapper (kmer_mapper.hpp)
    def substitute(self, km):
        n = 0
        while km in self.kmap and n <= len(self.kmap):
            km = self.kmap[km]
            n += 1
        return km

    def remap_kmers(self, old_s, new_s):
        k1 = self.k + 1
        old_len, new_len = len(old_s) - k1 + 1, len(new_s) - k1 + 1

        def aligner(up, low, pos):                      # UniformPositionAligner::GetPosition
            if pos * 2 + 1 >= up:
                return (2 * pos + 1) * low // (2 * up)
            return low - 1 - aligner(up, low, up - 1 - pos)
        for i in range(k1 - 1, len(old_s)):
            ok = old_s[i - k1 + 1:i + 1]
            if ok in self.kmap:
                continue
            o_off = i - k1 + 1
            n_off = aligner(old_len, new_len, o_off)
            if o_off * 2 + 1 == old_len and new_len % 2 == 0:
                mid = new_s[new_len // 2:new_len // 2 + k1 - 1]
                if mid < rc(mid):
                    n_off = new_len - 1 - n_off
            nk = new_s[n_off:n_off + k1]
            if ok == nk:
                continue
            if nk in self.kmap:
                if self.substitute(nk) == ok:
                    del self.kmap[nk]
                else:
                    continue
            self.kmap[ok] = nk

    def handle_glue(self, glued, onto, self_conj):
        self.remap_kmers(glued, onto)
        if not self_conj:
            self.remap_kmers(rc(glued), rc(onto))

    # ---- accessors
    def length(self, e): return len(self.E[e]['seq']) - self.k
    def cov(self, e): return self.E[e]['raw'] / self.length(e)
    def conj(self, e): return self.E[e]['conj']
    def st(self, e): return self.E[e]['s']
    def en(self, e): return self.E[e]['e']
    def outs(self, v): return sorted(self.out.get(v, ()))
    def ins(self, v): return sorted(self.inc.get(v, ()), key=self.conj)    # graph_core.hpp IncomingEdges: by conjugate id (F3120)
    def related(self, a, b): return a == b or a == rc(b)

    # ---- raw graph edits (no events)
    def init_vertex_ids(self, numbered):
        """FastGraphFromSequencesConstructor: vreserve(2.01 * pairs), the i-th vertex pair in k-mer index order gets the ids 2i (canonical) and 2i + 1."""
        self.vfree = [True] * max(1, int(2.01 * len(numbered)))
        self.vlast = 0
        for i, v in enumerate(numbered):
            self.vid[v], self.vid[rc(v)] = 2 * i, 2 * i + 1
            self.vfree[2 * i] = self.vfree[2 * i + 1] = False

    def vkey(self, v):
        """The order of the reference's VertexId sets and queues (string order when the oracle has no ids)."""
        return (self.vid.get(v, 1 << 62), v)

    def _link(self, e):
        d = self.E[e]
        if self.vfree is not None:
            for v in (d['s'], d['e']):
                if v not in self.vid:
                    self.vid[v], self.vlast = self._allocate(self.vfree, self.vlast)
                    self.vid[rc(v)], self.vlast = self._allocate(self.vfree, self.vlast)
        self.out.setdefault(d['s'], set()).add(e)
        self.inc.setdefault(d['e'], set()).add(e)

    def _alloc(self):
        n, self.last_alloc = self._allocate(self.free, self.last_alloc)
        return n

    @staticmethod
    def _allocate(f, last):
        # ReclaimingIdDistributor::allocate: first free slot at or after the last allocated one, else the first free slot, else the map doubles
        n = next((i for i in range(min(last, len(f)), len(f)) if f[i]), None)
        if n is None:
            n = next((i for i in range(len(f)) if f[i]), None)
        if n is None:
            n = len(f)
            f.extend([True] * len(f))
        f[n] = False
        return n, n

    def clear_state(self):
        # Graph::clear_state() = ReclaimingIdDistributor::clear_state(): last_allocated_ = 0, called by GraphPack::PrepareForStage at the start of every pipeline stage (R20a, F1403)
        self.last_alloc = 0
        self.vlast = 0

    def init_ids(self, pairs):
        self.free = [True] * max(1, int(2.01 * pairs))
        for e in self.E:
            while e >= len(self.free):
                self.free.append(True)
            self.free[e] = False
        self.last_alloc = 0

    def _unlink(self, e):
        d = self.E.pop(e)
        if self.free is not None:
            self.free[e] = True
        self.out[d['s']].discard(e)
        self.inc[d['e']].discard(e)
        if self.vfree is not None:
            for v in (d['s'], d['e']):
                w = rc(v)
                if not (self.out.get(v) or self.inc.get(v) or self.out.get(w) or self.inc.get(w)):
                    for x in (v, w):
                        if x in self.vid:
                            self.vfree[self.vid.pop(x)] = True

    def add_pair(self, vs, ve, seq, raw, fa=0, fb=0):
        a = self.nid if self.free is None else self._alloc()
        if seq == rc(seq):
            self.nid += 1
            self.E[a] = dict(s=vs, e=ve, seq=seq, raw=raw, conj=a, fl=fa)
            self._link(a)
        else:
            b = a + 1 if self.free is None else self._alloc()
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

    def correct_merge_path(self, path):     # ObservableGraph::CorrectMergePath: a path with a self-conjugate edge is completed symmetrically
        for i in range(len(path)):
            if self.conj(path[i]) != path[i]:
                continue
            if i < len(path) - 1 - i:
                result = [self.conj(path[len(path) - 1 - j]) for j in range(len(path))]
                i = len(path) - 1 - i
            else:
                result = list(path)
            size = 2 * i + 1
            for j in range(len(result), size):
                result.append(self.conj(result[size - 1 - j]))
            return result
        return path

    def compress(self, v):
        if not self.can_compress(v):
            return
        self.merge_path(self.correct_merge_path([self.ins(v)[0], self.outs(v)[0]]))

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

    def merge_path(self, path):             # MergePath: EdgesToDelete keeps one edge of every conjugate pair
        k = self.k
        d = [self.E[e] for e in path]
        fa = self.merge_flank(path)
        fb = self.merge_flank([self.conj(e) for e in reversed(path)])
        seq = d[0]['seq'] + ''.join(x['seq'][k:] for x in d[1:])
        n = self.add_pair(d[0]['s'], d[-1]['e'], seq, sum(x['raw'] for x in d), fa, fb)
        to_delete = [path[0]]
        for e in path[1:]:
            if self.conj(e) not in to_delete:
                to_delete.append(e)
        for e in to_delete:
            self.fire_delete(e)
        self.fire_add(n)
        for e in to_delete:
            self.unlink_pair(e)

    def compress_all(self):
        """omnigraph::CompressAllVertices (CompressingProcessor over the canonical vertices): the longest unique-way path through the vertex is merged by one MergePath
        (Compressor::CompressWithoutChecks); vertices in the reference's id order (vkey)."""
        for v in sorted(set(list(self.out) + list(self.inc)), key=self.vkey):
            if self.vkey(v) > self.vkey(rc(v)) or not self.can_compress(v):
                continue
            e = self.outs(v)[0]
            start = e

            def unique_way(u):
                return len(self.outs(u)) == 1 and len(self.ins(u)) == 1
            while True:                                     # GoUniqueWayBackward
                u = self.st(e)
                if not unique_way(u):
                    break
                e = self.ins(u)[0]
                if e == start or self.related(self.st(e), self.en(e)):
                    break
            path = []
            start = e
            while True:
                path.append(e)
                u = self.en(e)                              # GoUniqueWayForward
                if not unique_way(u):
                    break
                e = self.outs(u)[0]
                if e == start or self.related(self.st(e), self.en(e)):
                    break
            self.merge_path(self.correct_merge_path(path))

    def merge(self, e1, e2):
        self.merge_path([e1, e2])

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
        for h in self.handlers:                     # FireSplit precedes FireDeleteEdge / FireAddVertex / FireAddEdge
            h.handle_split(e, a, b)
        self.fire_delete(e)
        for vq in self.vqueues:
            vq.add(sv)
            vq.add(rc(sv))
        self.fire_add(a)
        self.fire_add(b)
        self.unlink_pair(e)
        return a, b

    def vertex_exists(self, v):
        return bool(self.out.get(v)) or bool(self.inc.get(v))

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
    if EDGE_ORDER[0] == 'index':
        verts.sort(key=lambda v: eo.key(v, SEGMENTS[0]))      # the early tip clipper iterates the k-mer index (F1164)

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


_XXH128 = []


def xxh3_128(data):
    """(high64, low64) of XXH3_128bits (system libxxhash)."""
    if not _XXH128:
        class H(ctypes.Structure):
            _fields_ = [('low', ctypes.c_uint64), ('high', ctypes.c_uint64)]
        lib = ctypes.CDLL('libxxhash.so.0')
        lib.XXH3_128bits.restype = H
        lib.XXH3_128bits.argtypes = [ctypes.c_char_p, ctypes.c_size_t]
        _XXH128.append(lib)
    h = _XXH128[0].XXH3_128bits(data, len(data))
    return h.high, h.low


def mphf_positions(keys, levels=25, gamma=4.0):
    """(level, bit) of every key in boomphf::mphf (BooPHF.h: the hash of level 0 / 1 the high / low half of XXH3_128, then XorshiftHashFunctors::next); ranks increase in this order."""
    mask = (1 << 64) - 1
    n = len(keys)
    domain = math.ceil(n * gamma)
    collision = 1.0 - ((gamma * n - 1) / (gamma * n)) ** (n - 1)
    pending = []
    for key in keys:
        high, low = xxh3_128(b''.join(w.to_bytes(8, 'little') for w in eo.words(key)))
        pending.append([key, high, low, high])
    out = {}
    for level in range(levels - 1):
        if not pending:
            break
        size = (int(domain * collision ** level) + 63) // 64 * 64 or 64
        for p in pending:
            if level == 1:
                p[3] = p[2]
            elif level > 1:
                s1, s0 = p[1], p[2]
                p[1] = s0
                s1 ^= (s1 << 23) & mask
                p[2] = s1 ^ s0 ^ (s1 >> 17) ^ (s0 >> 26)
                p[3] = (p[2] + s0) & mask
        hits = {}
        for p in pending:
            b = (p[3] * size) >> 64
            hits[b] = hits.get(b, 0) + 1
        rest = []
        for p in pending:
            b = (p[3] * size) >> 64
            if hits[b] == 1:
                out[p[0]] = (level, b)
            else:
                rest.append(p)
        pending = rest
    for p in pending:
        out[p[0]] = (levels, 0)
    return out


def kmer_index_order(g, vertices):
    """The canonical vertices sorted by their place in the reference's k-mer index (segment, MPHF position)."""
    kmers, _ = g.index_info
    segments = {}
    for w in kmers:
        for x in (w[:g.k], w[1:]):
            c = min(x, rc(x))
            segments.setdefault(eo.key(c, SEGMENTS[0])[0], set()).add(c)
    where = {}
    for seg, keys in segments.items():
        for kmer, pos in mphf_positions(sorted(keys)).items():
            where[kmer] = (seg,) + pos
    return sorted(vertices, key=lambda v: (where.get(v, (1 << 30,)), v))


def vertex_positions(g):
    """The reference's vertex ids (Graph.vid: index order at construction, then the ReclaimingIdDistributor); None without index numbering."""
    return dict(g.vid) if g.vfree is not None else None


def build_graph(k, counts, trusted, early=None):
    """counts: canonical (k+1)-mer -> read count; trusted: contigs whose (k+1)-mers are added with count 0."""
    cnt = dict(counts)
    for c in trusted:
        for i in range(len(c) - k):
            w = c[i:i + k + 1]
            cw = min(w, rc(w))
            cnt.setdefault(cw, 0)
    indexed = list(cnt)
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
    start_seq = {}          # (first k-mer, next nucleotide) -> sequence of the path
    loops = []              # perfect loops: (index key of the start k-mer, larger strand)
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
            start_seq[(v, nxt[-1])] = seq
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
            if EDGE_ORDER[0] == 'index':      # CollectLoops cuts the loop at the first of its canonical k-mers in index order
                start = min((x for x in cyc + list(others) if x <= rc(x)), key=lambda x: eo.key(x, SEGMENTS[0]))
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
            loops.append((eo.key(start, SEGMENTS[0]), max(seq, rc(seq))))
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
    g.index_info = None
    if EDGE_ORDER[0] == 'index':
        g.index_info = (indexed, [v for v in verts if v <= rc(v)])
        # UnbranchingPathExtractor::ExtractUnbranchingPathsAndLoops: junction k-mers in index order; the outgoing edges of the stored k-mer, then those of its reverse
        # complement; a path is kept when !(s < !s) (the larger strand); then the perfect loops in index order. Edge i has id 2*i (its conjugate 2*i + 1).
        junc = sorted((v for v in verts if is_node(v) and v <= rc(v)), key=lambda v: eo.key(v, SEGMENTS[0]))
        order = []
        for kh in junc:
            for x in ([kh] if kh == rc(kh) else [kh, rc(kh)]):
                for nxt in sorted(outs.get(x, ())):
                    sq = start_seq[(x, nxt[-1])]
                    if sq < rc(sq):
                        continue
                    order.append(sq)
        order += [sq for _, sq in sorted(loops, key=lambda t: t[0])]
        for i, sq in enumerate(order):
            if sq in done:
                continue
            done.add(sq)
            done.add(rc(sq))
            vs2, ve2, raw2, cl2 = raw_edges[sq]
            cl3 = raw_edges[rc(sq)][3]
            g.nid = 2 * i
            g.add_pair(vs2, ve2, sq, raw2, sum(cl2[:FLANK_RANGE]), sum(cl3[:FLANK_RANGE]))
        g.nid = 2 * len(order)
        g.init_ids(len(order))
        g.init_vertex_ids(kmer_index_order(g, {min(x, rc(x)) for x in list(g.out) + list(g.inc)}))
        return g, skipped_cycle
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
    canon = True                        # canonical_only of the persistent iterator (False for DisconnectionAlgorithm)

    def __init__(self, g):
        self.g = g
        self.q = Q(g, self.key, True, self.canon, self.add_cond)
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
                if (not self.canon or e <= g.conj(e)) and self.interesting(e):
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
            inc.sort(key=lambda x: (dist[g.st(x)], -g.cov(x)))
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
        """BulgeGluer::InnerProcessBulge on the real graph operations (R20a, F1403): per path edge SplitEdge (both pieces allocated, then the split edge freed) and GlueEdges
        (the glued edge allocated, then the piece and the path edge freed)."""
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
        to_split = e
        for x in path:
            prefix += g.length(x)
            p = pos(prefix)
            if p > prev:
                part = p - prev
                piece = to_split
                if part != g.length(to_split):
                    piece, to_split = g.split_edge(to_split, part)
                glue_edges(g, piece, x)
            prev = p
        assert prev == low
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
    cand = sorted((v for v in set(list(g.out) + list(g.inc)) if hidden_ec_suspicious(g, v, opt['hecUniqueness'])), key=g.vkey)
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


# ------------------------------------------------------------------ topology family (R6-WP1, F683-F686)
VERIFY_FAIL = [False]


def d_out(g, v, fwd): return g.outs(v) if fwd else g.ins(v)
def d_in(g, v, fwd): return g.ins(v) if fwd else g.outs(v)
def d_start(g, e, fwd): return g.st(e) if fwd else g.en(e)
def d_end(g, e, fwd): return g.en(e) if fwd else g.st(e)


def unique_path(g, e, fwd):                         # UniquePathFinder::operator()
    path, was, cur = [e], set(), e
    while len(d_out(g, d_end(g, cur, fwd), fwd)) == 1:
        cur = d_out(g, d_end(g, cur, fwd), fwd)[0]
        if cur in was:
            break
        was.add(cur)
        path.append(cur)
    return path


def plausible_path(g, e, fwd, bound):               # PlausiblePathFinder::DFS::find + RestoreAnswer
    def find(edge, length):
        length += g.length(edge)
        cross = d_end(g, edge, fwd)
        result = (length, edge)
        if length < bound and len(d_in(g, cross, fwd)) == 1:
            for nx in d_out(g, cross, fwd):
                cand = find(nx, length)
                if cand[0] > result[0]:
                    result = cand
        return result
    end = find(e, 0)[1]
    res = []
    while end != e:
        res.append(end)
        end = d_in(g, d_start(g, end, fwd), fwd)[0]
    res.append(e)
    return res[::-1]


def path_lb(g, finder, e, min_len):                 # PathLengthLowerBound::Check (with the VERIFY)
    f = sum(g.length(x) for x in finder(g, e, True))
    b = sum(g.length(x) for x in finder(g, e, False))
    if not (f == g.length(e) or b == g.length(e)):
        VERIFY_FAIL[0] = True                       # SPAdes would abort here: such input rows are skipped by the generator
    return max(f, b) >= min_len


def uniq_lb(g, e, n): return path_lb(g, unique_path, e, n)
def plaus_lb(g, e, bound, n): return path_lb(g, lambda gg, x, fw: plausible_path(gg, x, fw, bound), e, n)


def uniq_plaus_check(g, e, unique, plausible):      # UniquenessPlausabilityCondition::Check
    def one(fwd):
        inc = d_in(g, d_start(g, e, fwd), fwd)
        if not (len(inc) == 1 and unique(inc[0], not fwd)):
            return False
        return any(x != e and plausible(x, fwd) for x in d_out(g, d_start(g, e, fwd), fwd))
    return one(True) or one(False)


def mda_thorn(g, e, uniq_len):                      # AdditionalMDAThornCondition
    def unique_v(v):
        return len(g.ins(v)) == 1 and g.length(g.ins(v)[0]) >= uniq_len

    def alt_ok(edges):
        for x in edges:
            if x != e and g.length(x) < 400 and ls(g.cov(x) / g.cov(e), 15.0):
                return False
        return True
    s, t = g.st(e), g.en(e)
    return unique_v(s) or unique_v(rc(t)) or (alt_ok(g.outs(s) + g.ins(s)) and alt_ok(g.outs(t) + g.ins(t)))


def process_paths_found(g, v1, v2, max_len):        # ProcessPaths(g, 0, max_len, v1, v2, BestPathStorage): is any path reported (literal PathProcessor)
    import heapq
    dist, settled, heap, counted = {v1: 0}, set(), [(0, v1)], {}
    while heap:
        d, v = heapq.heappop(heap)
        if v in settled:
            continue
        if len(settled) >= 3000:
            break
        settled.add(v)
        counted[v] = d
        for x in g.outs(v):
            nd = d + g.length(x)
            if nd > max_len:
                continue
            w = g.en(x)
            if w not in dist or nd < dist[w]:
                dist[w] = nd
                heapq.heappush(heap, (nd, w))
    state = dict(calls=0, found=False, usage={})
    if v2 not in counted or counted[v2] > max_len:
        return False
    cur = [0]

    def go(v):
        state['calls'] += 1
        if state['calls'] >= 3000:
            return True
        if v == v1:
            state['found'] = True
        inc = [x for x in g.ins(v) if g.st(x) in counted]
        inc.sort(key=lambda x: (counted[g.st(x)], -g.cov(x)))
        for x in inc:
            sv = g.st(x)
            if counted[sv] + g.length(x) + cur[0] > max_len:
                continue
            if state['calls'] >= 500 and state['usage'].get(sv, 0) >= 5:
                continue
            cur[0] += g.length(x)
            state['usage'][sv] = state['usage'].get(sv, 0) + 1
            lim = go(sv)
            state['usage'][sv] -= 1
            cur[0] -= g.length(x)
            if lim:
                return True
        return False
    state['usage'][v2] = 1
    go(v2)
    return state['found']


def thorn_cond(g, e, span):                         # TopologicalThornCondition::Check
    s, t = g.st(e), g.en(e)
    if s == t or len(g.outs(s)) != 2 or len(g.ins(s)) != 1 or len(g.outs(t)) != 1 or len(g.ins(t)) != 2:
        return False
    if rc(t) == s:
        return True
    return process_paths_found(g, s, rc(t), span)


def edge_removing(g, cond, key, proceed):           # EdgeRemovingAlgorithm::Run over a SmartEdgeIterator on BOTH strands (conjugate_symmetry false)
    q = Q(g, key, True, False)
    g.queues.append(q)
    for e in sorted(g.E):
        q.push(e)
    triggered = False
    while not q.empty():
        e = q.top()
        if not proceed(e):
            break
        q.erase(e)
        if len(g.outs(g.st(e))) > 1 and len(g.ins(g.en(e))) > 1 and cond(e):      # AlternativesPresenceCondition & condition
            g.delete_edge(e)
            triggered = True
            STATS['Topology'] = STATS.get('Topology', 0) + 1
    g.queues.remove(q)
    return triggered


def final_remove_erroneous(g, k, o):
    changed = False
    mx = k + o['tecMaxEc']
    changed |= edge_removing(g, lambda e: uniq_plaus_check(g, e, lambda x, f: uniq_lb(g, x, o['tecUniq']),
                                                           lambda x, f: plaus_lb(g, x, 2 * o['tecPlaus'], o['tecPlaus'])),
                             g.length, lambda e: g.length(e) <= mx)
    mx = k + o['trecMaxEc']
    changed |= edge_removing(g, lambda e: le(g.cov(e), o['trecUnreliable']) and uniq_plaus_check(g, e, lambda x, f: uniq_lb(g, x, o['trecUniq']), lambda x, f: True),
                             g.length, lambda e: g.length(e) <= mx)
    mx = k + o['isecMaxEc']
    changed |= edge_removing(g, lambda e: g.length(e) <= mx and mda_thorn(g, e, o['isecUniq']) and thorn_cond(g, e, o['isecSpan']),
                             g.cov, lambda e: True)

    def mult_unique(x, fwd):
        m = multiplicity_count(g, x, g.en(x) if fwd else g.st(x), o['tecUniq'])
        return m is not None and m <= 1
    mx = k + o['tecMaxEc']
    changed |= edge_removing(g, lambda e: uniq_plaus_check(g, e, mult_unique, lambda x, f: plaus_lb(g, x, 2 * o['tecPlaus'], o['tecPlaus'])),
                             g.length, lambda e: g.length(e) <= mx)
    if o.get('mfec'):                              # MaxFlowRemoveErroneousEdges: Process() returns false, so it never changes `changed`
        m = o['mfec']
        max_flow_ec_remove(g, k + m['maxEc'], m['uniq'], m['plaus'])
    return changed


class PredClipper(PAlgo):
    """ParallelEdgeRemovingAlgorithm(AddTipCondition / AddDeadEndCondition(predicate)) in length order; tracking False = detached after every run."""

    def __init__(self, g, pred, tracking=True):
        super().__init__(g)
        self.pred, self.tracking = pred, tracking

    def interesting(self, e): return self.pred(e)
    def key(self, e): return self.g.length(e)

    def process(self, e):
        if self.pred(e):
            self.g.delete_edge(e)
            return True
        return False

    def run(self, primary=False, progress=1.0):
        n = super().run(primary, progress)
        if not self.tracking:
            self.detach()
        return n


def parse_condition(g, text, rl, ec_bound):         # ConditionParser (tokens split on " ,;")
    import re
    toks = [t for t in re.split(r'[ ,;]+', text) if t]
    pos = [0]

    def nxt():
        t = toks[pos[0]] if pos[0] < len(toks) else ''
        pos[0] += 1
        return t
    its = 1
    t = nxt()
    if t == 'loop':
        its = int(nxt())
        t = nxt()
    assert t == '{'
    disj = []
    max_lb = 0
    while t == '{':
        conj = []
        lbs = []
        t = nxt()
        while t != '}':
            if t == 'tc_lb':
                b = max_tip_length(rl, g.k, float(nxt())); lbs.append(b); conj.append(lambda e, b=b: g.length(e) <= b)
            elif t == 'rlmk':
                b = sround(float(nxt()) * (rl - g.k)); lbs.append(b); conj.append(lambda e, b=b: g.length(e) <= b)
            elif t == 'rl':
                b = sround(float(nxt()) * rl); lbs.append(b); conj.append(lambda e, b=b: g.length(e) <= b)
            elif t == 'to_ec_lb':
                b = 2 * max_tip_length(rl, g.k, float(nxt())) - 1; lbs.append(b); conj.append(lambda e, b=b: g.length(e) <= b)
            elif t == 'ec_lb':
                b = g.k + int(nxt()); lbs.append(b); conj.append(lambda e, b=b: g.length(e) <= b)
            elif t == 'lb':
                b = int(nxt()); lbs.append(b); conj.append(lambda e, b=b: g.length(e) <= b)
            elif t in ('cb', 'icb'):
                v = nxt(); b = ec_bound if v == 'auto' else float(v); conj.append(lambda e, b=b: le(g.cov(e), b))
            elif t == 'rctc':
                r = float(nxt()); conj.append(lambda e, r=r: rel_cov_tip(g, e, r))
            elif t == 'disabled':
                conj.append(lambda e: False)
            else:
                raise ValueError(t)
            t = nxt()
        disj.append(conj)
        max_lb = max(max_lb, min(lbs) if lbs else 1 << 62)
        t = nxt()
    return (lambda e: any(all(c(e) for c in conj) for conj in disj)), its, max_lb


def dead_end_cond(g, e):
    def dead(v): return len(g.ins(v)) * len(g.outs(v)) == 0
    return (dead(g.en(e)) or dead(g.st(e))) and len(g.outs(g.en(e))) + len(g.ins(g.st(e))) >= 1



# ------------------------------------------------------------------ red (RelativeCovDisconnectionCondition + DisconnectionAlgorithm)
def high_cov_length(g, v, bound, limit):            # HighCoverageComponentFinder::CumulativeEdgeLength = CoverageBoundedDFS::Fill (edge limit 500)
    st = dict(total=0)
    done = set()

    def fill(e):
        if st['total'] >= limit or len(done) > 500:
            return
        if ls(g.cov(e), bound):
            return
        if e in done or g.conj(e) in done:
            return
        st['total'] += g.length(e)
        done.add(e)
        done.add(g.conj(e))
        for x in g.ins(g.en(e)) + g.outs(g.en(e)):
            fill(x)
        for x in g.ins(g.st(e)) + g.outs(g.st(e)):
            fill(x)
    for x in g.outs(v):
        fill(x)
    for x in g.ins(v):
        fill(x)
    return st['total']


def red_cond(g, e, diff, min_nb):
    v = g.st(e)
    bound = g.cov(e) * diff
    mi = max([g.cov(x) for x in g.ins(v)], default=0.0)
    mo = max([g.cov(x) for x in g.outs(v)], default=0.0)
    return gr(mi, bound) and gr(mo, bound) and high_cov_length(g, v, bound, min_nb) >= min_nb


class RedAlgo(PAlgo):
    canon = False

    def __init__(self, g, cond):
        super().__init__(g)
        self.cond = cond

    def interesting(self, e): return self.cond(e)

    def process(self, e):
        if self.cond(e):
            self.g.disconnect(e, 1, True)
            return True
        return False


# ------------------------------------------------------------------ complex tip clipper (ComplexTipFinder + DominatedSetFinder + ComponentRemover)
def complex_tip(g, v, rel, max_edge, max_path):
    if g.ins(v):
        return []
    thr = rel if ge(rel, 0.0) else float('inf')
    dom = {v: (0, 0)}
    queue = []

    def can(w):
        return all(g.st(e) in dom for e in g.ins(w))

    def update(w):
        for e in g.outs(w):
            if can(g.en(e)):
                queue.append(g.en(e))
    update(v)
    qi = 0
    while qi < len(queue):
        w = queue[qi]
        qi += 1
        lo, hi = 1 << 62, 0
        for e in g.ins(w):
            a, b = dom[g.st(e)]
            lo, hi = min(lo, a + g.length(e)), max(hi, b + g.length(e))
        if lo > max_path:
            return []
        if any(g.en(e) == v for e in g.outs(w)):
            continue
        dom.setdefault(w, (lo, hi))
        update(w)
    comp = set(e for w in dom for e in g.outs(w) if g.en(e) in dom)
    for w in sorted(dom):
        if all(e in comp for e in g.outs(w)):
            continue
        for e in g.outs(w):
            if dom[w][1] + g.length(e) > max_path:
                return []
            comp.add(e)
    if not comp:
        return []
    verts = set(x for e in comp for x in (g.st(e), g.en(e)))
    if len(verts) == 2 or any(g.length(e) > max_edge for e in comp):
        return []
    tip = min(g.cov(e) for e in comp)
    out = 0.0
    for w in verts:
        for e in g.ins(w) + g.outs(w):
            if e not in comp:
                out = max(out, g.cov(e))
    ratio = tip / out if out != 0 else float('inf')
    if ge(ratio, thr):
        return []
    return sorted(comp)


def delete_component(g, edges, alter=True):
    es, vs = set(), []
    for e in sorted(edges):
        if g.conj(e) not in es:
            es.add(e)
        for x in (g.st(e), g.en(e)):
            if rc(x) not in vs:
                vs.append(x)
    for e in sorted(es):
        if e in g.E:
            g.delete_now(e)
    if alter:
        for x in sorted(set(vs), key=g.vkey):      # std::set<VertexId>
            g.remove_isolated_or_compress(x)


class CtcAlgo:
    def __init__(self, g, rel, max_edge, max_path):
        self.g, self.rel, self.max_edge, self.max_path = g, rel, max_edge, max_path

    def run(self, primary=False, progress=1.0):
        g = self.g
        verts = sorted(set(list(g.out) + list(g.inc)), key=g.vkey)      # queue of VertexId
        cand = [v for v in verts if (g.outs(v) or g.ins(v)) and complex_tip(g, v, self.rel, self.max_edge, self.max_path)]
        n = 0
        for v in cand:
            if not (g.outs(v) or g.ins(v)):
                continue
            comp = complex_tip(g, v, self.rel, self.max_edge, self.max_path)
            if comp:
                delete_component(g, comp)
                n += 1
        STATS['ComplexTip'] = STATS.get('ComplexTip', 0) + n
        return n


# ------------------------------------------------------------------ GlueEdges
def glue_edges(g, e1, e2):
    """ObservableGraph::GlueEdges: the new edge has the nucleotides of e2 and the summed coverages (CoverageIndex / FlankingCoverage HandleGlue);
    FireGlue (KmerMapper, handlers), FireDeleteEdge x2, FireAddEdge, hidden deletes, then DeleteVertex for the dead start / end of edge1."""
    d1, d2 = g.E[e1], g.E[e2]
    c1, c2 = g.E[g.conj(e1)], g.E[g.conj(e2)]
    s1, t1 = d1['s'], d1['e']
    g.handle_glue(d1['seq'], d2['seq'], g.conj(e1) == e1)
    new = g.add_pair(d2['s'], d2['e'], d2['seq'], d1['raw'] + d2['raw'], d1['fl'] + d2['fl'], c1['fl'] + c2['fl'])
    for h in g.handlers:
        h.handle_glue(new, e1, e2)
    g.fire_delete(e1)
    g.fire_delete(e2)
    g.fire_add(new)
    g.unlink_pair(e1)
    g.unlink_pair(e2)
    for v in (s1, t1):
        if not g.vertex_exists(v):
            for h in reversed(g.handlers):
                h.handle_delete_vertex(v)
    return new


# ------------------------------------------------------------------ mfec (mf_ec_remover.hpp)
class FlowGraph:
    def __init__(self):
        self.vmap = {}
        self.cap = {}
        self.vertices = []
        self.nv = 0
        self.source = self._add()
        self.sink = self._add()

    def _add(self):
        self.vertices.append(self.nv)
        self.cap[self.nv] = {}
        self.nv += 1
        return self.nv - 1

    def add_vertex(self, outer):
        self.vmap[outer] = self._add()

    def _edge(self, a, b, c):
        self.cap[a][b] = self.cap[a].get(b, 0) + c
        self.cap[b][a] = self.cap[b].get(a, 0) + 0

    def add_edge(self, o1, o2, c=10000):
        self._edge(self.vmap[o1], self.vmap[o2], c)

    def add_source(self, v, c):
        self._edge(self.source, self.vmap[v], c)

    def add_sink(self, v, c):
        self._edge(self.vmap[v], self.sink, c)

    def connected(self, a, b):
        return self.cap.get(a, {}).get(b, 0) > 0

    def outgoing(self, v):
        return [(v, u) for u, c in sorted(self.cap[v].items()) if c > 0]

    def incoming(self, v):
        return [(u, v) for u, _ in sorted(self.cap[v].items()) if self.connected(u, v)]

    def push(self, path, c):
        for i in range(len(path) - 1):
            assert self.cap[path[i]][path[i + 1]] >= c
            self.cap[path[i]][path[i + 1]] -= c
            self.cap[path[i + 1]][path[i]] += c


def flow_bfs(fg, start, finish):
    from collections import deque
    q = deque([start])
    prev = {start: start}
    while q:
        cur = q.popleft()
        for _, nxt in fg.outgoing(cur):
            if nxt not in prev:
                q.append(nxt)
                prev[nxt] = cur
            if nxt == finish:
                res = [finish]
                c = finish
                while c != start:
                    c = prev[c]
                    res.append(c)
                return res[::-1]
    return []


def max_flow(fg):
    while True:
        path = flow_bfs(fg, fg.source, fg.sink)
        if not path:
            break
        c = min(fg.cap[path[i]][path[i + 1]] for i in range(len(path) - 1))
        assert c > 0
        fg.push(path, c)


def flow_colour(fg):
    order, seen = [], set()

    def find(v):
        seen.add(v)
        for _, nxt in fg.outgoing(v):
            if nxt not in seen:
                find(nxt)
        order.append(v)
    for v in fg.vertices:
        if v not in seen:
            find(v)
    res = {}

    def rfind(v, cc):
        res[v] = cc
        for u, _ in fg.incoming(v):
            if u not in res:
                rfind(u, cc)
    cc = 0
    for v in reversed(order):
        if v not in res:
            rfind(v, cc)
            cc += 1
    return res


def short_edge_component(g, start, bound):
    """DijkstraHelper::CreateShortEdgeDijkstra: edges of length <= bound cost 0 (BoundedEdgeLenCalculator), other cost 1; unoriented neighbours;
    ZeroLengthProcessChecker: only vertices at distance 0 are processed; GraphComponent::FromVertices(processed vertices)."""
    import heapq
    dist, processed = {}, set()
    heap = [(0, start)]
    while heap:
        d, v = heapq.heappop(heap)
        if v in dist:
            continue
        dist[v] = d
        if d != 0:
            continue
        processed.add(v)
        for e, w in [(e, g.st(e)) for e in g.ins(v)] + [(e, g.en(e)) for e in g.outs(v)]:
            if w not in dist:
                heapq.heappush(heap, ((0 if g.length(e) <= bound else 1) + d, w))
    return processed


def max_flow_ec_remove(g, max_length, uniq, plaus):
    if not (uniq >= plaus and plaus > max_length):
        VERIFY_FAIL[0] = True
        return

    def is_terminal(v): return len(g.outs(v)) + len(g.ins(v)) == 1

    def is_tip(e): return is_terminal(g.st(e)) or is_terminal(g.en(e))

    def suspicious(e): return g.length(e) <= max_length and not is_tip(e)

    def plausible(e): return g.length(e) >= plaus and not is_tip(e)

    def unique(e): return g.length(e) >= uniq
    relaxed = set()
    for start in sorted(set(list(g.out) + list(g.inc)), key=g.vkey):
        if not g.vertex_exists(start) or start in relaxed:
            continue
        component = sorted(short_edge_component(g, start, uniq), key=g.vkey)      # std::set<VertexId>
        for v in component:
            relaxed.add(v)
        cset = set(component)
        fg = FlowGraph()
        for v in component:
            fg.add_vertex(v)
        for v in component:
            for e in g.outs(v):
                if not unique(e) and g.st(e) in cset and g.en(e) in cset:
                    fg.add_edge(g.st(e), g.en(e))
                if plausible(e) or unique(e):
                    fg.add_sink(g.st(e), 1)
            for e in g.ins(v):
                if plausible(e) or unique(e):
                    fg.add_source(g.en(e), 1)
        max_flow(fg)
        if fg.outgoing(fg.source) or fg.incoming(fg.sink):
            continue
        col = flow_colour(fg)
        unused = set()
        for s in component:
            for e in g.outs(s):
                if g.en(e) in cset and suspicious(e) and col[fg.vmap[s]] != col[fg.vmap[g.en(e)]]:
                    unused.add(e)
        if unused:
            STATS['MaxFlow'] = STATS.get('MaxFlow', 0) + 1
        delete_component(g, sorted(unused), alter=False)
    g.compress_all()


# ------------------------------------------------------------------ rcc (relative_coverage_remover.hpp)
def local_cov(g, e, v):                         # FlankingCoverage::LocalCoverage
    if g.st(e) == v:
        return g.flank_cov(e)
    assert g.en(e) == v
    return g.flank_cov(g.conj(e))


def max_local(g, edges, v):
    a = 0.0
    for e in edges:
        a = max(a, local_cov(g, e, v))
    return a


def highly_covered(g, edges, v, base, gap):     # RelativeCoverageHelper::CheckAnyHighlyCovered
    return gr(max_local(g, edges, v), base * gap)


class RccComponent:
    def __init__(self, g, e):
        self.g = g
        self.edges, self.inner, self.terminating = {e}, set(), set()
        self.border = {g.st(e), g.en(e)}
        self.length = g.length(e)
        self.deadends = False

    def make_inner(self, v):
        g = self.g
        assert v in self.border
        if not g.outs(v) or not g.ins(v):
            self.deadends = True
        self.inner.add(v)
        for e in list(g.ins(v)) + list(g.outs(v)):
            if e not in self.edges:
                self.edges.add(e)
                self.length += g.length(e)
                other = g.en(e) if g.st(e) == v else g.st(e)
                if other not in self.inner:
                    self.border.add(other)
        self.border.remove(v)

    def terminate_on(self, v):
        self.terminating.add(v)
        self.border.remove(v)


def rcc_longest_path(g, comp):                  # LongestPathFinder::Find: None = NOT_FOUND
    maxd, stack = {}, []
    cyc = [False]
    NEG = -2 ** 31

    def try_get(v):
        if v in maxd:
            return True, maxd[v]
        dist = NEG
        for e in g.ins(v):
            st = g.st(e)
            if e in comp.edges:
                if st not in maxd:
                    if st in stack:
                        cyc[0] = True
                    stack.append(st)
                    return False, 0
                dist = max(dist, maxd[st] + g.length(e))
        if v in comp.terminating:
            dist = max(dist, 0)
        return True, dist
    ans = 0
    for t in sorted(comp.terminating):
        stack.append(t)
        while stack:
            if cyc[0]:
                break
            v = stack[-1]
            ok, d = try_get(v)
            if ok:
                maxd[v] = d
                stack.pop()
        if cyc[0]:
            return None
        ans = max(ans, maxd[t])
    assert ans >= 0
    return None if ans == 0 else ans


def rcc_find(g, e, p):
    """RelativeCovComponentFinder::operator() + InnerComponentSearcher::FindComponent + ComponentChecker::FullCheck; the edge set or None."""
    v = g.st(e)
    if not g.ins(v) or len(g.outs(v)) < 2:
        return None
    lc = local_cov(g, e, v)
    gap = p['gap']
    if not (highly_covered(g, g.ins(v), v, lc, gap) and highly_covered(g, g.outs(v), v, lc, gap)):
        return None
    c = RccComponent(g, e)
    while c.border:
        if len(c.inner) > p['vertexLimit']:
            return None
        w = min(c.border)
        inc = list(g.ins(w)) + list(g.outs(w))
        base = max_local(g, [x for x in inc if x in c.edges], w)
        term = (highly_covered(g, [x for x in g.outs(w) if x not in c.edges], w, base, gap)
                and highly_covered(g, [x for x in g.ins(w) if x not in c.edges], w, base, gap))
        if not term:
            c.make_inner(w)
            if w in c.terminating:
                return None
        else:
            c.terminate_on(w)
    lp = rcc_longest_path(g, c)
    if lp is not None and lp >= p['connecting']:
        return None
    if not c.deadends and c.length > p['lengthBound']:
        return None
    elif c.length > p['tipBound']:
        return None
    if len(c.inner) > p['vertexLimit']:
        return None
    for x in c.edges:
        if gr(g.cov(x), p['maxCov']):
            return None
    return sorted(c.edges)


class RccAlgo(PAlgo):
    canon = False

    def __init__(self, g, p):
        super().__init__(g)
        self.p = p

    def key(self, e): return self.g.cov(e)
    def interesting(self, e): return rcc_find(self.g, e, self.p) is not None

    def process(self, e):
        comp = rcc_find(self.g, e, self.p)
        if comp is None:
            return False
        delete_component(self.g, comp)
        return True

    def run(self, primary=False, progress=1.0):
        n = super().run(primary, progress)
        self.detach()                    # track_changes = false
        return n


# ------------------------------------------------------------------ cbr (complex_bulge_remover.hpp, dominated_set_finder.hpp)
BIG = 1 << 62


class Rng:
    def __init__(self, s=0, e=0):
        self.s, self.e = s, e

    def size(self): return self.e - self.s
    def shift(self, d): self.s += d; self.e += d
    def copy(self): return Rng(self.s, self.e)


class DominatedSetFinder:
    def __init__(self, g, v, max_length):
        self.g, self.start, self.max_length = g, v, max_length
        self.dominated = {}

    def can_be_processed(self, v):
        return all(self.g.st(e) in self.dominated for e in self.g.ins(v))

    def update(self, v, q):
        for e in self.g.outs(v):
            n = self.g.en(e)
            if self.can_be_processed(n):
                q.append(n)

    def neighbour_range(self, v):
        g = self.g
        mn, mx = BIG, 0
        assert g.ins(v) and self.can_be_processed(v)
        for e in g.ins(v):
            r = self.dominated[g.st(e)].copy()
            r.shift(g.length(e))
            mn, mx = min(mn, r.s), max(mx, r.e)
        assert mx > 0 and mn < BIG and mn <= mx
        return Rng(mn, mx)

    def fill(self):
        from collections import deque
        self.dominated.setdefault(self.start, Rng(0, 0))
        q = deque()
        self.update(self.start, q)
        while q:
            v = q.popleft()
            r = self.neighbour_range(v)
            if r.s > self.max_length:
                return False
            if all(self.g.en(e) != self.start for e in self.g.outs(v)):
                self.dominated.setdefault(v, r)
                self.update(v, q)
        return True


class LocalizedComponent:
    def __init__(self, g, start):
        self.g, self.start = g, start
        self.ends = {start}
        self.depth = {start: Rng(0, 0)}
        self.h2v = [(0, start)]               # multimap<size_t, VertexId> (insertion order inside a key)

    def is_end(self, v):
        return not any(self.g.en(e) in self.depth for e in self.g.outs(v))

    def add_vertex(self, v, rng):
        self.depth.setdefault(v, rng)
        self.h2v.append((rng.s, v))
        for e in self.g.ins(v):
            self.ends.discard(self.g.st(e))
        if self.is_end(v):
            self.ends.add(v)

    def all_edge_out(self, v):
        return not any(self.g.en(e) in self.depth for e in self.g.outs(v))

    def all_edge_in(self, v):
        return all(self.g.en(e) in self.depth for e in self.g.outs(v))

    def check_completeness(self):
        return all(v == self.start or self.all_edge_in(v) or self.all_edge_out(v) for v in self.depth)

    def needs_projection(self):
        for v in sorted(self.depth):
            if v == self.start:
                continue
            filt = [e for e in self.g.ins(v) if self.g.st(e) in self.depth]
            assert len(filt) == len(self.g.ins(v)), 'Strange component'
            if len(self.g.ins(v)) > 1:
                return True
        return False

    def contains_edge(self, e): return self.g.st(e) in self.depth and self.g.en(e) in self.depth
    def avg(self, v): return self.depth[v].s
    def avg_distances(self): return sorted({r.s for r in self.depth.values()})

    def on_height(self, h): return sorted({v for hh, v in self.h2v if hh == h})

    def induced_edges(self):
        out = set()
        for v in self.depth:
            for e in self.g.outs(v):
                if self.g.en(e) in self.depth:
                    out.add(e)
        return sorted(out)

    def contains_conjugate_vertices(self):
        seen = set()
        for v in sorted(self.depth):
            if v not in seen:
                seen.add(rc(v))
            else:
                return True
        return False

    def handle_delete_vertex(self, v):
        assert v not in self.ends
        if v in self.depth:
            d = self.depth[v].s
            del self.depth[v]
            for i, (h, x) in enumerate(self.h2v):
                if h == d and x == v:
                    del self.h2v[i]
                    return
            assert False

    def handle_split(self, old, n1, n2):
        g = self.g
        assert old != g.conj(old)
        s, t = g.st(old), g.en(old)
        if s in self.depth:
            assert t in self.depth and self.avg(t) > self.avg(s)
            nv = g.en(n1)
            r = self.depth[s].copy()
            r.shift(g.length(n1))
            self.depth.setdefault(nv, r)
            self.h2v.append((r.s, nv))

    def handle_glue(self, new, e1, e2):
        pass


class SkeletonTree:
    def __init__(self, g, comp, edges):
        self.g, self.edges = g, set(edges)
        self.vertices = set()
        for e in self.edges:
            self.vertices.add(g.st(e))
            self.vertices.add(g.en(e))

    def handle_delete_vertex(self, v):
        assert v not in self.vertices

    def handle_glue(self, new, e1, e2):
        if e2 in self.edges:
            self.edges.discard(e2)
            self.edges.add(new)

    def handle_split(self, old, n1, n2):
        if old in self.edges:
            self.edges.discard(old)
            self.vertices.add(self.g.en(n1))
            self.edges.add(n1)
            self.edges.add(n2)


class ComponentColoring:
    def __init__(self, g, comp):
        self.g, self.comp = g, comp
        self.cnt = len(comp.ends)
        assert self.cnt <= 63
        self.vc = {}
        for i, v in enumerate(sorted(comp.ends)):
            self.vc[v] = 1 << i
        for h, v in [x for _, x in sorted(enumerate(comp.h2v), key=lambda t: (t[1][0], t[0]), reverse=True)]:
            if v not in self.vc:
                self.vc[v] = self.count_color(v)

    def count_color(self, v):
        a = 0
        for e in self.g.outs(v):
            a |= self.color_e(e)
        return a

    def color_v(self, v):
        assert v in self.vc
        return self.vc[v]

    def color_e(self, e): return self.color_v(self.g.en(e))

    def count_primitive(self, c):
        n = sum(1 for sh in range(self.cnt) if c >> sh & 1)
        assert n > 0
        return n

    def any_primitive(self, c):
        for sh in range(self.cnt):
            if c >> sh & 1:
                return sh
        assert False

    @staticmethod
    def is_subset(sup, sub): return (sup | sub) == sup

    def handle_delete_vertex(self, v):
        self.vc.pop(v, None)

    def handle_glue(self, new, e1, e2):
        if self.comp.contains_edge(e1):
            assert self.comp.contains_edge(e2)
            assert self.is_subset(self.color_e(e2), self.color_e(e1))

    def handle_split(self, old, n1, n2):
        assert old != self.g.conj(old)
        if self.comp.contains_edge(old):
            v = self.g.en(n1)
            self.vc.setdefault(v, self.count_color(v))


class DSU:
    def __init__(self, n):
        self.p = list(range(n))
        self.sz = [1] * n

    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def unite(self, a, b):
        a, b = self.find(a), self.find(b)
        if a != b:
            if self.sz[a] < self.sz[b]:
                a, b = b, a
            self.p[b] = a
            self.sz[a] += self.sz[b]

    def set_size(self, x): return self.sz[self.find(x)]


class SkeletonTreeFinder:
    def __init__(self, g, comp, col):
        self.g, self.comp, self.col = g, comp, col
        self.levels = comp.avg_distances()
        self.cur = len(self.levels) - 1
        self.dsu = DSU(len(comp.ends))
        self.good_v, self.good_e = set(), set()
        self.next_edges, self.subtree = {}, {}
        for v in comp.ends:
            self.good_v.add(v)
            self.subtree[v] = 0

    def consistent(self, color):
        return self.dsu.set_size(self.dsu.find(self.col.any_primitive(color))) == self.col.count_primitive(color)

    def is_good_edge(self, e):
        end = self.g.en(e)
        if end not in self.good_v:
            return False
        return self.consistent(self.col.color_v(end))

    def update_partition(self, v):
        outs = self.g.outs(v)
        assert outs
        ds = self.dsu.find(self.col.any_primitive(self.col.color_e(outs[0])))
        for e in outs:
            self.dsu.unite(ds, self.dsu.find(self.col.any_primitive(self.col.color_e(e))))

    def is_good_vertex(self, v):
        if not self.consistent(self.col.color_v(v)):
            return False
        u = 0
        for e in self.g.outs(v):
            if e in self.good_e:
                u |= self.col.color_e(e)
        return self.col.color_v(v) == u

    def abs_cov(self, e): return int(self.g.cov(e) * self.g.length(e))

    def update_next(self, v):
        best_cov, best_alt = {}, {}
        for e in self.g.outs(v):
            if e in self.good_e:
                end = self.g.en(e)
                color = self.col.color_e(e)
                assert end in self.subtree
                if self.subtree[end] + self.abs_cov(e) >= best_cov.get(color, 0):
                    best_cov[color] = self.subtree[end] + self.abs_cov(e)
                    best_alt[color] = e
        self.next_edges[v] = sorted(set(best_alt.values()))
        self.subtree[v] = sum(best_cov.values())

    def tree_edges(self):
        ans, q = set(), [self.comp.start]
        while q:
            v = q.pop(0)
            if v not in self.next_edges:
                continue
            for e in self.next_edges[v]:
                ans.add(e)
                q.append(self.g.en(e))
        return ans

    def find_tree(self):
        g, comp = self.g, self.comp
        while self.cur >= 0:
            h = self.levels[self.cur]
            lv = comp.on_height(h)
            assert lv
            for v in lv:
                if v not in comp.ends:
                    for e in g.outs(v):
                        if self.is_good_edge(e):
                            self.good_e.add(e)
            for v in lv:
                if v not in comp.ends:
                    self.update_partition(v)
                    if self.is_good_vertex(v):
                        self.good_v.add(v)
                        self.update_next(v)
            self.cur -= 1
        return comp.start in self.good_v


def cbr_project(g, comp, col, tree, added_marker=None):
    """ComponentProjector::ProjectComponent (SplitComponent, then glue every edge of the split component to its tree edge)."""
    levels = comp.avg_distances()
    for e0 in comp.induced_edges():
        s, t = g.st(e0), g.en(e0)
        sd, ed = comp.avg(s), comp.avg(t)
        to_split = [h for h in levels if sd <= h <= ed]
        offset, e = sd, e0
        for curr in to_split:
            if curr == sd or curr == ed:
                continue
            pos = curr - offset
            if pos >= g.length(e):
                return False
            a, b = g.split_edge(e, pos)
            assert comp.avg(g.en(a)) == curr
            e, offset = b, curr
    # SmartSetIterator over the edges of the split component (add_new false: erased on deletion)
    items = set(comp.induced_edges())

    # edge deletions erase from the iterator: emulate through a queue object
    class EQ:
        add_new = False

        def push(self, e): pass

        def erase(self, e): items.discard(e)
    eq = EQ()
    g.queues.append(eq)
    try:
        while items:
            e = min(items)
            start_h, end_h = comp.avg(g.st(e)), comp.avg(g.en(e))
            color = col.color_e(e)
            target = None
            for v in comp.on_height(start_h):
                if v not in comp.ends:
                    for x in g.outs(v):
                        assert comp.avg(g.en(x)) == end_h
                        if x in tree.edges and col.is_subset(col.color_e(x), color):
                            target = x
                            break
                if target is not None:
                    break
            assert target is not None
            if target != e:
                glue_edges(g, e, target)
            items.discard(e)
    finally:
        g.queues.remove(eq)
    return True


class CbrAlgo:
    """ComplexBulgeRemover: PersistentProcessingAlgorithm<VertexId> without change tracking (fresh primary launch every run)."""

    def __init__(self, g, max_length, length_diff):
        self.g, self.max_length, self.length_diff = g, max_length, length_diff

    def finder(self, v):
        g = self.g
        comp = LocalizedComponent(g, v)
        dom = DominatedSetFinder(g, v, self.max_length)
        dom.fill()
        return LocalizedFinder(g, comp, dom.dominated, self.length_diff)

    def candidate(self, v):
        f = self.finder(v)
        while f.proceed_further():
            col = ComponentColoring(self.g, f.comp)
            if SkeletonTreeFinder(self.g, f.comp, col).find_tree():
                return True
        return False

    def inner_process(self, v):
        g = self.g
        f = self.finder(v)
        while f.proceed_further():
            comp = f.comp
            col = ComponentColoring(g, comp)
            tf = SkeletonTreeFinder(g, comp, col)
            if not tf.find_tree():
                continue
            tree = SkeletonTree(g, comp, tf.tree_edges())
            g.handlers = [comp, col, tree]
            try:
                ok = cbr_project(g, comp, col, tree)
            finally:
                g.handlers = []
            if not ok:
                continue
            return True, sorted(comp.depth, key=g.vkey)
        return False, []

    def run(self, primary=False, progress=1.0):
        g = self.g
        vq = set()
        for v in sorted(set(list(g.out) + list(g.inc))):
            if g.vertex_exists(v) and self.candidate(v):
                vq.add(v)
        g.vqueues.append(vq)
        n = 0
        while vq:
            v = min(vq, key=g.vkey)
            if g.vertex_exists(v):
                added = set()
                g.vqueues.append(added)
                ok, post = self.inner_process(v)
                g.vqueues.remove(added)
                if ok:
                    for p_p in post:
                        nb = set()
                        for e in list(g.ins(p_p)) + list(g.outs(p_p)):
                            nb.add(g.st(e))
                            nb.add(g.en(e))
                        for x in sorted(nb):
                            vq.add(x)
                        g.compress(p_p)
                    n += 1
                else:
                    for a in sorted(added, key=g.vkey):
                        g.compress(a)
            vq.discard(v)
        g.vqueues.remove(vq)
        STATS['Cbr'] = STATS.get('Cbr', 0) + n
        return n


class LocalizedFinder:
    """LocalizedComponentFinder."""
    EXIT_BOUND = 32

    def __init__(self, g, comp, dominated, length_diff):
        self.g, self.comp, self.dominated, self.length_diff = g, comp, dominated, length_diff
        self.interfering = set()

    def process_locality(self, v):
        g = self.g
        processed = [g.en(e) for e in g.outs(v) if g.en(e) in self.comp.depth]
        unprocessed = [g.en(e) for e in g.outs(v) if g.en(e) not in self.comp.depth]
        if processed:
            for w in unprocessed:
                if w in self.dominated:
                    self.interfering.add(w)
                else:
                    return False
        return True

    def add_with_backward_paths(self, v):
        g = self.g
        q = [v]
        while q:
            nv = q.pop(0)
            if not self.process_locality(nv):
                return False
            if nv not in self.comp.depth:
                assert v in self.dominated
                self.comp.add_vertex(nv, self.dominated[nv].copy())
                for e in g.ins(nv):
                    q.append(g.st(e))
        return True

    def closest(self):
        mn, ans = BIG, None
        for v in sorted(self.dominated):
            if v not in self.comp.depth and self.dominated[v].s < mn:
                mn, ans = self.dominated[v].s, v
        return ans

    def close_component(self):
        while self.interfering:
            v = min(self.interfering)
            self.interfering.discard(v)
            if not self.add_with_backward_paths(v):
                return False
        return True

    def proceed_further(self):
        g, comp = self.g, self.comp
        while True:
            nv = self.closest()
            if nv is None:
                return False
            self.interfering.add(nv)
            if not self.close_component():
                return False
            if comp.needs_projection():
                break
        assert not self.interfering and comp.check_completeness()
        for v in comp.ends:
            if comp.depth[v].size() > self.length_diff:
                return False
        for e in comp.induced_edges():
            if comp.avg(g.en(e)) <= comp.avg(g.st(e)):
                return False
        if comp.contains_conjugate_vertices():
            return False
        if len(comp.ends) > self.EXIT_BOUND:
            return False
        return True



def looped(fn, min_it, max_it, all_primary, first_primary):
    changed = True
    i = 0
    while i < max_it and (changed or i < min_it):
        changed = fn(all_primary or (first_primary and i == 0), 1.0) > 0
        i += 1


def simplify(g, k, rl, main_iter, ec_bound, mean_cov, trusted, cfg0, opt, gcp=None):
    """gcp = (pairs, gap closer options) when a paired-end library exists and gap_closer_enable is true."""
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
    if gcp and gcp[1]['beforeRaw']:
        g.clear_state()
        gap_close(g, gcp[0], gcp[1])                        # early_gapcloser, before RawSimplification
    g.clear_state()                                         # RawSimplification stage
    if cfg['init_clean']:
        T(OneShot(g, lambda e: g.conj(e) == e and g.length(e) <= k + 100 and le(g.cov(e), 1.0))).run(True)
        if initial:
            if cfg['init_tc']:
                T(TipClipper(g, [(max_tip_length(rl, k, 3.5), ec_bound, None)])).run(True)
            if cfg['init_ec']:
                T(ECRemover(g, k + 10, 2.0, False)).run(True)
            if cfg['init_ier']:
                ml = max(rl, 0)
                T(OneShot(g, lambda e: is_isolated(g, e) and (g.length(e) <= ml or (g.length(e) <= 0 and le(g.cov(e), 0))))).run(True)
    detach_all()
    if gcp and gcp[1]['beforeSimplify']:
        g.clear_state()
        gap_close(g, gcp[0], gcp[1])                        # early_gapcloser, between RawSimplification and Simplification
    g.clear_state()                                         # Simplification stage

    def mk_br():
        cfg = dict(cfg0, br_min_identity=opt.get('minIdentity', 0.0))
        return ParallelBulgeRemover(g, cfg, k, opt) if opt['parallel'] else BulgeRemover(g, cfg, k)
    tcs = [(max_tip_length(rl, k, 3.5), 1000000, 2.0), (max_tip_length(rl, k, 10.0), ec_bound, None)]
    tc, br = T(TipClipper(g, tcs)), T(mk_br())
    de = None
    if opt.get('deadEnd'):
        dcond, _, _ = parse_condition(g, opt['deadEnd'], rl, ec_bound)
        de = T(PredClipper(g, lambda e: dead_end_cond(g, e) and dcond(e)))
    ec = T(ECRemover(g, 2 * max_tip_length(rl, k, 5.0) - 1, ec_bound, True))

    def composite(primary, progress):
        return tc.run(primary, progress) + (de.run(primary, progress) if de else 0) + br.run(primary, progress) + ec.run(primary, progress)
    for i in range(10):
        composite(i == 0, (i + 1) / 10.0)
    looped(composite, 1, 10, False, True)
    g.compress_all()
    detach_all()
    if gcp and gcp[1]['afterSimplify']:
        g.clear_state()
        gap_close(g, gcp[0], gcp[1])                        # late_gapcloser, after Simplification
    g.clear_state()                                         # SimplificationCleanup stage
    # PostSimplification
    rce = [T(RelativeEC(g, opt['rcecMaxLength'], opt['rcecRatio']))] if opt['rcec'] else []
    topo = opt.get('topology') if main_iter else None
    ttc = None
    if topo:
        tb = max_tip_length(rl, k, topo['ttcCoeff'])
        ttc = T(PredClipper(g, lambda e: tip_condition(g, e) and g.length(e) <= tb
                            and uniq_plaus_check(g, e, lambda x, f: uniq_lb(g, x, topo['ttcUniq']),
                                                 lambda x, f: plaus_lb(g, x, 2 * topo['ttcPlaus'], topo['ttcPlaus'])), False))
    rccalgo = None
    if opt.get('rcc'):
        r = opt['rcc']
        if not gr(r['gap'], 1.0) or int(rl * r['tipCoeff']) < int(rl * r['lenCoeff']):
            VERIFY_FAIL[0] = True
        else:
            rccalgo = T(RccAlgo(g, dict(gap=r['gap'], lengthBound=int(rl * r['lenCoeff']), tipBound=int(rl * r['tipCoeff']), connecting=k + r['maxEc'],
                                        maxCov=(ec_bound * r['maxCovCoeff'] if ge(r['maxCovCoeff'], 0.0) else float('inf')), vertexLimit=r['maxVertex'])))
    redalgo = None
    if opt.get('red'):
        r = opt['red']

        def rcond(e):
            if r['uncond'] > 0 and red_cond(g, e, r['uncond'], 0):
                return True
            return red_cond(g, e, r['diff'], r['sum'])
        redalgo = T(RedAlgo(g, rcond))
    ctc = None
    if opt.get('ctc'):
        c = opt['ctc']
        _, _, mlb = parse_condition(g, c['cond'], rl, ec_bound)
        ctc = CtcAlgo(g, c['rel'], c['maxEdge'], mlb)
    cbralgo = CbrAlgo(g, int(k * opt['cbr']['maxRel']), opt['cbr']['maxDiff']) if opt.get('cbr') else None
    tc2 = T(TipClipper(g, tcs))
    ftc = None
    if opt.get('finalTc'):
        fcond, fits, _ = parse_condition(g, opt['finalTc'], rl, ec_bound)
        ftc = (T(PredClipper(g, lambda e: tip_condition(g, e) and fcond(e))), fits)
    br2 = T(mk_br())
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

    def run_ftc(primary, progress):
        if not ftc:
            return 0
        algo, its = ftc
        if its == 1:
            return algo.run(primary, progress)
        tot = 0
        for _ in range(its):                         # LoopedAlgorithm(algo, 1, its, force primary for all)
            n = algo.run(True, progress)
            tot += n
            if n == 0:
                break
        return tot

    def post(primary, progress):
        topo_n = 0
        if topo:
            topo_n = (1 if final_remove_erroneous(g, k, topo) else 0) + ttc.run(primary, progress)
        return (topo_n + sum(a.run(primary, progress) for a in rce) + (rccalgo.run(primary, progress) if rccalgo else 0) + (redalgo.run(primary, progress) if redalgo else 0) + (ctc.run(primary, progress) if ctc else 0) + (cbralgo.run(primary, progress) if cbralgo else 0) + tc2.run(primary, progress) + run_ftc(primary, progress) + br2.run(primary, progress)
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


def map_read(g, seq, k1, index):
    """BasicSequenceMapper::MapSequence: list of [edge, init_start, init_end, map_start, map_end]."""
    rngs = []
    if len(seq) < k1:
        return rngs

    def find(km, pos):
        if km not in index:
            return False
        e, off = index[km]
        if not rngs or rngs[-1][0] != e or pos != rngs[-1][2] or off + 1 < rngs[-1][4]:
            rngs.append([e, pos, pos + 1, off, off + 1])
        else:
            rngs[-1][2] = pos + 1
            rngs[-1][4] = off + 1
        return True

    def thread(km, pos):
        e, _, _, _, mend = rngs[-1]
        if mend < g.length(e):
            if g.E[e]['seq'][mend + k1 - 1] == km[k1 - 1]:
                rngs[-1][2] += 1
                rngs[-1][4] += 1
                return True
        else:
            for nx in sorted(g.outs(g.en(e))):
                if g.E[nx]['seq'][k1 - 1] == km[k1 - 1]:
                    rngs.append([nx, pos, pos + 1, 0, 1])
                    return True
        return False

    def process(km, pos, th):
        if th:
            if not thread(km, pos):
                find(g.substitute(km), pos)
                return False
            return True
        if km in g.kmap:
            find(g.substitute(km), pos)
            return False
        return find(km, pos)
    th = process(seq[:k1], 0, False)
    for i in range(k1, len(seq)):
        th = process(seq[i - k1 + 1:i + 1], i - k1 + 1, th)
    return rngs


def mismatch_correction(g, reads, rel=2.0):
    """MismatchCorrection::run = MismatchShallNotPass(gp, 2).ParallelStopAllMismatches(1) (projects/spades/mismatch_correction.cpp)."""
    k = g.k
    k1 = k + 1
    index = {}
    for e in sorted(g.E):
        sq = g.E[e]['seq']
        for off in range(len(sq) - k1 + 1):
            index.setdefault(sq[off:off + k1], (e, off))
    roots = {a: g.substitute(a) for a in g.kmap}              # KmerMapper::Normalize
    g.kmap.update(roots)
    cand = {}
    for frm, to in g.kmap.items():
        if to not in index:
            continue
        e, off = index[to]
        diff = [i for i in range(k1) if frm[i] != to[i]]
        quarters = [0, 0, 0, 0]
        for i in diff:
            quarters[i * 4 // k1] += 1
        if not diff or len(diff) > k1 // 3 or quarters[0] > k1 // 6 or quarters[3] > k1 // 6:
            continue
        cand.setdefault(e, set()).update(off + i for i in diff)
    if not cand:
        return 0
    stat = {}
    code = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
    for r0 in reads:
        for r in (r0, rc(r0)):
            rg = map_read(g, r, k1, index)
            if len(rg) != 1:
                continue
            e, i0, i1, m0, m1 = rg[0]
            if i1 - i0 != m1 - m0 or e not in cand:
                continue
            sq = g.E[e]['seq']
            ln = (i1 - i0) + k
            if sum(1 for i in range(ln) if r[i0 + i] != sq[m0 + i]) > k // 3:
                continue
            for i in range(ln):
                if m0 + i in cand[e]:
                    stat.setdefault(e, {}).setdefault(m0 + i, [0, 0, 0, 0])[code[r[i0 + i]]] += 1
    total = 0
    vpos = vertex_positions(g)
    for e in sorted(g.E):
        c = g.conj(e)
        # ConstEdgeBegin meets the edge of a pair whose start vertex has the lower id first; FindMismatches scans that strand
        first = e <= c if vpos is None else (vpos[g.st(e)], e) <= (vpos[g.st(c)], c)
        if not first or e not in stat or g.related(g.st(e), g.en(e)):
            continue
        sq = list(g.E[e]['seq'])
        i = k
        changed = False
        while i < g.length(e):
            nc = stat[e].get(i, [0, 0, 0, 0])
            best = 0
            for j in range(1, 4):
                if nc[j] > nc[best]:
                    best = j
            if nc[best] > rel * nc[code[g.E[e]['seq'][i]]] + 1.0:
                sq[i] = 'ACGT'[best]
                changed = True
                total += 1
                i += k
            i += 1
        if changed:
            g.E[e]['seq'] = ''.join(sq)
            if c != e:
                g.E[c]['seq'] = rc(g.E[e]['seq'])
    return total


DEFAULT_CFG = dict(br_len_coeff=3.0, br_add=100, br_max_cov=1000.0, br_rel=1.1, br_delta=3,
                   br_rel_delta=0.1, br_max_edges=1000, br_dij=3000,
                   init_clean=True, init_early_only=False, init_activation=10.0, init_ier=True, init_tc=True, init_ec=True)
CAREFUL_CFG = dict(DEFAULT_CFG, br_rel=0.5, init_early_only=True, init_activation=-1.0, init_ier=False, init_tc=False, init_ec=False)   # careful_mode.info: tip_condition "" / ec_condition "" (R16-WP10, F1391)
DEFAULT_OPT = dict(correctMismatches=False, parallel=True, bufSize=10000, bufCovDiff=2.0, bufCovRelDiff=0.2, smallBuf=1000, disruptSc=True, maxRepeat=8000,
                   useCovThr=False, covThr=10.0, rcec=False, rcecMaxLength=30, rcecRatio=0.5, earlyTc=False, earlyTcBound=None, minIdentity=0.0,
                   hec=False, hecUniqueness=1500, hecUnreliability=4.0, hecRelative=5.0,
                   finalBr=False, subspeciesBr=False, lcer=False, lcerThreshold=0.0)


DEFAULT_GC = dict(enabled=True, minInt=10, weight=2.0, maxDist=5000, avoidRc=True, beforeRaw=True, beforeSimplify=False, afterSimplify=True)


def count_kp1(reads, k):
    cnt = {}
    for r in reads:
        for i in range(len(r) - k):
            w = r[i:i + k + 1]
            c = min(w, rc(w))
            cnt[c] = cnt.get(c, 0) + (2 if w == rc(w) else 1)     # a reverse-complement palindrome is counted on both strands (F2700)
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



# ------------------------------------------------------------------ R9-WP3: GapCloser (projects/spades/gap_closer.cpp)
class TipIndex:
    """EdgeIndex<Graph> refilled with the tip-area edges: only the minimal (k+1)-mers are stored with (edge, offset); a lookup of the other strand returns the conjugate entry."""
    def __init__(self, g, edges, k1):
        self.g, self.k1, self.d = g, k1, {}
        for e in edges:
            sq = g.E[e]['seq']
            for off in range(len(sq) - k1 + 1):
                km = sq[off:off + k1]
                if km <= rc(km):
                    self.d.setdefault(km, (e, off))

    def __contains__(self, km):
        return min(km, rc(km)) in self.d

    def __getitem__(self, km):
        e, off = self.d[min(km, rc(km))]
        if km <= rc(km):
            return (e, off)
        return (self.g.conj(e), self.g.length(e) - off - 1)


class PairedInfoIndex:
    """PairedIndex over PairedBuffer: pair (e1, e2) and its conjugate pair (conj e2, conj e1) share one histogram; Get(e) lists the second edges in ascending id order."""
    def __init__(self, g):
        self.g, self.store = g, {}

    def conj_pair(self, a, b):
        return (self.g.conj(b), self.g.conj(a))

    def add_raw(self, e1, e2, w=1.0):
        sp = (e1, e2)
        cp = self.conj_pair(e1, e2)
        ip = min(sp, cp)                                    # the filler adds the smaller of the pair and its conjugate
        mn, mx = (ip, self.conj_pair(*ip)) if ip < self.conj_pair(*ip) else (self.conj_pair(*ip), ip)
        selfconj = ip[0] == self.g.conj(ip[1])
        h = self.store.setdefault(mn[0], {}).get(mn[1])
        if h is None:
            h = self.store[mn[0]][mn[1]] = [0.0]
            if not selfconj:
                self.store.setdefault(mx[0], {})[mx[1]] = h
        h[0] += w * (2 if selfconj else 1)

    def get(self, e):
        return [(e2, self.store[e][e2][0]) for e2 in sorted(self.store.get(e, {}))]


def prepare_tip_map(g, max_dist):
    m = {}
    for edge in sorted(g.E):
        if g.out.get(g.en(edge)):                           # !IsDeadEnd(EdgeEnd(edge))
            continue
        m.setdefault(edge, edge)
        stack = [(edge, 0)]
        while stack:
            cur, dist = stack.pop()
            start = g.st(cur)
            dist += g.length(cur)
            if len(g.out.get(start, ())) != 1 or dist > max_dist:
                continue
            for e in g.ins(start):
                m.setdefault(e, edge)
                stack.append((e, dist))
    return m


def gap_process_pair(g, first, second, gc):
    """GapCloser::ProcessPair with hamming_dist_bound 0 (HandlePositiveHammingDistanceCase is unreachable: every candidate overlap with a mismatch is skipped)."""
    k, mi = g.k, gc['minInt']
    if gc['avoidRc'] and (first == g.conj(second) or first == second):
        return False
    s1, s2 = g.E[first]['seq'], g.E[second]['seq']
    for gap in range(1, k - mi + 1):
        ov = k - gap
        a, b = (s1[len(s1) - ov:] if ov else ''), s2[:ov]
        if sum(1 for x, y in zip(a, b) if x != y) > 0:      # LimitedHammingDistance(.., bound 0) > bound
            continue
        counts = {c: a.count(c) for c in 'ACGT'}
        curm = max(counts.values())
        den = (k - mi - 1) & 0xFFFFFFFFFFFFFFFF             # size_t arithmetic of `k_ - min_intersection_ - 1`
        ratio = 0.8 + 0.2 * (gap - 1) / den if den else float('nan')
        if gr(float(curm), ratio * ov):                     # low-complexity overlap: give up on this pair
            return False
        assert ov != k
        new_seq = s1[len(s1) - k:] + s2[ov:k]
        n = g.add_pair(g.en(first), g.st(second), new_seq, 0)
        g.fire_add(n)
        return True
    return False


class Libs(list):
    """Several paired-end libraries (R10-WP13): GapClosing::run loops over the PairedEnd libraries, clearing the tip paired index per library (StartProcessLibrary) and closing the gaps
    after each one. Each element is a list of (mate1, mate2) pairs on one strand."""


def gap_close(g, pairs, gc):
    """GapClosing::run: pairs = [(mate1, mate2)] already on one strand for one paired-end library, or Libs([...]) for several (the stage runs once per library, in order)."""
    if isinstance(pairs, Libs):
        return sum(gap_close(g, lib, gc) for lib in pairs)
    k1 = g.k + 1
    tips = prepare_tip_map(g, gc['maxDist'])
    if not tips:
        return 0
    edges = []
    for e in sorted(tips):
        edges.append(e)
        if g.conj(e) not in tips:
            edges.append(g.conj(e))
    index = TipIndex(g, edges, k1)
    pii = PairedInfoIndex(g)
    for r1, r2 in pairs:
        p1, p2 = map_read(g, r1, k1, index), map_read(g, r2, k1, index)
        for a in p1:
            if a[0] not in tips:
                continue
            for b in p2:
                it = tips.get(g.conj(b[0]))
                if it is None:
                    continue
                pii.add_raw(tips[a[0]], g.conj(it))
    assert gc['minInt'] < g.k, 'VERIFY(min_intersection_ < g_.k())'
    filled = 0
    cur = -1
    while True:                                             # SmartEdgeIterator: ascending ids, added edges are visited too
        nxt = [e for e in g.E if e > cur]
        if not nxt:
            break
        first = cur = min(nxt)
        for second, w in pii.get(first):
            if first == second:
                continue
            if g.out.get(g.en(first)) or g.inc.get(g.st(second)):
                continue
            if w < gc['weight'] and gc['weight'] - w > EPS:  # math::ls(point.weight, weight_threshold)
                continue
            if gap_process_pair(g, first, second, gc):
                filled += 1
                break
    g.compress_all()
    STATS['gapclose'] = STATS.get('gapclose', 0) + filled
    return filled


LAST_GRAPH = [None]                                       # the graph of the last k after the whole pipeline (R10-WP13: the input of the PairInfoCount transcription)


def spades(reads, ks, ec_bound=None, mean_cov=None, careful=False, opt=None, fit_fn=None, pairs=None, driver=False):
    """driver=True: the per-k substitutions of spades.py (spades_iteration_stage.py, R10-WP13 F920): gap_closer_enable only for the last k or k >= 55, correct_mismatches only for the last k."""
    cfg = CAREFUL_CFG if careful else DEFAULT_CFG
    opt = dict(DEFAULT_OPT, **opt) if opt else DEFAULT_OPT           # rows of the earlier corpora store a subset of the keys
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
        gcp = None
        last = idx == len(ks) - 1
        # gap_closer_enable of this k decides the early tip clipper with or without a paired library (construction.cpp: early_tc.enable && !gap_closer_enable, F1221)
        gc_k = opt.get('gc', DEFAULT_GC)['enabled'] and (not driver or last or k >= 55)
        if pairs is not None and gc_k:
            gcp = (pairs, opt.get('gc', DEFAULT_GC))
        early = None
        if opt.get('earlyTc') and not gc_k:
            early = opt['earlyTcBound'] if opt.get('earlyTcBound') is not None else rl - k
        g, sk = build_graph(k, counts, contigs, early)
        skipped |= sk
        simplify(g, k, rl, idx == len(ks) - 1, eb, mc, tr, cfg, opt, gcp)
        if opt.get('correctMismatches') and (not driver or last):
            STATS['mismatch'] = STATS.get('mismatch', 0) + mismatch_correction(g, reads)
        contigs = sorted(g.E[e]['seq'] for e in g.E if e <= g.conj(e))
        LAST_GRAPH[0] = g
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


REUSE = [None]    # regen: an iterator over the rows of an earlier corpus; gen / gen_r7 / gen_r9 then recompute every expected value for exactly these cases


def reused_case(with_lib=False):
    row = next(REUSE[0])
    opt = dict(row.get('options', {}))
    if opt.get('earlyTc') and 'gc' not in opt and not with_lib:
        opt['gc'] = dict(DEFAULT_GC, enabled=False)          # the early tip clipper is built only with gap_closer_enable false (construction.cpp, F1221)
    t = (row.get('genome', ''), row['reads'], row['ks'], row['ecBound'], row['meanCoverage'], row['careful'], opt)
    return t + (row['library'], row['kind']) if with_lib else t


def sim_case(rng, big=False, extras=False, hec=False, mm=False, topo=False, red_mode=False, ctc_mode=False):
    glen = rng.randint(6000, 9000) if big else rng.randint(220, 420)
    genome = ''.join(rng.choice('ACGT') for _ in range(glen))
    if rng.random() < 0.6:                         # repeat
        rl = rng.randint(14, 30)
        a = rng.randint(0, glen // 2 - rl)
        b = rng.randint(glen // 2, glen - rl)
        genome = genome[:b] + genome[a:a + rl] + genome[b + rl:]
    if topo:                                         # one more (longer) repeat: a cross-link between unique flanks
        rl2 = rng.randint(20, 60)
        a2 = rng.randint(0, glen // 2 - rl2)
        b2 = rng.randint(glen // 2, glen - rl2)
        genome = genome[:b2] + genome[a2:a2 + rl2] + genome[b2 + rl2:]
    if topo and rng.random() < 0.7:                  # inverted repeat v T rc(v) (thorn / hidden EC topology)
        v = ''.join(rng.choice('ACGT') for _ in range(rng.randint(18, 45)))
        t = ''.join(rng.choice('ACGT') for _ in range(rng.randint(0, 70)))
        a = ''.join(rng.choice('ACGT') for _ in range(rng.randint(30, 140)))
        b = ''.join(rng.choice('ACGT') for _ in range(rng.randint(30, 140)))
        genome = a + v + t + rc(v) + b
        glen = len(genome)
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
    if topo:
        cov = rng.choice([8, 12, 16, 22])
        err = rng.choice([0.004, 0.01, 0.02, 0.03])
    if ctc_mode:
        cov = rng.choice([10, 14, 20, 30])
        err = rng.choice([0.03, 0.05, 0.08])
    if red_mode:
        cov = rng.choice([20, 30, 40])
        err = rng.choice([0.01, 0.02, 0.04])
    if mm:
        cov = rng.choice([8, 10, 14, 20, 30])
        err = rng.choice([0.05, 0.08, 0.1, 0.12])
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
    ks = rng.choice([[13], [15], [11, 17], [15, 21], [15, 23], [13, 19, 25]] if mm else kopt)
    ks = [k for k in ks if k < rlen] or [11]
    if big:
        ecb, mean = 0.0, 0.0
    else:
        ecb = rng.choice([None, None, 0.0, 2.0, 3.0, 5.0])
        mean = rng.choice([None, 0.0, 0.0, float(cov)])
    careful = rng.random() < 0.1
    opt = dict(DEFAULT_OPT)
    if ctc_mode:
        ecb = rng.choice([0.0, 1.0, 2.0])
        mean = rng.choice([0.0, float(cov)])
        opt['ctc'] = dict(rel=rng.choice([-1.0, -1.0, 0.5, 1.0, 3.0]), maxEdge=rng.choice([30, 100, 300]), cond=rng.choice(['{ tc_lb 3.5 }', '{ tc_lb 10 }', '{ lb 120 }', '{ rl 2.0 cb 100 } { tc_lb 3.5 }']))
        opt['parallel'] = rng.random() < 0.7
        opt['correctMismatches'] = rng.random() < 0.3
        if rng.random() < 0.3:
            opt['red'] = dict(diff=rng.choice([2.0, 5.0]), sum=rng.choice([0, 60]), uncond=rng.choice([0.0, 3.0]))
        return genome, reads, ks, ecb, mean, careful, opt
    if topo:
        ecb = rng.choice([2.0, 3.0, 5.0, 8.0, 12.0])
        mean = rng.choice([0.0, float(cov)])
        opt['correctMismatches'] = rng.random() < 0.3
        opt['parallel'] = rng.random() < 0.7
        opt['smallBuf'] = rng.choice([1, 3, 1000])
        opt['disruptSc'] = rng.random() < 0.8
        opt['maxRepeat'] = rng.choice([8, 8000])
        if rng.random() < 0.85:
            opt['topology'] = dict(tecMaxEc=rng.choice([100, 200, 400]), tecUniq=rng.choice([20, 40, 80, 1500]), tecPlaus=rng.choice([10, 30, 60, 200]),
                                   trecMaxEc=rng.choice([100, 200, 400]), trecUniq=rng.choice([20, 40, 80, 1500]), trecUnreliable=rng.choice([2.5, 5.0, 10.0, 30.0]),
                                   isecMaxEc=rng.choice([100, 300]), isecUniq=rng.choice([20, 40, 1500]), isecSpan=rng.choice([200, 1000, 15000]),
                                   ttcCoeff=rng.choice([3.5, 10.0, 30.0]), ttcPlaus=rng.choice([20, 60, 250]), ttcUniq=rng.choice([20, 40, 1500]))
        if red_mode:
            if rng.random() < 0.7:
                opt['ctc'] = dict(rel=rng.choice([-1.0, -1.0, 0.5, 1.0, 3.0]), maxEdge=rng.choice([30, 100, 300]), cond=rng.choice(['{ tc_lb 3.5 }', '{ tc_lb 10 }', '{ lb 120 }', '{ rl 2.0 cb 100 } { tc_lb 3.5 }']))
            ecb = rng.choice([0.0, 0.0, 1.0, 2.0])
            opt['red'] = dict(diff=rng.choice([1.5, 2.0, 3.0, 5.0, 20.0]), sum=rng.choice([0, 20, 60, 150, 10000]), uncond=rng.choice([0.0, 0.0, 2.0, 4.0, 8.0]))
            if rng.random() < 0.4:
                opt['topology'] = None
        if rng.random() < 0.55:
            opt['finalTc'] = rng.choice(['{ tc_lb 3.5 }', '{ tc_lb 10, cb auto }', '{ tc_lb 3.5, cb 1000000, rctc 2.0 } { tc_lb 10., cb auto }',
                                         'loop 3 { rl 1.0 cb 5 }', '{ ec_lb 20 icb 4 }', '{ lb 30 rctc 1.0 }', '{ rlmk 2.0 cb auto } { to_ec_lb 5 cb 3 }', '{ disabled }'])
        if rng.random() < 0.4:
            opt['deadEnd'] = rng.choice(['{ tc_lb 3.5 }', '{ lb 60 cb auto }', '{ tc_lb 10, cb 4 }', '{ ec_lb 40 rctc 3.0 }'])
        return genome, reads, ks, ecb, mean, careful, opt
    if mm:
        opt['correctMismatches'] = True
        ecb = rng.choice([None, None, 0.0, 2.0, 3.0])
        mean = rng.choice([None, 0.0, float(cov)])
        opt['parallel'] = rng.random() < 0.7
        opt['smallBuf'] = rng.choice([1, 3, 1000])
        opt['disruptSc'] = rng.random() < 0.85
        return genome, reads, ks, ecb, mean, careful, opt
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
        if opt['earlyTc']:
            opt['gc'] = dict(DEFAULT_GC, enabled=False)       # the early tip clipper is built only with gap_closer_enable false (construction.cpp)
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


def mutate_window(rng, seq, pos, nsnp, spread, indel=False):
    """A haplotype of seq that differs in nsnp positions within [pos, pos+spread) (and, if indel, one 1-3 base deletion between them)."""
    ps = sorted(rng.sample(range(pos, pos + spread), nsnp))
    out = list(seq)
    for q in ps:
        out[q] = rng.choice([c for c in 'ACGT' if c != seq[q]])
    h = ''.join(out)
    if indel:
        q = rng.choice(ps)
        h = h[:q] + h[q + rng.randint(1, 3):]
    return h


def sample_reads(rng, haps, weights, rlen, nreads, err):
    reads = []
    for _ in range(nreads):
        h = rng.choices(haps, weights)[0]
        p = rng.randint(0, len(h) - rlen)
        r = h[p:p + rlen]
        if rng.random() < 0.5:
            r = rc(r)
        if err:
            r = ''.join(rng.choice('ACGT'.replace(ch, '')) if rng.random() < err else ch for ch in r)
        reads.append(r)
    return reads


def chimeric_reads(rng, genome, rlen, n):
    """Reads that jump from one position of the genome to another (a junction without shared sequence)."""
    reads = []
    for _ in range(n):
        a, b = rng.randint(0, len(genome) - rlen), rng.randint(0, len(genome) - rlen)
        cut = rng.randint(rlen // 3, 2 * rlen // 3)
        r = genome[a:a + cut] + genome[b + cut:b + rlen]
        reads.append(rc(r) if rng.random() < 0.5 else r)
    return reads


def sim_case_r7(rng, kind):
    """R7-WP1 cases. kind 'cbr': several haplotypes that differ in a cluster of close SNPs (complex bulges); 'rcc': the same with minor haplotypes at
    4-30 % weight between well covered flanks (relatively low covered components); 'mfec': chimeric reads (short bridges between unique paths) and
    the topology block with mfec enabled. Every row may carry the options of the other two features as well."""
    glen = rng.randint(150, 260) if kind != 'mfec' else rng.randint(260, 420)
    genome = ''.join(rng.choice('ACGT') for _ in range(glen))
    rlen = rng.choice([40, 50, 60]) if kind == 'mfec' else rng.choice([40, 50])
    ks = rng.choice([[13], [15], [17], [11], [11, 17], [13, 19], [15, 21]]) if kind != 'mfec' else rng.choice([[13], [15], [21], [11, 17], [15, 21], [13, 19]])
    ks = [k for k in ks if k < rlen] or [11]
    haps, weights = [genome], [1.0]
    cov = rng.choice([20, 40]) if kind == 'cbr' else rng.choice([40, 60]) if kind == 'rcc' else rng.choice([20, 30, 40])
    err = rng.choice([0.0, 0.0, 0.003, 0.01])
    chim = 0
    opt = dict(DEFAULT_OPT)
    opt['parallel'] = rng.random() < 0.7
    opt['correctMismatches'] = rng.random() < 0.3
    opt['smallBuf'] = rng.choice([1, 3, 1000])
    ecb = rng.choice([0.0, 0.0, 2.0, 3.0])
    mean = rng.choice([0.0, float(cov)])
    if kind in ('cbr', 'rcc'):
        pos = rng.randint(30, glen - 60)
        ps = sorted(rng.sample(range(pos, pos + rng.choice([8, 12, 16])), rng.randint(2, 4)))
        alts = {q: rng.choice([c for c in 'ACGT' if c != genome[q]]) for q in ps}
        for _ in range(rng.randint(2, 5) if kind == 'cbr' else rng.randint(1, 4)):
            sub = [q for q in ps if rng.random() < (0.5 if kind == 'cbr' else 0.6)] or [ps[0]]
            o = list(genome)
            for q in sub:
                o[q] = alts[q]
            h = ''.join(o)
            if kind == 'cbr' and rng.random() < 0.12:       # a deletion makes the path lengths differ (a range wider than one point)
                q = rng.choice(ps)
                h = h[:q] + h[q + rng.randint(1, 2):]
            if h not in haps:
                haps.append(h)
                weights.append(rng.uniform(0.6, 1.4) if kind == 'cbr' else rng.choice([0.04, 0.08, 0.15, 0.3]))
        if kind == 'cbr' and rng.random() < 0.3:             # a second cluster
            pos2 = rng.randint(30, glen - 60)
            if abs(pos2 - pos) > 40:
                q2 = rng.randint(pos2, pos2 + 6)
                alt2 = rng.choice([c for c in 'ACGT' if c != genome[q2]])
                for idx in range(len(haps)):
                    if rng.random() < 0.5:
                        haps[idx] = haps[idx][:q2] + alt2 + haps[idx][q2 + 1:] if len(haps[idx]) == glen else haps[idx]
    else:
        chim = rng.choice([4, 8, 16])
        ecb = rng.choice([0.0, 0.0, 1.0])
        mean = rng.choice([0.0, float(cov)])
        if rng.random() < 0.5:
            pos = rng.randint(20, glen - 40)
            haps.append(mutate_window(rng, genome, pos, 2, 10))
            weights = [1.0, 0.5]
    extra_p = 0.12 if kind == 'rcc' else 0.3
    if kind == 'cbr' or rng.random() < extra_p:
        opt['cbr'] = dict(maxRel=rng.choice([5.0, 5.0, 5.0, 3.0, 8.0]), maxDiff=rng.choice([5, 5, 0, 2, 12]))
    if kind == 'rcc':
        ecb = rng.choice([0.0, 0.0, 0.0, 1.0])               # the coverage-bound removers would take the minor haplotypes first
    if kind == 'rcc' or rng.random() < extra_p:
        if rng.random() < 0.8:
            opt['rcc'] = dict(gap=rng.choice([2.0, 3.0, 5.0]), lenCoeff=rng.choice([2.0, 3.0]), tipCoeff=rng.choice([3.0, 5.0]),
                              maxVertex=rng.choice([30, 100]), maxEc=rng.choice([30, 100]), maxCovCoeff=rng.choice([-1.0, -1.0, -1.0, 100.0]))
        else:
            opt['rcc'] = dict(gap=rng.choice([1.5, 5.0]), lenCoeff=rng.choice([0.5, 2.0]), tipCoeff=rng.choice([3.0, 8.0]),
                              maxVertex=rng.choice([30, 6]), maxEc=rng.choice([30, 5]), maxCovCoeff=rng.choice([2.0, 0.5, -1.0]))
        if opt['rcc']['tipCoeff'] < opt['rcc']['lenCoeff']:
            opt['rcc']['tipCoeff'] = opt['rcc']['lenCoeff']
    if kind == 'rcc' and rng.random() < 0.12:
        opt['rcec'] = True
        opt['rcecMaxLength'] = rng.choice([30, 100])
        opt['rcecRatio'] = rng.choice([0.5, 1.0])
    if rng.random() < extra_p * 0.7:
        opt['red'] = dict(diff=rng.choice([2.0, 5.0]), sum=rng.choice([0, 60]), uncond=rng.choice([0.0, 3.0]))
    if rng.random() < extra_p * 0.7:
        opt['ctc'] = dict(rel=rng.choice([-1.0, 0.5, 3.0]), maxEdge=rng.choice([30, 100]), cond=rng.choice(['{ tc_lb 3.5 }', '{ tc_lb 10 }']))
    if kind == 'mfec' or rng.random() < extra_p:
        opt['topology'] = dict(tecMaxEc=rng.choice([100, 200]), tecUniq=rng.choice([40, 80, 1500]), tecPlaus=rng.choice([10, 30, 60]),
                               trecMaxEc=rng.choice([100, 200]), trecUniq=rng.choice([40, 80, 1500]), trecUnreliable=rng.choice([2.5, 5.0]),
                               isecMaxEc=rng.choice([100, 300]), isecUniq=rng.choice([40, 1500]), isecSpan=rng.choice([200, 15000]),
                               ttcCoeff=rng.choice([3.5, 10.0]), ttcPlaus=rng.choice([20, 60]), ttcUniq=rng.choice([40, 1500]))
        opt['topology']['mfec'] = dict(maxEc=rng.choice([10, 20, 30, 60]), uniq=rng.choice([60, 120, 200, 1500]), plaus=rng.choice([40, 80, 100, 200]))
        m = opt['topology']['mfec']
        if m['plaus'] > m['uniq']:
            m['plaus'] = m['uniq']
    nreads = max(8, int(cov * glen / rlen))
    reads = sample_reads(rng, haps, weights, rlen, nreads, err)
    if chim:
        reads += chimeric_reads(rng, genome, rlen, int(chim * nreads / 40) + 2)
    careful = rng.random() < (0.03 if kind == 'rcc' else 0.08)
    return genome, reads, ks, ecb, mean, careful, opt


FIRED = {}


def gen(seed, n, out, nbig=0, extras=False, hec=False, mm=False, topo=False, red_mode=False, ctc_mode=False):
    import spades_covmodel_oracle as cm
    rng = random.Random(seed)
    rows = []
    total = n + nbig
    while len(rows) < total:
        big = len(rows) >= n
        VERIFY_FAIL[0] = False
        if REUSE[0] is not None:
            genome, reads, ks, ecb, mean, careful, opt = reused_case()
        else:
            genome, reads, ks, ecb, mean, careful, opt = sim_case(rng, big, extras, hec, mm, topo or red_mode, red_mode, ctc_mode)
            if big:
                opt = dict(DEFAULT_OPT)
        STATS.clear()
        exp, sk = spades(reads, ks, ecb, mean, careful, opt, cm.fit)
        if sk or VERIFY_FAIL[0]:
            assert REUSE[0] is None, 'regen: the case was accepted once and is now skipped'
            continue
        for kk, vv in STATS.items():
            FIRED[kk] = FIRED.get(kk, 0) + (1 if vv else 0)
        single, _ = spades(reads, [ks[0]], ecb, mean, careful, opt, cm.fit)
        extra = {}
        if topo or red_mode or ctc_mode:
            off = dict(opt, topology=None, finalTc='', deadEnd='', red=None, ctc=None)
            extra['expectedNoTopology'] = spades(reads, ks, ecb, mean, careful, off, cm.fit)[0]
        if red_mode:
            extra['expectedNoRed'] = spades(reads, ks, ecb, mean, careful, dict(opt, red=None), cm.fit)[0]
        if ctc_mode:
            extra['expectedNoCtc'] = spades(reads, ks, ecb, mean, careful, dict(opt, ctc=None), cm.fit)[0]
        if mm:
            off = dict(opt, correctMismatches=False)
            extra['expectedNoMm'] = spades(reads, ks, ecb, mean, careful, off, cm.fit)[0]
        sub = all(c in genome or rc(c) in genome for c in exp)
        rows.append(dict(id=len(rows), genome=genome if not big else '', reads=reads, ks=ks, ecBound=ecb, meanCoverage=mean, careful=careful,
                         options=opt, expected=exp, substrings=sub, n50=n50(exp), n50Single=n50(single), **extra))
    with open(out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r) + '\n')
    print('cases where each algorithm triggered:', FIRED)
    print('rows', len(rows), 'substring-ok', sum(r['substrings'] for r in rows),
          'n50>=single', sum(r['n50'] >= r['n50Single'] for r in rows))


R7_KEYS = {'cbr': 'Cbr', 'rcc': 'RccAlgo', 'mfec': 'MaxFlow'}


def gen_r7(seed, n, out, kind):
    """R7-WP1 corpus: rows where the feature fires are always kept, the others with probability 0.35 (0.2 for rcc, which fires rarely). Every row carries `expected` and, for each of the
    three features that is on, `expectedNo<Feature>` (that feature off, everything else on) and `fires` (the number of times each fired)."""
    import spades_covmodel_oracle as cm
    sys.setrecursionlimit(100000)
    rng = random.Random(seed)
    keep = random.Random(seed + 7)
    rows = []
    while len(rows) < n:
        genome, reads, ks, ecb, mean, careful, opt = reused_case() if REUSE[0] is not None else sim_case_r7(rng, kind)
        VERIFY_FAIL[0] = False
        STATS.clear()
        try:
            exp, sk = spades(reads, ks, ecb, mean, careful, opt, cm.fit)
        except (AssertionError, ZeroDivisionError):
            assert REUSE[0] is None, 'regen: the case was accepted once and now fails'
            continue
        if sk or VERIFY_FAIL[0]:
            assert REUSE[0] is None, 'regen: the case was accepted once and is now skipped'
            continue
        fires = {k: STATS.get(v, 0) for k, v in R7_KEYS.items()}
        if REUSE[0] is None and not fires[kind] and keep.random() >= (0.2 if kind == 'rcc' else 0.35):
            continue
        extra = {}
        for kd in R7_KEYS:
            if kd == 'cbr' and opt.get('cbr'):
                extra['expectedNoCbr'] = spades(reads, ks, ecb, mean, careful, dict(opt, cbr=None), cm.fit)[0]
            if kd == 'rcc' and opt.get('rcc'):
                extra['expectedNoRcc'] = spades(reads, ks, ecb, mean, careful, dict(opt, rcc=None), cm.fit)[0]
            if kd == 'mfec' and opt.get('topology') and opt['topology'].get('mfec'):
                extra['expectedNoMfec'] = spades(reads, ks, ecb, mean, careful, dict(opt, topology=dict(opt['topology'], mfec=None)), cm.fit)[0]
        rows.append(dict(id=len(rows), kind=kind, genome=genome, reads=reads, ks=ks, ecBound=ecb, meanCoverage=mean, careful=careful, options=opt,
                         expected=exp, fires=fires, **extra))
    with open(out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r) + '\n')
    fired = sum(1 for r in rows if r['fires'][kind])
    changed = sum(1 for r in rows if ('expectedNo' + kind.capitalize()) in r and r['expected'] != r['expectedNo' + kind.capitalize()])
    print(kind, 'rows', len(rows), 'fired', fired, 'changes the contigs', changed,
          'multi-k', sum(len(r['ks']) > 1 for r in rows), 'careful', sum(r['careful'] for r in rows))


def sim_case_paired(rng, kind):
    """R9-WP3 cases (GapCloser): a genome of 1-3 coverage holes (segments overlapping by ov < k bases, so every junction is two dead-end tips), paired reads whose mates
    straddle the holes (0-10 spanning pairs per hole against weight_threshold), in-segment pairs and noise pairs. kind: 'span' (random overlaps), 'lowc' (homopolymer
    overlap: the complexity check), 'palin' (palindromic overlap with a mis-declared orientation: tip and its own conjugate, avoid_rc_connections), 'ff' (library orientations)."""
    ks = rng.choice([[13], [15], [17], [21], [11], [11, 17], [13, 19], [15, 21], [17, 25], [15]])
    rl = rng.choice([36, 40, 50])
    ks = [k for k in ks if k + 6 < rl] or [13]
    basek = rng.choice(ks)
    orient = 'fr'
    declared = 'fr'
    if kind == 'ff':
        orient = rng.choice(['fr', 'rf', 'ff', 'rr'])
        declared = orient
    if kind == 'palin':
        declared = 'ff'                      # FR reads declared as the same strand: the second mate maps onto the conjugate of the tip
    opt = dict(DEFAULT_OPT)
    opt['parallel'] = rng.random() < 0.7
    opt['correctMismatches'] = rng.random() < 0.2
    opt['smallBuf'] = rng.choice([1, 3, 1000])
    mi = rng.choice([10, 10, 10, 8, 5, 3, 0])
    mi = min(mi, min(ks) - 1)
    gc = dict(DEFAULT_GC, minInt=mi, weight=rng.choice([2.0, 2.0, 2.0, 1.0, 3.0, 5.0, 0.0]), maxDist=rng.choice([5000, 5000, 5000, 60, 10, 200]),
              avoidRc=rng.random() < 0.8 if kind != 'palin' else rng.random() < 0.3)
    pos = rng.choice([(True, False, True)] * 6 + [(False, False, True)] * 2 + [(True, False, False)] * 2 + [(False, True, True)] * 3 + [(False, True, False)] + [(False, False, False)])
    gc['beforeRaw'], gc['beforeSimplify'], gc['afterSimplify'] = pos
    if rng.random() < 0.05:
        gc['enabled'] = False
    opt['gc'] = gc
    if rng.random() < 0.1:
        opt['earlyTc'] = True
    cov = rng.choice([20, 30, 40])
    err = rng.choice([0.0, 0.0, 0.004, 0.01])
    ng = rng.choice([1, 1, 2, 3])
    segs = []
    genome = ''
    a = 0
    ovs = []
    for i in range(ng + 1):
        ln = rng.randint(100, 170)
        if i == 0:
            genome = ''.join(rng.choice('ACGT') for _ in range(ln))
            segs.append((0, ln))
        else:
            hi = min(basek - 1, 40)
            lo = max(1, mi - 2)
            ov = rng.randint(lo, hi) if rng.random() < 0.85 else rng.randint(1, hi)
            if kind == 'palin' and i == 1:
                ov = rng.choice([x for x in range(max(2, mi), basek) if x % 2 == 0] or [basek - 1 if (basek - 1) % 2 == 0 else basek - 2])
            b = segs[-1][1]
            c = b - ov
            tail = genome[c:b]
            if kind == 'lowc' and i == 1:
                tail = rng.choice('ACGT') * ov
            elif kind == 'palin' and i == 1:
                half = ''.join(rng.choice('ACGT') for _ in range(ov // 2))
                tail = half + rc(half)
            genome = genome[:c] + tail + ''.join(rng.choice('ACGT') for _ in range(ln))
            segs[-1] = (segs[-1][0], b)
            segs.append((c, len(genome)))
            ovs.append(ov)
    # the tail of the previous segment must equal the head of the next one: rewrite the genome part c..b with `tail` (done above: genome[:c] + tail ...) and keep the previous segment's tail consistent
    segs = [(segs[0][0], segs[0][1])] + segs[1:]
    # recompute the segment boundaries: segment i ends where the next one starts + ov
    bounds = []
    for i in range(len(segs)):
        st = segs[i][0]
        en = segs[i + 1][0] + ovs[i] if i + 1 < len(segs) else len(genome)
        bounds.append((st, en))
    mean_ins = rng.choice([100, 140, 180])
    sd_ins = rng.choice([10, 15])
    def mate_pair(frag_start, frag_end, reverse):
        frag = genome[frag_start:frag_end]
        if reverse:
            frag = rc(frag)
        m1, m2 = frag[:rl], rc(frag[-rl:])           # FR as sequenced
        return m1, m2
    def noisy(r):
        if not err:
            return r
        return ''.join(rng.choice('ACGT'.replace(ch, '')) if rng.random() < err else ch for ch in r)
    def deliver(m1, m2):
        # apply the inverse of the orientation of the library to the same-strand mates (m2 is rc'd already by FR); `orient` is the true library orientation
        # (m1, m2) as sequenced FR: same strand mates = (m1, rc(m2))
        x, y = m1, rc(m2)
        rl_, rr_ = {'fr': (False, True), 'rf': (True, False), 'ff': (False, False), 'rr': (True, True)}[orient]
        return noisy(rc(x) if rl_ else x), noisy(rc(y) if rr_ else y)
    pairs = []
    for (st, en) in bounds:
        ln = en - st
        npairs = max(2, int(cov * ln / (2 * rl)))
        for _ in range(npairs):
            ins = max(rl + 4, min(int(rng.gauss(mean_ins, sd_ins)), ln))
            if ins > ln:
                continue
            f0 = rng.randint(st, en - ins)
            pairs.append(deliver(*mate_pair(f0, f0 + ins, rng.random() < 0.5)))
    for gi in range(ng):
        (s0, e0), (s1, e1) = bounds[gi], bounds[gi + 1]
        for _ in range(rng.choice([0, 1, 2, 2, 3, 5, 10])):
            f0 = rng.randint(max(s0, e0 - rl - 50), e0 - rl)
            f1 = rng.randint(s1 + rl, min(e1, s1 + rl + 50))
            if f1 - f0 < rl + 2:
                continue
            pairs.append(deliver(*mate_pair(f0, f1, rng.random() < 0.5)))
    for _ in range(rng.choice([0, 0, 3, 8])):
        x, y = rng.randint(0, len(genome) - rl), rng.randint(0, len(genome) - rl)
        pairs.append(deliver(genome[x:x + rl], rc(genome[y:y + rl])))
    rng.shuffle(pairs)
    reads = [r for pr in pairs for r in pr]
    lib = dict(orientation=declared, insert=float(mean_ins), sd=float(sd_ins), pairs=None)
    if rng.random() < 0.2:                        # explicit index pairs, shuffled reads, some single reads
        order = list(range(len(reads)))
        rng.shuffle(order)
        reads2 = [reads[i] for i in order]
        pos_of = {orig: new for new, orig in enumerate(order)}
        lib['pairs'] = [[pos_of[2 * i], pos_of[2 * i + 1]] for i in range(len(pairs))]
        reads = reads2
    careful = rng.random() < 0.08
    ecb = rng.choice([0.0, 0.0, 2.0])
    mean = rng.choice([0.0, float(cov)])
    return genome, reads, ks, ecb, mean, careful, opt, lib


def pairs_from_lib(reads, lib):
    fl = {'fr': (False, True), 'rf': (True, False), 'ff': (False, False), 'rr': (True, True)}[lib['orientation']]
    idx = lib['pairs'] if lib['pairs'] is not None else [[i, i + 1] for i in range(0, len(reads) - 1, 2)]
    return [(rc(reads[a]) if fl[0] else reads[a], rc(reads[b]) if fl[1] else reads[b]) for a, b in idx]


def gen_r9(seed, n, out):
    """R9-WP3 corpus: rows where a gap was closed are always kept, the others with probability 0.3. Every row carries `expected` (paired library), `expectedNoLibrary` (reads only,
    SPAdes skips the gap closer) and `fires` (gaps closed over all k)."""
    import spades_covmodel_oracle as cm
    sys.setrecursionlimit(100000)
    rng = random.Random(seed)
    keep = random.Random(seed + 9)
    rows = []
    kinds = ['span'] * 6 + ['lowc', 'palin', 'ff', 'ff']
    while len(rows) < n:
        if REUSE[0] is not None:
            genome, reads, ks, ecb, mean, careful, opt, lib, kind = reused_case(True)
        else:
            kind = kinds[len(rows) % len(kinds)] if keep.random() < 0.5 else rng.choice(kinds)
            genome, reads, ks, ecb, mean, careful, opt, lib = sim_case_paired(rng, kind)
        VERIFY_FAIL[0] = False
        STATS.clear()
        pairs = pairs_from_lib(reads, lib)
        try:
            exp, sk = spades(reads, ks, ecb, mean, careful, opt, cm.fit, pairs)
        except (AssertionError, ZeroDivisionError):
            assert REUSE[0] is None, 'regen: the case was accepted once and now fails'
            continue
        if sk or VERIFY_FAIL[0]:
            assert REUSE[0] is None, 'regen: the case was accepted once and is now skipped'
            continue
        fires = STATS.get('gapclose', 0)
        if REUSE[0] is None and not fires and keep.random() >= 0.3:
            continue
        base = spades(reads, ks, ecb, mean, careful, opt, cm.fit, None)[0]
        # gap_closer_enable false: the library changes nothing and the early tip clipper (if on) runs at every k (F1221)
        off = spades(reads, ks, ecb, mean, careful, dict(opt, gc=dict(opt['gc'], enabled=False)), cm.fit, pairs)[0]
        rows.append(dict(id=len(rows), kind=kind, genome=genome, reads=reads, ks=ks, ecBound=ecb, meanCoverage=mean, careful=careful, options=opt, library=lib,
                         expected=exp, expectedNoLibrary=base, expectedNoGapCloser=off, fires=fires))
    with open(out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r) + '\n')
    print('rows', len(rows), 'fired', sum(1 for r in rows if r['fires']), 'changes the contigs', sum(1 for r in rows if r['expected'] != r['expectedNoLibrary']),
          'multi-k', sum(len(r['ks']) > 1 for r in rows), 'careful', sum(r['careful'] for r in rows), 'explicit pairs', sum(1 for r in rows if r['library']['pairs'] is not None),
          'kinds', {kd: sum(1 for r in rows if r['kind'] == kd) for kd in set(kinds)}, 'fires total', sum(r['fires'] for r in rows))


if __name__ == '__main__':
    if sys.argv[1] == 'regen':
        # regen KIND OLD.jsonl[.gz] OUT.jsonl: the same cases (inputs and options of the rows of an earlier corpus), every expected value recomputed with the current oracle
        # (the numbering of the initial edges: SPADES_EDGE_ORDER = index (default) | sorted). KIND: plain | mm | topo | red | ctc | cbr | rcc | mfec | r9
        import gzip
        kind_, old_, out_ = sys.argv[2], sys.argv[3], sys.argv[4]
        opener = gzip.open if old_.endswith('.gz') else open
        with opener(old_, 'rt') as fh:
            old_rows = [json.loads(line) for line in fh]
        REUSE[0] = iter(old_rows)
        if kind_ == 'r9':
            gen_r9(0, len(old_rows), out_)
        elif kind_ in ('cbr', 'rcc', 'mfec'):
            gen_r7(0, len(old_rows), out_, kind_)
        else:
            gen(0, len(old_rows), out_, 0, False, False, kind_ == 'mm', kind_ == 'topo', kind_ == 'red', kind_ == 'ctc')
        # keep the layout of the earlier corpus: rows without `genome` (extras, hec) keep their recorded `substrings`, rows without `options` (the R4 corpus) stay without
        with open(out_) as fh:
            new_rows = [json.loads(line) for line in fh]
        with open(out_, 'w') as fh:
            for nr, orow in zip(new_rows, old_rows):
                if 'genome' not in orow:
                    nr.pop('genome', None)
                    nr['substrings'] = orow['substrings']
                if 'options' not in orow:
                    nr.pop('options', None)
                fh.write(json.dumps(nr) + '\n')
        sys.exit(0)
    if sys.argv[1] == 'gen9':
        gen_r9(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    elif sys.argv[1] == 'gen7':
        gen_r7(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5])
    elif sys.argv[1] == 'gen':
        gen(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], int(sys.argv[5]) if len(sys.argv) > 5 else 0, len(sys.argv) > 6 and sys.argv[6] not in ('mm', 'topo', 'red', 'ctc'), len(sys.argv) > 7, len(sys.argv) > 6 and sys.argv[6] == 'mm', len(sys.argv) > 6 and sys.argv[6] == 'topo', len(sys.argv) > 6 and sys.argv[6] == 'red', len(sys.argv) > 6 and sys.argv[6] == 'ctc')
