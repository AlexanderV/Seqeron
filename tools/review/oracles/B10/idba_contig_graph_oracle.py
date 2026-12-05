"""Oracle for B10 R4-WP9b: IDBA-UD ContigGraph stages + LocalAssembler (SequenceAssembler.AssembleDeBruijnMultiK, IdbaContigGraphOptions).

Independent transcription of loneknightpy/idba (master, opened as text):
  release/idba_ud.cpp           Assemble(hash_graph), LocalAssembly, Iterate, main loop
  graph/contig_graph.cpp/.h     Initialize, RefreshEdges/Vertices, MergeSimplePaths, Assemble, Trim, RemoveDeadEnd, RemoveBubble,
                                MergeSimilarPath, GetSimilarity, RemoveLowCoverage, RemoveLocalLowCoverage, IterateCoverage,
                                IterateLocalCoverage, LocalCoverage(Single), SortVertices
  graph/contig_graph_vertex.h   vertex + strand adaptor; graph/contig_graph_path.h (Path, internal_size); graph/contig_builder.h
  graph/contig_graph_branch_group.cpp   Search / Merge
  graph/contig_info.h           kmer_count, counts, in/out edges, kmer_size (uint16)
  graph/hash_graph.cpp/.h       Assemble (AssembleFunc), coverage_histgram; basic/histgram.h (mean, percentile)
  assembly/local_assembler.cpp  LocalAssembler::AddReadByHashAlignerRecord, LocalAssemble, IterativeAssemble, LocalAssembleThread
  assembly/assembly_utility.cpp IterateHashGraph, InsertExistKmers (counts), AlignReads, CorrectReads, EstimateDistance
The hash graph / HashAligner / CorrectReads / EstimateDistance parts are imported from idba_oracle.py (R4-WP9a, already verified).
Conventions fixed here because the reference is not reproducible (hash-table iteration order, thread interleaving):
  single thread (omp = 1 thread, ascending index order); hash-graph contigs are emitted in ascending order of the contig string, each in
  the ordinal-smaller of its two strand orientations; `std::sort` is libstdc++'s introsort (insertion sort for <= 16 elements).
  gcc/x86-64: `unsigned half = size * p` with p < 0 wraps (cvttsd2si) -> Histgram::percentile returns 0.

  python3 idba_contig_graph_oracle.py gen <seed> <n> <out.jsonl>
"""
import json, math, os, random, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import idba_oracle as B

rc = B.rc
INF = float('inf')


# ----------------------------------------------------------------------------------------------------------------
# libstdc++ std::sort (bits/stl_algo.h): introsort + final insertion sort; comp(a, b) = "a before b"
# ----------------------------------------------------------------------------------------------------------------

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


# ----------------------------------------------------------------------------------------------------------------
# ContigInfo / vertices / adaptors
# ----------------------------------------------------------------------------------------------------------------

class Info:
    def __init__(self, ks=0, count=0, counts=None, ine=0, oute=0):
        self.ks, self.count, self.counts, self.ine, self.oute = ks, count, list(counts or []), ine, oute

    def copy(self):
        return Info(self.ks, self.count, self.counts, self.ine, self.oute)


def bits(x):
    return bin(x).count('1')


class Vertex:
    def __init__(self, contig, info):
        self.contig, self.info = contig, info.copy()
        self.id = 0
        self.dead = False
        self.used = False
        self.lock = -1            # -1 = unlocked, otherwise the lock owner id (VertexStatus)


def a_contig(a):
    return rc(a[0].contig) if a[1] else a[0].contig


def a_in(a):
    return a[0].info.oute if a[1] else a[0].info.ine


def a_out(a):
    return a[0].info.ine if a[1] else a[0].info.oute


def a_set_in(a, x):
    if a[1]:
        a[0].info.oute = x
    else:
        a[0].info.ine = x


def a_set_out(a, x):
    if a[1]:
        a[0].info.ine = x
    else:
        a[0].info.oute = x


def a_counts(a):
    return list(reversed(a[0].info.counts)) if a[1] else list(a[0].info.counts)


def a_begin(a, k):
    return rc(a[0].contig[len(a[0].contig) - k:]) if a[1] else a[0].contig[:k]


def a_end(a, k):
    return rc(a[0].contig[:k]) if a[1] else a[0].contig[len(a[0].contig) - k:]


def a_rc(a):
    return (a[0], not a[1])


def a_size(a):
    return len(a[0].contig)


def v_num_kmer(v):
    return len(v.contig) - v.info.ks + 1


def v_coverage(v):
    return 1.0 * v.info.count / (len(v.contig) - v.info.ks + 1)


def is_palin(s):
    return s == rc(s)


class Path:
    def __init__(self):
        self.v, self.d = [], []

    def copy(self):
        p = Path()
        p.v, p.d = list(self.v), list(self.d)
        return p

    def append(self, a, d):
        self.v.append(a)
        if len(self.v) > 1:
            self.d.append(d)

    def pop(self):
        self.v.pop()
        if self.d:
            self.d.pop()

    def back(self):
        return self.v[-1]

    def front(self):
        return self.v[0]

    def reverse_complement(self):
        self.v = [a_rc(a) for a in reversed(self.v)]
        self.d.reverse()

    def internal_size(self, k):
        if len(self.v) <= 1:
            return len(self.v)
        size = k + 1
        for i in range(1, len(self.v) - 1):
            size += a_size(self.v[i])
        return size + sum(self.d)

    def kmer_count(self):
        return sum(a[0].info.count for a in self.v)

    def assemble(self):
        """ContigBuilder::Append(adaptor, d) over the path -> (contig, Info)."""
        a0 = self.v[0]
        contig = a_contig(a0)
        info = Info(a0[0].info.ks, a0[0].info.count, a_counts(a0), a_in(a0), a_out(a0))
        for i in range(1, len(self.v)):
            x, d = self.v[i], self.d[i - 1]
            if d <= 0:
                contig += a_contig(x)[min(-d, a_size(x)):]
                info.oute = a_out(x)
                info.count += x[0].info.count
                info.counts += a_counts(x)[min(-d - info.ks + 1, len(x[0].info.counts)):]
            else:
                raise NotImplementedError
        return contig, info


# ----------------------------------------------------------------------------------------------------------------
# ContigGraph
# ----------------------------------------------------------------------------------------------------------------

class ContigGraph:
    def __init__(self, k, contigs=None, infos=None):
        self.k = k
        self.vertices = []
        self.begin_map = {}
        self.in_kmer_count_table = {}
        if contigs is not None:
            self.initialize(contigs, infos)

    def initialize(self, contigs, infos):
        self.vertices = []
        for i, (c, info) in enumerate(zip(contigs, infos)):
            v = Vertex(c, info)
            v.id = i
            self.vertices.append(v)
        self.refresh_edges()

    # --- structure ---------------------------------------------------------------------------------------------
    def build_begin_map(self):
        self.begin_map = {}
        for i, v in enumerate(self.vertices):
            for strand in (False, True):
                km = a_begin((v, strand), self.k)
                self.begin_map[min(km, rc(km))] = i

    def find_by_begin(self, kmer):
        i = self.begin_map.get(min(kmer, rc(kmer)))
        if i is not None:
            v = self.vertices[i]
            if a_begin((v, False), self.k) == kmer:
                return (v, False)
            if a_begin((v, True), self.k) == kmer:
                return (v, True)
        return None

    def neighbor(self, a, x):
        return self.find_by_begin(a_end(a, self.k)[1:] + 'ACGT'[x])

    def neighbors(self, a):
        return [self.neighbor(a, x) for x in range(4) if (a_out(a) >> x) & 1]

    def refresh_edges(self):
        k = self.k
        self.build_begin_map()
        for v in self.vertices:
            for strand in (False, True):
                a = (v, strand)
                for x in range(4):
                    if (a_out(a) >> x) & 1:
                        if self.find_by_begin(a_end(a, k)[1:] + 'ACGT'[x]) is None:
                            a_set_out(a, a_out(a) & ~(1 << x))
            if len(v.contig) == k and is_palin(v.contig):
                v.info.ine = v.info.oute | v.info.oute
                v.info.oute = v.info.ine

    def refresh_vertices(self):
        self.vertices = [v for v in self.vertices if not v.dead]
        for i, v in enumerate(self.vertices):
            v.id = i

    def refresh(self):
        self.refresh_vertices()
        self.refresh_edges()

    def clear_status(self):
        for v in self.vertices:
            v.dead = v.used = False
            v.lock = -1

    @staticmethod
    def _lock(v, tid):
        if v.lock >= 0:
            return False
        v.lock = tid
        return True

    @staticmethod
    def _lock_preempt(v, tid):
        old = v.lock
        if old >= tid:
            return False
        v.lock = tid
        return True

    def get_next(self, cur):
        if bits(a_out(cur)) != 1:
            return None
        nxt = self.neighbor(cur, a_out(cur).bit_length() - 1)
        if bits(a_in(nxt)) == 1 and not (a_size(nxt) == self.k and is_palin(a_contig(nxt))):
            return nxt
        return None

    @staticmethod
    def is_loop(path, nxt):
        return path.front()[0].id == nxt[0].id or path.back()[0].id == nxt[0].id

    def assemble(self):
        k = self.k
        contigs, infos = [], []
        for v in self.vertices:
            if len(v.contig) == k and is_palin(v.contig):
                v.lock = 1 << 12
                contigs.append(v.contig)
                infos.append(Info(0, v.info.count, [], v.info.ine, v.info.oute))
        for v in self.vertices:
            if not self._lock(v, 0):
                continue
            path = Path()
            path.append((v, False), 0)
            failed = False
            for strand in range(2):
                while True:
                    nxt = self.get_next(path.back())
                    if nxt is None:
                        break
                    if self.is_loop(path, nxt):
                        break
                    if not self._lock_preempt(nxt[0], 0):
                        failed = True
                        break
                    path.append(nxt, -k + 1)
                if failed:
                    break
                path.reverse_complement()
            if failed:
                continue
            c, info = path.assemble()
            contigs.append(c)
            infos.append(info)
        self.clear_status()
        return contigs, infos

    def merge_simple_paths(self):
        c, i = self.assemble()
        self.initialize(c, i)

    # --- cleaning ------------------------------------------------------------------------------------------------
    def trim(self, min_length):
        k = self.k
        for v in self.vertices:
            if len(v.contig) == k and is_palin(v.contig):
                continue
            if (v.info.ine == 0 or v.info.oute == 0) and len(v.contig) < min_length + k - 1 \
                    and bits(v.info.ine) + bits(v.info.oute) <= 1:
                v.dead = True
        self.refresh()
        self.merge_simple_paths()

    def remove_dead_end(self, min_length):
        l = 1
        while True:
            l = min(2 * l, min_length)
            self.trim(l)
            if l == min_length:
                break
        self.trim(min_length)

    def remove_low_coverage(self, min_cover, min_length):
        k = self.k
        changed = False
        for v in self.vertices:
            a = (v, False)
            i, o = bits(a_in(a)), bits(a_out(a))
            if len(v.contig) < min_length + k - 1 and ((i <= 1 and o <= 1) or i == 0 or o == 0):
                if v_coverage(v) < min_cover:
                    changed = True
                    v.dead = True
        self.refresh()
        self.merge_simple_paths()
        return changed

    def iterate_coverage(self, min_length, min_cover, max_cover, factor=1.1):
        min_cover = min(min_cover, max_cover)
        while True:
            self.remove_low_coverage(min_cover, min_length)
            min_cover *= factor
            if min_cover >= max_cover:
                break
        return min_cover

    def remove_local_low_coverage(self, min_cover, min_length, ratio):
        k = self.k
        region = 1000
        changed = False
        for v in self.vertices:
            a = (v, False)
            i, o = bits(a_in(a)), bits(a_out(a))
            if len(v.contig) < min_length + k - 1 and ((i <= 1 and o <= 1) or i == 0 or o == 0):
                if changed and v_coverage(v) > min_cover:
                    continue
                mean = self.local_coverage(a, region)
                threshold = min_cover
                if min_cover < mean * ratio:
                    changed = True
                else:
                    threshold = mean * ratio
                if v_coverage(v) < threshold:
                    changed = True
                    v.dead = True
        self.refresh()
        self.merge_simple_paths()
        return changed

    def iterate_local_coverage(self, min_length, ratio, min_cover, max_cover, factor=1.1):
        min_cover = min(min_cover, max_cover)
        while True:
            changed = self.remove_local_low_coverage(min_cover, min_length, ratio)
            if not changed:
                break
            if min_cover >= max_cover:
                break
            min_cover *= factor
        return min_cover

    def local_coverage(self, a, region):
        tot = [0, 0]
        self._local_single(a, region, tot)
        self._local_single(a_rc(a), region, tot)
        return 0 if tot[1] == 0 else tot[0] / tot[1]

    def _local_single(self, cur, region, tot):
        k = self.k
        visited = {cur[0].id: 0}
        qu = [cur]
        index = 0
        num_added = num_count = num_kmer = 0
        while index < len(qu):
            cur = qu[index]
            index += 1
            if num_added >= 4 * region:
                break
            if len(visited) > 32:
                break
            if visited[cur[0].id] >= region:
                continue
            dist = visited[cur[0].id]
            for x in range(4):
                if (a_out(cur) >> x) & 1:
                    nxt = self.neighbor(cur, x)
                    if nxt[0].id not in visited:
                        nk = v_num_kmer(nxt[0])
                        visited[nxt[0].id] = dist + nk
                        qu.append(nxt)
                        if nk + dist > region:
                            if nk < region:
                                num_count += nxt[0].info.count * (region - dist) // nk
                                num_kmer += region - dist
                                num_added += region - dist
                            else:
                                bk = a_begin(nxt, k)
                                if bk not in self.in_kmer_count_table:
                                    cnts = a_counts(nxt)
                                    self.in_kmer_count_table[bk] = sum(cnts[:region])
                                num_count += self.in_kmer_count_table[bk] * (region - dist) // region
                                num_kmer += region - dist
                                num_added += region - dist
                        else:
                            num_count += nxt[0].info.count
                            num_kmer += nk
                            num_added += nk
        tot[0] += num_count
        tot[1] += num_kmer

    # --- bubbles ---------------------------------------------------------------------------------------------------
    def remove_bubble(self):
        k = self.k
        candidates = []
        for v in self.vertices:
            for strand in (False, True):
                cur = (v, strand)
                if bits(a_out(cur)) > 1 and a_size(cur) > k:
                    if self._bubble_at(cur) is not None:
                        candidates.append(cur)
        bubble = 0
        for cur in candidates:
            if bits(a_out(cur)) > 1:
                g = self._bubble_at(cur)
                if g is not None:
                    g.merge()
                    bubble += 1
        self.refresh()
        self.merge_simple_paths()
        return bubble

    def _bubble_at(self, cur):
        k = self.k
        g = BranchGroup(self, cur, 4, k + 2)
        if g.search():
            begin, end = a_rc(g.end_), a_rc(g.begin)
            r = BranchGroup(self, begin, 4, k + 2)
            if r.search() and r.end_ == end:
                return g
        return None

    # --- similar paths -------------------------------------------------------------------------------------------------
    def merge_similar_path(self):
        k = self.k
        for v in self.vertices:
            for strand in (False, True):
                cur = (v, strand)
                if cur[0].dead:
                    continue
                if bits(a_out(cur)) > 1:
                    nb = self.neighbors(cur)
                    std_sort(nb, lambda x, y: v_coverage(x[0]) > v_coverage(y[0]))
                    for j in range(len(nb)):
                        if nb[j][0].dead:
                            continue
                        for t in range(j + 1, len(nb)):
                            if (not nb[t][0].dead and a_in(nb[j]) == a_in(nb[t]) and a_out(nb[j]) == a_out(nb[t])
                                    and a_begin(nb[j], k - 1) == a_begin(nb[t], k - 1)
                                    and a_end(nb[j], k - 1) == a_end(nb[t], k - 1)
                                    and similarity(a_contig(nb[j]), a_contig(nb[t])) > 0.98):
                                nb[t][0].dead = True
        self.refresh()
        self.merge_simple_paths()

    def sort_vertices(self):
        std_sort(self.vertices, lambda x, y: len(x.contig) > len(y.contig))
        self.refresh()

    def get_contigs(self):
        return [v.contig for v in self.vertices], [v.info.copy() for v in self.vertices]


def similarity(a, b):
    if len(a) >= 1024 or len(b) > 1024:
        return 0
    prev = list(range(len(b) + 1))
    for i in range(1, len(a) + 1):
        cur = [i] + [0] * len(b)
        for j in range(1, len(b) + 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (a[i - 1] != b[j - 1]))
        prev = cur
    return 1.0 - 1.0 * prev[len(b)] / max(len(a), len(b))


class BranchGroup:
    def __init__(self, g, begin, max_branches, max_length):
        self.g, self.begin, self.max_branches, self.max_length = g, begin, max_branches, max_length
        self.end_ = None
        self.branches = []

    def search(self):
        g, k = self.g, self.g.k
        p = Path()
        p.append(self.begin, 0)
        self.branches = [p]
        out = bits(a_out(self.begin))
        if out <= 1 or out > self.max_branches or a_size(self.begin) == k:
            return False
        converge = False
        for _ in range(1, self.max_length):
            nb = len(self.branches)
            extend = False
            for i in range(nb):
                if self.branches[i].internal_size(k) >= self.max_length:
                    continue
                cur = self.branches[i].back()
                if bits(a_out(cur)) == 0:
                    return False
                first = True
                path = self.branches[i].copy()
                for x in range(4):
                    if (a_out(cur) >> x) & 1:
                        nxt = g.neighbor(cur, x)
                        if nxt[0].dead:
                            return False
                        if first:
                            self.branches[i].append(nxt, -k + 1)
                            first = False
                        else:
                            if len(self.branches) == self.max_branches:
                                return False
                            path.append(nxt, -k + 1)
                            self.branches.append(path.copy())
                            path.pop()
                        extend = True
            self.end_ = self.branches[0].back()
            if a_size(self.end_) > k:
                converge = True
                for b in self.branches:
                    if b.back() != self.end_ or b.internal_size(k) != self.max_length:
                        converge = False
                        break
                if converge:
                    break
            if not extend:
                break
        return converge and self.begin != self.end_

    def merge(self):
        g, k = self.g, self.g.k
        best = 0
        for i in range(1, len(self.branches)):
            if self.branches[i].kmer_count() > self.branches[best].kmer_count():
                best = i
        for p in self.branches:
            a_set_out(p.v[0], 0)
            a_set_in(p.v[-1], 0)
            for j in range(1, len(p.v) - 1):
                a_set_in(p.v[j], 0)
                a_set_out(p.v[j], 0)
                p.v[j][0].dead = True
        p = self.branches[best]
        for j in range(1, len(p.v) - 1):
            p.v[j][0].dead = False
        for j in range(len(p.v) - 1):
            frm, to = p.v[j], p.v[j + 1]
            a_set_out(frm, a_out(frm) | (1 << 'ACGT'.index(a_contig(to)[k - 1])))
            f2, t2 = a_rc(to), a_rc(frm)
            a_set_out(f2, a_out(f2) | (1 << 'ACGT'.index(a_contig(t2)[k - 1])))


# ----------------------------------------------------------------------------------------------------------------
# hash graph -> contigs with ContigInfo (AssembleFunc + ContigBuilder), counts
# ----------------------------------------------------------------------------------------------------------------

def hg_assemble(hg):
    """HashGraph::Assemble(contigs, contig_infos); orientation = ordinal-smaller strand, sorted (see module doc)."""
    k = hg.k
    locked = set()
    out = []
    for key in sorted(hg.V):
        if key in locked:
            continue
        locked.add(key)
        v0 = hg.V[key]
        st = dict(contig=key, counts=[v0[0]], ine=v0[1], oute=v0[2])

        def brc(s):
            s['contig'] = rc(s['contig'])
            s['ine'], s['oute'] = s['oute'], s['ine']
            s['counts'] = list(reversed(s['counts']))

        if key != rc(key):
            for _ in range(2):
                cur = st['contig'][-k:]
                while True:
                    a = hg.find(cur)
                    o = hg.get_out(a)
                    if bits(o) != 1:
                        break
                    nxt = cur[1:] + 'ACGT'[o.bit_length() - 1]
                    na = hg.find(nxt)
                    if na is None or nxt == rc(nxt) or bits(hg.get_in(na)) != 1:
                        break
                    if st['contig'][:k] == nxt or st['contig'][-k:] == rc(nxt):
                        raise B.Cycle()
                    nk = hg.key(nxt)
                    if nk in locked:
                        raise B.Cycle()
                    locked.add(nk)
                    st['contig'] += nxt[-1]
                    st['oute'] = hg.get_out(na)
                    st['counts'].append(na[0][0])
                    cur = nxt
                brc(st)
        if rc(st['contig']) < st['contig']:
            brc(st)
        out.append((st['contig'], Info(k, sum(st['counts']), st['counts'], st['ine'], st['oute'])))
    out.sort(key=lambda t: t[0])
    return [c for c, _ in out], [i for _, i in out]


def hist_mean(counts):
    return sum(counts) / len(counts) if counts else float('nan')


def hist_percentile(counts, p):
    """Histgram::percentile; `unsigned half = size() * p` (gcc x86-64: truncate to int64, keep the low 32 bits)."""
    x = len(counts) * p
    if x != x:
        half = 0
    else:
        half = int(x) & 0xFFFFFFFF
    s = 0
    for v in sorted(set(counts)):
        s += counts.count(v)
        if s > half:
            return v
    return 0


# ----------------------------------------------------------------------------------------------------------------
# idba_ud.cpp
# ----------------------------------------------------------------------------------------------------------------

class Opt:
    def __init__(self, c):
        self.min_count = c.get('minCount', 2)
        self.min_support = c.get('minSupport', 1)
        self.min_contig = c.get('minLen', 200)
        self.similar = c.get('similar', 0.95)
        self.max_mismatch = c.get('maxMismatch', 3)
        self.seed = c.get('seed', 30)
        self.inner_mink = c.get('innerMinK', 10)
        self.inner_step = c.get('innerStep', 5)
        self.no_bubble = not c.get('bubble', True)
        self.no_local = not c.get('local', True)
        self.no_coverage = not c.get('coverage', True)
        self.no_correct = not c.get('correct', True)


def first_graph(reads, k, min_count):
    hg = B.HashGraph(k)
    for r in reads:
        hg.insert_kmers(r)
    hg.refresh_vertices(min_count)
    hg.refresh_edges()
    for r in reads:
        hg.insert_internal_kmers(r, min_count)
    hg.restore_and_merge()
    hg.refresh_edges()
    return hg


def iterate_graph(reads, old_contigs, old_k, new_k, min_support):
    """IterateHashGraph + Iterate's RefreshEdges; old_contigs = pieces (contigs + local contigs split at the separator + graph contigs)."""
    hg = B.HashGraph(old_k)
    for c in old_contigs:
        hg.insert_kmers(c, count=False)
    hg.add_all_edges()
    contigs = hg.assemble()
    old = B.HashGraph(old_k)
    for c in contigs:
        n = min(new_k, len(c))
        old.insert_kmers(c[:n])
        old.insert_kmers(c[len(c) - n:])
    hg = B.HashGraph(new_k)
    for r in reads:
        B.insert_iterative(old, r, hg, new_k, old_k)
    hg.refresh_vertices(min_support)
    for c in old_contigs:
        hg.insert_kmers(c, count=False)
    hg.clear_count()
    for r in reads:
        hg.insert_exist_kmers(r)
    hg.refresh_edges()
    return hg


def assemble_stage(hg, k, kmax, o):
    """idba_ud.cpp Assemble(HashGraph&): returns (graph contigs = graph-k.fa, contigs = contig-k.fa)."""
    mink_first = hg.first
    min_cover = max(1, o.min_count if mink_first else o.min_support)
    counts = [v[0] for v in hg.V.values()]
    expected = hist_mean(counts)
    contigs, infos = hg_assemble(hg)
    g = ContigGraph(k, contigs, infos)
    g.remove_dead_end(o.min_contig)
    if not o.no_bubble:
        g.remove_bubble()
        g.merge_similar_path()
    if not o.no_coverage:
        g.remove_local_low_coverage(min_cover, o.min_contig, 0.1)
    g.sort_vertices()
    graph_contigs = g.get_contigs()[0]
    if not o.no_coverage:
        ratio = 0.5 if k < kmax else 0.2
        if expected == 0:
            r2 = INF
        else:
            r2 = 2.0 / expected
        if ratio < r2:
            ratio = r2
        g.iterate_local_coverage(o.min_contig, ratio, min_cover, 1e100, 1.1)
        g.merge_similar_path()
    g.sort_vertices()
    c, infos = g.get_contigs()
    return graph_contigs, c, infos


def match(a, b):
    return sum(1 for x, y in zip(a, b) if x == y)


def iterative_assemble(reads, tail, o, read_length, local_range, maxk):
    """LocalAssembler::IterativeAssemble"""
    contigs = []
    kk = o.inner_mink
    while kk <= min(maxk, read_length):
        hg = B.HashGraph(kk)
        for r in reads:
            if len(r) < kk:
                continue
            hg.insert_kmers(r)
        counts = [v[0] for v in hg.V.values()]
        nv = len(hg.V)
        if nv == 0:
            threshold = 0
        else:
            threshold = hist_percentile(counts, 1 - 1.0 * local_range / nv)
        hg.insert_kmers(tail)
        for c in contigs:
            hg.insert_kmers(c, count=False)
        cs, infos = hg_assemble(hg)
        g = ContigGraph(kk)
        g.initialize(cs, infos)
        g.remove_dead_end(kk * 2)
        g.remove_bubble()
        g.iterate_coverage(kk * 2, 1, threshold)
        contigs, _ = g.assemble()
        if len(contigs) == 1:
            break
        kk += o.inner_step
    return [c for c in contigs if len(c) > o.min_contig]


def local_assembly(reads, contigs, recs, k_new, o, median, sd, read_length):
    """idba_ud.cpp LocalAssembly + LocalAssembler::Assemble: returns the list of per-(contig, strand) local-contig piece lists."""
    local_range = min(median * 2, median + 3 * sd)
    in_reads = [[] for _ in contigs]
    out_reads = [[] for _ in contigs]
    for idx, rec in enumerate(recs):
        if rec is None or (idx ^ 1) >= len(reads):
            continue
        if rec['ref_from'] >= rec['n'] - local_range:
            offset = ((rec['n'] - rec['ref_from']) << 4) | (len(reads[idx]) - rec['match'])
            val = (offset << 32) | (idx ^ 1)
            (in_reads if rec['rev'] else out_reads)[rec['cid']].append(val)
    contigs = list(contigs)
    result = [[] for _ in range(2 * len(contigs))]
    min_num_reads = int(median / read_length)
    for i in range(len(contigs)):
        if len(contigs[i]) < o.min_contig:
            continue
        for strand in range(2):
            local_reads = in_reads[i] if strand == 0 else out_reads[i]
            one_round = []
            if len(local_reads) > min_num_reads:
                local_reads.sort()
                sel, last, cnt = [], -1, 0
                for val in local_reads:
                    off = val >> 36
                    cnt = cnt + 1 if off == last else 1
                    last = off
                    if cnt <= 3:
                        sel.append(reads[val & ((1 << 32) - 1)])
                tail = contigs[i]
                if len(tail) > local_range:
                    tail = tail[:int(local_range)]
                one_round = iterative_assemble(sel, tail, o, read_length, local_range, k_new)
            prefix = contigs[i]
            if len(prefix) > local_range:
                prefix = prefix[:int(local_range)]
            for j in range(len(one_round)):
                if len(one_round[j]) >= len(prefix):
                    suffix = one_round[j][len(one_round[j]) - len(prefix):]
                    m = match(prefix, suffix)
                    if m < len(prefix) * 0.95:
                        one_round[j] = rc(one_round[j])
                        suffix = one_round[j][len(one_round[j]) - len(prefix):]
                        m = match(prefix, suffix)
                    if m >= len(prefix) * 0.95:
                        break
            result[2 * i + strand] = one_round
            contigs[i] = rc(contigs[i])
    return result


def idba_run(c):
    o = Opt(c)
    reads = list(c['reads'])
    ks = c['ks']
    lens = sorted(len(r) for r in reads)
    read_length = lens[len(lens) // 2]
    old_contigs_extra = []
    trace = []
    old_k = 0
    contigs = graph_contigs = None
    for idx, k in enumerate(ks):
        if idx == 0:
            hg = first_graph(reads, k, o.min_count)
            hg.first = True
        else:
            pieces = list(contigs) + old_contigs_extra + list(graph_contigs)
            hg = iterate_graph(reads, pieces, old_k, k, o.min_support)
            hg.first = False
        graph_contigs, contigs, infos = assemble_stage(hg, k, ks[-1], o)
        step = dict(k=k, graph=list(graph_contigs), contigs=list(contigs), counts=[i.count for i in infos], local=[])
        if idx < len(ks) - 1:
            ali = B.Aligner(o.seed, o.min_contig, 2, contigs)
            recs = [ali.align(r, int(len(r) * o.similar)) for r in reads]
            mean, sd, pairs = B.estimate_distance(reads, contigs, o.seed, o.min_contig, o.similar)
            if not o.no_correct:
                reads, contigs = B.correct_reads(reads, contigs, o.seed, o.min_contig, o.similar, o.max_mismatch)
            step['contigsCorrected'] = list(contigs)
            valid = not (mean < 0 or mean != mean or sd != sd or sd > 2 * mean)
            old_contigs_extra = []
            if valid:
                local = [] if o.no_local else local_assembly(reads, contigs, recs, ks[idx + 1], o, mean, sd, read_length)
                step['local'] = local
                old_contigs_extra = [p for lst in local for p in lst]
            step['valid'] = valid
        trace.append(step)
        old_k = k
    final = sorted(set(min(x, rc(x)) for x in contigs if len(x) >= o.min_contig))
    return dict(final=final, trace=trace)


def graph_ops(c):
    """Stage-level case: reads -> first hash graph -> ContigGraph; apply the listed operations."""
    hg = first_graph(c['reads'], c['k'], c['minCount'])
    contigs, infos = hg_assemble(hg)
    g = ContigGraph(c['k'], contigs, infos)
    for op in c['ops']:
        name, args = op[0], op[1:]
        if name == 'RemoveDeadEnd':
            g.remove_dead_end(*args)
        elif name == 'RemoveBubble':
            g.remove_bubble()
        elif name == 'MergeSimilarPath':
            g.merge_similar_path()
        elif name == 'RemoveLocalLowCoverage':
            g.remove_local_low_coverage(*args)
        elif name == 'IterateLocalCoverage':
            g.iterate_local_coverage(*args)
        elif name == 'RemoveLowCoverage':
            g.remove_low_coverage(*args)
        elif name == 'IterateCoverage':
            g.iterate_coverage(*args)
        elif name == 'SortVertices':
            g.sort_vertices()
        elif name == 'Trim':
            g.trim(*args)
        elif name == 'MergeSimplePaths':
            g.merge_simple_paths()
        else:
            raise ValueError(name)
    cs, infos = g.get_contigs()
    return [[cs[i], infos[i].count, infos[i].ine, infos[i].oute, infos[i].counts, infos[i].ks] for i in range(len(cs))]


# ----------------------------------------------------------------------------------------------------------------
# case generation
# ----------------------------------------------------------------------------------------------------------------

def mutate(r, rng, rate):
    r = list(r)
    for p in range(len(r)):
        if rng.random() < rate:
            r[p] = rng.choice([x for x in 'ACGT' if x != r[p]])
    return ''.join(r)


def gen_genome(rng, n):
    g = [rng.choice('ACGT') for _ in range(n)]
    for _ in range(rng.choice([0, 1, 1, 2])):
        L = rng.randint(14, 30)
        a = rng.randrange(0, n // 2 - L)
        b = rng.randrange(n // 2, n - L)
        g[b:b + L] = g[a:a + L]
    return ''.join(g)


def gen_reads(rng, g, rl, cov, ins, ins_sd, err, dips):
    n = len(g)
    reads = []
    for _ in range(max(1, n * cov // (2 * rl))):
        f = int(rng.gauss(ins, ins_sd))
        f = max(rl + 5, min(f, n))
        s = rng.randrange(0, n - f + 1)
        if any(a <= s < a + 120 for a in dips) and rng.random() < 0.7:
            continue
        frag = g[s:s + f]
        if rng.random() < 0.5:
            frag = rc(frag)
        r1 = mutate(frag[:rl], rng, err)
        r2 = mutate(rc(frag)[:rl], rng, err)
        reads.append(r1)
        reads.append(r2)
    return reads


def gen_case(rng, kind):
    n = rng.randint(500, 1100)
    g = gen_genome(rng, n)
    rl = rng.randint(50, 80)
    cov = rng.choice([30, 40, 60])
    ins = rng.choice([180, 250, 300])
    err = rng.choice([0.003, 0.01, 0.02])
    dips = [rng.randrange(0, n - 120) for _ in range(rng.choice([1, 2, 3]))]
    reads = gen_reads(rng, g, rl, cov, ins, rng.choice([8, 15, 25]), err, dips)
    kmin = rng.choice([15, 17, 21])
    ks = [kmin]
    for _ in range(rng.randint(1, 3)):
        ks.append(ks[-1] + rng.choice([4, 6, 8]))
    ks = [x for x in ks if x < rl]
    c = dict(reads=reads, ks=ks, minLen=rng.choice([30, 45, 60, 80]), minSupport=rng.choice([1, 1, 2]), minCount=rng.choice([2, 2, 3]),
             correct=rng.random() < 0.8, seed=rng.choice([14, 16, 20]), similar=rng.choice([0.9, 0.95]), maxMismatch=rng.choice([2, 3]),
             bubble=rng.random() < 0.85, coverage=rng.random() < 0.85, local=rng.random() < 0.85,
             innerMinK=rng.choice([10, 11, 13]), innerStep=rng.choice([4, 5, 6]))
    return c


def gen_ops_case(rng):
    n = rng.randint(400, 1000)
    g = gen_genome(rng, n)
    rl = rng.randint(50, 80)
    reads = gen_reads(rng, g, rl, rng.choice([25, 40, 60]), 250, 15, rng.choice([0.005, 0.01, 0.02]), [rng.randrange(0, n - 120)])
    k = rng.choice([13, 15, 17, 21])
    ml = rng.choice([20, 30, 50, 80])
    pool = [
        [['RemoveDeadEnd', ml]],
        [['RemoveDeadEnd', ml], ['RemoveBubble']],
        [['RemoveDeadEnd', ml], ['RemoveBubble'], ['MergeSimilarPath']],
        [['RemoveDeadEnd', ml], ['RemoveBubble'], ['MergeSimilarPath'], ['RemoveLocalLowCoverage', 2, ml, 0.1], ['SortVertices']],
        [['RemoveDeadEnd', ml], ['RemoveBubble'], ['IterateLocalCoverage', ml, rng.choice([0.2, 0.5]), 2, 1e100, 1.1], ['MergeSimilarPath'], ['SortVertices']],
        [['Trim', ml], ['IterateCoverage', 2 * k, 1, rng.choice([3, 6, 12])]],
        [['RemoveDeadEnd', 2 * k], ['RemoveBubble'], ['IterateCoverage', 2 * k, 1, rng.choice([3, 6, 12])], ['MergeSimplePaths']],
        [['RemoveLowCoverage', rng.choice([2, 4, 8]), ml], ['RemoveBubble'], ['MergeSimilarPath'], ['SortVertices']],
    ]
    return dict(reads=reads, k=k, minCount=rng.choice([1, 2, 2]), ops=rng.choice(pool))


def main():
    mode = sys.argv[1]
    seed, n, out = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    rng = random.Random(seed)
    rows, tries = [], 0
    while len(rows) < n and tries < n * 6:
        tries += 1
        try:
            if mode == 'ops':
                c = gen_ops_case(rng)
                c['exp'] = graph_ops(c)
            else:
                c = gen_case(rng, mode)
                r = idba_run(c)
                c['exp'] = r['final']
                c['trace'] = r['trace']
        except B.Cycle:
            continue
        rows.append(c)
    with open(out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r) + '\n')
    print(mode, len(rows), 'cases', tries, 'tries', file=sys.stderr)


if __name__ == '__main__':
    main()
