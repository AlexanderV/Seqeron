#!/usr/bin/env python3
"""Oracle for B10 R6-WP2: SGA SGContainRemoveVisitor remodel branch + SGIdenticalRemoveVisitor (SequenceAssembler.ProcessSgaStringGraph).

Independent transcription (jts/sga master, opened as text with curl):
  StringGraph/SGUtil.cpp         loadASQG (VT -> Vertex, SS tag -> contained, ED -> createEdgesFromOverlap, super-repeat + duplicate visitors)
  SGAlgorithms.cpp               createEdgesFromOverlap, remodelVertexForExcision, updateContainFlags, calcErrorRate, inferTransitiveOverlap,
                                 isOverlapTransitive, partitionTransitiveOverlaps, removeSubmaximalOverlaps, overlapToEdgeDesc, hasTransitiveOverlap
  StringGraph/RemovalAlgorithm.cpp  computeRequiredOverlaps, findPotentialOverlaps, eliminateReachableEdges, enqueueEdges
  SGVisitors.cpp                 SGIdenticalRemoveVisitor, SGContainRemoveVisitor, SGDuplicateVisitor, SGSuperRepeatVisitor
  Bigraph/{Bigraph,Vertex,Edge,EdgeDesc}.cpp; Util/{Match,SeqCoord,Util}.cpp (+ isErrorRateAcceptable: tolerance = 0.000001f)
Conventions fixed because the reference is not reproducible: vertices are visited in ascending id order (SGA: SparseHashMap order);
std::sort is libstdc++'s (idba_contig_graph_oracle.std_sort); std::priority_queue is libstdc++'s push_heap/pop_heap (ties).

  python3 sga_remodel_oracle.py gen <seed> <n> <out.jsonl>
"""
import json, os, random, struct, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import idba_contig_graph_oracle as A

WHITE, GRAY, BLACK, RED = 0, 1, 2, 3
TOL = struct.unpack('f', struct.pack('f', 0.000001))[0]
COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}


def rc(s):
    return ''.join(COMP[c] for c in reversed(s))


def f32(x):
    return struct.unpack('f', struct.pack('f', x))[0]


def er_ok(er, th):
    return er - TOL <= th


class Coord:
    def __init__(self, s=0, e=-1, l=0, check=True):
        self.s, self.e, self.l = s, e, l
        if check and not self.valid():
            raise AssertionError('SeqCoord')

    def cp(self):
        return Coord(self.s, self.e, self.l, False)

    def length(self): return self.e - self.s + 1
    def left(self): return self.s == 0
    def right(self): return self.e + 1 == self.l
    def extreme(self): return self.left() or self.right()
    def contained(self): return self.left() and self.right()
    def full(self): return self.length() == self.l
    def empty(self): return self.s == 0 and self.e == -1
    def valid(self): return self.empty() or (self.s <= self.e and self.s >= 0 and self.e < self.l)

    def flip(self):
        tmp = self.l - self.s - 1
        self.s = self.l - self.e - 1
        self.e = tmp
        assert self.s <= self.e

    def complement(self):
        o = Coord(0, -1, self.l, False)
        if self.full():
            o.s, o.e = 0, -1
        elif self.empty():
            o.s, o.e = 0, self.l - 1
        elif self.left():
            o.s, o.e = max(self.s, self.e) + 1, o.l - 1
        else:
            assert self.right()
            o.s, o.e = 0, min(self.s, self.e) - 1
        return o

    def sub(self, st):
        return '' if self.empty() else st[self.s:self.s + self.length()]


class Match:
    def __init__(self, c0, c1, rc_, nd):
        self.c = [c0, c1]
        self.rc, self.nd = rc_, nd

    def cp(self):
        return Match(self.c[0].cp(), self.c[1].cp(), self.rc, self.nd)

    def min_len(self): return min(self.c[0].length(), self.c[1].length())
    def containment(self): return self.c[0].contained() or self.c[1].contained()

    def swap(self):
        self.c[0], self.c[1] = self.c[1], self.c[0]

    def canonize(self):
        if self.rc:
            self.c[1].flip()
        self.rc = False

    def decanonize(self):
        if not self.rc:
            self.c[1].flip()
        self.rc = True

    def translation(self):
        if not self.rc:
            return self.c[1].s - self.c[0].s
        f = self.c[1].cp()
        f.flip()
        return f.s - self.c[0].s

    def translate(self, c):
        t = self.translation()
        o = Coord(c.s + t, c.e + t, self.c[1].l, False)
        if self.rc:
            o.flip()
        return o

    def expand(self):
        flipped = False
        if self.rc:
            flipped = True
            self.canonize()
        if not self.c[0].left() or not self.c[1].left():
            d = min(self.c[0].s, self.c[1].s)
            self.c[0].s -= d
            self.c[1].s -= d
        if not self.c[0].right() or not self.c[1].right():
            d = min(self.c[0].l - self.c[0].e - 1, self.c[1].l - self.c[1].e - 1)
            self.c[0].e += d
            self.c[1].e += d
        if flipped:
            self.decanonize()

    def diffs(self, s1, s2):
        m1 = self.c[0].sub(s1)
        m2 = self.c[1].sub(s2)
        if self.rc:
            m2 = rc(m2)
        return sum(1 for i in range(len(m1)) if m1[i] != m2[i])


def infer(xy, xz):
    s = max(xy.c[0].s, xz.c[0].s)
    e = min(xy.c[0].e, xz.c[0].e)
    ry = Coord(s, e, xy.c[0].l)
    rz = Coord(s, e, xz.c[0].l)
    ty = xy.translate(ry)
    tz = xz.translate(rz)
    ty.l = xy.c[1].l
    tz.l = xz.c[1].l
    return Match(ty, tz, xy.rc != xz.rc, -1)


def intersect(xy, xz):
    return not (max(xy.c[0].s, xz.c[0].s) > min(xy.c[0].e, xz.c[0].e))


class Overlap:
    def __init__(self, i0, i1, m):
        self.id = [i0, i1]
        self.m = m

    def cp(self):
        return Overlap(self.id[0], self.id[1], self.m.cp())

    def swap(self):
        self.id.reverse()
        self.m.swap()

    def contained_idx(self):
        c = self.m.c
        if c[0].contained() and c[1].contained():
            return 1 if self.id[0] < self.id[1] else 0
        return 0 if c[0].contained() else 1

    def olen(self, i): return self.m.c[i].length()


class Vertex:
    def __init__(self, vid, seq):
        self.id, self.seq = vid, seq
        self.contained = False
        self.super = False
        self.color = WHITE
        self.edges = []


class Edge:
    def __init__(self, end, d, comp, coord):
        self.end, self.dir, self.comp, self.coord = end, d, comp, coord
        self.twin = None
        self.color = WHITE

    def start(self): return self.twin.end
    def tdir(self): return self.dir if self.comp == 0 else 1 - self.dir
    def seqlen(self): return self.twin.coord.complement().length()
    def desc(self): return (self.end, self.dir, self.comp)

    def overlap(self):
        return Overlap(self.start().id, self.end.id, Match(self.coord.cp(), self.twin.coord.cp(), self.comp == 1, -1))


def dkey(d):
    return (d[0].id, d[1], d[2])


def d_eq(a, b):
    return dkey(a) == dkey(b)


def d_tdir(d):
    return d[1] if d[2] == 0 else 1 - d[1]


class Heap:
    """libstdc++ std::priority_queue (push_heap / pop_heap), comp(a, b) = a has lower priority."""

    def __init__(self, comp):
        self.a, self.comp = [], comp

    def push(self, v):
        self.a.append(v)
        hole = len(self.a) - 1
        parent = (hole - 1) // 2
        while hole > 0 and self.comp(self.a[parent], v):
            self.a[hole] = self.a[parent]
            hole = parent
            parent = (hole - 1) // 2
        self.a[hole] = v

    def pop(self):
        top = self.a[0]
        value = self.a.pop()
        n = len(self.a)
        if n > 0:
            self.adjust(0, n, value)
        return top

    def adjust(self, hole, n, value):
        top = hole
        second = hole
        while second < (n - 1) // 2:
            second = 2 * (second + 1)
            if self.comp(self.a[second], self.a[second - 1]):
                second -= 1
            self.a[hole] = self.a[second]
            hole = second
        if n % 2 == 0 and second == (n - 2) // 2:
            second = 2 * (second + 1)
            self.a[hole] = self.a[second - 1]
            hole = second - 1
        parent = (hole - 1) // 2
        while hole > top and self.comp(self.a[parent], value):
            self.a[hole] = self.a[parent]
            hole = parent
            parent = (hole - 1) // 2
        self.a[hole] = value


class Graph:
    def __init__(self, er, min_overlap, has_transitive, exact):
        self.V = {}
        self.er = f32(er)
        self.min_overlap, self.has_transitive, self.exact = min_overlap, has_transitive, exact
        self.has_containment = True
        self.remodeled = 0

    def vs(self):
        return [self.V[k] for k in sorted(self.V)]

    def create_edges(self, o, allow_contained, max_edges):
        pv = [self.V.get(o.id[0]), self.V.get(o.id[1])]
        if pv[0] is None or pv[1] is None:
            return None
        comp = 1 if o.m.rc else 0
        is_cont = o.m.containment()
        assert allow_contained or not is_cont
        for idx in range(2):
            if not o.m.c[idx].extreme():
                pv[1 - idx].color = RED
                self.has_containment = True
                return None
        if len(pv[0].edges) > max_edges or len(pv[1].edges) > max_edges:
            pv[0].super = True
            pv[1].super = True
            return None
        if not is_cont:
            e = []
            for idx in range(2):
                d = 1 if o.m.c[idx].left() else 0
                e.append(Edge(pv[1 - idx], d, comp, o.m.c[idx].cp()))
            e[0].twin, e[1].twin = e[1], e[0]
            pv[0].edges.append(e[0])
            pv[1].edges.append(e[1])
            return e[0]
        e = [None] * 4
        for idx in range(2):
            e[idx] = Edge(pv[1 - idx], 0, comp, o.m.c[idx].cp())
            e[idx + 2] = Edge(pv[1 - idx], 1, comp, o.m.c[idx].cp())
        e[0].twin, e[1].twin = e[1], e[0]
        e[2].twin, e[3].twin = e[3], e[2]
        pv[0].edges.append(e[0])
        pv[0].edges.append(e[2])
        pv[1].edges.append(e[1])
        pv[1].edges.append(e[3])
        if o.contained_idx() == 0:
            pv[0].contained = True
        else:
            pv[1].contained = True
        self.has_containment = True
        return e[0]

    @staticmethod
    def delete_edges(v):
        for e in v.edges:
            e.end.edges.remove(e.twin)
        v.edges = []

    def set_colors(self, c):
        for v in self.vs():
            v.color = c
            for e in v.edges:
                e.color = c

    def sweep_vertices(self):
        for v in self.vs():
            if v.color == BLACK:
                self.delete_edges(v)
                del self.V[v.id]

    # ---- visitors
    def super_repeat(self):
        for v in self.vs():
            if v.super:
                self.delete_edges(v)

    def duplicate(self):
        self.set_colors(WHITE)
        has = False
        for v in self.vs():
            A.std_sort(v.edges, lambda a, b: a.seqlen() < b.seqlen())
            for d in (0, 1):
                for e in v.edges:
                    if e.dir == d:
                        if e.end.color == BLACK:
                            e.twin.color = RED
                            e.color = RED
                        else:
                            e.end.color = BLACK
                for e in v.edges:
                    e.end.color = WHITE
            has = True
        removed = 0
        if has:
            for v in self.vs():
                keep = [e for e in v.edges if e.color != RED]
                removed += len(v.edges) - len(keep)
                v.edges = keep
        return removed

    def identical(self):
        self.set_colors(WHITE)
        count = 0
        for v in self.vs():
            if not v.contained:
                continue
            for e in list(v.edges):
                other = e.end
                if len(v.seq) != len(other.seq):
                    continue
                ovr = e.overlap()
                if not ovr.m.containment() or ovr.contained_idx() != 0:
                    continue
                if v.seq == other.seq:
                    v.color = BLACK
                    count += 1
                    break
        self.sweep_vertices()
        return count

    def contain_remove(self):
        self.set_colors(WHITE)
        self.has_containment = False
        before = len(self.V)
        for v in self.vs():
            if not v.contained:
                continue
            nb = list(v.edges)
            if not self.has_transitive and not self.exact:
                A.std_sort(nb, lambda a, b: a.seqlen() < b.seqlen())
                for e in nb:
                    self.remodel(e.end, e.twin)
            for e in nb:
                e.end.edges.remove(e.twin)
                v.edges.remove(e)
            v.color = BLACK
        self.sweep_vertices()
        return before - len(self.V)

    # ---- SGAlgorithms
    def remodel(self, x, del_edge):
        if del_edge.overlap().m.containment():
            return
        add = compute_required(x, del_edge, self.er, self.min_overlap)
        for k in sorted(add, key=dkey):
            if self.create_edges(add[k], False, 1 << 62) is not None:
                self.remodeled += 1


def calc_er(x, y, o):
    return o.m.diffs(x.seq, y.seq) / o.m.min_len()


def infer_transitive(oxy, oyz):
    myx = oxy.m.cp()
    myx.swap()
    myz = oyz.m.cp()
    mxz = infer(myx, myz)
    mxz.expand()
    return Overlap(oxy.id[0], oyz.id[1], mxz)


def is_transitive(y, z, oxy, oxz, max_er, min_overlap):
    oyx = oxy.cp()
    oyx.swap()
    oyz = infer_transitive(oyx, oxz)
    if oyz.m.containment():
        return False
    if oyz.olen(0) < min_overlap:
        return False
    return er_ok(calc_er(y, z, oyz), max_er)


def to_desc(y, oxy):
    return (y, 1 if oxy.m.c[0].left() else 0, 1 if oxy.m.rc else 0)


def has_transitive_overlap(oxy, oyz):
    myx = oxy.m.cp()
    myx.swap()
    return intersect(myx, oyz.m)


def partition_transitive(omap, max_er, min_length):
    q = Heap(lambda a, b: a[1].m.c[0].length() < b[1].m.c[0].length())
    for k in sorted(omap, key=dkey):
        q.push((k, omap[k]))
    while q.a:
        exy, oxy = q.pop()
        for k in sorted(omap, key=dkey):
            oxz = omap[k]
            move = False
            if not d_eq(k, exy) and exy[1] == k[1] and oxy.olen(0) > oxz.olen(0):
                move = is_transitive(exy[0], k[0], oxy, oxz, max_er, min_length)
            if move:
                del omap[k]


def remove_submaximal(omap):
    q = Heap(lambda a, b: a[1].m.c[0].length() < b[1].m.c[0].length())
    items = [(k, omap[k]) for k in sorted(omap, key=dkey)]
    for it in items:
        q.push(it)
    omap.clear()
    seen = set()
    while q.a:
        k, o = q.pop()
        if k[0].id not in seen:
            seen.add(k[0].id)
            omap[k] = o


class Dmap(dict):
    """std::map<EdgeDesc, Overlap>: keys compared by (vertex id, dir, comp); insert keeps the first."""
    pass


def kfind(omap, d):
    for k in omap:
        if d_eq(k, d):
            return k
    return None


def enqueue(y, dir_y, oxy, min_overlap, queue, seen):
    for e in [e for e in y.edges if e.dir == dir_y]:
        z = e.end
        oyz = e.overlap()
        if not oyz.m.containment() and has_transitive_overlap(oxy, oyz):
            oxz = infer_transitive(oxy, oyz)
            exz = to_desc(z, oxz)
            if not any(d_eq(exz, s) for s in seen) and oxz.olen(0) >= min_overlap:
                queue.append((exz, oxz))
                seen.append(exz)


def compute_required(x, removal, max_er, min_length):
    assert not removal.overlap().m.containment()
    omap = {}
    # findPotentialOverlaps
    queue = []
    y = removal.end
    oxy = removal.overlap()
    seen = []
    dir_y = 1 - removal.twin.dir
    enqueue(y, dir_y, oxy, min_length, queue, seen)
    while queue:
        exz, oxz = queue.pop(0)
        z = exz[0]
        olen = oxz.olen(0)
        if z is x:
            continue
        if olen >= min_length:
            er = calc_er(x, z, oxz)
            if er_ok(er, max_er):
                if kfind(omap, exz) is None:
                    omap[exz] = oxz
            else:
                enqueue(z, d_tdir(exz), oxz, min_length, queue, seen)
    remove_submaximal(omap)
    # eliminateReachableEdges
    partition_transitive(omap, max_er, min_length)
    shortest = -1
    for k in omap:
        cur = omap[k].olen(0)
        if shortest == -1 or cur < shortest:
            shortest = cur
    seen = []
    queue = []
    dir_x = removal.dir
    for e in [e for e in x.edges if e.dir == dir_x]:
        if e is removal:
            continue
        ed = e.desc()
        ovr = e.overlap()
        if ovr.olen(0) >= shortest and not ovr.m.containment():
            queue.append((ed, ovr))
            seen.append(ed)
    while queue:
        if not omap:
            return omap
        exy, oxy = queue.pop(0)
        for k in sorted(list(omap), key=dkey):
            oxz = omap[k]
            elim = False
            if oxy.olen(0) >= oxz.olen(0):
                if exy[0] is k[0]:
                    elim = True
                else:
                    elim = is_transitive(exy[0], k[0], oxy, oxz, max_er, min_length)
            if elim:
                del omap[k]
        if omap:
            enqueue(exy[0], d_tdir(exy), oxy, shortest, queue, seen)
    return omap


# ---------------------------------------------------------------------------------------------------------------
def run(c):
    g = Graph(c['errorRate'], c['minOverlap'], c['hasTransitive'], c['exact'])
    for vid, seq, ss in c['vertices']:
        v = Vertex(vid, seq)
        if ss:
            v.contained = True
            g.has_containment = True
        g.V[vid] = v
    for (i1, i2, s1, e1, l1, s2, e2, l2, rc_, nd) in c['overlaps']:
        o = Overlap(i1, i2, Match(Coord(s1, e1, l1), Coord(s2, e2, l2), rc_, nd))
        if o.m.min_len() >= c['loadMinOverlap']:
            g.create_edges(o, True, c['maxEdges'])
    g.super_repeat()
    dups = g.duplicate()
    ident = g.identical() if c['removeIdentical'] else 0
    rounds = contained = 0
    if c['removeContained']:
        while g.has_containment:
            contained += g.contain_remove()
            rounds += 1
    out = []
    for v in g.vs():
        out.append([v.id, v.contained, [[e.end.id, bool(e.dir), bool(e.comp), e.coord.s, e.coord.e, e.coord.l] for e in v.edges]])
    return dict(vertices=out, hasContainment=g.has_containment, rounds=rounds, remodeled=g.remodeled, identical=ident, contained=contained, dups=dups)


# ---------------------------------------------------------------------------------------------------------------
# case generation: reads of a mutated genome, brute-force overlaps, irreducible (transitively reduced) dovetail edges
# ---------------------------------------------------------------------------------------------------------------

def mutate(s, rng, rate):
    s = list(s)
    for i in range(len(s)):
        if rng.random() < rate:
            s[i] = rng.choice([x for x in 'ACGT' if x != s[i]])
    return ''.join(s)


def ham(a, b):
    return sum(1 for x, y in zip(a, b) if x != y)


def perspective(reads, i, j, rc_, er, min_ol):
    """overlaps of read i (as read 1) with read j (read 2, optionally reverse-complemented): best dovetail per side + best containment."""
    X, Y = reads[i], reads[j]
    Yp = rc(Y) if rc_ else Y
    lx, ly = len(X), len(Yp)
    out = {'suf': None, 'pre': None, 'cont': None}
    for L in range(min(lx, ly) - 1, min_ol - 1, -1):
        m = ham(X[lx - L:], Yp[:L])
        if m / L <= er:
            cY = (ly - L, ly - 1) if rc_ else (0, L - 1)
            out['suf'] = (lx - L, lx - 1, cY[0], cY[1], m)
            break
    for L in range(min(lx, ly) - 1, min_ol - 1, -1):
        m = ham(X[:L], Yp[ly - L:])
        if m / L <= er:
            cY = (0, L - 1) if rc_ else (ly - L, ly - 1)
            out['pre'] = (0, L - 1, cY[0], cY[1], m)
            break
    best = None
    if ly <= lx:
        for off in range(0, lx - ly + 1):
            m = ham(X[off:off + ly], Yp)
            if m / ly <= er and (best is None or m < best[4]):
                best = (off, off + ly - 1, 0, ly - 1, m)
    else:
        for off in range(0, ly - lx + 1):
            m = ham(X, Yp[off:off + lx])
            if m / lx <= er and (best is None or m < best[4]):
                cY = (ly - (off + lx), ly - 1 - off) if rc_ else (off, off + lx - 1)
                best = (0, lx - 1, cY[0], cY[1], m)
    out['cont'] = best
    return out


def gen_case(rng):
    glen = rng.randint(80, 150)
    g = ''.join(rng.choice('ACGT') for _ in range(glen))
    rl = rng.randint(22, 40)
    er = rng.choice([0.0, 0.03, 0.05, 0.1])
    n = rng.randint(14, 30)
    reads = []
    for _ in range(n):
        s = rng.randrange(0, glen - rl + 1)
        r = g[s:s + rng.choice([rl, rl - 8, rl - 12, rl + 5, rl + 12]) if s + rl + 5 <= glen else s + rl]
        r = mutate(r, rng, 0.02 if er > 0 else 0)
        reads.append(rc(r) if rng.random() < 0.5 else r)
    if rng.random() < 0.5:
        reads.append(reads[rng.randrange(len(reads))])
    if rng.random() < 0.4:
        r = reads[rng.randrange(len(reads))]
        a = rng.randrange(0, len(r) // 3)
        reads.append(r[a:len(r) - rng.randrange(0, len(r) // 3)])
    min_ol = rng.choice([8, 10, 12])
    ids = ['r%02d' % i for i in range(len(reads))]
    ids2 = list(ids)
    if rng.random() < 0.3:
        ids2 = [('x' if rng.random() < 0.5 else '') + i for i in ids]
    # complete overlap set from every read's perspective
    recs = []
    cont_done = set()
    per_vertex = {}
    verts = {}
    gtmp = Graph(er, min_ol, False, False)
    for i in range(len(reads)):
        v = Vertex(ids2[i], reads[i])
        gtmp.V[ids2[i]] = v
    for i in range(len(reads)):
        omap = {}
        for j in range(len(reads)):
            if i == j:
                continue
            for rc_ in (False, True):
                p = perspective(reads, i, j, rc_, er, min_ol)
                for kind in ('suf', 'pre'):
                    if p[kind] is not None:
                        s1, e1, s2, e2, nd = p[kind]
                        o = Overlap(ids2[i], ids2[j], Match(Coord(s1, e1, len(reads[i])), Coord(s2, e2, len(reads[j])), rc_, nd))
                        if o.m.containment():
                            continue
                        d = (gtmp.V[ids2[j]], 1 if o.m.c[0].left() else 0, 1 if rc_ else 0)
                        if kfind(omap, d) is None:
                            omap[d] = o
                if p['cont'] is not None and (min(i, j), max(i, j), rc_) not in cont_done:
                    cont_done.add((min(i, j), max(i, j), rc_))
                    s1, e1, s2, e2, nd = p['cont']
                    recs.append((ids2[i], ids2[j], s1, e1, len(reads[i]), s2, e2, len(reads[j]), rc_, nd))
        partition_transitive(omap, f32(er), min_ol)
        for k in sorted(omap, key=dkey):
            o = omap[k]
            recs.append((o.id[0], o.id[1], o.m.c[0].s, o.m.c[0].e, o.m.c[0].l, o.m.c[1].s, o.m.c[1].e, o.m.c[1].l, o.m.rc, o.m.nd))
    rng.shuffle(recs)
    ss = [False] * len(reads)
    if rng.random() < 0.2:
        ss[rng.randrange(len(reads))] = True
    return dict(vertices=[[ids2[i], reads[i], ss[i]] for i in range(len(reads))], overlaps=[list(r) for r in recs],
                errorRate=er, minOverlap=min_ol, hasTransitive=rng.random() < 0.15, exact=rng.random() < 0.1,
                loadMinOverlap=rng.choice([0, 0, min_ol]), maxEdges=rng.choice([128, 128, 128, 6]),
                removeIdentical=rng.random() < 0.4, removeContained=rng.random() < 0.9)


def main():
    seed, n, out = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    rng = random.Random(seed)
    rows, tries = [], 0
    while len(rows) < n and tries < n * 10:
        tries += 1
        try:
            c = gen_case(rng)
            c['exp'] = run(c)
        except AssertionError:
            continue
        rows.append(c)
    with open(out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r) + '\n')
    print(len(rows), 'cases', tries, 'tries', file=sys.stderr)


if __name__ == '__main__':
    main()
