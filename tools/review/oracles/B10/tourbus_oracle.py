"""Oracle for audit round 4, WP8 (A21-29, Tour Bus deviations 1-4): transcription of the Velvet 1.2.10 pieces that fix
the ORDER of the Tour Bus (dzerbino/velvet src, fetched as text with a neutral User-Agent):

  dfib.c / dfibHeap.c   Fibonacci heap with double keys (dfh_insertkey, dfh_replacekey(data), dfh_extractmin(el),
                        dfh_consolidate, dfh_heaplink, dfh_cut, dfh_cascading_cut, dfhe_insertafter/-before/remove,
                        dfh_delete = replace key by INT_MIN + extract) used for the Dijkstra queue `dheap`;
  fib.c / fibHeap.c     the same heap with integer keys, used for the starting points;
  correctedGraph.c      determineEligibleStartingPoints (+1 then -1 inserted with key -maxmult, extraction order =
                        starting order), nextStartingPoint, tourBus (heap pop), initializeTodoLists (tickets sorted by the
                        SIGNED node id), remapNodeTimesOntoTargetNode (+ remapNodeInwardReferencesOntoNode),
                        remapNodeFibHeapReferencesOntoNode, remapNodeOntoNeighbour (order: times of the node and of its twin,
                        arcs, heap references of the twin, then of the node), foldSymmetricalNode (reference block),
                        remapBackOfNodeTimesOntoNeighbour / remapBackOfNodeMarkers (halfway point, virtual coverage).

Model: the wp14 unitig-graph oracle (wp14_oracle.TourBus) with its queue, start order, ticket order and time/heap remap replaced by the
transcriptions above, node pairs numbered by the ordinal order of min(sequence, reverse complement) with the smaller spelling
as +id (single strand: ids by ordinal spelling).  The palindromic fold and the unequal-length remap with node splitting
(deviations 9/10 of the old table) are modelled in `clean_up` below; see the Evidence file for what the unitig model cannot represent.
Usage: python3 -I tourbus_oracle.py OUT.jsonl [cases] [seed]        (Tour Bus corpus)
       python3 -I tourbus_oracle.py heap OUT.jsonl CASES SEED        (Fibonacci-heap operation logs)
"""
import json
import random
import sys

sys.path.insert(0, __file__.rsplit('/', 1)[0])
import wp4_oracle as w4  # noqa: E402
import wp5_oracle as w5  # noqa: E402
import wp14_oracle as w14  # noqa: E402

INT_MIN = -2147483648.0


class HNode:
    __slots__ = ('key', 'data', 'degree', 'mark', 'p', 'child', 'left', 'right')

    def __init__(self):
        self.key = 0.0; self.data = None; self.degree = 0; self.mark = 0
        self.p = None; self.child = None; self.left = self; self.right = self


class DFibHeap:
    """dfib.c, statement by statement."""

    def __init__(self):
        self.n = 0; self.min = None; self.root = None

    # -- element lists
    @staticmethod
    def insertafter(a, b):
        if a is a.right:
            a.right = b; a.left = b; b.right = a; b.left = a
        else:
            b.right = a.right; a.right.left = b; a.right = b; b.left = a

    def insertbefore(self, a, b):
        self.insertafter(a.left, b)

    @staticmethod
    def remove(x):
        ret = None if x is x.left else x.left
        if x.p is not None and x.p.child is x:
            x.p.child = ret
        x.right.left = x.left; x.left.right = x.right
        x.p = None; x.left = x; x.right = x
        return ret

    def insertrootlist(self, x):
        if self.root is None:
            self.root = x; x.left = x; x.right = x
            return
        self.insertafter(self.root, x)

    def removerootlist(self, x):
        if x.left is x:
            self.root = None
        else:
            self.root = self.remove(x)

    # -- public
    def insertkey(self, key, data):
        x = HNode(); x.data = data; x.key = key
        self.insertrootlist(x)
        if self.min is None or x.key < self.min.key:
            self.min = x
        self.n += 1
        return x

    def replacekey(self, x, key):
        okey = x.key
        assert not key > x.key          # dfh_comparedata > 0 would abort()
        r = 0 if key == x.key else -1
        x.key = key
        if r == 0:
            return okey
        y = x.p
        if y is not None and x.key <= y.key:
            self.cut(x, y); self.cascading_cut(y)
        if x.key <= self.min.key:
            self.min = x
        return okey

    def extractmin(self):
        if self.min is None:
            return None
        z = self.extractminel()
        return z.data

    def delete(self, x):
        k = x.data
        self.replacekey(x, INT_MIN)
        self.extractmin()
        return k

    # -- private
    def extractminel(self):
        ret = self.min
        orig = None
        x = ret.child
        while x is not orig and x is not None:
            if orig is None:
                orig = x
            y = x.right
            x.p = None
            self.insertrootlist(x)
            x = y
        self.removerootlist(ret)
        self.n -= 1
        if self.n == 0:
            self.min = None
        else:
            self.min = ret.right
            self.consolidate()
        return ret

    def consolidate(self):
        a = [None] * 160
        while self.root is not None:
            w = self.root; x = w
            self.removerootlist(w)
            d = x.degree
            while a[d] is not None:
                y = a[d]
                if x.key > y.key:
                    x, y = y, x
                self.heaplink(y, x)
                a[d] = None
                d += 1
            a[d] = x
        self.min = None
        for e in a:
            if e is not None:
                self.insertrootlist(e)
                if self.min is None or e.key < self.min.key:
                    self.min = e

    def heaplink(self, y, x):
        if x.child is None:
            x.child = y
        else:
            self.insertbefore(x.child, y)
        y.p = x; x.degree += 1; y.mark = 0

    def cut(self, x, y):
        self.remove(x); y.degree -= 1
        self.insertrootlist(x); x.p = None; x.mark = 0

    def cascading_cut(self, y):
        while y.p is not None:
            z = y.p
            if y.mark == 0:
                y.mark = 1
                return
            self.cut(y, z); y = z


class TourBus2(w14.TourBus):
    def __init__(self, g, max_read_length=100, max_divergence=0.2, max_gaps=3):
        super().__init__(g, max_read_length, max_divergence, max_gaps)
        seq = g.seq
        self.vid = {}
        if g.rc:
            reps = sorted({abs(x) for x in self.ids})
            pairs = sorted(reps, key=lambda i: min(seq[i], seq[-i]))
            for j, i in enumerate(pairs, 1):
                plus = i if seq[i] < seq[-i] else -i
                self.vid[plus] = j; self.vid[-plus] = -j
            self.plus = {j: (i if seq[i] < seq[-i] else -i) for j, i in enumerate(pairs, 1)}
        else:
            order = sorted(self.ids, key=lambda x: seq[x])
            for j, x in enumerate(order, 1):
                self.vid[x] = j
            self.plus = {j: x for j, x in enumerate(order, 1)}
        self.dheap = DFibHeap()
        self.dnode = {x: None for x in self.ids}

    # ---- start order: determineEligibleStartingPoints
    def run(self):
        heap = DFibHeap()
        for j in sorted(self.plus):
            node = self.plus[j]
            if not self.live(node):
                continue
            for x in ((node, -node) if self.g.rc else (node,)):
                mm = max([self.mult(x, y) for y in self.out(x)] or [0])
                heap.insertkey(-float(mm), x)
        starts = []
        while True:
            x = heap.extractmin()
            if x is None:
                break
            starts.append(x)
        self.start_list = starts
        for s in starts:
            if not self.live(s) or self.status[s] > 0:
                continue
            self.start = s
            self.tour_bus(s)
            self.update_node_status(self.start)
        return self.changed

    def tour_bus(self, s):
        self.time[s] = 0.0
        self.prev[s] = s
        cur = s
        while cur is not None:
            self.dnode[cur] = None
            self.tour_bus_node(cur)
            cur = self.pop_heap()

    def pop_heap(self):
        while True:
            x = self.dheap.extractmin()
            if x is None:
                return None
            if self.live(x):
                return x

    def tour_bus_node(self, node):
        self.status[node] = 2
        self.active = node
        t0 = self.time[node]
        todo = sorted({d for d in self.out(node) if d != node}, key=self.vid.get)
        done = set()
        while todo:
            d = todo.pop(0)
            if self.prev[d] == self.active:
                continue
            done.add(d)
            if not self.live(d) or d not in self.out(self.active):
                continue
            before = self.active
            self.tour_bus_arc(self.active, d, t0)
            if self.active != before:
                for t in self.out(self.active):
                    if t != self.active and t not in done and t not in todo:
                        todo.append(t)
                todo.sort(key=self.vid.get)

    def tour_bus_arc(self, origin, dest, origin_time):
        old = self.prev[dest]
        if old == origin or self.status[dest] == 1:
            return
        m = self.mult(origin, dest)
        total = origin_time + (self.length(origin) / m if m else float('inf'))
        dt = self.time[dest]
        if dt == -1:
            self.time[dest] = total
            self.dnode[dest] = self.dheap.insertkey(total, dest)
            self.prev[dest] = origin
        elif dt > total:
            if self.dnode[dest] is None:
                return
            self.time[dest] = total
            self.dheap.replacekey(self.dnode[dest], total)
            self.prev[dest] = origin
            self.compare_paths(dest, old)
        else:
            if dt == self.time[origin] and self.is_previous(dest, origin):
                return
            self.compare_paths(dest, origin)

    # ---- remap of a slow node onto its fast neighbour (remapNodeOntoNeighbour order)
    def remap_times(self, source, target, fallback):
        if target is None:
            return self.remove_times(source, fallback)

    def remove_times(self, source, fallback):
        e = self.dnode.get(source)
        if e is not None:
            self.dheap.delete(e); self.dnode[source] = None
        if self.active == source:
            self.active = fallback
        if self.start == source:
            self.start = fallback
        for d in self.ids:
            if d != source and self.prev[d] == source:
                self.prev[d] = None
        self.prev[source] = None

    def times_onto_target(self, source, target):
        nt = self.time[source]; previous = self.prev[source]; tt = self.time[target]
        if nt == -1:
            return
        if previous == source:
            self.time[target] = nt; self.prev[target] = target
        elif tt == -1 or tt > nt or (tt == nt and not self.is_previous(target, previous)):
            self.time[target] = nt
            if previous != self.twin(source):
                self.prev[target] = previous
            else:
                self.prev[target] = self.twin(target)
        for d in self.out(source):                     # remapNodeInwardReferencesOntoNode
            if d == target or d == source:
                continue
            if self.prev[d] == source:
                self.prev[d] = target
        self.prev[source] = None

    def heap_refs(self, source, target):
        se = self.dnode.get(source); te = self.dnode.get(target)
        if se is None:
            return
        if te is None:
            self.dnode[target] = se; se.data = target
        elif te.key > se.key:
            self.dnode[target] = se; se.data = target
            self.dheap.delete(te)
        else:
            self.dheap.delete(se)
        self.dnode[source] = None

    def remap_node_onto_neighbour(self, source, target):
        self.times_onto_target(source, target)
        if self.twin(source) is not None:
            self.times_onto_target(self.twin(source), self.twin(target))
        for s, t in ((source, target),) + (((self.twin(source), self.twin(target)),) if self.twin(source) is not None else ()):
            if self.active == s:
                self.active = t
        if self.twin(source) is not None:
            self.heap_refs(self.twin(source), self.twin(target))
        self.heap_refs(source, target)
        if self.start == source:
            self.start = target
        if self.twin(source) is not None and self.start == self.twin(source):
            self.start = self.twin(target)


STATS = {'fold': 0, 'backSlowToFast': 0, 'backFastToSlow': 0, 'equalRemap': 0, 'cleanUps': 0}


def tdiv(a, b):
    """C integer division (truncation toward zero)."""
    q = abs(a) // abs(b)
    return q if (a >= 0) == (b > 0) else -q


class M:
    """A passage marker of the compared paths (node, start, finish, links), correctedGraph.c comparePaths."""
    __slots__ = ('node', 'start', 'finish', 'prev', 'next', 'oi')

    def __init__(self, node, oi):
        self.node = node; self.start = 0; self.finish = 0; self.prev = None; self.next = None; self.oi = oi


def link(nodes, tag):
    ms = [M(n, i if tag == 's' else 1000 + i) for i, n in enumerate(nodes)]
    for a, b in zip(ms, ms[1:]):
        a.next = b; b.prev = a
    return ms


def map_both(F, fast, slow):
    """mapSlowOntoFast with both mappings (dfs traceback of the LCS matrix)."""
    si, fi = len(slow), len(fast)
    s2f = [0] * (si + 1); f2s = [0] * (fi + 1)
    while si > 0 and fi > 0:
        sim = 1 if fast[fi - 1] == slow[si - 1] else 0
        if F[fi][si] == F[fi - 1][si - 1] + sim:
            fi -= 1; si -= 1
            f2s[fi] = si; s2f[si] = fi
        elif F[fi][si] == F[fi - 1][si]:
            fi -= 1
            f2s[fi] = si - 1
        else:
            si -= 1
            s2f[si] = fi - 1
    while si > 0:
        si -= 1; s2f[si] = -1
    while fi > 0:
        fi -= 1; f2s[fi] = -1
    s2f[len(slow)] = len(fast); f2s[len(fast)] = len(slow)
    return s2f, f2s


def clean_up(self, fp, sp, fs, ss, F):
    """cleanUpRedundancy: the Velvet loop on passage markers, with remapBackOfNode (unequal aligned lengths: node split,
    virtual coverage moved by the halfway point) and foldSymmetricalNode (slow node = twin of a fast node)."""
    STATS['cleanUps'] += 1
    s2f, f2s = map_both(F, fs, ss)
    slow = link(sp, 's'); fast = link(fp, 'f')
    total = 0
    for m in slow[1:]:
        m.start = total; total += self.length(m.node); m.finish = total
    total = 0
    for m in fast[1:]:
        m.start = total; total += self.length(m.node); m.finish = total
    final = total
    ln = {}
    for n in set(sp) | set(fp):
        ln[n] = self.length(n)
    vcov = {abs(n): self.g.cov[abs(n)] for n in set(sp) | set(fp)}
    owner = {}                       # pair of a slow node that holds a piece of fast sequence -> fast pair
    sm, fm = slow[1], fast[1]
    sc = fc = 0
    remove, remaps, pairs = [], [], [(0, 1000)]
    fold_nodes = []
    while sm is not None and fm is not None:
        if sm.next is None:
            sl = final
        else:
            sl = s2f[sm.finish - 1] if sm.finish != 0 else s2f[0]
            if sl < sc:
                sl = sc
        fl = fm.finish - 1
        if fl < fc:
            fl = fc
        sn, fn = sm.node, fm.node
        if sn == fn:
            if fl > sl: sc = fl
            elif fl < sl: fc = sl
            pairs.append((sm.oi, fm.oi)); sm = sm.next; fm = fm.next
        elif self.twin(fn) is not None and sn == self.twin(fn):
            if fl > sl: sc = fl
            elif fl < sl: fc = sl
            sm = sm.next; fm = fm.next
            self.fold(fn)
            STATS['fold'] += 1
        elif leads(sm, fn):
            while sm.node != fn:
                remove.append(sm.node); sm = sm.next
        elif leads(fm, sn):
            while fm.node != sn:
                fm = fm.next
        elif sl == fl:
            STATS['equalRemap'] += 1
            remaps.append((sn, fn)); pairs.append((sm.oi, fm.oi))
            vcov[abs(fn)] += vcov[abs(sn)]; vcov[abs(sn)] = 0
            sm = sm.next; fm = fm.next
        elif sl < fl:
            STATS['backFastToSlow'] += 1
            back(self, fn, fm, sn, sm, False, f2s, s2f, ln, vcov, owner, fast)
            remove.append(sn)
            sm = sm.next
        else:
            STATS['backSlowToFast'] += 1
            back(self, sn, sm, fn, fm, True, s2f, f2s, ln, vcov, owner, fast)
            fm = fm.next
    torem = list(dict.fromkeys(remove + [r[0] for r in remaps]))
    if not torem:
        return
    for r in torem:
        if r in fp or (self.twin(r) is not None and self.twin(r) in fp):
            return
    # coverage: every pair of the fast path ends up with the virtual coverage of the nodes that hold its sequence
    fpairs = {abs(n) for n in fp[1:]}
    delta = {}
    for p in fpairs:
        got = vcov[p] + sum(vcov[abs(n)] for n, o in owner.items() if o == p)
        delta[p] = got - self.g.cov[p]
    # arcs (aligned, equal-length pairs only)
    aadds = []
    for a, b in zip(pairs, pairs[1:]):
        if b[0] != a[0] + 1 or b[1] != a[1] + 1:
            continue
        sa, sb, fa, fb = sp[a[0]], sp[b[0]], fp[a[1] - 1000], fp[b[1] - 1000]
        if sa == fa and sb == fb:
            continue
        aadds.append((fa, fb, self.mult(sa, sb)))
    for p, add in delta.items():
        if add:
            self.g.cov[p] += add
            key = self.g.seq[p][:self.k]
            self.g.F[key] = self.g.F.get(key, 0) + add
    for fa, fb, mu in aadds:
        if mu:
            w = self.g.seq[fa][-self.k:] + self.g.seq[fb][self.k - 1]
            self.g.F1[w] = self.g.F1.get(w, 0) + mu
    fallback = fp[max(0, len(fp) - 2)]
    tmap = dict(remaps)
    for r in torem:
        if r in tmap:
            self.remap_node_onto_neighbour(r, tmap[r])
        else:
            self.remove_times(r, fallback)
            if self.twin(r) is not None:
                self.remove_times(self.twin(r), self.twin(fallback))
    for r in torem:
        self.g.destroy(r)
    self.changed = True


def leads(marker, node):
    while marker is not None:
        if marker.node == node:
            return True
        marker = marker.next
    return False


def back(self, source, smarker, target, tmarker, slow_to_fast, s2t, t2s, ln, vcov, owner, fast):
    """remapBackOfNodeMarkersOntoNeighbour for the path marker + the virtual coverage block, splitNodeDescriptor lengths.
    s2t / t2s: sourceToTargetMapping / targetToSourceMapping."""
    if smarker.prev is not None and smarker.prev.node == target:
        return
    aligned_t = tmarker.finish - tmarker.start
    aligned_s = smarker.finish - smarker.start
    real_s = ln[source]
    if aligned_s > 0 and tmarker.finish > 0:
        halfway = tdiv((t2s[tmarker.finish - 1] - smarker.start + 1) * real_s, aligned_s)
    else:
        halfway = 0
    halfway = max(0, min(halfway, real_s))
    offset = real_s - halfway
    # the marker of the source path: split at the breakpoint, the front part lives on the target
    if real_s > 0:
        bp = tdiv(halfway * (smarker.finish - smarker.start), real_s)
        if bp > smarker.finish - smarker.start:
            bp = smarker.finish - smarker.start
        bp += smarker.start
    else:
        bp = smarker.start
    nm = M(target, -5)
    nm.start = smarker.start; nm.finish = bp
    smarker.start = bp
    nm.prev = smarker.prev; nm.next = smarker
    if smarker.prev is not None:
        smarker.prev.next = nm
    smarker.prev = nm
    # virtual coverage
    if aligned_s != 0:
        cov = tdiv(vcov[abs(source)] * halfway, aligned_s)
        vcov[abs(target)] += cov
        vcov[abs(source)] -= cov
    ln[source] = offset
    if not slow_to_fast:
        ln[target] = halfway
        owner[target] = abs(source)      # the slow node now holds the front of the fast node's sequence


def fold(self, node):
    """foldSymmetricalNode: the Dijkstra state block (times / previous / active / starting node). The arc moves and the
    marker/read bookkeeping have no effect on the k-mer set (the twin's arcs are the node's reversed in-arcs)."""
    twin = self.twin(node)
    if len(self.out(node)) < len(self.out(twin)):
        node, twin = twin, node
    t, p = self.time, self.prev
    if t[node] == -1 and t[twin] == -1:
        pass
    elif t[node] == -1:
        t[node] = t[twin]
    elif t[twin] == -1:
        t[twin] = t[node]; p[twin] = p[node]
    elif p[node] == node:
        t[twin] = t[node]; p[twin] = twin
    elif t[node] < t[twin]:
        t[twin] = t[node]; p[twin] = p[node]
    elif t[node] == t[twin] and self.is_previous(node, twin):
        p[twin] = p[node]
    else:
        t[node] = t[twin]
    p[node] = twin
    for d in self.out(twin):
        if d == node or d == twin:
            continue
        if p[d] == twin:
            p[d] = node
    if twin == self.active:
        self.active = node
    if self.start == node:
        self.start = twin


TourBus2.clean_up = clean_up
TourBus2.fold = fold


def clean(reads, k, rc, clip, cov_cutoff, auto, bubbles, maxlen=100, div=0.2, gaps=3):
    F = w5.occurrences(reads, k, k)
    F1 = w5.occurrences(reads, k, k + 1)
    ks = w4.kmer_set(reads, k, rc)
    build = lambda s: w5.Graph(s, k, rc, F, F1)
    g = build(ks)
    if clip:
        g.clip_tips_pg()
    if bubbles:
        g = build(g.kmers())
        if TourBus2(g, maxlen, div, gaps).run():
            g = build(g.kmers())
    if clip:
        g.clip_tips_hard()
        g = build(g.kmers())
    cutoff = cov_cutoff
    if cutoff <= 0 and auto:
        cutoff = g.estimated_cov() / 2
    if cutoff > 0:
        g.remove_low_coverage(cutoff)
        g = build(g.kmers())
        g.remove_low_coverage(cutoff)
        if clip:
            g = build(g.kmers())
            g.clip_tips_hard()
    return g.kmers()


def expected(case):
    w5.clean = lambda reads, k, rc, clip, cov, auto: clean(reads, k, rc, clip, cov, auto, case['bubbles'],
                                                          case.get('maxLen', 100), case.get('div', 0.2),
                                                          case.get('gaps', 3))
    return w5.expected(case)


def _reads(rng, srcs, rl, strand_mix=0.7):
    reads = []
    for src, depth in srcs:
        n = len(src)
        for _ in range(max(1, depth * n // rl) + 2):
            st = rng.randint(0, max(0, n - rl))
            r = src[st:st + rl]
            reads.append(r if rng.random() < strand_mix else w4.revc(r))
    return reads


def indel_case(rng):
    """A one- to three-base deletion / insertion haplotype: the two branches have different lengths (unequal aligned lengths)."""
    k = rng.choice([5, 7, 9, 11])
    n = rng.randint(50, 110)
    genome = ''.join(rng.choice('ACGT') for _ in range(n))
    p = rng.randint(k + 2, max(k + 3, n - k - 6))
    d = rng.randint(1, 3)
    var = genome[:p] + genome[p + d:] if rng.random() < 0.5 else genome[:p] + ''.join(rng.choice('ACGT') for _ in range(d)) + genome[p:]
    rl = rng.randint(k + 6, k + 16)
    hi = rng.randint(3, 7)
    lo = hi if rng.random() < 0.25 else rng.randint(1, 3)          # sometimes equal coverage: heap ties decide
    return genome, k, _reads(rng, [(genome, hi), (var, lo)], rl)


def palin_case(rng):
    """A genome containing an inverted repeat (a self-complementary stretch, i.e. a palindromic path) with a planted variant."""
    k = rng.choice([5, 7, 9])
    arm = ''.join(rng.choice('ACGT') for _ in range(rng.randint(k + 3, k + 14)))
    mid = ''.join(rng.choice('ACGT') for _ in range(rng.randint(0, 3)))
    left = ''.join(rng.choice('ACGT') for _ in range(rng.randint(8, 25)))
    right = ''.join(rng.choice('ACGT') for _ in range(rng.randint(8, 25)))
    genome = left + arm + mid + w4.revc(arm) + right
    var = list(genome)
    pos = rng.randint(len(left), len(genome) - len(right) - 1)
    var[pos] = rng.choice([c for c in 'ACGT' if c != var[pos]])
    var = ''.join(var)
    rl = rng.randint(k + 5, k + 14)
    hi = rng.randint(3, 6)
    lo = hi if rng.random() < 0.3 else rng.randint(1, 3)
    return genome, k, _reads(rng, [(genome, hi), (var, lo)], rl)


def tie_case(rng):
    """SNP bubble with equal depth on both haplotypes: arrival times tie."""
    k = rng.choice([5, 7, 9, 11])
    n = rng.randint(40, 100)
    genome = ''.join(rng.choice('ACGT') for _ in range(n))
    var = list(genome)
    p = rng.randint(k + 2, max(k + 3, n - k - 6))
    var[p] = rng.choice([c for c in 'ACGT' if c != var[p]])
    rl = rng.randint(k + 6, k + 16)
    d = rng.randint(2, 5)
    return genome, k, _reads(rng, [(genome, d), (''.join(var), d)], rl)


def wp8_case(rng):
    mode = rng.random()
    if mode < 0.25:
        genome, k, reads = indel_case(rng)
    elif mode < 0.45:
        genome, k, reads = palin_case(rng)
    elif mode < 0.65:
        genome, k, reads = tie_case(rng)
    else:
        c = w14.random_case(rng)
        genome, k, reads = c['genome'], c['k'], c['reads']
    return {"reads": reads, "k": k, "rc": rng.random() < 0.85, "minContig": rng.choice([1, k, 2 * k]),
            "clip": rng.random() < 0.7, "cov": rng.choice([0, 0, 0, 2, 3]), "auto": rng.random() < 0.15,
            "bubbles": True, "genome": genome,
            "maxLen": rng.choice([100, 100, 100, 30]), "div": rng.choice([0.2, 0.2, 0.05, 0.5]),
            "gaps": rng.choice([3, 3, 0, 5])}


def heap_cases(rng, n):
    """Random operation sequences on the Fibonacci heap (insert with many equal keys, replace-key to a smaller key, delete, extract-min)."""
    cases = []
    for _ in range(n):
        h = DFibHeap(); handles = []; alive = []; ops = []; out = []; data = 0
        for _ in range(rng.randint(10, 80)):
            r = rng.random()
            if r < 0.5 or not alive:
                key = float(rng.randint(-3, 6)) if rng.random() < 0.8 else rng.randint(0, 12) / 4.0
                handles.append(h.insertkey(key, data)); alive.append(len(handles) - 1)
                ops.append(['i', key, data]); data += 1
            elif r < 0.75:
                x = h.extractmin()
                out.append(x); ops.append(['x'])
                alive = [a for a in alive if handles[a].data != x]
            elif r < 0.9:
                a = rng.choice(alive)
                e = handles[a]
                nk = e.key - rng.choice([0, 1, 2, 5])
                if nk > e.key:
                    nk = e.key
                h.replacekey(e, nk); ops.append(['r', a, nk])
            else:
                a = rng.choice(alive)
                out.append(h.delete(handles[a])); ops.append(['d', a])
                alive.remove(a)
        while h.min is not None:
            out.append(h.extractmin())
        cases.append({"ops": ops, "out": out})
    return cases


if __name__ == '__main__' and sys.argv[1] == 'heap':
    rng = random.Random(int(sys.argv[4]))
    with open(sys.argv[2], 'w') as fh:
        for c in heap_cases(rng, int(sys.argv[3])):
            fh.write(json.dumps(c) + '\n')
elif __name__ == '__main__':
    out = sys.argv[1]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    rng = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 20261205)
    old_exp = w14.expected
    with open(out, 'w') as fh:
        diff_old = diff_nb = 0
        written = 0
        while written < n:
            c = wp8_case(rng)
            c['exp'] = expected(c)
            if c['exp']['cycles']:
                continue                     # isolated cycles are reported by the C# unit as contigs; the corpus keeps acyclic cases only
            written += 1
            c['expOld'] = old_exp(c)
            c['expNoBubble'] = expected(dict(c, bubbles=False))
            diff_old += c['exp']['contigs'] != c['expOld']['contigs']
            diff_nb += c['exp']['contigs'] != c['expNoBubble']['contigs']
            c['changedVsPreviousModel'] = c['exp']['contigs'] != c['expOld']['contigs']
            del c['expOld']
            fh.write(json.dumps(c) + '\n')
    print(STATS, file=sys.stderr)
    print(n, 'cases;', diff_nb, 'where the tour bus changes the contigs;', diff_old, 'differ from the old (wp14) model', file=sys.stderr)
