"""Oracle for audit round 1, WP14 (A2-3 bubble removal): Python transcription of Velvet 1.2.10 Tour Bus
(dzerbino/velvet src/correctedGraph.c, fetched with a neutral User-Agent): correctGraph, determineEligibleStartingPoints,
nextStartingPoint, tourBus, tourBusNode, tourBusArc, isPreviousToNode, comparePaths, extractSequence,
compareSequences (score = LCS: match 1, mismatch 0, indel 0; fail when LCS < maxLength - MAXGAPS or
1 - LCS/maxLength > MAXDIVERGENCE), mapSlowOntoFast, cleanUpRedundancy, updateNodeStatus.  Defaults of run2.c:
-max_branch_length 100 (MAXREADLENGTH; MAXNODELENGTH = 2 * that), -max_divergence 0.2, -max_gap_count 3.  The
Tour Bus runs always in velvetg (no switch).  Order in velvetg: clipTips_pg -> correctGraph(tour bus, then
clipTipsHard) -> estimated_cov / -cov_cutoff -> clipTipsHard.

Model (same as the C# unit and wp5_oracle): unitig graph on the k-mer set; node = unitig, arcs = (k-1)-overlaps,
arc multiplicity = (k+1)-mer count, node coverage = k-mer count; ids are oriented (+i / -i).  Deviations, shared with
the C# unit and recorded in the Evidence file:
  * arcs are implied by the (k-1)-overlap, so a merge cannot create arcs: the slow path's nodes are removed, their coverage
    and the multiplicity of the path arcs are added to the aligned fast nodes (equal aligned length case,
    remapNodeOntoNeighbour); for unequal aligned lengths (remapBackOfNodeOntoNeighbour splits a node and keeps the
    slow tail) the slow node is dropped without transfer;
  * a bubble whose slow node is the twin of a fast node (Velvet foldSymmetricalNode) is left untouched;
  * ties of the Fibonacci heaps (unspecified in Velvet) are broken by the spelled sequence of the oriented node.
Usage: python3 -I wp14_oracle.py OUT.json [cases] [seed]
"""
import json
import random
import sys

sys.path.insert(0, __file__.rsplit('/', 1)[0])
import wp4_oracle as w4  # noqa: E402
import wp5_oracle as w5  # noqa: E402

revc = w4.revc


class TourBus:
    def __init__(self, g, max_read_length=100, max_divergence=0.2, max_gaps=3):
        self.g = g
        self.MAXREAD = max_read_length
        self.MAXNODE = 2 * max_read_length
        self.DIV = max_divergence
        self.GAPS = max_gaps
        self.k = g.k
        self.ids = [x for i in sorted(g.alive) for x in ((i, -i) if g.rc else (i,))]
        self.key = lambda x: g.seq[x]
        self.time = {x: -1.0 for x in self.ids}
        self.prev = {x: None for x in self.ids}
        self.status = {x: 0 for x in self.ids}
        self.heap = {}            # node -> time (in heap)
        self.F1 = g.F1
        self.cov = dict(g.cov)    # per node pair (positive id)
        self.changed = False

    # ---- graph access (live nodes only)
    def live(self, x):
        return abs(x) in self.g.alive

    def out(self, x):
        return [y for y in self.g.arcs(x) if self.live(y)]

    def twin(self, x):
        return -x if self.g.rc else None

    def mult(self, a, b):
        return self.g.mult(a, b)

    def length(self, x):
        return self.g.length(x)

    # ---- run
    def run(self):
        g = self.g
        starts = sorted((x for x in self.ids if self.live(x)),
                        key=lambda x: (-max([self.mult(x, y) for y in self.out(x)] or [0]), self.key(x)))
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
            self.heap.pop(cur, None)
            self.tour_bus_node(cur)
            cur = self.pop_heap()

    def pop_heap(self):
        while self.heap:
            n = min(self.heap, key=lambda x: (self.heap[x], self.key(x)))
            del self.heap[n]
            if self.live(n):
                return n
        return None

    def update_node_status(self, s):
        self.status[s] = 1
        q = [s]
        while q:
            c = q.pop()
            for d in self.out(c):
                if self.status[d] > 1:
                    self.status[d] = 1
                    q.append(d)

    def tour_bus_node(self, node):
        self.status[node] = 2
        self.active = node
        t0 = self.time[node]
        todo = {d for d in self.out(node) if d != node}
        done = set()
        while todo:
            d = min(todo, key=self.key)
            todo.discard(d)
            if self.prev[d] == self.active:
                continue
            done.add(d)
            if not self.live(d) or d not in self.out(self.active):
                continue
            before = self.active
            self.tour_bus_arc(self.active, d, t0)
            if self.active != before:
                for t in self.out(self.active):
                    if t != self.active and t not in done:
                        todo.add(t)

    def tour_bus_arc(self, origin, dest, origin_time):
        old = self.prev[dest]
        if old == origin or self.status[dest] == 1:
            return
        m = self.mult(origin, dest)
        arc_time = self.length(origin) / m if m else float('inf')
        total = origin_time + arc_time
        dt = self.time[dest]
        if dt == -1:
            self.time[dest] = total
            self.heap[dest] = total
            self.prev[dest] = origin
        elif dt > total:
            if dest not in self.heap:
                return
            self.time[dest] = total
            self.heap[dest] = total
            self.prev[dest] = origin
            self.compare_paths(dest, old)
        else:
            if dt == self.time[origin] and self.is_previous(dest, origin):
                return
            self.compare_paths(dest, origin)

    def is_previous(self, previous, target):
        if target is None:
            return False
        cur, prior, tt = target, None, self.time[target]
        while True:
            if cur == previous:
                return True
            if cur == prior or cur is None:
                return False
            if self.time[cur] != tt:
                return False
            prior, cur = cur, self.prev[cur]

    def compare_paths(self, destination, origin):
        sl = fl = 0
        fast, slow = destination, origin
        guard = 0
        while fast != slow:
            guard += 1
            if fast is None or slow is None or guard > 4 * len(self.ids) + 8:
                return
            if self.time[fast] > self.time[slow]:
                fl += 1
                fast = self.prev[fast]
            elif self.time[fast] < self.time[slow]:
                sl += 1
                slow = self.prev[slow]
            elif self.is_previous(slow, fast):
                while fast != slow:
                    guard += 1
                    if fast is None or guard > 4 * len(self.ids) + 8:
                        return
                    fl += 1
                    fast = self.prev[fast]
            elif self.is_previous(fast, slow):
                while slow != fast:
                    guard += 1
                    if slow is None or guard > 4 * len(self.ids) + 8:
                        return
                    sl += 1
                    slow = self.prev[slow]
            else:
                fl += 1
                fast = self.prev[fast]
                sl += 1
                slow = self.prev[slow]
            if sl > self.MAXNODE or fl > self.MAXNODE:
                return
        if fl == 0:
            return
        fp = [destination]
        for _ in range(fl):
            fp.insert(0, self.prev[fp[0]])
        sp = [origin]
        for _ in range(sl):
            sp.insert(0, self.prev[sp[0]])
        sp.append(destination)
        if None in fp or None in sp or fp[0] != sp[0] or len(set(fp)) != len(fp) or len(set(sp)) != len(sp):
            return
        fs, ss = self.extract(fp), self.extract(sp)
        if fs is None or ss is None:
            return
        F = self.compare(fs, ss)
        if F is None:
            return
        self.clean_up(fp, sp, fs, ss, F)

    def extract(self, path):
        if sum(self.length(x) for x in path[1:]) > self.MAXREAD:
            return None
        return ''.join(self.g.seq[x][:self.length(x)] for x in path[1:])

    def compare(self, a, b):
        l1, l2 = len(a), len(b)
        if l1 == 0 or l2 == 0:
            return None
        ml = max(l1, l2)
        if l1 < self.k or l2 < self.k:
            if ml - l1 > self.GAPS or ml - l2 > self.GAPS:
                return None
            if self.k - l1 > self.GAPS or self.k - l2 > self.GAPS:
                return None
        F = [[0] * (l2 + 1) for _ in range(l1 + 1)]
        for i in range(1, l1 + 1):
            for j in range(1, l2 + 1):
                F[i][j] = max(F[i - 1][j - 1] + (1 if a[i - 1] == b[j - 1] else 0), F[i - 1][j], F[i][j - 1])
        s = F[l1][l2]
        if s < ml - self.GAPS:
            return None
        if (1 - s / ml) > self.DIV:
            return None
        return F

    @staticmethod
    def map_slow(F, fast, slow):
        si, fi = len(slow), len(fast)
        s2f = [0] * (len(slow) + 1)
        while si > 0 and fi > 0:
            sim = 1 if fast[fi - 1] == slow[si - 1] else 0
            if F[fi][si] == F[fi - 1][si - 1] + sim:
                fi -= 1
                si -= 1
                s2f[si] = fi
            elif F[fi][si] == F[fi - 1][si]:
                fi -= 1
            else:
                si -= 1
                s2f[si] = fi - 1
        while si > 0:
            si -= 1
            s2f[si] = -1
        s2f[len(slow)] = len(fast)
        return s2f

    def clean_up(self, fp, sp, fs, ss, F):
        s2f = self.map_slow(F, fs, ss)
        m, n = len(sp) - 1, len(fp) - 1
        sfin, ffin, t = [0] * (m + 1), [0] * (n + 1), 0
        for i in range(1, m + 1):
            t += self.length(sp[i]); sfin[i] = t
        t = 0
        for j in range(1, n + 1):
            t += self.length(fp[j]); ffin[j] = t
        final = t
        remove, remaps, pairs = [], [], [(0, 0)]
        si = fi = sc = fc = 0
        si = fi = 1
        while si <= m and fi <= n:
            if si == m:
                sl = final
            else:
                sl = s2f[sfin[si] - 1] if sfin[si] != 0 else s2f[0]
                if sl < sc:
                    sl = sc
            fl = ffin[fi] - 1
            if fl < fc:
                fl = fc
            sn, fn = sp[si], fp[fi]
            if sn == fn:
                if fl > sl:
                    sc = fl
                elif fl < sl:
                    fc = sl
                pairs.append((si, fi)); si += 1; fi += 1
            elif self.twin(fn) is not None and sn == self.twin(fn):
                return
            elif fn in sp[si:]:
                a = sp.index(fn, si)
                remove += sp[si:a]
                si = a
            elif sn in fp[fi:]:
                fi = fp.index(sn, fi)
            elif sl == fl:
                remaps.append((sn, fn)); pairs.append((si, fi)); si += 1; fi += 1
            elif sl < fl:
                remove.append(sn); si += 1
            else:
                remove.append(sn); fi += 1
        for i in range(si, m + 1):
            if sp[i] not in fp:
                remove.append(sp[i])
        torem = list(dict.fromkeys(remove + [r[0] for r in remaps]))
        if not torem:
            return
        for r in torem:
            if r in fp or (self.twin(r) is not None and self.twin(r) in fp):
                return
        # transfers
        cadds = [(f, self.g.cov[abs(s)]) for s, f in remaps]
        aadds = []
        for p in range(len(pairs) - 1):
            a, b = pairs[p], pairs[p + 1]
            if b[0] != a[0] + 1 or b[1] != a[1] + 1:
                continue
            sa, sb, fa, fb = sp[a[0]], sp[b[0]], fp[a[1]], fp[b[1]]
            if sa == fa and sb == fb:
                continue
            aadds.append((fa, fb, self.mult(sa, sb)))
        for f, add in cadds:
            self.g.cov[abs(f)] += add
            self.g.F[self.g.seq[abs(f)][:self.k]] = self.g.F.get(self.g.seq[abs(f)][:self.k], 0) + add
        for fa, fb, mu in aadds:
            if mu:
                w = self.g.seq[fa][-self.k:] + self.g.seq[fb][self.k - 1]
                self.g.F1[w] = self.g.F1.get(w, 0) + mu
        fallback = fp[max(0, n - 1)]
        tmap = dict(remaps)
        for r in torem:
            tgt = tmap.get(r)
            self.remap_times(r, tgt, fallback)
            if self.twin(r) is not None:
                self.remap_times(self.twin(r), self.twin(tgt) if tgt is not None else None,
                                 self.twin(fallback))
        for r in torem:
            self.g.destroy(r)
        self.changed = True

    def remap_times(self, source, target, fallback):
        src_in = source in self.heap
        self.heap.pop(source, None)
        if self.active == source:
            self.active = target if target is not None else fallback
        if self.start == source:
            self.start = target if target is not None else fallback
        if target is not None and self.time[source] != -1:
            nt, prev = self.time[source], self.prev[source]
            take, newprev = False, prev
            if prev == source:
                take, newprev = True, target
            elif self.time[target] == -1 or self.time[target] > nt or \
                    (self.time[target] == nt and not self.is_previous(target, prev)):
                take = True
                newprev = prev if (prev != self.twin(source) or self.twin(target) is None) else self.twin(target)
            if take:
                tin = target in self.heap
                self.heap.pop(target, None)
                self.time[target], self.prev[target] = nt, newprev
                if tin or (src_in and self.status[target] != 2):
                    self.heap[target] = nt
        for d in self.ids:
            if d != source and self.prev[d] == source:
                self.prev[d] = target
        self.prev[source] = None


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
        if TourBus(g, maxlen, div, gaps).run():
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


def snp_case(rng):
    """Genome (ground truth) + reads covering it at high depth, plus reads of one planted variant haplotype
    (1-3 substitutions) at lower depth: the planted variant is a bubble of lower coverage."""
    k = rng.choice([5, 7, 9, 11])
    n = rng.randint(40, 110)
    genome = ''.join(rng.choice('ACGT') for _ in range(n))
    var = list(genome)
    nsub = rng.randint(1, 3)
    pos0 = rng.randint(k + 2, max(k + 3, n - k - 6))
    for _ in range(nsub):
        p = min(n - 1, max(0, pos0 + rng.randint(-2, 2)))
        var[p] = rng.choice([c for c in 'ACGT' if c != var[p]])
    var = ''.join(var)
    rl = rng.randint(k + 6, k + 16)
    hi, lo = rng.randint(4, 7), rng.randint(1, 3)
    reads = []
    for src, depth in ((genome, hi), (var, lo)):
        for _ in range(depth * n // rl + 2):
            s = rng.randint(0, max(0, n - rl))
            r = src[s:s + rl]
            reads.append(r if rng.random() < 0.7 else revc(r))
    return genome, k, reads


def random_case(rng):
    mode = rng.random()
    if mode < 0.65:
        genome, k, reads = snp_case(rng)
    elif mode < 0.85:
        genome, k, reads = w5.planted_case(rng)
    else:
        k = rng.choice([3, 5, 7])
        reads = [''.join(rng.choice('ACGT') for _ in range(rng.randint(k, k + 14))) for _ in range(rng.randint(2, 9))]
        genome = None
    return {"reads": reads, "k": k, "rc": rng.random() < 0.8, "minContig": rng.choice([1, k, 2 * k]),
            "clip": rng.random() < 0.7, "cov": rng.choice([0, 0, 0, 2, 3]), "auto": rng.random() < 0.15,
            "bubbles": True, "genome": genome,
            "maxLen": rng.choice([100, 100, 100, 30]), "div": rng.choice([0.2, 0.2, 0.05, 0.5]),
            "gaps": rng.choice([3, 3, 0, 5])}


if __name__ == '__main__':
    out = sys.argv[1]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    rng = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 20260526)
    cases = []
    for _ in range(n):
        c = random_case(rng)
        c['exp'] = expected(c)
        c['expNoBubble'] = expected(dict(c, bubbles=False))
        cases.append(c)
    json.dump(cases, open(out, 'w'))
    diff = sum(1 for c in cases if c['exp']['contigs'] != c['expNoBubble']['contigs'])
    print(len(cases), 'cases;', diff, 'where the tour bus changes the contigs')
