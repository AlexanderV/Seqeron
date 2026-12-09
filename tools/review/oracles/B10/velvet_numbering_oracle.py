"""Oracle for audit round 7, WP2 part 1 (F710-F714): Velvet 1.2.10 node numbering by read order. An independent transcription (read as text with a neutral
User-Agent, nothing compiled or run) of

  splayTable.c          printAnnotations / findOrInsertOccurenceInSplayTable (velveth roadmaps: canonical k-mer table, (sequence, novel coordinate) per k-mer,
                        annotations = runs of already seen k-mers, `position` = novel coordinate of the run); splay.c findOrInsertOccurenceInSplayTree
  roadMap.c             annotation length (finish - start, start - finish for a negative sequence), incrementAnnotationCoordinates
  preGraphConstruction.c  setInsertionMarkers, countPreNodes, createPreNodes, convertInsertionMarkers, connectPreNodes / connectAnnotation /
                        connectPreNodeToTheNext, chooseNextInternalPreNode (read order preNode ids, chains, arcs created while threading the reads)
  preGraph.c            createPreArc_pg (head insertion, multiplicity, hairpin), createAnalogousPreArc_pg, destroyPreArc_pg, destroyPreNode_pg,
                        renumberPreNodes_pg, isLoop_pg, hasSinglePreArc_pg, simplePreArcCount_pg, getOtherEnd_pg, getDestination_pg
  concatenatedPreGraph.c  concatenatePreNodes, concatenatePreGraph_pg (the loop stops before the last preNode), isEligibleTip, clipTips_pg
  graph.c               readPreGraphFile (descriptor = last nucleotide of every k-mer, twin descriptor by the complement)
  graphReConstruction.c referenceGraphKmers (canonical k-mer -> node, offset), threadSequenceThroughGraph (virtual coverage per k-mer, createArc for every
                        transition, a read stops at its first k-mer that is not in the graph once it has met a node)
  run2.c                the order newPreGraph_pg, concatenatePreGraph_pg, clipTips_pg, importPreGraph, correctGraph

The Tour Bus itself is tourbus_explicit_oracle.Corrected (F545-F549). Usage:
  python3 -I velvet_numbering_oracle.py corpus OUT.jsonl TOTAL SEED [POOL]
  python3 -I velvet_numbering_oracle.py nodes OUT.jsonl TOTAL SEED [POOL]   (F732: contigs = the nodes after the Tour Bus, clipTipsHard, -cov_cutoff; 150 cases, seed 20261213)
  python3 -I velvet_numbering_oracle.py reads OUT.jsonl TOTAL SEED [POOL]   (F730: read-start arrays at four moments of the same run; 150 cases, seed 20261211)
"""
import json
import random
import sys

sys.path.insert(0, __file__.rsplit('/', 1)[0])
import tourbus_explicit_oracle as E  # noqa: E402
import tourbus_oracle as t8  # noqa: E402
import wp4_oracle as w4  # noqa: E402
import velvet_readstarts as RS  # noqa: E402

revc = w4.revc


# ------------------------------------------------------------------------------------------------ velveth: roadmaps
def roadmaps(reads, k):
    """printAnnotations for every read in order (double strand): returns, per read, the annotations (refId, position, start, finish)."""
    table = {}
    result = []
    for sid, read in enumerate(reads, 1):
        ann = []
        result.append(ann)
        if len(read) < k:
            continue
        write = 0
        closed = True
        ref = pos = start = finish = 0
        for i in range(k - 1, len(read)):
            word = read[i - k + 1:i + 1]
            anti = revc(word)
            if word <= anti:
                s, c = sid, write
                if word in table:
                    s, c = table[word]
                    found = True
                else:
                    table[word] = (s, c)
                    found = False
            else:
                s, c = -sid, write
                if anti in table:
                    s, c = table[anti]
                    found = True
                else:
                    table[anti] = (s, c)
                    found = False
                s = -s
            if not found:
                write += 1
                if not closed:
                    ann.append((ref, pos, start, finish))
                closed = True
            else:
                if closed:
                    ref = s
                    pos = write
                    start = finish = c
                    finish += 1 if ref > 0 else -1
                    closed = False
                elif s == ref and c == finish:
                    finish += 1 if ref > 0 else -1
                else:
                    ann.append((ref, pos, start, finish))
                    ref = s
                    pos = write
                    start = finish = c
                    finish += 1 if ref > 0 else -1
        if not closed:
            ann.append((ref, pos, start, finish))
    return result


# ------------------------------------------------------------------------------------------------ preGraph.c
class PreArc:
    __slots__ = ('left', 'right', 'mult')

    def __init__(self, left, right, mult):
        self.left = left
        self.right = right
        self.mult = mult


class PreGraph:
    def __init__(self, k):
        self.k = k
        self.seq = [None]          # 1-based; None = destroyed
        self.length = [0]
        self.lists = {}            # signed id -> list of arcs, head first

    @property
    def count(self):
        return len(self.seq) - 1

    def lst(self, i):
        return self.lists.setdefault(i, [])

    def first(self, i):
        l = self.lst(i)
        return l[0] if l else None

    @staticmethod
    def dest(arc, i):
        if arc is None:
            return 0
        return -arc.right if i == arc.left else -arc.left

    @staticmethod
    def other_end(arc, i):
        return arc.right if i == arc.left else arc.left

    def single(self, i):
        return len(self.lst(i)) == 1

    def simple_count(self, i):
        return len(self.lst(i))

    @staticmethod
    def is_loop(arc):
        return arc.left == arc.right or arc.left == -arc.right

    def arc_between(self, o, d):
        if o == 0 or d == 0:
            return None
        for a in self.lst(o):
            if self.dest(a, o) == d:
                return a
        return None

    def _add(self, arc, i):
        self.lst(i).insert(0, arc)

    def create_arc(self, o, d):
        if o == 0 or d == 0:
            return None
        a = self.arc_between(o, d)
        if a is not None:
            a.mult += 1
            if d == -o:
                a.mult += 1
            return a
        a = PreArc(o, -d, 1)
        self._add(a, o)
        if d == -o:
            a.mult += 1
            return a
        self._add(a, -d)
        return a

    def create_analogous(self, o, d, ref):
        if o == 0 or d == 0:
            return
        a = self.arc_between(o, d)
        if a is not None:
            a.mult += ref.mult
            return
        a = PreArc(o, -d, ref.mult)
        self._add(a, o)
        if d == -o:
            return
        self._add(a, -d)

    def destroy_arc(self, a):
        l, r = a.left, a.right
        self.lst(l).remove(a)
        if r != l:
            self.lst(r).remove(a)

    def destroy_node(self, i):
        i = abs(i)
        while self.lst(-i):
            self.destroy_arc(self.lst(-i)[0])
        while self.lst(i):
            self.destroy_arc(self.lst(i)[0])
        self.seq[i] = None

    def oriented(self, i):
        s = self.seq[abs(i)]
        return s if i > 0 else revc(s)

    def renumber(self):
        alive = [i for i in range(1, self.count + 1) if self.seq[i] is not None]
        new = {old: n for n, old in enumerate(alive, 1)}
        arcs = {}
        for old in alive:
            for sign in (1, -1):
                for a in self.lst(sign * old):
                    arcs[id(a)] = a
        for a in arcs.values():
            a.left = (1 if a.left > 0 else -1) * new[abs(a.left)]
            a.right = (1 if a.right > 0 else -1) * new[abs(a.right)]
        lists = {}
        for old in alive:
            for sign in (1, -1):
                lists[sign * new[old]] = self.lst(sign * old)
        self.lists = lists
        self.seq = [None] + [self.seq[o] for o in alive]
        self.length = [0] + [self.length[o] for o in alive]

    def concatenate_nodes(self, a_id, arc):
        k = self.k
        b = a_id
        total = 0
        while self.single(b) and self.single(self.other_end(arc, b)) and not self.is_loop(arc) and self.dest(arc, b) != a_id:
            total += self.length[abs(b)]
            b = self.dest(arc, b)
            arc = self.first(b)
        # the string of the walk a -> b
        walk = self.oriented(a_id)
        cur = self.dest(self.first(a_id), a_id)
        while cur != b:
            walk += self.oriented(cur)[k - 1:]
            cur = self.dest(self.first(cur), cur)
        walk += self.oriented(b)[k - 1:]
        i = abs(a_id)
        self.seq[i] = walk if a_id > 0 else revc(walk)
        self.length[i] = len(walk) - (k - 1)
        for pa in list(self.lst(b)):
            if self.dest(pa, b) != -b:
                self.create_analogous(a_id, self.dest(pa, b), pa)
            else:
                self.create_analogous(a_id, -a_id, pa)
        cur = -b
        while cur != -a_id:
            pa = self.first(cur)
            nxt = self.dest(pa, cur)
            self.destroy_node(cur)
            cur = nxt

    def concatenate(self):
        for idx in range(1, self.count):
            if self.seq[idx] is None:
                continue
            arc = self.first(idx)
            while self.single(idx) and self.single(self.other_end(arc, idx)):
                if self.is_loop(arc):
                    break
                self.concatenate_nodes(idx, arc)
                arc = self.first(idx)
            arc = self.first(-idx)
            while self.single(-idx) and self.single(self.other_end(arc, -idx)):
                if self.is_loop(arc):
                    break
                self.concatenate_nodes(-idx, arc)
                arc = self.first(-idx)
        self.renumber()

    def eligible_tip(self, index, cutoff):
        cur = -index
        total = 0
        active = None
        if self.first(index) is not None:
            return False
        while cur != 0 and self.simple_count(-cur) < 2 and self.simple_count(cur) < 2:
            total += self.length[abs(cur)]
            active = self.first(cur)
            cur = self.dest(active, cur)
        if total >= cutoff:
            return False
        if cur == 0:
            return True
        if self.simple_count(-cur) < 2:
            return False
        if active is not None and active.mult == 1:
            return True
        mx = 0
        for a in self.lst(-cur):
            if a.mult > mx:
                mx = a.mult
        return mx > (active.mult if active is not None else 0)

    def clip_tips(self, cutoff):
        modified = True
        while modified:
            modified = False
            for index in range(1, self.count + 1):
                if self.seq[index] is None:
                    continue
                if self.eligible_tip(index, cutoff) or self.eligible_tip(-index, cutoff):
                    self.destroy_node(index)
                    modified = True
        self.concatenate()


# ------------------------------------------------------------------------------------------------ preGraphConstruction.c
def build_pregraph(reads, k):
    rd = roadmaps(reads, k)
    n = len(reads)
    # setInsertionMarkers: per referenced sequence, the start and finish marker of every annotation that refers to it (annotations in read order)
    markers = {s: [] for s in range(1, n + 1)}
    ann = []                    # mutable annotation records: [ref, position, start, finish, startID, finishID]
    for sid in range(1, n + 1):
        for (ref, pos, start, finish) in rd[sid - 1]:
            rec = [ref, pos, start, finish, 0, 0]
            ann.append((sid, rec))
    for sid, rec in ann:
        ref = rec[0]
        if ref > 0:
            tgt = ref
        else:
            tgt = -ref
            rec[2] += 1
            rec[3] += 1
        markers[tgt].append((rec, True))
        markers[tgt].append((rec, False))

    def mpos(m):
        return m[0][2] if m[1] else m[0][3]

    for s in markers:
        markers[s].sort(key=mpos)          # qsort, ties only at equal positions (all converted alike)

    pg = PreGraph(k)
    chains = [0] * (n + 2)
    by_read = {sid: [] for sid in range(1, n + 1)}
    for sid, rec in ann:
        by_read[sid].append(rec)
    next_id = 1
    for sid in range(1, n + 1):
        read = reads[sid - 1]
        mk = markers[sid]
        mi = 0
        annots = by_read[sid]
        ai = 0
        if len(read) < k:
            chains[sid] = next_id
            continue
        pos_in_read = k - 1                   # nucleotides consumed (the initial k-1)
        current = 0
        latest = 0
        while ai < len(annots):
            rec = annots[ai]
            if mi == len(mk) or rec[1] <= mpos(mk[mi]):
                stop = rec[1]
            else:
                stop = mpos(mk[mi])
            if current != stop:
                length = stop - current
                pg.seq.append(read[pos_in_read - (k - 1):pos_in_read + length])
                pg.length.append(length)
                pos_in_read += length
                if latest == 0:
                    chains[sid] = next_id
                latest = next_id
                next_id += 1
                current = stop
            while mi < len(mk) and mpos(mk[mi]) == stop:
                m = mk[mi]
                if m[1]:
                    m[0][4] = latest
                else:
                    m[0][5] = latest
                mi += 1
            while ai < len(annots) and annots[ai][1] == stop:
                pos_in_read += annots[ai][3] - annots[ai][2] if annots[ai][0] > 0 else annots[ai][2] - annots[ai][3]
                ai += 1
        while mi < len(mk):
            if current == mpos(mk[mi]):
                m = mk[mi]
                if m[1]:
                    m[0][4] = latest
                else:
                    m[0][5] = latest
                mi += 1
            else:
                stop = mpos(mk[mi])
                length = stop - current
                pg.seq.append(read[pos_in_read - (k - 1):pos_in_read + length])
                pg.length.append(length)
                pos_in_read += length
                if latest == 0:
                    chains[sid] = next_id
                latest = next_id
                next_id += 1
                current = stop
        if latest == 0:
            chains[sid] = next_id
    chains[n + 1] = next_id
    # convertInsertionMarkers (order of the sorted marker lists per sequence, sequences ascending)
    for s in range(1, n + 1):
        for m in markers[s]:
            rec = m[0]
            if rec[0] > 0:
                if m[1]:
                    rec[4] = chains[s] if rec[4] == 0 else rec[4] + 1
            else:
                if m[1]:
                    rec[4] = -rec[4]
                else:
                    rec[5] = -chains[s] if rec[5] == 0 else -rec[5] - 1
    # connectPreNodes
    total = pg.count
    for sid in range(1, n + 1):
        annots = by_read[sid]
        ai = 0
        nxt_internal = chains[sid] - 1
        # chooseNextInternalPreNode(chains[sid] - 1, sid)
        def choose(cur):
            if cur >= total:
                return 0
            if sid >= n:
                return cur + 1
            if cur + 1 < chains[sid + 1]:
                return cur + 1
            return 0
        nxt = choose(chains[sid] - 1)
        current_internal_pos = 0
        cur = 0

        def connect(nextid):
            nonlocal cur
            if nextid == 0:
                return
            if cur != 0:
                pg.create_arc(cur, nextid)
            cur = nextid

        while ai < len(annots) or nxt != 0:
            if ai == len(annots) or (nxt != 0 and current_internal_pos < annots[ai][1]):
                connect(nxt)
                nxt = choose(cur)
                current_internal_pos += pg.length[abs(cur)]
            else:
                rec = annots[ai]
                connect(rec[4])
                while cur != rec[5]:
                    connect(cur + 1)
                ai += 1
    return pg


def build_graph(reads, k, clip, tip_cutoff=None, track=False):
    """newPreGraph_pg, concatenatePreGraph_pg, clipTips_pg, importPreGraph (readPreGraphFile + threading) -> (E.Graph, pre-graph node counts)."""
    pg = build_pregraph(reads, k)
    c0 = pg.count
    pg.concatenate()
    c1 = pg.count
    if clip:
        pg.clip_tips(2 * k if tip_cutoff is None else tip_cutoff)
    c2 = pg.count
    n = pg.count
    eg = E.Graph(n, k)
    table = {}
    kmers = set()
    for i in range(1, n + 1):
        s = pg.seq[i]
        length = pg.length[i]
        nd = E.Node(i, s[k - 1:], 0)
        tw = E.Node(-i, revc(s)[k - 1:], 0)
        nd.twin = tw
        tw.twin = nd
        eg.nodes[i] = nd
        for j in range(length):
            w = s[j:j + k]
            a = revc(w)
            kmers.add(w)
            kmers.add(a)
            if w <= a:
                table[w] = (i, j)
            else:
                table[a] = (-i, length - 1 - j)
    eg.input_kmers = kmers
    if track:
        eg.reads = {}
        eg.lengths = [len(r) - (k - 1) for r in reads]
    for sid, read in enumerate(reads):
        if len(read) < k:
            continue
        node = None
        prev = None
        coord = prev_coord = 0
        pile = set()            # memorizeNode / isNodeMemorized: one marker per (read, node) (the node, not its twin)
        for i in range(k - 1, len(read)):
            w = read[i - k + 1:i + 1]
            a = revc(w)
            if w <= a:
                occ, rev = table.get(w), False
            else:
                occ, rev = table.get(a), True
            if occ is not None:
                nid, pos = occ
                if not rev:
                    node = eg.node_in_graph(nid)
                    coord = pos
                else:
                    node = eg.node_in_graph(-nid)
                    coord = len(node.desc) - pos - 1
            else:
                node = None
                if prev is not None:
                    break
            if node is not None:
                if track and not (prev is node and prev_coord == coord - 1):
                    if node.id not in pile:
                        RS.add_read_start(eg, node, sid + 1, coord, i - k + 1)
                        pile.add(node.id)
                    else:
                        RS.blur_last(eg, node)
                if prev is node and prev_coord == coord - 1:
                    eg.increment_virtual_coverage(node, 1)
                else:
                    eg.increment_virtual_coverage(node, 1)
                    if prev is not None:
                        eg.create_arc(prev, node)
                prev = node
                prev_coord = coord
    if track:
        RS.order_arrays(eg)
    return eg, (c0, c1, c2)


def ordered_snapshot(eg):
    """Nodes by id with the arcs in the order of the arc lists (the order the Tour Bus heap sees)."""
    lines = []
    for i in range(1, eg.n + 1):
        nd = eg.nodes[i]
        if nd is None:
            continue
        lines.append('N %d %d %s %s %d' % (i, len(nd.desc), nd.desc, nd.twin.desc, nd.cov))
        for x in (nd, nd.twin):
            a = x.arc
            while a is not None:
                lines.append('A %d %d %d' % (x.id, a.dest.id, a.mult))
                a = a.next
    return lines


# ------------------------------------------------------------------------------------------------ corpus
def expected(case):
    eg, counts = build_graph(case['reads'], case['k'], case['clip'])
    if E.has_self_arc(eg):
        raise E.IsolatedCycle()
    initial = ordered_snapshot(eg)
    tb = E.Corrected(eg, case.get('maxLen', 100), case.get('div', 0.2), case.get('gaps', 3))
    tb.run_tour_bus()
    s1 = eg.snapshot()
    eg.concatenate_graph()
    s2 = eg.snapshot()
    kmers = sorted(eg.kmers())
    tb.clip_tips_hard()
    s3 = eg.snapshot()
    return {'preNodes': list(counts), 'initial': initial, 'merges': tb.merges, 'tourBus': s1, 'concatenated': s2, 'clipped': s3, 'kmers': kmers,
            'stats': tb.stats}


def expected_reads(case):
    """The same run with read starts activated (velvetg read tracking): the read-start arrays of every live node at four moments."""
    eg, counts = build_graph(case['reads'], case['k'], case['clip'], track=True)
    if E.has_self_arc(eg):
        raise E.IsolatedCycle()
    initial = RS.dump(eg)
    tb = E.Corrected(eg, case.get('maxLen', 100), case.get('div', 0.2), case.get('gaps', 3))
    tb.run_tour_bus()
    s1 = RS.dump(eg)
    eg.concatenate_graph()
    s2 = RS.dump(eg)
    tb.clip_tips_hard()
    s3 = RS.dump(eg)
    return {'initialReads': initial, 'tourBusReads': s1, 'concatenatedReads': s2, 'clippedReads': s3}


def gen_case(rng):
    c = E.gen_case(rng)
    reads = list(c['reads'])
    r = rng.random()
    if r < 0.5:
        rng.shuffle(reads)
    if rng.random() < 0.15:
        # reads shorter than k: they own a roadmap but no k-mer
        for _ in range(rng.randint(1, 3)):
            reads.insert(rng.randint(0, len(reads)), E.rnd(rng, rng.randint(1, c['k'] - 1)))
    c['reads'] = reads
    return c


def corpus(out, total, seed, pool_size):
    rng = random.Random(seed)
    pool = []
    dangling = 0
    while len(pool) < pool_size:
        c = gen_case(rng)
        try:
            c['exp'] = expected(c)
        except (RuntimeError, E.IsolatedCycle):
            continue
        except AttributeError:
            dangling += 1
            continue
        try:
            old = E.expected(c)
            c['oldKmersDiffer'] = old['kmers'] != c['exp']['kmers']
            c['oldMergesDiffer'] = old['merges'] != c['exp']['merges']
        except (RuntimeError, E.IsolatedCycle, AttributeError):
            c['oldKmersDiffer'] = True
            c['oldMergesDiffer'] = True
        pool.append(c)
    st = lambda c: c['exp']['stats']
    chosen = []

    def take(pred, limit):
        for c in pool:
            if len(chosen) >= total or limit <= 0:
                return
            if c not in chosen and pred(c):
                chosen.append(c)
                limit -= 1
    take(lambda c: c['oldKmersDiffer'], 40)
    take(lambda c: 'empty_path_devious' in st(c), 10)
    take(lambda c: 'empty_path_simple' in st(c), 15)
    take(lambda c: 'fold' in st(c), 15)
    take(lambda c: 'back_slow_to_fast' in st(c) and 'back_fast_to_slow' in st(c), 15)
    take(lambda c: 'identity_swap' in st(c), 10)
    take(lambda c: c['exp']['merges'] > 0, 40)
    take(lambda c: c['exp']['preNodes'][0] != c['exp']['preNodes'][1], 20)
    take(lambda c: True, total)
    with open(out, 'w') as fh:
        for c in chosen:
            fh.write(json.dumps(c) + '\n')
    print(len(chosen), 'cases (pool', pool_size, '+', dangling, 'dangling); numbering changes the exported k-mers in',
          sum(c['oldKmersDiffer'] for c in chosen), 'and the merge count in', sum(c['oldMergesDiffer'] for c in chosen), '; merges>0:',
          sum(c['exp']['merges'] > 0 for c in chosen), file=sys.stderr)


def expand_node(eg, node):
    """graph.c expandNode (what exportLongNodeSequences prints): the first k characters from the twin descriptor, the rest from the descriptor (index 1 on)."""
    k = eg.k
    n = len(node.desc)
    if n < k:
        return eg.spell(node)
    chars = [None] * (n + k - 1)
    for i in range(k):
        chars[i] = E.COMP[node.twin.desc[n - i - 1]]
    for i in range(1, n):
        chars[i + k - 1] = node.desc[i]
    return ''.join(chars)


def estimated_cov(eg):
    """graphStats.c estimated_cov: nodes (one per pair) by coverage per k-mer, first whose cumulative length reaches half the total length."""
    nodes = [eg.nodes[i] for i in range(1, eg.n + 1) if eg.nodes[i] is not None and len(eg.nodes[i].desc) > 0]
    if not nodes:
        return 0
    nodes.sort(key=lambda nd: nd.cov / len(nd.desc))
    half = sum(len(nd.desc) for nd in nodes) // 2
    total = 0
    for nd in nodes:
        total += len(nd.desc)
        if total >= half:
            return nd.cov / len(nd.desc)
    return -1


def remove_low_coverage(eg, cutoff):
    """removeLowCoverageNodesAndDenounceDubiousReads: integer quotient total coverage / length below the cut-off, twice, concatenateGraph after each pass."""
    for _ in range(2):
        for i in range(1, eg.n + 1):
            nd = eg.nodes[i]
            if nd is None or len(nd.desc) == 0:
                continue
            if nd.cov // len(nd.desc) < cutoff:
                eg.destroy_node(nd)
        eg.concatenate_graph()


def expected_nodes(case):
    """F732: velvetg after correctGraph's Tour Bus on the same graph (clipTipsHard, -cov_cutoff, clipTipsHard) and the contigs = the nodes."""
    eg, _ = build_graph(case['reads'], case['k'], case['clip'])
    if E.has_self_arc(eg):
        raise E.IsolatedCycle()
    tb = E.Corrected(eg, case.get('maxLen', 100), case.get('div', 0.2), case.get('gaps', 3))
    tb.run_tour_bus()
    eg.concatenate_graph()
    if case['clip']:
        tb.clip_tips_hard()
    cutoff = case['cutoff']
    if cutoff <= 0 and case['auto']:
        cutoff = estimated_cov(eg) / 2
    if cutoff > 0:
        remove_low_coverage(eg, cutoff)
        if case['clip']:
            tb.clip_tips_hard()
    contigs = []
    for i in range(1, eg.n + 1):
        nd = eg.nodes[i]
        if nd is None:
            continue
        text = expand_node(eg, nd)
        if text is None:
            continue
        rc = revc(text)
        contigs.append(rc if rc < text else text)
    contigs.sort()
    return {'contigs': contigs, 'merges': tb.merges}


def nodes_corpus(out, total, seed, pool_size):
    """F732 corpus: cases of `corpus` with a coverage cut-off (0, 1, 2, auto), stratified towards merged cases where the old k-mer re-entry differs."""
    rng = random.Random(seed)
    pool = []
    while len(pool) < pool_size:
        c = gen_case(rng)
        c['cutoff'] = rng.choice([0, 0, 1, 2, 3])
        c['auto'] = rng.random() < 0.3
        try:
            c['exp'] = expected_nodes(c)
        except (RuntimeError, E.IsolatedCycle, AttributeError):
            continue
        pool.append(c)
    chosen = []

    def take(pred, limit):
        for c in pool:
            if len(chosen) >= total or limit <= 0:
                return
            if c not in chosen and pred(c):
                chosen.append(c)
                limit -= 1
    take(lambda c: c['exp']['merges'] > 0 and c['cutoff'] > 0, 40)
    take(lambda c: c['exp']['merges'] > 0 and c['auto'], 30)
    take(lambda c: c['exp']['merges'] > 0, 50)
    take(lambda c: True, total)
    with open(out, 'w') as fh:
        for c in chosen:
            fh.write(json.dumps(c) + '\n')
    print(len(chosen), 'cases; merged:', sum(c['exp']['merges'] > 0 for c in chosen), '; with cut-off:', sum(c['cutoff'] > 0 or c['auto'] for c in chosen),
          file=sys.stderr)


if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'nodes':
    nodes_corpus(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) > 5 else 3000)

def reads_corpus(out, total, seed, pool_size):
    """Read-start corpus (F730): cases of `corpus`, plus the read-start arrays; stratified towards the operations that move read starts."""
    rng = random.Random(seed)
    pool = []
    while len(pool) < pool_size:
        c = gen_case(rng)
        try:
            c['exp'] = expected(c)
            c['exp'].update(expected_reads(c))
        except (RuntimeError, E.IsolatedCycle, AttributeError):
            continue
        # the Tour Bus run is the one of the plain corpus: tracking must not change anything but the arrays
        pool.append(c)
    st = lambda c: c['exp']['stats']
    chosen = []

    def take(pred, limit):
        for c in pool:
            if len(chosen) >= total or limit <= 0:
                return
            if c not in chosen and pred(c):
                chosen.append(c)
                limit -= 1
    take(lambda c: 'equal_length_remap' in st(c), 25)
    take(lambda c: 'back_slow_to_fast' in st(c), 20)
    take(lambda c: 'back_fast_to_slow' in st(c), 15)
    take(lambda c: 'fold' in st(c), 15)
    take(lambda c: 'empty_path_simple' in st(c), 15)
    take(lambda c: 'empty_path_devious' in st(c), 5)
    take(lambda c: c['exp']['merges'] > 0, 20)
    take(lambda c: c['exp']['initialReads'] != c['exp']['clippedReads'], 20)
    take(lambda c: True, total)
    with open(out, 'w') as fh:
        for c in chosen:
            fh.write(json.dumps(c) + '\n')
    keys = ('equal_length_remap', 'back_slow_to_fast', 'back_fast_to_slow', 'fold', 'empty_path_simple', 'empty_path_devious')
    print(len(chosen), 'cases (pool', pool_size, ');', {k2: sum(k2 in st(c) for c in chosen) for k2 in keys}, '; arrays changed by the Tour Bus/clip:',
          sum(c['exp']['initialReads'] != c['exp']['clippedReads'] for c in chosen), '; markers at the start:',
          sum(len(l.split()) - 2 for c in chosen for l in c['exp']['initialReads']), '; blurred:',
          sum(l.count(':-1:') for c in chosen for l in c['exp']['initialReads']), file=sys.stderr)


if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'reads':
    reads_corpus(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) > 5 else 3000)

if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'corpus':
    corpus(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) > 5 else 3000)
