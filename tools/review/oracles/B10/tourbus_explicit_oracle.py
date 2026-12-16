"""Oracle for audit round 4, WP8b (A21-29 remainder): the explicit node / arc Tour Bus of Velvet 1.2.10, transcribed function by
function from the C text (dzerbino/velvet src, read as text with a neutral User-Agent):

  correctedGraph.c   correctGraph, determineEligibleStartingPoints, nextStartingPoint, updateNodeStatus, initializeTodoLists, tourBus, tourBusNode,
                     tourBusArc, nextTodoTicket, freeDoneTickets, concatenateCommonTodoLists, concatenateTodoListIntoActive, concatenateTodoLists,
                     comparePaths, extractSequence, compareSequences, mapSlowOntoFast, mapDistancesOntoPaths, cleanUpRedundancy,
                     remapNodeOntoNeighbour, remapNodeArcsOntoTarget, remapNodeMarkersOntoNeighbour, remapBackOfNodeOntoNeighbour (markers, descriptor,
                     times = the Dijkstra identity swap, arcs, heap references), remapEmptyPathOntoMiddlePath (simple + devious), foldSymmetricalNode
                     (marker re-insertion, references, arcs, hairpin arc), transferNodeData, concatenateNodesAndVaccinate, simplifyNode, clipTipsHard
  graph.c            createArc, createAnalogousArc, destroyArc, destroyNode, splitNodeDescriptor, appendDescriptors, reduceNode, getArcBetweenNodes
  passageMarker.c    the two-orientation passage markers (addUncertainPassageMarker, addPassageMarker, setNextInNode, setMarker, insertPassageMarker,
                     extractPassageMarker, transposePassageMarker, destroyPassageMarker, disconnectNextPassageMarker, start / finish / offsets via the twin)
  concatenatedGraph.c concatenateGraph / concatenateStringOfNodes
  dfib.c / fib.c     the Fibonacci heap (tourbus_oracle.DFibHeap, an earlier independent transcription)

The initial graph is the unitig graph of wp5_oracle.Graph (node pair i = rank of min(sequence, reverse complement), descriptor = the last nucleotide of
every k-mer, twin descriptor likewise, coverage = k-mer coverage, arcs = (k-1)-overlaps with (k+1)-mer multiplicity), double-stranded.
No read markers, no read starts (velveth without read tracking); reference sequences are not modelled.

Usage: python3 -I tourbus_explicit_oracle.py corpus OUT.jsonl TOTAL SEED [POOL]   (stratified corpus embedded in the tests: 300 cases, seed 20261208, pool 12000)
       python3 -I tourbus_explicit_oracle.py local OUT.jsonl TOTAL SEED   (correctGraphLocally: 160 cases, seed 20261209)
       python3 -I tourbus_explicit_oracle.py gen OUT.jsonl [cases] [seed]  (random cases)
"""
import json
import random
import sys

sys.path.insert(0, __file__.rsplit('/', 1)[0])
import wp4_oracle as w4  # noqa: E402
import wp5_oracle as w5  # noqa: E402
import wp14_oracle as w14  # noqa: E402
import tourbus_oracle as t8  # noqa: E402
import velvet_readstarts as RS  # noqa: E402  (read-start arrays, F730; active only when a graph carries `reads`)

revc = w4.revc
COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}


# ------------------------------------------------------------------------------------------------ graph.c
class Arc:
    __slots__ = ('dest', 'mult', 'twin', 'next', 'prev')

    def __init__(self, dest, mult):
        self.dest = dest; self.mult = mult; self.twin = None; self.next = None; self.prev = None


class Node:
    __slots__ = ('id', 'twin', 'arc', 'arc_count', 'desc', 'cov', 'status', 'marker', 'unique')

    def __init__(self, id_, desc, cov):
        self.id = id_; self.twin = None; self.arc = None; self.arc_count = 0; self.desc = desc; self.cov = cov
        self.status = 0; self.marker = None; self.unique = False


class Marker:
    __slots__ = ('node', 'next_in_node', 'prev_in_node', 'twin', 'next_in_seq', 'start', 'finish_offset', 'seq_id', 'status')

    def __init__(self, seq_id, start, node):
        self.node = node; self.next_in_node = None; self.prev_in_node = None; self.twin = None; self.next_in_seq = None
        self.start = start; self.finish_offset = 0; self.seq_id = seq_id; self.status = False


class Graph:
    def __init__(self, n, k):
        self.n = n; self.k = k; self.nodes = [None] * (n + 1); self.input_kmers = set()
        self.reads = None      # signed node id -> [[read, position, offset], ...]; None = read starts not activated
        self.lengths = None    # getSequenceLengths: read length - (k - 1)

    def node_in_graph(self, i):
        if i == 0:
            return None
        nd = self.nodes[abs(i)]
        if nd is None:
            return None
        return nd if i > 0 else nd.twin

    # arcs
    def get_arc_between(self, o, d):
        a = o.arc
        while a is not None:
            if a.dest is d:
                return a
            a = a.next
        return None

    @staticmethod
    def _link(o, arc):
        arc.prev = None
        arc.next = o.arc
        if o.arc is not None:
            o.arc.prev = arc
        o.arc = arc
        o.arc_count += 1

    def create_arc(self, o, d):
        arc = self.get_arc_between(o, d)
        if arc is not None:
            arc.mult += 1
            arc.twin.mult += 1
            return arc
        arc = Arc(d, 1)
        self._link(o, arc)
        dt = d.twin
        if dt is o:
            arc.mult += 1
            arc.twin = arc
            return arc
        tw = Arc(o.twin, 1)
        self._link(dt, tw)
        arc.twin = tw; tw.twin = arc
        return arc

    def create_arc_mult(self, o, d, m):
        if self.get_arc_between(o, d) is not None:
            return
        arc = Arc(d, m)
        self._link(o, arc)
        dt = d.twin
        if dt is o:
            arc.twin = arc
            return
        tw = Arc(o.twin, m)
        self._link(dt, tw)
        arc.twin = tw; tw.twin = arc

    def create_analogous_arc(self, o, d, ref):
        if o is None or d is None:
            return
        arc = self.get_arc_between(o, d)
        if arc is not None:
            if ref.twin is not ref:
                arc.mult += ref.mult
                arc.twin.mult += ref.mult
            else:
                arc.mult += ref.mult // 2
                arc.twin.mult += ref.mult // 2
            return
        arc = Arc(d, ref.mult)
        self._link(o, arc)
        dt = d.twin
        if dt is o:
            arc.twin = arc
            if ref.twin is not ref:
                arc.mult *= 2
            return
        tw = Arc(o.twin, ref.mult)
        self._link(dt, tw)
        arc.twin = tw; tw.twin = arc

    @staticmethod
    def _unlink(owner, arc):
        if owner.arc is arc:
            owner.arc = arc.next
            if owner.arc is not None:
                owner.arc.prev = None
        else:
            arc.prev.next = arc.next
            if arc.next is not None:
                arc.next.prev = arc.prev
        owner.arc_count -= 1

    def destroy_arc(self, arc):
        if arc is None:
            return
        tw = arc.twin
        origin = tw.dest.twin
        destination = arc.dest.twin
        self._unlink(origin, arc)
        if destination is origin:
            return
        self._unlink(destination, tw)

    def destroy_node(self, node):
        tw = node.twin
        while node.arc is not None:
            self.destroy_arc(node.arc)
        while tw.arc is not None:
            self.destroy_arc(tw.arc)
        while node.marker is not None:
            destroy_marker(node.marker)
        if self.reads is not None:
            RS.destroy_node_reads(self, node)
        self.nodes[abs(node.id)] = None

    # descriptors
    @staticmethod
    def split_node_descriptor(source, target, offset):
        original = len(source.desc)
        back = original - offset
        fwd = source.desc
        twd = source.twin.desc
        if target is not None:
            target.desc = ''
            target.twin.desc = ''
        if back == 0:
            return
        if target is not None:
            target.desc = fwd[:back]
            target.twin.desc = twd[offset:original]
        source.desc = fwd[back:original]
        source.twin.desc = twd[:offset]

    @staticmethod
    def append_descriptors(dest, src):
        if len(src.desc) == 0:
            return
        f = dest.desc + src.desc
        t = src.twin.desc + dest.twin.desc
        dest.desc = f
        dest.twin.desc = t

    @staticmethod
    def reduce_node(node):
        node.desc = ''
        node.twin.desc = ''

    @staticmethod
    def increment_virtual_coverage(node, c):
        node.cov += c
        node.twin.cov = node.cov

    # concatenatedGraph.c
    def concatenate_string_of_nodes(self, node_a):
        twin_a = node_a.twin
        node_b = node_a
        while (node_b.arc_count == 1 and node_b.arc.dest.twin.arc_count == 1
               and node_b.arc.dest is not node_b.twin and node_b.arc.dest is not node_a):
            node_b = node_b.arc.dest
        twin_b = node_b.twin
        cur = node_a
        while cur is not node_b:
            cur = cur.arc.dest
            if self.reads is not None:
                RS.concatenate_read_starts(self, node_a, cur)
            self.increment_virtual_coverage(node_a, cur.cov)
            self.append_descriptors(node_a, cur)
        arc = node_b.arc
        while arc is not None:
            if arc.dest is not twin_b:
                self.create_analogous_arc(node_a, arc.dest, arc)
            else:
                self.create_analogous_arc(node_a, twin_a, arc)
            arc = arc.next
        cur = node_b.twin
        while cur is not twin_a:
            nxt = cur.arc.dest
            self.destroy_node(cur)
            cur = nxt

    def concatenate_graph(self):
        for index in range(1, self.n):
            node = self.node_in_graph(index)
            if node is None:
                continue
            twin = node.twin
            while node.arc_count == 1 and node.arc.dest.twin.arc_count == 1:
                if node.arc.dest is twin or node.arc.dest is node:
                    break
                self.concatenate_string_of_nodes(node)
            while twin.arc_count == 1 and twin.arc.dest.twin.arc_count == 1:
                if twin.arc.dest is node or twin.arc.dest is twin:
                    break
                self.concatenate_string_of_nodes(twin)

    def snapshot(self):
        lines = []
        for i in range(1, self.n + 1):
            nd = self.nodes[i]
            if nd is None:
                continue
            lines.append('N %d %d %s %s %d' % (i, len(nd.desc), nd.desc, nd.twin.desc, nd.cov))
            for x in (nd, nd.twin):
                arcs = []
                a = x.arc
                while a is not None:
                    arcs.append(a)
                    a = a.next
                for a in sorted(arcs, key=lambda q: q.dest.id):
                    lines.append('A %d %d %d' % (x.id, a.dest.id, a.mult))
        return lines

    def spell(self, node, depth=0):
        k = self.k
        n = len(node.desc)
        if n == 0 or depth > 2 * k:
            return None
        chars = [None] * (n + k - 1)
        for j in range(n):
            chars[j] = COMP[node.twin.desc[n - 1 - j]]
        for j in range(n):
            chars[j + k - 1] = node.desc[j]
        if n < k - 1:
            a = node.twin.arc
            pred = self.spell(a.dest.twin, depth + 1) if a is not None else None
            if pred is None or len(pred) < k - 1:
                return None
            for j in range(n, k - 1):
                chars[j] = pred[len(pred) - (k - 1) + j]
        return ''.join(chars)

    def kmers(self):
        """The k-mers of the spelled nodes that already belong to the graph before the Tour Bus (a merge never creates a k-mer; where re-pointed arcs
        joined nodes of different overlap the two descriptors disagree and the spelling would invent k-mers)."""
        out = set()
        k = self.k
        for i in range(1, self.n + 1):
            nd = self.nodes[i]
            if nd is None:
                continue
            s = self.spell(nd)
            if s is None:
                continue
            for j in range(len(s) - k + 1):
                if s[j:j + k] in self.input_kmers:
                    out.add(s[j:j + k])
                    out.add(revc(s[j:j + k]))      # the twin's k-mers are the reverse complements (the k-mer set is strand-closed)
        return out


# ------------------------------------------------------------------------------------------------ passageMarker.c
def get_next_in_seq(m):
    return None if m is None else m.next_in_seq


def get_prev_in_seq(m):
    if m is None:
        return None
    tw = m.twin
    if tw.next_in_seq is None:
        return None
    return tw.next_in_seq.twin


def set_next_in_seq(prev, nxt):
    if prev is None:
        return
    prev.next_in_seq = nxt


def set_prev_in_seq(prev, nxt):
    if nxt is None:
        return
    if prev is None:
        nxt.twin.next_in_seq = None
    else:
        nxt.twin.next_in_seq = prev.twin


def connect_markers(prev, nxt):
    if prev is not None:
        set_next_in_seq(prev, nxt)
    if nxt is not None:
        set_prev_in_seq(prev, nxt)


def is_terminal(m):
    return m is not None and m.next_in_seq is None


def is_initial(m):
    return m is not None and m.twin.next_in_seq is None


def get_finish(m):
    return m.twin.start


def set_finish(m, f):
    m.twin.start = f


def get_start_offset(m):
    return m.twin.finish_offset


def set_start_offset(m, o):
    m.twin.finish_offset = o


def marker_length(m):
    tw = m.twin
    if m.start == -10 or tw.start == -10:
        return 0
    if m.seq_id > 0:
        return tw.start - m.start
    return m.start - tw.start


def direction(m):
    return 1 if m.seq_id > 0 else -1


def set_status(m, st):
    m.status = st
    m.twin.status = st


def set_top(m):
    if m is not None:
        m.prev_in_node = m


def set_next_in_node(m, nxt):
    if m is None:
        return
    if nxt is None:
        m.next_in_node = None
        m.twin.next_in_node = None
    else:
        m.next_in_node = nxt
        m.twin.next_in_node = nxt.twin
        nxt.prev_in_node = m
        nxt.twin.prev_in_node = m.twin


def set_marker(node, m):
    if m is None:
        node.marker = None
        node.twin.marker = None
        return
    node.marker = m
    set_top(m)
    node.twin.marker = m.twin
    set_top(m.twin)


def insert_marker(m, dest):
    set_top(m)
    set_next_in_node(m, dest.marker)
    dest.marker = m


def extract_marker(m):
    if m is None or m.node is None:
        return
    if m.prev_in_node is m:
        set_marker(m.node, m.next_in_node)
    else:
        set_next_in_node(m.prev_in_node, m.next_in_node)
    m.prev_in_node = None
    m.next_in_node = None
    m.node = None
    tw = m.twin
    tw.next_in_node = None
    tw.prev_in_node = None
    tw.node = None


def transpose_marker(m, node):
    tw = m.twin
    insert_marker(m, node)
    m.node = node
    insert_marker(tw, node.twin)
    tw.node = node.twin


def destroy_marker(m):
    if m is None:
        return
    tw = m.twin
    extract_marker(m)
    if m.next_in_seq is not None and m.next_in_seq.twin.next_in_seq is tw:
        m.next_in_seq.twin.next_in_seq = None
    if tw.next_in_seq is not None and tw.next_in_seq.twin.next_in_seq is m:
        tw.next_in_seq.twin.next_in_seq = None


def add_uncertain_marker(seq_id, node):
    m = Marker(seq_id, -10, node)
    tw = Marker(-seq_id, -10, node.twin)
    m.twin = tw; tw.twin = m
    set_next_in_node(m, node.marker)
    set_marker(node, m)
    return m


def add_marker(seq_id, start, node):
    m = Marker(seq_id, start, node)
    tw = Marker(-seq_id, start + len(node.desc), node.twin)
    m.twin = tw; tw.twin = m
    set_next_in_node(m, node.marker)
    set_marker(node, m)
    return m


def disconnect_next_marker(m):
    middle = get_next_in_seq(m)
    nxt = get_next_in_seq(middle)
    set_prev_in_seq(m, nxt)
    m.finish_offset = middle.finish_offset
    m.twin.start = middle.twin.start
    m.next_in_seq = middle.next_in_seq
    set_next_in_seq(middle, None)
    set_prev_in_seq(None, middle)


def tdiv(a, b):
    """C integer division (truncation toward zero)."""
    q = abs(a) // abs(b)
    return q if (a >= 0) == (b >= 0) else -q


# ------------------------------------------------------------------------------------------------ correctedGraph.c
class Ticket:
    __slots__ = ('next', 'id_a')

    def __init__(self, id_a):
        self.id_a = id_a; self.next = None


UNGUARDED_READ = False   # True = the packaged velvetg binary (refresh_tourbus_header_corpora.py); False = the published text


def chunk_header(max_read):
    """The value velvetg 1.2.10 reads at slowToFastMapping[-1]: the glibc chunk-size field of calloc(MAXREADLENGTH + 1, 8) (817 for 100; observed with a gdb read watchpoint)."""
    chunk = max(32, (8 * (max_read + 1) + 8 + 15) & ~15)
    if chunk >= 128 * 1024:
        return ((chunk + 8 + 4095) & ~4095) | 2
    return chunk | 1


class Corrected:
    def __init__(self, graph, max_read=100, max_div=0.2, max_gaps=3):
        self.g = graph
        self.nodes = graph.n
        self.k = graph.k
        self.MAXREAD = max_read
        self.MAXNODE = 2 * max_read
        self.DIV = max_div
        self.GAPS = max_gaps
        sz = 2 * self.nodes + 1
        self.times = [-1.0] * sz
        self.previous = [None] * sz
        self.dheap_nodes = [None] * sz
        self.dheap = t8.DFibHeap()
        self.todo_lists = [None] * sz
        self.todo = 0                  # slot index of the active node's list
        self.done = None
        self.progress = [False] * sz
        self.active = None
        self.starting = None
        self.fast_path = None
        self.slow_path = None
        self.fast_seq = ''
        self.slow_seq = ''
        self.s2f = [0] * (max_read + 2)
        self.f2s = [0] * (max_read + 2)
        self.F = None
        self.merges = 0
        self.stats = {}
        self.trace = []
        self.counter = 0
        self.eligible = []

    def ix(self, node):
        return node.id + self.nodes

    def stat(self, name):
        self.stats[name] = self.stats.get(name, 0) + 1

    def get_time(self, node):
        return self.times[self.ix(node)]

    def set_time(self, node, t):
        self.times[self.ix(node)] = t

    def get_prev(self, node):
        return self.previous[self.ix(node)]

    def set_prev(self, prev, node):
        self.previous[self.ix(node)] = prev

    def at(self, arr, i):
        return arr[i] if 0 <= i < len(arr) else 0

    # --- main
    def run_tour_bus(self):
        for nd in self.g.nodes[1:]:
            if nd is not None:
                nd.status = 0
                nd.twin.status = 0
        self.determine_eligible()
        self.initialize_todo_lists()
        while True:
            self.starting = self.next_starting_point()
            if self.starting is None:
                break
            self.tour_bus(self.starting)
            self.update_node_status(self.starting)

    def determine_eligible(self):
        heap = t8.DFibHeap()
        for index in range(1, self.nodes + 1):
            node = self.g.node_in_graph(index)
            if node is None:
                continue
            maxmult = 0
            a = node.arc
            while a is not None:
                if a.mult > maxmult:
                    maxmult = a.mult
                a = a.next
            heap.insertkey(float(-maxmult), node)
            node = self.g.node_in_graph(-index)
            maxmult = 0
            a = node.arc
            while a is not None:
                if a.mult > maxmult:
                    maxmult = a.mult
                a = a.next
            heap.insertkey(float(-maxmult), node)
        self.eligible = []
        while True:
            nd = heap.extractmin()
            if nd is None:
                break
            self.eligible.append(nd.id)

    def next_starting_point(self):
        result = None
        while result is None or result.status > 0:
            if self.counter >= self.nodes * 2:
                return None
            result = self.g.node_in_graph(self.eligible[self.counter])
            self.counter += 1
        return result

    def update_node_status(self, node):
        heap = {}
        cur = node
        cur.status = 1
        cur.twin.status = 1
        while cur is not None:
            a = cur.arc
            while a is not None:
                d = a.dest
                if d.status > 1:
                    d.status = 1
                    d.twin.status = 1
                    heap[d.id] = d
                a = a.next
            cur = None
            if heap:
                key = min(heap)
                cur = heap.pop(key)

    def initialize_todo_lists(self):
        for index in range(-self.nodes, self.nodes + 1):
            node = self.g.node_in_graph(index)
            if node is None:
                continue
            slot = index + self.nodes
            self.todo_lists[slot] = None
            a = node.arc
            while a is not None:
                d = a.dest
                if d is node:
                    a = a.next
                    continue
                tkt = Ticket(d.id)
                cur = self.todo_lists[slot]
                if cur is None or cur.id_a > tkt.id_a:
                    tkt.next = cur
                    self.todo_lists[slot] = tkt
                    a = a.next
                    continue
                while cur.next is not None and cur.next.id_a < tkt.id_a:
                    cur = cur.next
                tmp = cur.next
                cur.next = tkt
                tkt.next = tmp
                a = a.next

    # --- ticket lists
    def concatenate_common(self, node_a, node_b):
        self.stat('ticket_merge_common')
        sa, sb = self.ix(node_a), self.ix(node_b)
        L = self.todo_lists
        head = tail = None
        target = node_a.id
        n = self.nodes
        if L[sb] is None:
            return
        if L[sa] is None:
            L[sa] = L[sb]
            L[sb] = None
            return
        while L[sa] is not None and L[sb] is not None:
            id_a = L[sa].id_a
            id_b = L[sb].id_a
            if self.previous[id_a + n] is node_a:
                L[sa] = L[sa].next
                continue
            if id_b == target or self.previous[id_b + n] is node_a:
                L[sb] = L[sb].next
                continue
            if id_a > id_b:
                tmp = L[sb]; L[sb] = L[sb].next
            elif id_a < id_b:
                tmp = L[sa]; L[sa] = L[sa].next
            else:
                L[sb] = L[sb].next
                tmp = L[sa]; L[sa] = L[sa].next
            if tail is None:
                tail = tmp; head = tail
            else:
                tail.next = tmp; tail = tail.next
        while L[sa] is not None:
            id_a = L[sa].id_a
            if self.previous[id_a + n] is node_a:
                L[sa] = L[sa].next
            elif tail is not None:
                tail.next = L[sa]; L[sa] = L[sa].next; tail = tail.next
            else:
                head = L[sa]; L[sa] = L[sa].next; tail = head
        while L[sb] is not None:
            id_b = L[sb].id_a
            if id_b == target or self.previous[id_b + n] is node_a:
                L[sb] = L[sb].next
            elif tail is not None:
                tail.next = L[sb]; L[sb] = L[sb].next; tail = tail.next
            else:
                head = L[sb]; L[sb] = L[sb].next; tail = head
        if tail is not None:
            tail.next = None
        L[sa] = head
        L[sb] = None

    def concatenate_into_active(self, node_b):
        self.stat('ticket_merge_active')
        sb = self.ix(node_b)
        L = self.todo_lists
        t = self.todo
        head = tail = None
        n = self.nodes
        active_id = self.active.id
        if L[sb] is None:
            return
        if L[t] is None:
            L[t] = L[sb]
            L[sb] = None
            return
        while L[t] is not None and L[sb] is not None:
            id_a = L[t].id_a
            id_b = L[sb].id_a
            ia, ib = id_a + n, id_b + n
            if self.previous[ia] is self.active or self.progress[ia]:
                L[t] = L[t].next
                continue
            if id_b == active_id or self.previous[ib] is self.active or self.progress[ib]:
                L[sb] = L[sb].next
                continue
            if id_a > id_b:
                tmp = L[sb]; L[sb] = L[sb].next
            elif id_a < id_b:
                tmp = L[t]; L[t] = L[t].next
            else:
                L[sb] = L[sb].next
                tmp = L[t]; L[t] = L[t].next
            if tail is None:
                tail = tmp; head = tail
            else:
                tail.next = tmp; tail = tmp
        while L[t] is not None:
            ia = L[t].id_a + n
            if self.previous[ia] is self.active or self.progress[ia]:
                L[t] = L[t].next
            elif tail is not None:
                tail.next = L[t]; L[t] = L[t].next; tail = tail.next
            else:
                head = L[t]; L[t] = L[t].next; tail = head
        while L[sb] is not None:
            id_b = L[sb].id_a
            ib = id_b + n
            if id_b == active_id or self.previous[ib] is self.active or self.progress[ib]:
                L[sb] = L[sb].next
            elif tail is not None:
                tail.next = L[sb]; L[sb] = L[sb].next; tail = tail.next
            else:
                head = L[sb]; L[sb] = L[sb].next; tail = head
        if tail is not None:
            tail.next = None
        L[t] = head
        L[sb] = None

    def concatenate_todo_lists(self, node_a, node_b):
        if node_a is self.active:
            self.concatenate_into_active(node_b)
        else:
            self.concatenate_common(node_a, node_b)

    def next_todo_ticket(self):
        L = self.todo_lists
        while L[self.todo] is not None:
            tkt = L[self.todo]
            L[self.todo] = tkt.next
            index = tkt.id_a + self.nodes
            if self.previous[index] is self.active:
                continue
            self.progress[index] = True
            tkt.next = self.done
            self.done = tkt
            return tkt.id_a
        return 0

    def free_done(self):
        while self.done is not None:
            tkt = self.done
            self.done = tkt.next
            self.progress[tkt.id_a + self.nodes] = False

    def set_active(self, node):
        self.active = node
        self.todo = self.ix(node)

    # --- Dijkstra
    def is_previous_to(self, previous, target):
        cur = target
        prior = None
        tt = self.get_time(target)
        while True:
            if cur is previous:
                return True
            if cur is prior or cur is None:
                return False
            if self.get_time(cur) != tt:
                return False
            prior = cur
            cur = self.get_prev(cur)

    def tour_bus(self, start):
        cur = start
        nid = start.id + self.nodes
        self.times[nid] = 0
        self.previous[nid] = cur
        while cur is not None:
            self.dheap_nodes[self.ix(cur)] = None
            self.tour_bus_node(cur)
            cur = self.remove_next_from_dheap()

    def remove_next_from_dheap(self):
        while True:
            nd = self.dheap.extractmin()
            if nd is None:
                return None
            if self.g.node_in_graph(nd.id) is nd:
                return nd

    def tour_bus_node(self, node):
        nt = self.get_time(node)
        tk = []
        t = self.todo_lists[self.ix(node)]
        while t is not None:
            tk.append(str(t.id_a)); t = t.next
        self.trace.append('visit %d t=%s tickets=%s' % (node.id, format(float(nt), '.12g'), ','.join(tk)))
        node.status = 2
        self.set_active(node)
        self.done = None
        while True:
            id_ = self.next_todo_ticket()
            if id_ == 0:
                break
            dest = self.g.node_in_graph(id_)
            if dest is None:
                continue
            arc = self.g.get_arc_between(self.active, dest)
            if arc is None:
                continue
            self.tour_bus_arc(self.active, arc, nt)
        self.free_done()

    def tour_bus_arc(self, origin, arc, origin_time):
        dest = arc.dest
        ni = self.ix(dest)
        old_prev = self.previous[ni]
        if old_prev is origin or dest.status == 1:
            return
        arc_time = (float(len(origin.desc)) / float(arc.mult) if arc.mult != 0
                    else (float('nan') if len(origin.desc) == 0 else float('inf')))   # IEEE: x / 0 = +inf, 0 / 0 = NaN
        total = origin_time + arc_time
        dt = self.times[ni]
        if dt == -1:
            self.set_time(dest, total)
            self.dheap_nodes[ni] = self.dheap.insertkey(total, dest)
            self.previous[ni] = origin
            return
        elif dt > total:
            if self.dheap_nodes[ni] is None:
                return
            self.set_time(dest, total)
            self.dheap.replacekey(self.dheap_nodes[ni], total)
            self.previous[ni] = origin
            self.compare_paths(dest, old_prev)
            return
        else:
            if dt == self.get_time(origin) and self.is_previous_to(dest, origin):
                return
            self.compare_paths(dest, origin)

    # --- paths
    def destroy_paths(self):
        while self.slow_path is not None:
            m = self.slow_path
            self.slow_path = get_next_in_seq(m)
            destroy_marker(m)
        while self.fast_path is not None:
            m = self.fast_path
            self.fast_path = get_next_in_seq(m)
            destroy_marker(m)

    def compare_paths(self, destination, origin):
        sl = fl = 0
        fast, slow = destination, origin
        while fast is not slow:
            if fast is None or slow is None:
                return
            if self.get_time(fast) > self.get_time(slow):
                fl += 1
                fast = self.get_prev(fast)
            elif self.get_time(fast) < self.get_time(slow):
                sl += 1
                slow = self.get_prev(slow)
            elif self.is_previous_to(slow, fast):
                while fast is not slow:
                    if fast is None:
                        return
                    fl += 1
                    fast = self.get_prev(fast)
            elif self.is_previous_to(fast, slow):
                while slow is not fast:
                    if slow is None:
                        return
                    sl += 1
                    slow = self.get_prev(slow)
            else:
                fl += 1
                fast = self.get_prev(fast)
                sl += 1
                slow = self.get_prev(slow)
            if sl > self.MAXNODE or fl > self.MAXNODE:
                return
        if fl == 0:
            return
        self.fast_path = add_uncertain_marker(1, destination)
        set_status(self.fast_path, True)
        for _ in range(fl):
            pv = self.get_prev(self.fast_path.node)
            if pv is None:
                self.destroy_paths()
                return
            m = add_uncertain_marker(1, pv)
            set_status(m, True)
            connect_markers(m, self.fast_path)
            self.fast_path = m
        self.slow_path = add_uncertain_marker(2, destination)
        set_status(self.slow_path, True)
        m = add_uncertain_marker(2, origin)
        set_status(m, True)
        connect_markers(m, self.slow_path)
        self.slow_path = m
        for _ in range(sl):
            pv = self.get_prev(self.slow_path.node)
            if pv is None:
                self.destroy_paths()
                return
            m = add_uncertain_marker(2, pv)
            set_status(m, True)
            connect_markers(m, self.slow_path)
            self.slow_path = m
        fs = self.extract_sequence(self.fast_path)
        ss = self.extract_sequence(self.slow_path)
        if fs is None or ss is None:
            self.destroy_paths()
            return
        self.fast_seq, self.slow_seq = fs, ss
        if self.compare_sequences(fs, ss):
            self.clean_up_redundancy()
            return
        self.destroy_paths()

    def extract_sequence(self, path):
        total = 0
        m = get_next_in_seq(path)
        parts = []
        while m is not None and not is_terminal(m):
            total += len(m.node.desc)
            parts.append(m.node.desc)
            m = get_next_in_seq(m)
        if total > self.MAXREAD:
            return None
        return ''.join(parts)

    def compare_sequences(self, a, b):
        l1, l2 = len(a), len(b)
        if l1 == 0 or l2 == 0:
            return False
        ml = max(l1, l2)
        if l1 < self.k or l2 < self.k:
            if ml - l1 > self.GAPS or ml - l2 > self.GAPS:
                return False
            if self.k - l1 > self.GAPS or self.k - l2 > self.GAPS:
                return False
        F = [[0] * (l2 + 1) for _ in range(l1 + 1)]
        for i in range(1, l1 + 1):
            for j in range(1, l2 + 1):
                F[i][j] = max(F[i - 1][j - 1] + (1 if a[i - 1] == b[j - 1] else 0), F[i - 1][j], F[i][j - 1])
        self.F = F
        s = F[l1][l2]
        if s < ml - self.GAPS:
            return False
        if (1 - s / ml) > self.DIV:
            return False
        return True

    def map_slow_onto_fast(self):
        F = self.F
        si, fi = len(self.slow_seq), len(self.fast_seq)
        s2f, f2s = self.s2f, self.f2s
        if si == 0:
            s2f[0] = fi
            while fi >= 0:
                f2s[fi] = 0
                fi -= 1
            return
        if fi == 0:
            while si >= 0:
                s2f[si] = 0
                si -= 1
            f2s[0] = si
            return
        while si > 0 and fi > 0:
            sim = 1 if self.fast_seq[fi - 1] == self.slow_seq[si - 1] else 0
            if F[fi][si] == F[fi - 1][si - 1] + sim:
                fi -= 1; si -= 1
                f2s[fi] = si
                s2f[si] = fi
            elif F[fi][si] == F[fi - 1][si]:
                fi -= 1
                f2s[fi] = si - 1
            elif F[fi][si] == F[fi][si - 1]:
                si -= 1
                s2f[si] = fi - 1
            else:
                raise RuntimeError('mapSlowOntoFast')
        while si > 0:
            si -= 1
            s2f[si] = -1
        while fi > 0:
            fi -= 1
            f2s[fi] = -1
        s2f[len(self.slow_seq)] = len(self.fast_seq)
        f2s[len(self.fast_seq)] = len(self.slow_seq)

    def map_distances(self):
        total = 0
        m = self.slow_path
        while not is_terminal(m):
            m = get_next_in_seq(m)
            m.start = total
            total += len(m.node.desc)
            set_finish(m, total)
        total = 0
        m = self.fast_path
        while not is_terminal(m):
            m = get_next_in_seq(m)
            m.start = total
            total += len(m.node.desc)
            set_finish(m, total)
        return total

    @staticmethod
    def marker_leads_to_node(m, node):
        while m is not None:
            if m.node is node:
                return True
            m = get_next_in_seq(m)
        return False

    def path_text(self, p):
        out = []
        while p is not None:
            out.append(str(p.node.id))
            p = get_next_in_seq(p)
        return ','.join(out)

    def clean_up_redundancy(self):
        self.merges += 1
        self.trace.append('merge fast=%s slow=%s' % (self.path_text(self.fast_path), self.path_text(self.slow_path)))
        slow_m = get_next_in_seq(self.slow_path)
        fast_m = get_next_in_seq(self.fast_path)
        fast_c = slow_c = 0
        self.map_slow_onto_fast()
        final = self.map_distances()
        while slow_m is not None and fast_m is not None:
            if is_terminal(slow_m):
                slow_len = final
            else:
                if get_finish(slow_m) != 0:
                    slow_len = self.at(self.s2f, get_finish(slow_m) - 1)
                elif UNGUARDED_READ:
                    # R14c (F1190), opt-in: the packaged velvetg 1.2.10 binary has no `finish != 0` guard (the published sources have it): index -1 reads the glibc chunk header of the calloc'ed array
                    slow_len = chunk_header(self.MAXREAD)
                else:
                    slow_len = self.at(self.s2f, 0)
                if slow_len < slow_c:
                    slow_len = slow_c
            fast_len = get_finish(fast_m) - 1
            if fast_len < fast_c:
                fast_len = fast_c
            slow_node = slow_m.node
            fast_node = fast_m.node
            if slow_node is fast_node:
                if fast_len > slow_len:
                    slow_c = fast_len
                elif fast_len < slow_len:
                    fast_c = slow_len
                slow_m = get_next_in_seq(slow_m)
                fast_m = get_next_in_seq(fast_m)
            elif slow_node is fast_node.twin:
                if fast_len > slow_len:
                    slow_c = fast_len
                elif fast_len < slow_len:
                    fast_c = slow_len
                slow_m = get_next_in_seq(slow_m)
                fast_m = get_next_in_seq(fast_m)
                self.fold_symmetrical_node(fast_node)
            elif self.marker_leads_to_node(slow_m, fast_node):
                m = slow_m
                while m.node is not fast_node:
                    self.g.reduce_node(m.node)
                    m = get_next_in_seq(m)
                self.remap_empty_path(fast_m, slow_m)
                while slow_m.node is not fast_node:
                    slow_m = get_next_in_seq(slow_m)
            elif self.marker_leads_to_node(fast_m, slow_node):
                self.remap_empty_path(slow_m, fast_m)
                while fast_m.node is not slow_node:
                    fast_m = get_next_in_seq(fast_m)
            elif slow_len == fast_len:
                self.remap_node_onto_neighbour(slow_node, slow_m, fast_node, fast_m)
                slow_m = get_next_in_seq(slow_m)
                fast_m = get_next_in_seq(fast_m)
            elif slow_len < fast_len:
                self.remap_back_of_node(fast_node, fast_m, slow_node, slow_m, False)
                slow_m = get_next_in_seq(slow_m)
            else:
                self.remap_back_of_node(slow_node, slow_m, fast_node, fast_m, True)
                fast_m = get_next_in_seq(fast_m)
        while not is_initial(self.slow_path):
            self.slow_path = get_prev_in_seq(self.slow_path)
        while not is_initial(self.fast_path):
            self.fast_path = get_prev_in_seq(self.fast_path)
        if slow_m is not None:
            self.concatenate_path_nodes(self.slow_path)
        else:
            self.concatenate_path_nodes(self.fast_path)
        self.destroy_paths()

    # --- node remaps
    def remap_node_arcs_onto_target(self, source, target):
        if source is self.active:
            self.set_active(target)
        self.concatenate_todo_lists(target, source)
        arc = source.arc
        while arc is not None:
            self.g.create_analogous_arc(target, arc.dest, arc)
            self.g.destroy_arc(arc)
            arc = source.arc

    def remap_node_arcs(self, source, target):
        self.remap_node_arcs_onto_target(source, target)
        self.remap_node_arcs_onto_target(source.twin, target.twin)

    def remap_node_markers(self, source, smarker, target, tmarker):
        t_start = tmarker.start
        t_finish = get_finish(tmarker)
        s_start = smarker.start
        s_finish = get_finish(smarker)
        al_t = t_finish - t_start
        al_s = s_finish - s_start
        real_t = len(target.desc)
        real_s = len(source.desc)
        while source.marker is not None:
            m = source.marker
            extract_marker(m)
            transpose_marker(m, target)
            if real_s != 0 and al_t != 0:
                if is_initial(m):
                    off = get_start_offset(m)
                    off *= al_s
                    off = tdiv(off, real_s)
                    off += s_start
                    off = self.at(self.s2f, off)
                    off -= t_start
                    off *= real_t
                    off = tdiv(off, al_t)
                    if off < 0:
                        off = 0
                    if off > real_t:
                        off = real_t
                else:
                    off = 0
                set_start_offset(m, off)
                if is_terminal(m):
                    off = m.finish_offset
                    off *= al_s
                    off = tdiv(off, real_s)
                    off = s_finish - off
                    off = self.at(self.s2f, off)
                    off = t_finish - off
                    off *= real_t
                    off = tdiv(off, al_t)
                    if off < 0:
                        off = 0
                    if off > real_t:
                        off = real_t
                else:
                    off = 0
                m.finish_offset = off
            else:
                set_start_offset(m, 0)
                m.finish_offset = 0
        if self.g.reads is not None:
            for src, dst, twin in ((source, target, False), (source.twin, target.twin, True)):
                arr = RS.get(self.g, src)
                for m in (arr or []):
                    pos = m[1]
                    if pos > -1:
                        if real_s > 0 and al_t > 0:
                            if twin:
                                pos = real_s - pos
                            pos *= al_s
                            pos = tdiv(pos, real_s)
                            pos += s_start
                            pos = self.at(self.s2f, pos)
                            pos -= t_start
                            pos *= real_t
                            pos = tdiv(pos, al_t)
                            if twin:
                                pos = real_t - pos
                            if pos < 0:
                                pos = 0
                            if pos > real_t:
                                pos = real_t
                        else:
                            pos = 0
                    m[1] = pos
                RS.merge_node_reads(self.g, dst, src)
        self.g.increment_virtual_coverage(target, source.cov)

    def remap_inward(self, source, target):
        arc = source.arc
        while arc is not None:
            d = arc.dest
            if d is not target and d is not source:
                if self.get_prev(d) is source:
                    self.set_prev(target, d)
            arc = arc.next

    def remap_times_onto_target(self, source, target):
        nt = self.get_time(source)
        prev = self.get_prev(source)
        tt = self.get_time(target)
        if nt == -1:
            return
        if prev is source:
            self.set_time(target, nt)
            self.set_prev(target, target)
        elif tt == -1 or tt > nt or (tt == nt and not self.is_previous_to(target, prev)):
            self.set_time(target, nt)
            if prev is not source.twin:
                self.set_prev(prev, target)
            else:
                self.set_prev(target.twin, target)
        self.remap_inward(source, target)
        self.set_prev(None, source)

    def remap_times_onto_neighbour(self, source, target):
        self.remap_times_onto_target(source, target)
        self.remap_times_onto_target(source.twin, target.twin)

    def remap_fibheap_refs(self, source, target):
        sd = self.dheap_nodes[self.ix(source)]
        td = self.dheap_nodes[self.ix(target)]
        if sd is None:
            return
        if td is None:
            self.dheap_nodes[self.ix(target)] = sd
            sd.data = target
        elif td.key > sd.key:
            self.dheap_nodes[self.ix(target)] = sd
            sd.data = target
            self.dheap.delete(td)
        else:
            self.dheap.delete(sd)
        self.dheap_nodes[self.ix(source)] = None

    def remap_node_onto_neighbour(self, source, smarker, target, tmarker):
        self.stat('equal_length_remap')
        self.remap_node_markers(source, smarker, target, tmarker)
        self.remap_times_onto_neighbour(source, target)
        self.remap_node_arcs(source, target)
        self.remap_fibheap_refs(source.twin, target.twin)
        self.remap_fibheap_refs(source, target)
        if self.starting is source:
            self.starting = target
        if self.starting is source.twin:
            self.starting = target.twin
        self.g.destroy_node(source)

    # --- back of node
    def remap_back_of_node(self, source, smarker, target, tmarker, slow_to_fast):
        self.stat('back_slow_to_fast' if slow_to_fast else 'back_fast_to_slow')
        offset = self.back_markers(source, smarker, target, tmarker, slow_to_fast)
        self.g.split_node_descriptor(source, None if slow_to_fast else target, offset)
        self.back_times(source, target)
        self.back_arcs(source, target)
        self.remap_fibheap_refs(source.twin, target.twin)
        if source.twin is self.starting:
            self.starting = target.twin

    def back_arcs(self, source, target):
        self.remap_node_arcs_onto_target(source.twin, target.twin)
        arc = source.arc
        while arc is not None:
            self.g.create_analogous_arc(target, source, arc)
            arc = arc.next

    def back_times(self, source, target):
        self.stat('identity_swap' if self.get_time(source) != -1 else 'identity_swap_unreached')
        tt = self.get_time(target)
        nt = self.get_time(source)
        twin_t = target.twin
        twin_s = source.twin
        if nt != -1:
            prev = self.get_prev(source)
            if prev is source:
                self.set_time(target, nt)
                self.set_prev(target, target)
            elif tt == -1 or tt > nt or (tt == nt and not self.is_previous_to(target, prev)):
                self.set_time(target, nt)
                if prev is not twin_s:
                    self.set_prev(prev, target)
                else:
                    self.set_prev(twin_t, target)
            self.set_prev(target, source)
        tt = self.get_time(twin_t)
        nt = self.get_time(twin_s)
        if nt != -1:
            if tt == -1 or tt > nt or (tt == nt and not self.is_previous_to(twin_t, twin_s)):
                self.set_time(twin_t, nt)
                self.set_prev(twin_s, twin_t)
        self.remap_inward(twin_s, twin_t)

    def back_markers(self, source, smarker, target, tmarker, slow_to_fast):
        t_start = tmarker.start
        t_finish = get_finish(tmarker)
        s_start = smarker.start
        s_finish = get_finish(smarker)
        al_t = t_finish - t_start
        al_s = s_finish - s_start
        real_t = len(target.desc)
        real_s = len(source.desc)
        t2s = self.f2s if slow_to_fast else self.s2f
        if al_s > 0 and t_finish > 0:
            half = self.at(t2s, t_finish - 1) - s_start + 1
            half *= real_s
            half = tdiv(half, al_s)
        else:
            half = 0
        if half < 0:
            half = 0
        if half > real_s:
            half = real_s
        half_off = real_s - half
        m = source.marker
        while m is not None:
            nxt = m.next_in_node
            pm = get_prev_in_seq(m)
            if pm is not None and pm.node is target:
                m = nxt
                continue
            if get_start_offset(m) > half:
                set_start_offset(m, get_start_offset(m) - half)
                m = nxt
                continue
            if m.finish_offset > half_off:
                if slow_to_fast:
                    if real_s > 0 and al_t > 0:
                        nf = m.finish_offset - half_off
                        nf *= al_s
                        nf = tdiv(nf, real_s)
                        nf *= real_t
                        nf = tdiv(nf, al_t)
                        if nf < 0:
                            nf = 0
                        elif nf > real_t:
                            nf = real_t
                    else:
                        nf = 0
                else:
                    nf = m.finish_offset - half_off
                m.finish_offset = nf
                extract_marker(m)
                transpose_marker(m, target)
                m = nxt
                continue
            nm = add_marker(m.seq_id, m.start, target)
            nm.start = m.start
            set_status(nm, m.status)
            if real_s - get_start_offset(m) - m.finish_offset > 0:
                bp = half - get_start_offset(m)
                bp *= marker_length(m)
                bp = tdiv(bp, real_s - get_start_offset(m) - m.finish_offset)
                if bp > marker_length(m):
                    bp = marker_length(m)
                bp *= direction(m)
                bp += m.start
            else:
                bp = m.start
            set_finish(nm, bp)
            m.start = bp
            if slow_to_fast:
                if real_s != 0 and al_t != 0:
                    ns = get_start_offset(m)
                    ns *= al_s
                    ns = tdiv(ns, real_s)
                    ns *= real_t
                    ns = tdiv(ns, al_t)
                    if ns < 0:
                        ns = 0
                    elif ns > real_t:
                        ns = real_t
                else:
                    ns = 0
            else:
                ns = get_start_offset(m)
            set_start_offset(nm, ns)
            nm.finish_offset = 0
            set_start_offset(m, 0)
            pmk = get_prev_in_seq(m)
            set_next_in_seq(pmk, nm)
            set_prev_in_seq(pmk, nm)
            set_prev_in_seq(nm, m)
            set_next_in_seq(nm, m)
            m = nxt
        if self.g.reads is not None:
            s2t = self.s2f if slow_to_fast else self.f2s
            for which in (0, 1):
                prev_m = get_prev_in_seq(smarker)
                prev_node = prev_m.node if prev_m is not None else None
                if which == 0:
                    sel, cnt = RS.extract_back(self.g, source, half, smarker, prev_node)
                else:
                    sel, cnt = RS.extract_front(self.g, source.twin, half, smarker, prev_node)
                if slow_to_fast and sel is not None:
                    for i in range(cnt):
                        pos = sel[i][1]
                        if pos > -1:
                            if real_s > 0 and al_t > 0:
                                if which == 1:
                                    pos = real_s - pos
                                pos *= al_s
                                pos = tdiv(pos, real_s)
                                pos += s_start
                                pos = self.at(s2t, pos)
                                pos -= t_start
                                pos *= real_t
                                pos = tdiv(pos, al_t)
                                if which == 1:
                                    pos = real_t - pos
                                if pos < 0:
                                    pos = 0
                                if pos > real_t:
                                    pos = real_t
                            else:
                                pos = 0
                        sel[i][1] = pos
                if sel is not None:
                    RS.inject(self.g, sel, cnt, target if which == 0 else target.twin)
        if al_s != 0:
            cov = source.cov
            cov *= half
            cov = tdiv(cov, al_s)
            self.g.increment_virtual_coverage(target, cov)
            self.g.increment_virtual_coverage(source, -cov)
        return half_off

    # --- fold
    def fold_symmetrical_node(self, node):
        self.stat('fold')
        twin = node.twin
        old = node.marker
        if node.arc_count < twin.arc_count:
            node, twin = twin, node
        set_marker(node, None)
        while old is not None:
            cur = old
            old = cur.next_in_node
            prev = get_prev_in_seq(cur)
            if prev is None or prev.node is not twin:
                nm = add_uncertain_marker(cur.seq_id, twin)
                set_status(nm, cur.status)
                nm.start = cur.start
                if cur is self.slow_path:
                    self.slow_path = nm
                elif cur is self.fast_path:
                    self.fast_path = nm
                half = tdiv(cur.start + get_finish(cur), 2)
                set_finish(nm, half)
                cur.start = half
                set_start_offset(nm, get_start_offset(cur))
                nm.finish_offset = 0
                set_start_offset(cur, 0)
                set_prev_in_seq(prev, nm)
                set_next_in_seq(prev, nm)
                set_prev_in_seq(nm, cur)
                set_next_in_seq(nm, cur)
            transpose_marker(cur, node)
        if self.g.reads is not None:
            RS.fold(self.g, node)
        tn, tt = self.get_time(node), self.get_time(twin)
        if tn == -1 and tt == -1:
            pass
        elif tn == -1:
            self.set_time(node, tt)
        elif tt == -1:
            self.set_time(twin, tn)
            self.set_prev(self.get_prev(node), twin)
        elif self.get_prev(node) is node:
            self.set_time(twin, tn)
            self.set_prev(twin, twin)
        elif tn < tt:
            self.set_time(twin, tn)
            self.set_prev(self.get_prev(node), twin)
        elif tn == tt and self.is_previous_to(node, twin):
            self.set_prev(self.get_prev(node), twin)
        else:
            self.set_time(node, tt)
        self.set_prev(node, twin)
        self.remap_inward(twin, node)
        if twin is self.active:
            self.set_active(node)
        self.concatenate_todo_lists(node, twin)
        arc = twin.arc
        total = 0
        while arc is not None:
            d = arc.dest
            if d is not node:
                self.g.create_analogous_arc(node, d, arc)
            total += arc.mult
            self.g.destroy_arc(arc)
            arc = twin.arc
        arc = self.g.create_arc(twin, node)
        arc.mult = total
        arc.twin.mult = total
        if self.starting is node:
            self.starting = twin

    # --- empty paths
    def times_onto_forward_middle(self, source, path):
        nt = self.get_time(source)
        prev_node = self.get_prev(source)
        m = path
        while m.node is not source:
            target = m.node
            tt = self.get_time(target)
            if tt == -1 or tt > nt or (tt == nt and not self.is_previous_to(target, prev_node)):
                self.set_time(target, nt)
                self.set_prev(prev_node, target)
            prev_node = target
            m = get_next_in_seq(m)
        self.set_prev(prev_node, source)

    def times_onto_twin_middle(self, source, path):
        prev_node = source.twin
        limit = get_prev_in_seq(path).twin
        nt = self.get_time(limit.node)
        m = path
        while m.node is not source:
            m = get_next_in_seq(m)
        m = m.twin
        while m is not limit:
            m = get_next_in_seq(m)
            target = m.node
            tt = self.get_time(target)
            if tt == -1 or tt > nt or (tt == nt and not self.is_previous_to(target, prev_node)):
                self.set_time(target, nt)
                self.set_prev(prev_node, target)
            prev_node = target

    def empty_arcs_simple(self, empty, target_path):
        start = get_prev_in_seq(empty).node
        finish = empty.node
        prev_node = start
        orig = self.g.get_arc_between(start, finish)
        if orig is None:
            return
        pm = target_path
        while pm.node is not finish:
            cur = pm.node
            self.g.create_analogous_arc(prev_node, cur, orig)
            prev_node = cur
            pm = get_next_in_seq(pm)
        self.g.create_analogous_arc(prev_node, finish, orig)
        self.g.destroy_arc(orig)

    def empty_markers_simple(self, empty, target_path):
        start = get_prev_in_seq(empty).node
        finish = empty.node
        old = finish.marker
        inter = RS.common(self.g, start, finish) if self.g.reads is not None else None
        twin_inter = RS.common(self.g, start.twin, finish.twin) if self.g.reads is not None else None
        set_marker(finish, None)
        while old is not None:
            marker = old
            old = marker.next_in_node
            new_m = get_prev_in_seq(marker)
            if new_m is None or new_m.node is not start:
                transpose_marker(marker, finish)
                continue
            mstart = marker.start
            pm = target_path
            while pm.node is not finish:
                prev_m = new_m
                new_m = add_uncertain_marker(marker.seq_id, pm.node)
                set_status(new_m, marker.status)
                new_m.start = mstart
                set_finish(new_m, mstart)
                set_next_in_seq(prev_m, new_m)
                set_prev_in_seq(prev_m, new_m)
                set_start_offset(new_m, 0)
                new_m.finish_offset = 0
                pm = get_next_in_seq(pm)
            set_next_in_seq(new_m, marker)
            set_prev_in_seq(new_m, marker)
            transpose_marker(marker, finish)
        if self.g.reads is not None:
            pm = target_path
            while pm.node is not finish:
                RS.spread(self.g, inter, len(inter) if inter else 0, pm.node)
                RS.spread(self.g, twin_inter, len(twin_inter) if twin_inter else 0, pm.node.twin)
                pm = get_next_in_seq(pm)

    @staticmethod
    def marker_follows_path(marker, start, finish):
        path = start
        cur = marker
        while True:
            if cur is None or path is finish or path is None:
                return True
            if cur.node is not path.node:
                return False
            cur = get_next_in_seq(cur)
            path = get_next_in_seq(path)

    @staticmethod
    def get_anchors(marker, node_a, node_b):
        twin_a, twin_b = node_a.twin, node_b.twin
        result = []
        cur = marker
        while cur is not None:
            nxt = get_next_in_seq(cur)
            if cur.node is node_a and nxt is not None and nxt.node is node_b:
                result.insert(0, nxt)
            if cur.node is twin_b and nxt is not None and nxt.node is twin_a:
                result.insert(0, cur.twin)
            cur = nxt
        return result

    def empty_markers_devious(self, empty, target_path):
        start = get_prev_in_seq(empty).node
        finish = empty.node
        anchors = self.get_anchors(target_path, start, finish)
        untouchable = False
        marker = finish.marker
        while marker is not None:
            new_m = get_prev_in_seq(marker)
            if new_m is None or new_m.node is not start:
                marker = marker.next_in_node
                continue
            for anc in anchors:
                if self.marker_follows_path(marker, anc, target_path):
                    untouchable = True
                    break
            if untouchable:
                marker = marker.next_in_node
                continue
            mstart = marker.start
            pm = target_path
            while pm.node is not finish:
                prev_m = new_m
                new_m = add_uncertain_marker(marker.seq_id, pm.node)
                set_status(new_m, marker.status)
                new_m.start = mstart
                set_finish(new_m, mstart)
                set_next_in_seq(prev_m, new_m)
                set_prev_in_seq(prev_m, new_m)
                set_start_offset(new_m, 0)
                new_m.finish_offset = 0
                pm = get_next_in_seq(pm)
            set_next_in_seq(new_m, marker)
            set_prev_in_seq(new_m, marker)
            marker = marker.next_in_node

    @staticmethod
    def marker_leads_to_arc(marker, node_a, node_b):
        twin_a, twin_b = node_a.twin, node_b.twin
        cur = marker
        while cur is not None:
            nxt = get_next_in_seq(cur)
            if cur.node is node_a and nxt is not None and nxt.node is node_b:
                return True
            if cur.node is twin_b and nxt is not None and nxt.node is twin_a:
                return True
            cur = nxt
        return False

    def remap_empty_path(self, empty, target_path):
        start = get_prev_in_seq(empty).node
        finish = empty.node
        if not self.marker_leads_to_arc(target_path, start, finish):
            self.stat('empty_path_simple')
            self.empty_arcs_simple(empty, target_path)
            self.empty_markers_simple(empty, target_path)
        else:
            self.stat('empty_path_devious')
            self.empty_markers_devious(empty, target_path)
        if self.get_prev(finish) is start:
            self.times_onto_forward_middle(finish, target_path)
        if self.get_prev(start.twin) is finish.twin:
            self.times_onto_twin_middle(finish, target_path)

    # --- concatenation inside the tour bus
    def transfer_node_data(self, source, target):
        ts, tt = source.twin, target.twin
        if self.get_prev(source) is source:
            self.set_time(target, self.get_time(source))
            self.set_prev(target, target)
        if self.get_time(ts) == -1:
            pass
        elif self.get_prev(ts) is ts:
            self.set_time(tt, self.get_time(ts))
            self.set_prev(tt, tt)
        elif (self.get_time(tt) == -1 or self.get_time(ts) < self.get_time(tt)
              or (self.get_time(ts) == self.get_time(tt) and not self.is_previous_to(tt, ts))):
            self.set_time(tt, self.get_time(ts))
            self.set_prev(self.get_prev(ts), tt)
        if self.get_prev(tt) is source:
            self.set_prev(target, tt)
        arc = source.arc
        while arc is not None:
            d = arc.dest
            if self.get_prev(d) is source:
                self.set_prev(target, d)
            arc = arc.next
        self.remap_fibheap_refs(source, target)
        self.remap_fibheap_refs(ts, tt)
        if self.starting is source:
            self.starting = target
        elif self.starting is ts:
            self.starting = tt
        if self.slow_path is not None and self.slow_path.node is ts:
            self.slow_path = get_next_in_seq(self.slow_path)
        if self.fast_path is not None and self.fast_path.node is ts:
            self.fast_path = get_next_in_seq(self.fast_path)
        if source is self.active:
            self.set_active(target)
        self.concatenate_todo_lists(target, source)
        if ts is self.active:
            self.set_active(tt)

    def concatenate_nodes_and_vaccinate(self, node_a, node_b):
        twin_a, twin_b = node_a.twin, node_b.twin
        while node_a.arc is not None:
            self.g.destroy_arc(node_a.arc)
        arc = node_b.arc
        while arc is not None:
            if arc.dest is not twin_b:
                self.g.create_analogous_arc(node_a, arc.dest, arc)
            else:
                self.g.create_analogous_arc(node_a, twin_a, arc)
            arc = arc.next
        m = node_a.marker
        while m is not None:
            if is_terminal(m):
                m.finish_offset += len(node_b.desc)
            m = m.next_in_node
        m = node_b.marker
        while m is not None:
            tmp = m.next_in_node
            if is_initial(m):
                extract_marker(m)
                transpose_marker(m, node_a)
                m.twin.finish_offset += len(node_a.desc)
            else:
                disconnect_next_marker(get_prev_in_seq(m))
            m = tmp
        if self.g.reads is not None:
            RS.concatenate_read_starts(self.g, node_a, node_b)
        self.g.append_descriptors(node_a, node_b)
        self.g.increment_virtual_coverage(node_a, node_b.cov)
        self.g.destroy_node(node_b)

    def simplify_node(self, node):
        self.stat('simplify_called')
        twin = node.twin
        if node.arc_count != 1:
            return
        dest = node.arc.dest
        twin_dest = dest.twin
        while node.arc_count == 1 and twin_dest.arc_count == 1 and dest is not twin and dest is not node:
            self.transfer_node_data(dest, node)
            self.concatenate_nodes_and_vaccinate(node, dest)
            if node.arc_count != 1:
                return
            dest = node.arc.dest
            twin_dest = dest.twin

    def concatenate_path_nodes(self, path_start):
        m = path_start
        while m is not None:
            if m.node is not None:
                self.simplify_node(m.node)
            m = get_next_in_seq(m)

    # --- clipTipsHard
    @staticmethod
    def tip_length(node):
        cur = node.twin
        length = 0
        if cur.arc_count > 1:
            return len(node.desc)
        while cur is not None and cur.twin.arc_count < 2 and cur.arc_count < 2:
            length += len(cur.desc)
            cur = cur.arc.dest if cur.arc is not None else None
        return length

    def clip_tips_hard(self):
        modified = True
        while modified:
            modified = False
            for index in range(1, self.nodes + 1):
                cur = self.g.node_in_graph(index)
                if cur is None:
                    continue
                twin = cur.twin
                if cur.arc is None and self.tip_length(cur) < 2 * self.k:
                    self.g.destroy_node(cur)
                    modified = True
                elif twin.arc is None and self.tip_length(twin) < 2 * self.k:
                    self.g.destroy_node(twin)
                    modified = True
        self.g.concatenate_graph()


# ------------------------------------------------------------------------------------------------ locallyCorrectedGraph.c
class Local:
    """correctGraphLocally: the local Tour Bus of shortReadPairs.c (expandLongNode); the marked area is given (status 1 on the marked nodes)."""

    def __init__(self, graph, max_read=100, max_div=0.2, max_gaps=3):
        self.g = graph
        self.nodes = graph.n
        self.k = graph.k
        self.MAXREAD = max_read
        self.MAXNODE = 2 * max_read
        self.DIV = max_div
        self.GAPS = max_gaps
        sz = 2 * self.nodes + 1
        self.times = [-1.0] * sz
        self.previous = [None] * sz
        self.dheap_nodes = [None] * sz
        self.dheap = t8.DFibHeap()
        self.fast_path = None
        self.slow_path = None
        self.marked = []
        self.tips = 0
        self.bubbles = 0

    def ix(self, node):
        return node.id + self.nodes

    def get_time(self, node):
        return self.times[self.ix(node)]

    def get_prev(self, node):
        return self.previous[self.ix(node)]

    @staticmethod
    def handicap(node):
        node.status = 10 if node.status > 0 else -10

    def correct_graph_locally(self, start, marked):
        self.marked = marked
        self.clip_tips_very_hard_locally()
        for nd in self.marked:
            i = self.ix(nd)
            self.times[i] = -1
            self.dheap_nodes[i] = None
            self.previous[i] = None
        self.tour_bus_local(start)

    @staticmethod
    def is_local_dead_end(node):
        a = node.arc
        while a is not None:
            if a.dest.status == 1:
                return False
            a = a.next
        return True

    @staticmethod
    def is_local_twin_dead_end(node):
        a = node.twin.arc
        while a is not None:
            if a.dest.twin.status == 1:
                return False
            a = a.next
        return True

    def clip_tips_very_hard_locally(self):
        modified = True
        while modified:
            modified = False
            for cur in self.marked:
                if cur is None or cur.status != 1:
                    continue
                if cur.unique:
                    continue
                if self.is_local_dead_end(cur) or self.is_local_twin_dead_end(cur):
                    self.tips += 1
                    self.handicap(cur)
                    modified = True

    def tour_bus_local(self, start):
        cur = start
        nid = self.ix(start)
        self.times[nid] = 0
        self.previous[nid] = cur
        while cur is not None:
            self.dheap_nodes[self.ix(cur)] = None
            self.tour_bus_node_local(cur)
            cur = self.remove_next()

    def remove_next(self):
        while True:
            nd = self.dheap.extractmin()
            if nd is None:
                return None
            if self.g.node_in_graph(nd.id) is nd:
                return nd

    def tour_bus_node_local(self, node):
        nt = self.get_time(node)
        a = node.arc
        while a is not None:
            if a.dest.status != 1:
                a = a.next
                continue
            self.tour_bus_arc_local(node, a, nt)
            if node.status != 1:
                break
            a = a.next

    def tour_bus_arc_local(self, origin, arc, origin_time):
        dest = arc.dest
        ni = self.ix(dest)
        old_prev = self.previous[ni]
        if old_prev is origin:
            return
        arc_time = (float(len(origin.desc)) / float(arc.mult) if arc.mult != 0
                    else (float('nan') if len(origin.desc) == 0 else float('inf')))
        total = origin_time + arc_time
        dt = self.times[ni]
        if dt == -1:
            self.times[ni] = total
            self.dheap_nodes[ni] = self.dheap.insertkey(total, dest)
            self.previous[ni] = origin
            return
        elif dt > total:
            if self.dheap_nodes[ni] is None:
                return
            self.times[ni] = total
            self.dheap.replacekey(self.dheap_nodes[ni], total)
            self.previous[ni] = origin
            self.compare_paths_local(dest, old_prev)
            return
        else:
            self.compare_paths_local(dest, origin)

    def is_previous_to(self, previous, target):
        cur = target
        prior = None
        tt = self.get_time(target)
        while True:
            if cur is previous:
                return True
            if cur is prior or cur is None:
                return False
            if self.get_time(cur) != tt:
                return False
            prior = cur
            cur = self.get_prev(cur)

    def destroy_paths(self):
        while self.slow_path is not None:
            m = self.slow_path
            self.slow_path = get_next_in_seq(m)
            destroy_marker(m)
        while self.fast_path is not None:
            m = self.fast_path
            self.fast_path = get_next_in_seq(m)
            destroy_marker(m)

    def compare_paths_local(self, destination, origin):
        sl = fl = 0
        fast, slow = destination, origin
        while fast is not slow:
            if fast is None or slow is None:
                return
            if self.get_time(fast) > self.get_time(slow):
                fl += 1
                fast = self.get_prev(fast)
            elif self.get_time(fast) < self.get_time(slow):
                sl += 1
                slow = self.get_prev(slow)
            elif self.is_previous_to(slow, fast):
                while fast is not slow:
                    if fast is None:
                        return
                    fl += 1
                    fast = self.get_prev(fast)
            elif self.is_previous_to(fast, slow):
                while slow is not fast:
                    if slow is None:
                        return
                    sl += 1
                    slow = self.get_prev(slow)
            else:
                fl += 1
                fast = self.get_prev(fast)
                sl += 1
                slow = self.get_prev(slow)
            if sl > self.MAXNODE or fl > self.MAXNODE:
                return
        if fl == 0:
            return
        self.fast_path = add_uncertain_marker(1, destination)
        set_status(self.fast_path, True)
        for _ in range(fl):
            pv = self.get_prev(self.fast_path.node)
            if pv is None:
                self.destroy_paths()
                return
            m = add_uncertain_marker(1, pv)
            set_status(m, True)
            connect_markers(m, self.fast_path)
            self.fast_path = m
        self.slow_path = add_uncertain_marker(2, destination)
        set_status(self.slow_path, True)
        m = add_uncertain_marker(2, origin)
        set_status(m, True)
        connect_markers(m, self.slow_path)
        self.slow_path = m
        for _ in range(sl):
            pv = self.get_prev(self.slow_path.node)
            if pv is None:
                self.destroy_paths()
                return
            m = add_uncertain_marker(2, pv)
            set_status(m, True)
            connect_markers(m, self.slow_path)
            self.slow_path = m
        fs = self.extract(self.fast_path)
        ss = self.extract(self.slow_path)
        if fs is None or ss is None:
            self.destroy_paths()
            return
        if self.compare(fs, ss):
            self.bubbles += 1
            cur = get_next_in_seq(self.slow_path)
            while cur is not None and not is_terminal(cur):
                self.handicap(cur.node)
                cur = get_next_in_seq(cur)
            self.destroy_paths()
            return
        self.destroy_paths()

    def extract(self, path):
        total = 0
        parts = []
        m = get_next_in_seq(path)
        while m is not None and not is_terminal(m):
            total += len(m.node.desc)
            parts.append(m.node.desc)
            m = get_next_in_seq(m)
        if total > self.MAXREAD:
            return None
        return ''.join(parts)

    def compare(self, a, b):
        l1, l2 = len(a), len(b)
        if l1 == 0 or l2 == 0:
            return False
        ml = max(l1, l2)
        if (l1 < self.k or l2 < self.k) and (ml - l1 > self.GAPS or ml - l2 > self.GAPS):
            return False
        F = [[0] * (l2 + 1) for _ in range(l1 + 1)]
        for i in range(1, l1 + 1):
            for j in range(1, l2 + 1):
                F[i][j] = max(F[i - 1][j - 1] + (1 if a[i - 1] == b[j - 1] else 0), F[i - 1][j], F[i][j - 1])
        s = F[l1][l2]
        if s < ml - self.GAPS:
            return False
        if (1 - s / ml) > self.DIV:
            return False
        return True


# ------------------------------------------------------------------------------------------------ driver
def build_explicit(reads, k, clip):
    F = w5.occurrences(reads, k, k)
    F1 = w5.occurrences(reads, k, k + 1)
    ks = w4.kmer_set(reads, k, True)
    build = lambda s: w5.Graph(s, k, True, F, F1)
    g = build(ks)
    if clip:
        g.clip_tips_pg()
    g = build(g.kmers())
    ids = sorted(g.alive)
    eg = Graph(len(ids), k)
    eg.input_kmers = g.kmers()
    mapping = {}
    for new, i in enumerate(ids, 1):
        nd = Node(new, g.seq[i][k - 1:], g.cov[i])
        tw = Node(-new, g.seq[-i][k - 1:], g.cov[i])
        nd.twin = tw; tw.twin = nd
        eg.nodes[new] = nd
        mapping[i] = nd
        mapping[-i] = tw
    for x in sorted(mapping, key=lambda q: (abs(q), q < 0)):
        for y in g.arcs(x):
            eg.create_arc_mult(mapping[x], mapping[y], g.mult(x, y))
    return eg


def has_self_arc(eg):
    for i in range(1, eg.n + 1):
        nd = eg.nodes[i]
        if nd is None:
            continue
        for x in (nd, nd.twin):
            a = x.arc
            while a is not None:
                if a.dest is x:
                    return True
                a = a.next
    return False


class IsolatedCycle(Exception):
    pass


def expected(case):
    eg = build_explicit(case['reads'], case['k'], case['clip'])
    if has_self_arc(eg):
        raise IsolatedCycle()          # an isolated cycle: the unitig builders rotate it differently (not part of the Tour Bus)
    nodes0 = len(eg.snapshot())
    tb = Corrected(eg, case.get('maxLen', 100), case.get('div', 0.2), case.get('gaps', 3))
    tb.run_tour_bus()
    s1 = eg.snapshot()
    eg.concatenate_graph()
    s2 = eg.snapshot()
    kmers = sorted(eg.kmers())
    tb.clip_tips_hard()
    s3 = eg.snapshot()
    return {'merges': tb.merges, 'tourBus': s1, 'concatenated': s2, 'clipped': s3, 'kmers': kmers, 'size0': nodes0, 'stats': tb.stats, 'trace': [t for t in tb.trace if t.startswith('merge')]}


def rnd(rng, n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


def multi_case(rng):
    """Several variants of mixed type (SNP, 1-9 base indel) on one genome, read at different depths: nested and neighbouring bubbles,
    branches of different length (back-of-node splits), bypasses (empty paths)."""
    k = rng.choice([5, 7, 9])
    n = rng.randint(60, 140)
    genome = rnd(rng, n)
    srcs = [(genome, rng.randint(3, 7))]
    for _ in range(rng.randint(1, 3)):
        var = list(genome)
        for _ in range(rng.randint(1, 3)):
            p = rng.randint(k + 1, max(k + 2, len(var) - k - 4))
            t = rng.random()
            if t < 0.3:
                var[p] = rng.choice([c for c in 'ACGT' if c != var[p]])
            elif t < 0.65:
                d = rng.randint(1, 9)
                del var[p:p + d]
            else:
                var[p:p] = list(rnd(rng, rng.randint(1, 9)))
        srcs.append((''.join(var), rng.randint(1, 5)))
    rl = rng.randint(k + 5, k + 18)
    return genome, k, t8._reads(rng, srcs, rl)


def repeat_case(rng):
    """A genome with a repeated segment (loops, converging paths) and a variant inside one copy."""
    k = rng.choice([5, 7])
    unit = rnd(rng, rng.randint(k + 2, k + 9))
    genome = rnd(rng, rng.randint(10, 20)) + unit + rnd(rng, rng.randint(5, 15)) + unit + rnd(rng, rng.randint(10, 20))
    var = list(genome)
    p = rng.randint(k + 1, len(var) - k - 2)
    var[p] = rng.choice([c for c in 'ACGT' if c != var[p]])
    rl = rng.randint(k + 4, k + 12)
    return genome, k, t8._reads(rng, [(genome, rng.randint(3, 6)), (''.join(var), rng.randint(1, 4))], rl)


def palin_indel_case(rng):
    """An inverted repeat (palindromic path) with an indel inside one arm: twin-node paths of different length."""
    k = rng.choice([5, 7, 9])
    arm = rnd(rng, rng.randint(k + 3, k + 12))
    mid = rnd(rng, rng.randint(0, 3))
    left, right = rnd(rng, rng.randint(8, 22)), rnd(rng, rng.randint(8, 22))
    genome = left + arm + mid + revc(arm) + right
    var = list(genome)
    p = rng.randint(len(left) + 1, len(left) + len(arm) + len(mid) - 1)
    if rng.random() < 0.5:
        del var[p:p + rng.randint(1, 4)]
    else:
        var[p:p] = list(rnd(rng, rng.randint(1, 4)))
    rl = rng.randint(k + 4, k + 12)
    return genome, k, t8._reads(rng, [(genome, rng.randint(3, 6)), (''.join(var), rng.randint(1, 5))], rl)


def local_case(rng):
    """A read set (bubble-rich, as the Tour Bus corpus), a start node, a random marked area (status 1, both strands, random order) and random unique nodes."""
    c = gen_case(rng)
    eg = build_explicit(c['reads'], c['k'], c['clip'])
    ids = [x for i in range(1, eg.n + 1) if eg.nodes[i] is not None for x in (i, -i)]
    if not ids:
        raise IsolatedCycle()
    mark_p = rng.choice([0.6, 1.0, 1.0])
    marked = [i for i in ids if rng.random() < mark_p]
    if not marked:
        marked = [ids[0]]
    rng.shuffle(marked)
    start = rng.choice(marked)
    unique_p = rng.choice([0.2, 0.7, 0.9])
    unique = [i for i in range(1, eg.n + 1) if eg.nodes[i] is not None and rng.random() < unique_p]
    c.update({'start': start, 'marked': marked, 'unique': unique})
    return c


def local_expected(case):
    eg = build_explicit(case['reads'], case['k'], case['clip'])
    if has_self_arc(eg):
        raise IsolatedCycle()
    for i in case['unique']:
        eg.nodes[i].unique = True
        eg.nodes[i].twin.unique = True
    for i in case['marked']:
        eg.node_in_graph(i).status = 1
    loc = Local(eg, case.get('maxLen', 100), case.get('div', 0.2), case.get('gaps', 3))
    loc.correct_graph_locally(eg.node_in_graph(case['start']), [eg.node_in_graph(i) for i in case['marked']])
    statuses = []
    for i in range(1, eg.n + 1):
        nd = eg.nodes[i]
        if nd is not None:
            statuses.append([i, nd.status])
            statuses.append([-i, nd.twin.status])
    return {'statuses': statuses, 'snapshot': eg.snapshot(), 'tips': loc.tips, 'bubbles': loc.bubbles}


def gen_case(rng):
    mode = rng.random()
    if mode < 0.25:
        genome, k, reads = multi_case(rng)
    elif mode < 0.35:
        genome, k, reads = repeat_case(rng)
    elif mode < 0.50:
        genome, k, reads = palin_indel_case(rng)
    elif mode < 0.65:
        genome, k, reads = t8.indel_case(rng)
    elif mode < 0.75:
        genome, k, reads = t8.palin_case(rng)
    elif mode < 0.80:
        genome, k, reads = t8.tie_case(rng)
    else:
        c = w14.random_case(rng)
        genome, k, reads = c['genome'], c['k'], c['reads']
    return {'reads': reads, 'k': k, 'clip': rng.random() < 0.7, 'genome': genome,
            'maxLen': rng.choice([100, 100, 100, 30]), 'div': rng.choice([0.2, 0.2, 0.05, 0.5]),
            'gaps': rng.choice([3, 3, 0, 5])}


def corpus(out, total, seed, pool_size=4000):
    """Stratified corpus: every case that reaches a rare operation (devious / simple empty path, fold), then the cases with both split directions,
    then merges, then no-merge cases, from a pool of random cases."""
    rng = random.Random(seed)
    pool = []
    dangling = 0
    while len(pool) < pool_size:
        c = gen_case(rng)
        try:
            c['exp'] = expected(c)
        except (RuntimeError, IsolatedCycle):
            continue
        except AttributeError:
            dangling += 1        # replacekey / delete on a heap handle that is no longer in the heap: undefined behaviour in C (dangling DFibHeapNode)
            continue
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
    take(lambda c: 'empty_path_devious' in st(c), 50)
    take(lambda c: 'empty_path_simple' in st(c), 30)
    take(lambda c: 'fold' in st(c), 60)
    take(lambda c: 'back_slow_to_fast' in st(c) and 'back_fast_to_slow' in st(c), 70)
    take(lambda c: 'back_slow_to_fast' in st(c), 25)
    take(lambda c: 'back_fast_to_slow' in st(c), 25)
    take(lambda c: 'identity_swap' in st(c), 25)
    take(lambda c: c['exp']['merges'] > 0, 30)
    take(lambda c: c['exp']['merges'] == 0, total)
    totals = {}
    with open(out, 'w') as fh:
        for c in chosen:
            for key in st(c):
                totals[key] = totals.get(key, 0) + 1
            fh.write(json.dumps(c) + '\n')
    print(len(chosen), 'cases (pool', pool_size, '+', dangling, 'excluded for a dangling heap handle);', sum(c['exp']['merges'] > 0 for c in chosen), 'with a merged bubble; cases using each operation:', totals, file=sys.stderr)


def local_corpus(out, total, seed):
    rng = random.Random(seed)
    written = handicapped = skipped = tips = bub = 0
    with open(out, 'w') as fh:
        while written < total:
            try:
                c = local_case(rng)
                c['exp'] = local_expected(c)
            except (RuntimeError, IsolatedCycle, AttributeError):
                skipped += 1
                continue
            if not any(abs(st) == 10 for _, st in c['exp']['statuses']) and rng.random() < 0.6:
                continue                                  # keep a minority of cases without any handicapped node
            if c['exp']['bubbles'] == 0 and rng.random() < 0.7:
                continue                                  # and favour the cases that handicap a bubble branch
            handicapped += any(abs(st) == 10 for _, st in c['exp']['statuses'])
            tips += c['exp']['tips'] > 0
            bub += c['exp']['bubbles'] > 0
            written += 1
            fh.write(json.dumps(c) + '\n')
    print(total, 'local cases;', handicapped, 'handicap at least one node;', tips, 'cases clip a local tip;', bub, 'cases handicap a bubble branch;', skipped, 'skipped (isolated cycle / dangling heap handle)', file=sys.stderr)


if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'local':
    local_corpus(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
elif __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'corpus':
    corpus(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) > 5 else 4000)
elif __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'gen':
    out = sys.argv[2]
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 200
    rng = random.Random(int(sys.argv[4]) if len(sys.argv) > 4 else 20261206)
    merged = 0
    totals = {}
    with open(out, 'w') as fh:
        written = 0
        while written < n:
            c = gen_case(rng)
            try:
                c['exp'] = expected(c)
            except (RuntimeError, IsolatedCycle):
                continue
            written += 1
            merged += c['exp']['merges'] > 0
            for key, val in c['exp']['stats'].items():
                totals[key] = totals.get(key, 0) + 1
            fh.write(json.dumps(c) + '\n')
    print(n, 'cases;', merged, 'with at least one merged bubble; cases using each operation:', totals, file=sys.stderr)
