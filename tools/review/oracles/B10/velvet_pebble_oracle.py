#!/usr/bin/env python3
"""Independent transcription (R9-WP1, F760-F769) of Velvet 1.2.10 Pebble on the explicit node graph, from the C text (curl with a neutral User-Agent; nothing
compiled or run): shortReadPairs.c (markInterestingNodes, integrateDerivativeDistances, readjust/reset/setEmpty MiniConnection, unmarkNode,
absorbExtension, absorbExtensionInScaffold, recenterNode, recenterLocalScaffold, adjustShortReads(ByLength), pathIsClear, pushNeighbours, findOppositeNode,
expandLongNode(s), exploitShortReadPairs), scaffold.c (read-to-node mapping, estimateMissingInsertLengths, the connection splay trees: splayConnection,
findOrCreateConnection, findConnection, createConnection, createTwinConnectionInTree, readjustConnectionInTree, splayToList, setAllConnectionsClean,
createNewConnection/createTwinConnection, readjustConnection, destroyConnection, projectFromSingleRead/ReadPair/ShortRead/Node, computeNodeToNodeMappings,
countShortReads, testConnection, expectedNumberOfConnections, removeUnreliableConnections, cleanScaffoldMemory), graph.c (appendGap, addBufferToDescriptor,
appendNodeGaps, sortGapMarkers, renumberNodes, destroyNode), concatenatedGraph.c (concatenateGraph = ... renumberNodes, sortGapMarkers; gaps and uniqueness
in concatenateStringOfNodes), graphStats.c (removeLowCoverageNodesAndDenounceDubiousReads, exportLongNodeSequence, estimated_cov), readSet.c
(createReadPairingArray, pairedCategories, detachDubiousReads), readCoherentGraph.c (isUniqueSolexa, renumberNodes), run2.c (order of the stages).
Reuses the graph, Tour Bus, local correction and read-start transcriptions of tourbus_explicit_oracle.py / velvet_numbering_oracle.py / velvet_readstarts.py.
C float fields are rounded to binary32 at every store, products of an integer and a float are binary32 products (C promotes the integer to float).
Usage: pebble_ext_oracle.py faithful N SEED  (rows: the case + `old` contigs of the earlier model + `exp` contigs of this model)."""
import math
import os
import struct
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tourbus_explicit_oracle as E  # noqa: E402
import velvet_numbering_oracle as N  # noqa: E402
import velvet_readstarts as RS  # noqa: E402
import wp4_oracle as w4  # noqa: E402

revc = w4.revc
BACK = 100


def f32(x):
    return struct.unpack('f', struct.pack('f', x))[0]


def erf(x):
    return math.erf(x)


# ------------------------------------------------------------------------------------------------ graph additions: gaps, renumber, concatenate
def activate_gaps(g):
    g.gaps = {}


def get_gap(g, node):
    return g.gaps.get(abs(node.id), []) if getattr(g, 'gaps', None) is not None else []


def append_gap(g, node, length):
    nid = node.id
    if nid > 0:
        g.gaps[nid] = [[len(node.desc), length]] + g.gaps.get(nid, [])
    else:
        for m in g.gaps.get(-nid, []):
            m[0] += length
        g.gaps[-nid] = [[0, length]] + g.gaps.get(-nid, [])
    node.desc = node.desc + 'A' * length
    node.twin.desc = 'A' * length + node.twin.desc


def append_node_gaps(g, dest, src):
    if getattr(g, 'gaps', None) is None:
        return
    d, s = dest.id, src.id
    if d > 0 and s > 0:
        for m in g.gaps.get(s, []):
            m[0] += len(dest.desc)
    elif d > 0 and s < 0:
        s = -s
        for m in g.gaps.get(s, []):
            m[0] = len(src.desc) + len(dest.desc) - m[0] - m[1]
    elif d < 0 and s > 0:
        d = -d
        for m in g.gaps.get(d, []):
            m[0] += len(src.desc)
        for m in g.gaps.get(s, []):
            m[0] = len(src.desc) - m[0] - m[1]
    else:
        d, s = -d, -s
        for m in g.gaps.get(d, []):
            m[0] += len(src.desc)
    g.gaps[d] = g.gaps.get(d, []) + g.gaps.get(s, [])
    g.gaps[s] = []


def sort_gaps(g):
    if getattr(g, 'gaps', None) is None:
        return
    for k2 in list(g.gaps):
        g.gaps[k2] = sorted(g.gaps[k2], key=lambda m: m[0])


def renumber(g):
    counter = 0
    nodes = g.n
    for idx in range(1, nodes + 1):
        cur = g.nodes[idx]
        if cur is None:
            counter += 1
        elif counter:
            new = idx - counter
            cur.id = new
            cur.twin.id = -new
            g.nodes[new] = cur
            if g.reads is not None:
                for sg in (1, -1):
                    if sg * idx in g.reads:
                        g.reads[sg * new] = g.reads.pop(sg * idx)
                    else:
                        g.reads.pop(sg * new, None)
            if getattr(g, 'gaps', None) is not None:
                g.gaps[new] = g.gaps.get(idx, [])
                g.gaps[idx] = []
    if counter:
        g.n -= counter
        g.nodes = g.nodes[:g.n + 1]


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
        append_node_gaps(self, node_a, cur)
        node_a.unique = node_a.twin.unique = (node_a.unique or cur.unique)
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


def concatenate_graph_r(self, renum=True):
    """concatenateGraph: ... renumberNodes, sortGapMarkers (Velvet always renumbers; the earlier oracles' graph states are the renum=False ones)."""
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
    if renum:
        renumber(self)
        sort_gaps(self)


_orig_concat = E.Graph.concatenate_graph
E.Graph.concatenate_string_of_nodes = concatenate_string_of_nodes   # patched for this process: gaps and uniqueness (inactive on graphs without them)
_RENUMBER = {'on': False}


def _patched_concat(self):
    concatenate_graph_r(self, _RENUMBER['on'])


E.Graph.concatenate_graph = _patched_concat


def remove_low_coverage(g, cutoff, dubious):
    for _ in range(2):
        i = 1
        while i <= g.n:
            nd = g.nodes[i]
            i += 1
            if nd is None or len(nd.desc) == 0:
                continue
            if nd.cov // len(nd.desc) < cutoff:
                if g.reads is not None:
                    for x in (nd, nd.twin):
                        for m in (RS.get(g, x) or []):
                            dubious[m[0] - 1] = True
                g.destroy_node(nd)
        g.concatenate_graph()


def is_unique_solexa(node, cov):
    n = len(node.desc)
    if n > 50:
        d = node.cov / n
        p = 0.693147 / 2 + n / (2 * cov) * (cov * cov - d * d / 2)
        return p > 5
    return False


# ------------------------------------------------------------------------------------------------ the connection list (scaffold.c)
class Conn:
    __slots__ = ('dest', 'left', 'right', 'twin', 'dist', 'var', 'direct', 'paired', 'clean')

    def __init__(self):
        self.dest = None; self.left = None; self.right = None; self.twin = None
        self.dist = 0.0; self.var = 0.0; self.direct = 0; self.paired = 0; self.clean = False


class Mini:
    __slots__ = ('front', 'back', 'nodelist', 'dist', 'var')

    def __init__(self):
        self.front = None; self.back = None; self.nodelist = None; self.dist = 0; self.var = 0.0


def project_single(node, nl, target, tl, position, offset, length, opos, ooff):
    """scaffold.c projectFromSingleRead after the early return: the createConnection calls in order as (from, to, distance, variance)."""
    out = []
    distance = 0
    variance = 1.0
    nl2, tl2 = nl // 2, tl // 2
    half = nl2 + tl2
    if position < 0:
        variance += nl * nl // 16
    else:
        distance += position - nl2
    if opos < 0:
        variance += tl * tl // 16
    else:
        distance += -opos + tl2
    if ooff < 0 or offset < 0:
        variance += length * length // 16
    else:
        distance += ooff - offset

    def add(a, b, d):
        out.append((a, b, d, variance))
    if offset > 0 and ooff > 0:
        if offset < ooff:
            if distance - nl2 - tl2 < -10:
                pass
            elif distance < half:
                add(node, target, half)
            else:
                add(node, target, distance)
        elif offset > ooff:
            if -distance - nl2 - tl2 < -10:
                pass
            elif -distance < half:
                add(-node, -target, half)
            else:
                add(-node, -target, -distance)
    elif offset > 0 and position > 0:
        if distance - offset > -nl2 and distance - offset + length > nl2:
            add(node, target, half)
        elif distance - offset < -nl2 and distance - offset + length < nl2:
            add(-node, -target, half)
        else:
            add(node, target, half)
            add(-node, -target, half)
    elif ooff > 0 and opos > 0:
        if -distance - ooff > -tl2 and -distance - ooff + length > tl2:
            add(-node, -target, half)
        if -distance - ooff < -tl2 and -distance - ooff + length < tl2:
            add(node, target, half)
        else:
            add(node, target, half)
            add(-node, -target, half)
    else:
        add(node, target, half)
        add(-node, -target, half)
    return out


def norm(x):
    return 0.4 * math.exp(-x * x / 2)


def norm_int(x, y):
    return (erf(0.7 * y) - erf(0.7 * x)) / 2


class Pebble:
    def __init__(self, g, setup):
        self.g = g
        self.s = setup
        self.n = g.n
        self.k = g.k
        self.round = 0
        self.scaffold = None
        self.local = None
        self.marked = []          # newest first (Python list, index 0 = markedNodes head)
        self.estimated = [False, False]
        self.correct = None

    # ---- helpers
    def L(self, node):
        return len(node.desc)

    def ins_var(self, lib):
        return float(self.s['dev'][lib] * self.s['dev'][lib])

    def cdist(self, c):
        return int(c.dist)           # (Coordinate) of a float: truncation

    # ---- scaffold.c
    def read_nodes(self):
        rn = {}
        for nid in range(-self.n, self.n + 1):
            node = self.g.node_in_graph(nid)
            if nid == 0 or node is None:
                continue
            for m in (RS.get(self.g, node) or []):
                rn.setdefault(m[0], []).append((nid, m[1], m[2]))
        self.rn = rn

    def occ(self, read):
        return self.rn.get(read, [])

    def estimate_missing(self):
        self.estimated = [False, False]
        obs = {0: [], 1: []}
        s = self.s
        for ri in range(len(s['cats'])):
            mate = s['mates'][ri]
            if mate < ri:
                continue
            lib = s['cats'][ri] // 2
            if s['ins'][lib] > -1:
                continue
            a = self.occ(ri + 1)
            b = self.occ(mate + 1)
            x, y = 0, len(b) - 1
            while x < len(a) and y >= 0:
                if a[x][0] == -b[y][0]:
                    if a[x][1] > 0 and b[y][1] > 0:
                        obs[lib].append(self.L(self.g.node_in_graph(a[x][0])) + self.k - 1 - (a[x][1] - a[x][2]) - (b[y][1] - b[y][2]))
                        break
                    x += 1
                    y -= 1
                elif a[x][0] < -b[y][0]:
                    x += 1
                else:
                    y -= 1
        for lib in (0, 1):
            o = sorted(obs[lib])
            if not o:
                continue
            med = o[len(o) // 2]
            var = 0
            cnt = 0
            for v in o:
                if v > 0 and v < 5 * med:
                    var += (v - med) * (v - med)
                    cnt += 1
            if cnt:
                var = var // cnt
            else:
                var = 0
                for v in o:
                    var += (v - med) * (v - med)
                var = var // len(o)
            if var == 0:
                var = 1
            s['ins'][lib] = med
            s['dev'][lib] = int(math.sqrt(var))
            self.estimated[lib] = True

    # splay trees
    @staticmethod
    def rot_left(k2):
        k1 = k2.left
        k2.left = k1.right
        k1.right = k2
        return k1

    @staticmethod
    def rot_right(k1):
        k2 = k1.right
        k1.right = k2.left
        k2.left = k1
        return k2

    def splay(self, t, nid):
        if t is None:
            return None
        header = Conn()
        lmax = rmin = header
        while nid != t.dest.id:
            if nid < t.dest.id:
                if t.left is None:
                    break
                if nid < t.left.dest.id:
                    t = self.rot_left(t)
                if t.left is None:
                    break
                rmin.left = t
                rmin = t
                t = t.left
            else:
                if t.right is None:
                    break
                if nid > t.right.dest.id:
                    t = self.rot_right(t)
                if t.right is None:
                    break
                lmax.right = t
                lmax = t
                t = t.right
        lmax.right = t.left
        rmin.left = t.right
        t.left = header.right
        t.right = header.left
        return t

    def find_or_create(self, nid, n2):
        ix = nid + self.n
        if self.scaffold[ix] is None:
            c = Conn()
            self.scaffold[ix] = c
            return c
        root = self.splay(self.scaffold[ix], n2)
        self.scaffold[ix] = root
        did = root.dest.id
        if did == n2:
            return root
        c = Conn()
        if n2 < did:
            c.left = root.left
            c.right = root
            root.left = None
        else:
            c.right = root.right
            c.left = root
            root.right = None
        self.scaffold[ix] = c
        return c

    def find_connection(self, nid, n2):
        ix = nid + self.n
        if self.scaffold[ix] is None:
            return None
        self.scaffold[ix] = self.splay(self.scaffold[ix], n2)
        return self.scaffold[ix] if self.scaffold[ix].dest.id == n2 else None

    @staticmethod
    def readjust(c, distance, variance, direct, paired):
        c.direct += direct
        c.paired += paired
        nd = (variance * c.dist + f32(f32(distance) * c.var)) / (variance + c.var)
        nv = (variance * c.var) / (variance + c.var)
        c.dist = f32(nd)
        c.var = f32(nv)
        if c.twin is not None:
            c.twin.direct = c.direct
            c.twin.paired = c.paired
            c.twin.dist = c.dist
            c.twin.var = c.var

    @staticmethod
    def fill(c, dest, direct, paired, distance, variance):
        c.dest = dest
        c.direct = direct
        c.paired = paired
        c.dist = f32(float(distance))
        c.var = f32(variance)

    def create_connection(self, nid, n2, direct, paired, distance, variance):
        dest = self.g.node_in_graph(n2)
        if dest.unique and n2 < nid:
            return
        c = self.find_or_create(nid, n2)
        if c.dest is None:
            self.fill(c, dest, direct, paired, distance, variance)
            if dest.unique:
                t = self.find_or_create(n2, nid)
                if t.dest is None:
                    self.fill(t, self.g.node_in_graph(nid), c.direct, c.paired, int(c.dist), c.var)
                    t.twin = c
                    c.twin = t
                else:
                    self.readjust(t, int(c.dist), c.var, c.direct, c.paired)
            else:
                c.twin = None
        else:
            self.readjust(c, distance, variance, direct, paired)

    def create_new_connection(self, nid, n2, direct, paired, distance, variance):
        dest = self.g.node_in_graph(n2)
        ix = nid + self.n
        c = Conn()
        c.dest = dest
        c.direct = direct
        c.paired = paired
        c.dist = f32(float(distance))
        c.var = f32(variance)
        c.left = None
        c.right = self.scaffold[ix]
        if self.scaffold[ix] is not None:
            self.scaffold[ix].left = c
        self.scaffold[ix] = c
        if dest.unique:
            ix2 = n2 + self.n
            t = Conn()
            t.dist = c.dist; t.var = c.var; t.direct = c.direct; t.paired = c.paired
            t.dest = self.g.node_in_graph(nid)
            t.twin = c
            c.twin = t
            t.left = None
            t.right = self.scaffold[ix2]
            if self.scaffold[ix2] is not None:
                self.scaffold[ix2].left = t
            self.scaffold[ix2] = t
        else:
            c.twin = None
        return c

    def destroy_connection(self, c, nid):
        if c is None:
            return
        prev, nxt = c.left, c.right
        if prev is not None:
            prev.right = nxt
        if nxt is not None:
            nxt.left = prev
        if self.scaffold[nid + self.n] is c:
            self.scaffold[nid + self.n] = nxt
        if c.twin is not None:
            c.twin.twin = None
            self.destroy_connection(c.twin, c.dest.id)

    def splay_to_list(self, ix):
        root = self.scaffold[ix]
        if root is None:
            return
        stack = []
        lst = None
        cur = root
        while cur is not None:
            r, l = cur.right, cur.left
            if r is not None:
                stack.append(r)
            if l is not None:
                stack.append(l)
            if lst is not None:
                lst.left = cur
            cur.right = lst
            lst = cur
            cur = stack.pop() if stack else None
        lst.left = None
        self.scaffold[ix] = lst

    def set_all_clean(self):
        for ix in range(2 * self.n, -1, -1):
            root = self.scaffold[ix]
            if root is None:
                continue
            stack = []
            cur = root
            while cur is not None:
                cur.clean = True
                if cur.right is not None:
                    stack.append(cur.right)
                if cur.left is not None:
                    stack.append(cur.left)
                cur = stack.pop() if stack else None

    def project_single_read(self, node, occ, position, offset, length):
        target = self.g.node_in_graph(-occ[0])
        if target is node.twin or target is node:
            return
        for a, b, d, v in project_single(node.id, self.L(node), target.id, self.L(target), position, offset, length, occ[1], occ[2]):
            self.create_connection(a, b, 1, 0, d, v)

    def project_read_pair(self, node, occ, position, offset, ins, ins_var, do_mate):
        distance = ins
        variance = int(ins_var)
        target = self.g.node_in_graph(occ[0])
        if target is node.twin or target is node:
            return
        nid, n2 = node.id, target.id
        if target.unique and n2 < nid:
            return
        if do_mate:
            rev = self.find_connection(-nid, -n2)
            if rev is not None and rev.clean and rev.paired + rev.direct >= self.s['minpair']:
                return
        nl, tl = self.L(node), self.L(target)
        if position < 0:
            variance += nl * nl // 16
        else:
            distance += position - offset - nl // 2
        if occ[1] < 0:
            variance += tl * tl // 16
        else:
            distance += occ[1] - occ[2] - tl // 2
        if distance - nl // 2 - tl // 2 < -6 * math.sqrt(ins_var):
            return
        elif distance < nl // 2 + tl // 2:
            distance = nl // 2 + tl // 2
        self.create_connection(nid, n2, 0, 1, distance, float(variance))

    def project_short_read(self, node, m, do_mate, this_cat):
        read = m[0]
        pos, off = m[1], m[2]
        length = self.g.lengths[read - 1]
        s = self.s
        occs = self.occ(read)
        if not do_mate and s['single'] and len(occs) > 1:
            for o in occs:
                self.project_single_read(node, o, pos, off, length)
        mate = s['mates'][read - 1] + 1
        if mate == 0:
            return
        cat = s['cats'][read - 1] // 2
        ins, iv = s['ins'][cat], self.ins_var(cat)
        if s['shadow'][cat] and cat > self.round:
            return
        if not s['shadow'][cat] and not do_mate:
            for o in self.occ(mate):
                self.project_read_pair(node, o, pos, off, ins, iv, False)
        elif s['shadow'][cat] and do_mate and cat == this_cat:
            for o in self.occ(mate):
                self.project_read_pair(node, o, pos, off, ins, iv, True)

    def project_from_node(self, nid, do_mate, this_cat):
        node = self.g.node_in_graph(nid)
        if nid == 0 or node is None or not node.unique:
            return
        for m in (RS.get(self.g, node) or []):
            if self.s['dubious'][m[0] - 1]:
                continue
            self.project_short_read(node, m, do_mate, this_cat)

    def compute_node_to_node(self):
        self.scaffold = [None] * (2 * self.n + 1)
        for nid in range(-self.n, self.n + 1):
            self.project_from_node(nid, False, 0)
        if any(self.s['shadow']):
            for cat in range(2):
                self.set_all_clean()
                if not self.s['shadow'][cat]:
                    continue
                for nid in range(-self.n, self.n + 1):
                    self.project_from_node(nid, True, cat)
        for ix in range(2 * self.n, -1, -1):
            self.splay_to_list(ix)
        self.round += 1

    def expected(self, ida, c, counts, lib):
        a = self.g.node_in_graph(ida)
        b = c.dest
        # testConnection passes the library index as `cat`, getInsertLength(graph, cat) reads insertLengths[cat / 2] (graph.c): both libraries get library 1's values
        mu = self.s['ins'][lib // 2]
        sigma = math.sqrt(self.ins_var(lib // 2))
        if mu <= 0:
            return 0
        la, lb = self.L(a), self.L(b)
        if la < lb:
            ll, sl, lc = lb, la, counts[lib].get(b.id, 0)
        else:
            ll, sl, lc = la, lb, counts[lib].get(ida, 0)
        d = self.cdist(c) - (ll + sl) // 2
        M = (d - mu) / sigma
        Nn = (d + sl - mu) / sigma
        O = (d + ll - mu) / sigma
        P = (d + sl + ll - mu) / sigma
        left = ((norm(M) - norm(Nn)) - M * norm_int(M, Nn)) * sigma
        middle = sl * norm_int(Nn, O)
        right = ((norm(O) - norm(P)) - P * norm_int(O, P)) * (-sigma)
        r = (lc * (left + middle + right)) / ll
        return int(r) if r > 0 else 0

    def test_connection(self, ida, c, counts):
        if not c.dest.unique:
            return True
        if c.paired + c.direct < self.s['minpair']:
            return False
        total = 0
        for lib in range(2):
            if not self.s['shadow'][lib] or lib <= self.round:
                total += self.expected(ida, c, counts, lib)
        return c.paired >= total * self.s['frac']

    def count_short_reads(self):
        counts = [{}, {}]
        for nid in range(-self.n, self.n + 1):
            node = self.g.node_in_graph(nid)
            if nid == 0 or node is None or not node.unique:
                continue
            for m in (RS.get(self.g, node) or []):
                cat = self.s['cats'][m[0] - 1]
                if cat % 2 == 1:
                    counts[cat // 2][nid] = counts[cat // 2].get(nid, 0) + 1
        return counts

    def remove_unreliable(self):
        counts = self.count_short_reads()
        for ix in range(2 * self.n + 1):
            c = self.scaffold[ix]
            while c is not None:
                nxt = c.right
                if not self.test_connection(ix - self.n, c, counts):
                    self.destroy_connection(c, ix - self.n)
                c = nxt

    def build_scaffold(self):
        self.read_nodes()
        self.estimate_missing()
        self.compute_node_to_node()
        self.remove_unreliable()
        self.rn = {}

    # ---- shortReadPairs.c
    def conn(self, node):
        return self.scaffold[node.id + self.n]

    def record(self, node):
        self.marked.insert(0, node)
        return node

    def reset_mini(self, node, lc, distance, variance, front, back, status):
        node.status = status
        lc.dist = int(distance)
        lc.var = f32(variance)
        lc.front = front
        lc.back = back
        lc.nodelist = self.record(node)

    def set_empty_mini(self, node):
        lc = self.local[node.id + self.n]
        lc.dist = 0
        lc.var = 1.0
        lc.front = None
        lc.back = None
        lc.nodelist = self.record(node)
        node.status = 1

    @staticmethod
    def readjust_mini(node, lc, distance, mind, variance, front, back):
        nd = (variance * lc.dist + f32(f32(distance) * lc.var)) / (variance + lc.var)
        nv = (variance * lc.var) / (variance + lc.var)
        lc.dist = int(nd)
        lc.var = f32(nv)
        if front is not None:
            lc.front = front
        if back is not None:
            lc.back = back
        node.status = 1 if lc.dist > mind else -1

    def integrate(self, c, mind, direction):
        ref = c.dest
        if not ref.unique:
            return
        base_d = self.cdist(c)
        base_v = c.var
        c2 = self.conn(ref)
        while c2 is not None:
            if c2 is c.twin:
                c2 = c2.right
                continue
            dest = c2.dest
            if not direction:
                dest = dest.twin
            if direction:
                d = base_d - self.cdist(c2)
            else:
                d = self.cdist(c2) - base_d
            v = c2.var + base_v
            lc = self.local[dest.id + self.n]
            if d >= mind:
                if dest.status != 0:
                    self.readjust_mini(dest, lc, d, mind, v, None, None)
                else:
                    self.reset_mini(dest, lc, d, v, None, None, 1)
            c2 = c2.right

    def mark_interesting(self, node):
        mind = self.L(node) // 2 - BACK
        self.set_empty_mini(node)
        c = self.conn(node)
        while c is not None:
            dest = c.dest.twin
            lc = self.local[dest.id + self.n]
            if dest.status != 0:
                self.readjust_mini(dest, lc, self.cdist(c), mind, c.var, c, None)
                lc.back = None
            else:
                self.reset_mini(dest, lc, self.cdist(c), c.var, c, None, 1)
            self.integrate(c, mind, True)
            c = c.right
        c = self.conn(node.twin)
        while c is not None:
            dest = c.dest
            lc = self.local[dest.id + self.n]
            if dest.status != 0:
                self.readjust_mini(dest, lc, -self.cdist(c), mind, c.var, None, c)
            else:
                self.reset_mini(dest, lc, -self.cdist(c), c.var, None, c, -1)
            self.integrate(c, mind, False)
            c = c.right

    def unmark(self, node, lc):
        if lc.front is not None or lc.back is not None:
            node.status = 10 if node.status > 0 else -10
        else:
            node.status = 0
            if lc.nodelist is not None:
                self.marked.remove(lc.nodelist)
            lc.front = None
            lc.back = None
            lc.nodelist = None

    def absorb_extension(self, node, ext):
        append_node_gaps(self.g, node, ext)
        E.Graph.append_descriptors(node, ext)
        while node.arc is not None:
            self.g.destroy_arc(node.arc)
        a = ext.arc
        while a is not None:
            self.g.create_analogous_arc(node, a.dest, a)
            a = a.next

    def absorb_in_scaffold(self, node, source):
        nid, sid = node.id, source.id
        six = sid + self.n
        tsource = source.twin
        tsix = tsource.id + self.n
        shift = (self.L(node) - self.L(source)) // 2
        mind = self.L(node) // 2 - BACK
        while True:
            c = self.conn(source)
            if c is None:
                break
            dest = c.dest.twin
            if dest is node.twin:
                lc = self.local[tsix]
                lc.front = None
                self.unmark(tsource, lc)
                self.destroy_connection(c, sid)
                continue
            if dest is node:
                lc = self.local[six]
                lc.back = None
                self.unmark(source, lc)
                self.destroy_connection(c, sid)
                continue
            did = dest.id
            lc = self.local[did + self.n]
            c.dist = f32(c.dist + f32(shift))
            dist = self.cdist(c)
            var = c.var
            direct, paired = c.direct, c.paired
            if dest.status != 0:
                self.readjust_mini(dest, lc, dist, mind, var, None, None)
                if lc.front is not None:
                    self.readjust(lc.front, dist, var, direct, paired)
                else:
                    lc.front = self.create_new_connection(nid, -did, direct, paired, dist, var)
            else:
                created = self.create_new_connection(nid, -did, direct, paired, dist, var)
                self.reset_mini(dest, lc, dist, var, created, None, 1)
            self.integrate(c, mind, True)
            self.destroy_connection(c, sid)
        while True:
            c = self.conn(tsource)
            if c is None:
                break
            dest = c.dest
            if dest is node:
                lc = self.local[six]
                lc.front = None
                self.unmark(source, lc)
                self.destroy_connection(c, -sid)
                continue
            if dest is node.twin:
                lc = self.local[tsix]
                lc.back = None
                self.unmark(tsource, lc)
                self.destroy_connection(c, -sid)
                continue
            did = dest.id
            lc = self.local[did + self.n]
            c.dist = f32(c.dist + f32(-shift))
            dist = self.cdist(c)
            var = c.var
            direct, paired = c.direct, c.paired
            if dist > mind and dest.status < 0:
                self.readjust_mini(dest, lc, -dist, mind, var, None, None)
                if lc.back is not None:
                    self.readjust(lc.back, dist, var, direct, paired)
            elif dest.status < 0:
                if lc.back is not None:
                    self.destroy_connection(lc.back, -nid)
                    lc.back = None
                self.unmark(dest, lc)
            elif dest.status > 0:
                if lc.front is not None:
                    self.destroy_connection(lc.front, nid)
                    lc.front = None
                self.unmark(dest, lc)
            elif dist > mind:
                created = self.create_new_connection(-nid, did, direct, paired, dist, var)
                self.reset_mini(dest, lc, -dist, var, None, created, -1)
                self.integrate(c, mind, True)
            self.destroy_connection(c, -sid)

    def recenter_node(self, node, old):
        nid = node.id
        shift = (self.L(node) - old) // 2
        mind = self.L(node) // 2 - BACK
        c = self.conn(node)
        while c is not None:
            nxt = c.right
            c.dist = f32(c.dist + f32(-shift))
            if self.cdist(c) < mind:
                lc = self.local[-c.dest.id + self.n]
                lc.front = None
                self.unmark(c.dest.twin, lc)
                self.destroy_connection(c, nid)
            elif c.twin is not None:
                c.twin.dist = f32(c.twin.dist + f32(-shift))
            c = nxt
        c = self.conn(node.twin)
        while c is not None:
            nxt = c.right
            c.dist = f32(c.dist + f32(shift))
            if c.twin is not None:
                c.twin.dist = f32(c.twin.dist + f32(shift))
            c = nxt

    def recenter_local(self, node, old):
        shift = (self.L(node) - old) // 2
        mind = self.L(node) // 2 - BACK
        for node2 in list(self.marked):
            if node2 is node:
                node2.status = 1
                continue
            lc = self.local[node2.id + self.n]
            lc.dist -= shift
            if lc.dist < mind and lc.back is None and lc.front is None:
                self.unmark(node2, lc)
            elif node2.status > 0:
                node2.status = 1
            elif node2.status < 0:
                node2.status = -1

    def adjust_short(self, target, length):
        arr = RS.get(self.g, target.twin)
        if arr:
            for m in arr:
                if m[1] != -1:
                    m[1] += length

    def path_is_clear(self, node, opposite, distance):
        ext = 0
        max_rep = 1
        entrance = None
        path = []
        node.status = 2
        cur = node
        while True:
            cand = None
            a = cur.arc
            while a is not None:
                dest = a.dest
                a = a.next
                if dest is node or dest is node.twin:
                    continue
                if dest.status <= 0:
                    continue
                dd = self.local[dest.id + self.n].dist - self.L(dest) // 2
                if cand is None or cand.status > dest.status or (cand.status == dest.status and ext > dd):
                    ext = dd
                    cand = dest
            if cand is None:
                a = cur.arc
                while a is not None:
                    dest = a.dest
                    a = a.next
                    if dest.status == 0:
                        continue
                    if dest is node or dest is node.twin:
                        continue
                    dd = self.local[dest.id + self.n].dist - self.L(dest) // 2
                    if cand is None or cand.status < dest.status or (cand.status == dest.status and ext < dd):
                        ext = dd
                        cand = dest
            if cand is None:
                return None
            st = abs(cand.status)
            if cand is entrance and st == max_rep + 1:
                return None
            elif st > max_rep:
                max_rep = st
                entrance = cand
            elif st == 1:
                max_rep = 1
                entrance = None
            cand.status += 1 if cand.status > 0 else -1
            if abs(cand.status) > 100:
                return None
            if cand.unique and opposite is not None and cand is not opposite and ext > distance:
                return None
            path.append(cand)
            if cand.unique:
                return path
            cur = cand

    def release(self, node, absorbed):
        for x in (absorbed, absorbed.twin):
            if x.status != 0:
                lc = self.local[x.id + self.n]
                if lc.front is not None:
                    self.destroy_connection(lc.front, node.id)
                    lc.front = None
                if lc.back is not None:
                    self.destroy_connection(lc.back, -node.id)
                    lc.back = None
                self.unmark(x, lc)

    def push_neighbours(self, node, opposite, distance):
        old = self.L(node)
        path = self.path_is_clear(node, opposite, distance)
        if path:
            for cand in path:
                if cand.unique:
                    RS.concatenate_read_starts(self.g, node, cand)
                    self.absorb_extension(node, cand)
                    self.recenter_node(node, old)
                    self.recenter_local(node, old)
                    self.absorb_in_scaffold(node, cand)
                    self.g.increment_virtual_coverage(node, cand.cov)
                    self.release(node, cand)
                    self.g.destroy_node(cand)
                    return True
                self.adjust_short(node, self.L(cand))
                self.absorb_extension(node, cand)
        if self.s['jumps'] and opposite is not None and abs(opposite.id) < abs(node.id):
            distance -= self.L(node) // 2
            distance -= self.L(opposite) // 2
            gap = distance if distance > 10 else 10
            self.adjust_short(node, gap)
            append_gap(self.g, node, gap)
            RS.concatenate_read_starts(self.g, node, opposite)
            self.absorb_extension(node, opposite)
            self.recenter_node(node, old)
            self.recenter_local(node, old)
            self.absorb_in_scaffold(node, opposite)
            self.g.increment_virtual_coverage(node, opposite.cov)
            self.release(node, opposite)
            self.g.destroy_node(opposite)
        return False

    def find_opposite(self, node):
        opp = None
        dist = 0
        for n2 in self.marked:
            lc = self.local[n2.id + self.n]
            if n2 is node or not n2.unique or lc.dist < 0:
                continue
            if opp is None or dist > lc.dist:
                opp = n2
                dist = lc.dist
        return opp, dist

    def expand_long_node(self, node):
        hit = True
        modified = False
        self.mark_interesting(node)
        while hit:
            if self.correct is not None:
                self.correct.correct_graph_locally(node, list(self.marked))
            opp, dist = self.find_opposite(node)
            hit = self.push_neighbours(node, opp, dist)
            modified = modified or hit
        while self.marked:
            nd = self.marked.pop(0)
            self.local[nd.id + self.n].nodelist = None
            nd.status = 0
            lc = self.local[nd.id + self.n]
            lc.front = None
            lc.back = None
            lc.nodelist = None
        return modified

    def expand_long_nodes(self):
        modified = False
        for nid in range(1, self.n + 1):
            node = self.g.node_in_graph(nid)
            if node is not None and node.unique:
                modified = self.expand_long_node(node) or modified
                modified = self.expand_long_node(node.twin) or modified
        return modified

    def exploit(self):
        for nid in range(1, self.n + 1):
            nd = self.g.nodes[nid]
            if nd is not None:
                nd.status = 0
                nd.twin.status = 0
        self.build_scaffold()
        self.local = [Mini() for _ in range(2 * self.n + 1)]
        self.correct = E.Local(self.g) if self.s['local'] else None
        modified = True
        while modified:
            modified = self.expand_long_nodes()
        for lib in (0, 1):
            if self.estimated[lib]:
                self.s['ins'][lib] = -1
                self.s['dev'][lib] = -1
        sort_gaps(self.g)


# ------------------------------------------------------------------------------------------------ run2.c
def folded(r):
    return ''.join(c if c in 'ACGT' else 'A' for c in r.upper())


def expand_with_gaps(g, node, k):
    text = list(N.expand_node(g, node))
    gaps = get_gap(g, node)
    gi = 0
    for position in range(k, len(text)):
        index = position - k + 1
        while gi < len(gaps) and index >= gaps[gi][0] + gaps[gi][1]:
            gi += 1
        if gi < len(gaps) and index >= gaps[gi][0]:
            text[position] = 'N'
    return ''.join(text)


def velvet_pebble(reads, libs, k, exp_cov, min_pair=5, frac=0.1, min_len=0, single=True, jumps=True, local=True, clean=False, cutoff=0, auto_cutoff=False):
    """libs: [dict(pairs=[[a, b], ...], ins=..|None, sd=..|None, mate=False)]; same-strand orientation is folded by the caller. Returns the contigs."""
    reads = list(reads)
    for lib in libs:
        if lib.get('orient', 'FR') == 'SS':
            for a, _ in lib['pairs']:
                reads[a] = revc(reads[a])
    reads = [folded(r) for r in reads]
    k = int(k)
    _RENUMBER['on'] = True
    try:
        g, _ = N.build_graph(reads, k, clean, 2 * k, track=True)
        if E.has_self_arc(g):
            raise E.IsolatedCycle()
        if clean:
            tb = E.Corrected(g)
            tb.run_tour_bus()
            g.concatenate_graph()
            E.Corrected(g).clip_tips_hard()
        cov = exp_cov if exp_cov is not None else N.estimated_cov(g)
        cut = cutoff
        if cut <= 0 and auto_cutoff:
            cut = N.estimated_cov(g) / 2
        dubious = [False] * len(reads)
        remove_low_coverage(g, cut, dubious)
        if clean:
            E.Corrected(g).clip_tips_hard()
        if cov > 0:
            for i in range(1, g.n + 1):
                nd = g.nodes[i]
                if nd is not None:
                    nd.unique = nd.twin.unique = is_unique_solexa(nd, cov)
            renumber(g)
            cats = [0] * len(reads)
            mates = [-1] * len(reads)
            ins = [-1, -1]
            dev = [-1, -1]
            shadow = [False, False]
            for li, lib in enumerate(libs):
                # run2.c passes a given deviation also without an insert length
                ins[li] = int(lib['ins']) if lib.get('ins') is not None else -1
                dev[li] = int(lib['sd']) if lib.get('sd') is not None else (ins[li] // 10 if ins[li] > -1 else -1)
                shadow[li] = bool(lib.get('mate', False))
                for a, b in lib['pairs']:
                    mates[a], mates[b] = b, a
                    cats[a] = cats[b] = 2 * li + 1
            for i in range(len(reads)):
                if not dubious[i] or cats[i] % 2 == 0:
                    continue
                p = mates[i]
                cats[i] = cats[i] // 2 * 2
                if p >= 0:
                    cats[p] = cats[p] // 2 * 2
            activate_gaps(g)
            setup = dict(cats=cats, mates=mates, ins=ins, dev=dev, shadow=shadow, dubious=dubious, minpair=min_pair, frac=frac, single=single,
                         jumps=jumps, local=local)
            pb = Pebble(g, setup)
            for _ in range(1 + sum(1 for l in libs if l['pairs'])):
                pb.exploit()
        g.concatenate_graph()
        min_kmers = k if min_len < 2 * k else min_len - k + 1
        out = []
        for i in range(1, g.n + 1):
            nd = g.nodes[i]
            if nd is None or len(nd.desc) < min_kmers or len(nd.desc) < k:
                continue
            t = expand_with_gaps(g, nd, k)
            r = revc(t)
            out.append(min(t, r))
        out.sort(key=lambda s: (-len(s), s))
        return out
    finally:
        _RENUMBER['on'] = False
