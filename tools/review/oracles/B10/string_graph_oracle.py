#!/usr/bin/env python3
"""Independent oracle for ASSEMBLY-STRINGGRAPH-001 (Myers string graph, transitive reduction).

Transcribed from the SGA source `src/StringGraph/SGVisitors.cpp` `SGTransitiveReductionVisitor::visit`
(Myers 2005 Algorithm 1 with fuzz; FUZZ is a parameter here) -- written independently of the C# port:
dict-based adjacency, edges of a vertex sorted by (overhang, target).

Usage (python3 -I):
  string_graph_oracle.py tr <seed> <n> <out.jsonl>   random string graphs + expected remaining edges
  string_graph_oracle.py genome <seed> <n> <out.jsonl>   error-free reads of a random genome (both strands)
                                                      + expected single canonical contig
  string_graph_oracle.py cleanup <seed> <n> <out.jsonl>  SGA assemble clean-up (edge cap / super repeats, SGTrimVisitor,
                                                      SGSmallRepeatResolveVisitor, SGSmoothingVisitor + SGSearch BFS walks)
JSONL line (tr):  {"nodes":N,"ds":bool,"fuzz":F,"edges":[[from,to,overhang,overlap],...],"keep":[[from,to],...]}
JSONL line (cleanup): {"ds":bool,"nodes":[oriented seqs],"cov":[per read],"edges":[[f,t,overhang,overlap]],"opt":{...},
                       "removed":[reads],"keep":[[f,t]],"stats":[super,tip,small,bubbles,complex,bubbleReads]}
JSONL line (genome): {"genome":"...","reads":[...],"min":L,"contig":"canonical genome"}
"""
import json
import random
import sys


def transitive_reduce(nodes, edges, fuzz, ds):
    out = {v: [] for v in range(nodes)}
    for f, t, oh, _ in edges:
        out[f].append((oh, t))
    for v in out:
        out[v].sort()
    has = {(f, t) for f, t, _, _ in edges}
    removed = set()
    for v in range(nodes):
        es = out[v]
        if not es:
            continue
        state = {t: "inplay" for _, t in es}
        longest = es[-1][0] + fuzz
        for ovw, w in es:  # stage 1
            if state[w] != "inplay":
                continue
            for owx, x in out[w]:
                if ovw + owx > longest:
                    break
                if state.get(x) == "inplay":
                    state[x] = "elim"
        for _, w in es:  # stage 2
            for j, (owx, x) in enumerate(out[w]):
                if j == 0 or owx < fuzz:
                    if state.get(x) == "inplay":
                        state[x] = "elim"
                else:
                    break
        for _, t in es:
            if state[t] == "elim":
                removed.add((v, t))
                if ds and (t ^ 1, v ^ 1) in has:
                    removed.add((t ^ 1, v ^ 1))
    return sorted((f, t) for f, t, _, _ in edges if (f, t) not in removed)


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def longest_overlap(a, b, minov):
    for k in range(min(len(a), len(b)) - 1, minov - 1, -1):  # proper overlaps only
        if a[-k:] == b[:k]:
            return k
    return 0


def random_graph_case(rng):
    ds = rng.random() < 0.5
    reads = rng.randint(2, 9)
    mult = 2 if ds else 1
    n = reads * mult
    length = [rng.randint(8, 40) for _ in range(reads)]
    nl = lambda u: length[u // mult]
    edges = {}
    for _ in range(rng.randint(1, reads * 4)):
        u, v = rng.randrange(n), rng.randrange(n)
        if u // mult == v // mult:
            continue
        ov = rng.randint(1, min(nl(u), nl(v)) - 1)
        edges[(u, v)] = ov
        if ds:
            edges[(v ^ 1, u ^ 1)] = ov
    el = [[u, v, nl(v) - ov, ov] for (u, v), ov in sorted(edges.items())]
    return {"nodes": n, "ds": ds, "fuzz": rng.choice([0, 0, 3, 10]), "edges": el}


def genome_graph_case(rng):
    g = "".join(rng.choice("ACGT") for _ in range(rng.randint(60, 160)))
    ds = rng.random() < 0.5
    rl = rng.randint(14, 30)
    reads = []
    for p in range(0, len(g) - rl + 1, rng.randint(3, 9)):
        reads.append(g[p:p + rl])
    reads.append(g[-rl:])
    reads = sorted(set(reads))
    seqs = []
    for r in reads:
        seqs.append(r)
        if ds:
            seqs.append(revcomp(r))
    mult = 2 if ds else 1
    edges = []
    for u, a in enumerate(seqs):
        for v, b in enumerate(seqs):
            if u // mult == v // mult:
                continue
            k = longest_overlap(a, b, 6)
            if k:
                edges.append([u, v, len(b) - k, k])
    return {"nodes": len(seqs), "ds": ds, "fuzz": rng.choice([0, 10]), "edges": edges}


# ----------------------------------------------------------------------------------------------
# SGA assemble clean-up, transcribed from SGA src/StringGraph/{SGVisitors.cpp,SGSearch.cpp,GraphSearchTree.h,SGAlgorithms.cpp}
# and src/Bigraph/{Bigraph.cpp,Vertex.cpp}. Oriented-node model: node 2r / 2r+1 (ds) = read r / its reverse complement; a SGA
# vertex is the pair {2r, 2r+1}; "dir" of an edge = which node of the vertex it leaves.
# ----------------------------------------------------------------------------------------------
GAP_OPEN, GAP_EXT, MATCH, MISMATCH = -5, -2, 2, -3  # SGA aln_param_blast scaled as in SequenceAligner.BlastDna
NEG = -10 ** 9


def affine_global(a, b):
    """Gotoh global alignment (gap of k costs open + k*ext); traceback ties M > X > Y (as SequenceAligner)."""
    m, n = len(a), len(b)
    oe = GAP_OPEN + GAP_EXT
    M = [[NEG] * (n + 1) for _ in range(m + 1)]
    X = [[NEG] * (n + 1) for _ in range(m + 1)]
    Y = [[NEG] * (n + 1) for _ in range(m + 1)]
    M[0][0] = 0
    for i in range(1, m + 1):
        X[i][0] = GAP_OPEN + i * GAP_EXT
    for j in range(1, n + 1):
        Y[0][j] = GAP_OPEN + j * GAP_EXT
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            sc = MATCH if a[i - 1] == b[j - 1] else MISMATCH
            M[i][j] = max(M[i - 1][j - 1], X[i - 1][j - 1], Y[i - 1][j - 1]) + sc
            X[i][j] = max(M[i - 1][j] + oe, X[i - 1][j] + GAP_EXT, Y[i - 1][j] + oe)
            Y[i][j] = max(M[i][j - 1] + oe, Y[i][j - 1] + GAP_EXT, X[i][j - 1] + oe)
            for T in (M, X, Y):
                if T[i][j] < NEG:
                    T[i][j] = NEG
    i, j = m, n
    best = max(M[i][j], X[i][j], Y[i][j])
    st = "M" if M[i][j] == best else ("X" if X[i][j] == best else "Y")
    ra, rb = [], []
    while i > 0 or j > 0:
        if st == "M":
            sc = MATCH if a[i - 1] == b[j - 1] else MISMATCH
            prev = M[i][j] - sc
            ra.append(a[i - 1]); rb.append(b[j - 1]); i -= 1; j -= 1
            st = "M" if M[i][j] == prev else ("X" if X[i][j] == prev else "Y")
        elif st == "X":
            cur = X[i][j]
            ra.append(a[i - 1]); rb.append("-"); i -= 1
            if i == 0 and j == 0:
                break
            st = "M" if M[i][j] + oe == cur else ("X" if X[i][j] + GAP_EXT == cur else "Y")
        else:
            cur = Y[i][j]
            ra.append("-"); rb.append(b[j - 1]); j -= 1
            if i == 0 and j == 0:
                break
            st = "M" if M[i][j] + oe == cur else ("Y" if Y[i][j] + GAP_EXT == cur else "X")
    return "".join(reversed(ra)), "".join(reversed(rb))


class Compact:
    """Bigraph::simplify: unbranched chains merged into one vertex (unit); compact node = unit * S + orientation."""

    def __init__(self, seqs, edges, removed, S, cov):
        self.S = S
        alive = [e for e in edges if e[0] // S not in removed and e[1] // S not in removed]
        total = len(seqs)
        outs = {v: [] for v in range(total)}
        indeg = {v: 0 for v in range(total)}
        for e in alive:
            outs[e[0]].append(e)
            indeg[e[1]] += 1
        nxt, haspred = {}, set()
        for u in range(total):
            if u // S in removed or len(outs[u]) != 1:
                continue
            e = outs[u][0]
            if indeg[e[1]] != 1 or e[1] // S == u // S:
                continue
            nxt[u] = e[1]
            haspred.add(e[1])
        visited, paths = set(), []

        def walk(st):
            path, seen, cur = [], set(), st
            while cur is not None and cur // S not in seen:
                seen.add(cur // S)
                visited.add(cur // S)
                path.append(cur)
                cur = nxt.get(cur)
            paths.append(path)
        for s0 in range(total):
            if s0 // S not in removed and s0 not in haspred and s0 // S not in visited:
                walk(s0)
        for s0 in range(total):
            if s0 // S not in removed and s0 // S not in visited:
                walk(s0)
        self.units = len(paths)
        self.dead = [False] * self.units
        self.cov = [sum(cov[n // S] for n in p) for p in paths]
        self.paths = paths
        by = {}
        for e in alive:
            by.setdefault((e[0], e[1]), e)
        nodepaths = []
        for p in paths:
            nodepaths.append(p)
            if S == 2:
                nodepaths.append([n ^ 1 for n in reversed(p)])
        self.seq = []
        for p in nodepaths:
            t = seqs[p[0]]
            for a, b in zip(p, p[1:]):
                oh = by[(a, b)][2]
                t += seqs[b][len(seqs[b]) - oh:]
            self.seq.append(t)
        head = {}
        for c, p in enumerate(nodepaths):
            head.setdefault(p[0], c)
        # compact edge: [from, to, label_len, overlap_from, overlap_to, read_from, read_to]
        self.out = []
        for c, p in enumerate(nodepaths):
            lst = []
            for e in alive:
                if e[0] == p[-1] and e[1] in head:
                    to = head[e[1]]
                    ovt = len(seqs[e[1]]) - e[2]
                    lst.append([c, to, len(self.seq[to]) - ovt, e[3], ovt, e[0], e[1]])
            lst.sort(key=lambda x: (x[2], x[1]))
            self.out.append(lst)

    def in_edges(self, node):
        return [e for l in self.out for e in l if e[1] == node]

    def kill(self, u, removed):
        self.dead[u] = True
        n = 0
        for node in self.paths[u]:
            if node // self.S not in removed:
                removed.add(node // self.S)
                n += 1
        return n

    def prune(self):
        for c in range(len(self.out)):
            if self.dead[c // self.S]:
                self.out[c] = []
            else:
                self.out[c] = [e for e in self.out[c] if not self.dead[e[1] // self.S]]

    def twin(self, e):
        if self.S != 2:
            return None
        for x in self.out[e[1] ^ 1]:
            if x[1] == e[0] ^ 1 and x[5] == e[6] ^ 1 and x[6] == e[5] ^ 1:
                return x
        return None

    def remove(self, e):
        self.out[e[0]] = [x for x in self.out[e[0]] if not (x[1] == e[1] and x[5] == e[5] and x[6] == e[6])]

    def neighbours(self, u):
        S = self.S
        res = []
        for d in range(S):
            res += [e[1] // S for e in self.out[u * S + d]]
        if S == 1:
            res += [e[0] for e in self.in_edges(u)]
        return res


def edge_cap(edges, reads, S, max_edges):
    count = [0] * reads
    sup = set()
    seen, drop = set(), set()
    for e in edges:
        if (e[0], e[1]) in seen:
            continue
        seen.add((e[0], e[1]))
        if S == 2:
            seen.add((e[1] ^ 1, e[0] ^ 1))
        a, b = e[0] // S, e[1] // S
        if count[a] > max_edges or count[b] > max_edges:
            sup.add(a); sup.add(b)
            drop.add((e[0], e[1]))
            if S == 2:
                drop.add((e[1] ^ 1, e[0] ^ 1))
            continue
        count[a] += 1
        count[b] += 1
    if not sup:
        return edges, 0
    return [e for e in edges if (e[0], e[1]) not in drop and e[0] // S not in sup and e[1] // S not in sup], len(sup)


def small_repeat(g, u, min_diff, deleted):
    """SGSmallRepeatResolveVisitor::visit for one vertex."""
    S, changed, nrem = g.S, False, 0
    for d in range(S):
        x = u * S + d
        xe = list(g.out[x])
        if len(xe) < 2 or len(xe) > 10:
            continue
        xy = xe[-1]
        if xy[3] == xe[0][3]:
            continue
        if S == 2:
            back = [(e, e[3]) for e in g.out[xy[1] ^ 1]]
        else:
            back = [(e, e[4]) for e in g.in_edges(xy[1])]
        if len(back) > 10:
            continue
        ylong = 0
        for e, ys in back:
            isyx = (e[1] == (x ^ 1) and e[5] == (xy[6] ^ 1) and e[6] == (xy[5] ^ 1)) if S == 2 else e == xy
            if not isyx and ys > ylong:
                ylong = ys
        yx = xy[4]
        if ylong > yx and xe[0][3] - xy[3] > min_diff and ylong - yx > min_diff:
            tw = g.twin(xy)
            g.remove(xy)
            deleted.add((xy[5], xy[6]))
            if tw:
                g.remove(tw)
                deleted.add((tw[5], tw[6]))
            nrem += 1
            changed = True
    return changed, nrem


class SNode:
    def __init__(self, cn, parent, edge, dist):
        self.cn, self.parent, self.edge, self.dist = cn, parent, edge, dist


class Tree:
    """GraphSearchTree (goal-less)."""

    def __init__(self, g, start, dist_limit, node_limit):
        self.g, self.dl, self.nl = g, dist_limit, node_limit
        self.root = SNode(start, None, None, 0)
        self.nodes = [self.root]
        self.expand, self.done, self.aborted, self.total = [self.root], [], False, 1

    def step(self):
        if not self.expand:
            return False
        if self.total > self.nl:
            self.done += self.expand
            self.expand = []
            self.aborted = True
            return False
        inc = []
        for nd in self.expand:
            if nd.dist > self.dl:
                self.done.append(nd)
                continue
            made = 0
            for e in self.g.out[nd.cn]:
                ch = SNode(e[1], nd, e, nd.dist + e[2])
                self.nodes.append(ch)
                inc.append(ch)
                made += 1
            self.total += made
            if made == 0:
                self.done.append(nd)
        self.expand = inc
        return True

    def unit(self, nd):
        return nd.cn // self.g.S

    def find(self, leaf, unit):
        nd = leaf
        while nd is not None and nd is not self.root:
            if self.unit(nd) == unit:
                return nd
            nd = nd.parent
        return None

    def converged(self):
        leaves = self.expand + self.done
        for nd in self.expand:
            if self.unit(nd) == self.unit(self.root):
                continue
            if all(self.find(l, self.unit(nd)) is not None for l in leaves):
                return self.unit(nd)
        return None

    def walks(self, unit):
        found = {}
        for leaf in self.expand + self.done:
            f = self.find(leaf, unit)
            found[id(f)] = f
        res = []
        for f in sorted(found.values(), key=lambda n: self.nodes.index(n)):
            w, nd = [], f
            while nd.parent is not None:
                w.append(nd.edge)
                nd = nd.parent
            res.append(w[::-1])
        return res


def variant_walks(g, x, o):
    S = g.S
    t = Tree(g, x, o["maxdist"], 500)
    walks = None
    while True:
        done = not t.step()
        if t.aborted:
            break
        u = t.converged()
        if u is not None:
            walks = t.walks(u)
            break
        if done:
            break
    if not walks or len(walks) <= 1 or len(walks) > o["maxwalks"]:
        return []
    last = walks[0][-1][1]
    vs = {x // S}
    for w in walks:
        if w[-1][1] != last:
            return []
        for e in w:
            vs.add(e[1] // S)
    clean = all(e[1] // S in vs for e in g.out[x])
    if S == 2:
        back = [e[1] // S for e in g.out[last ^ 1]]
    else:
        back = [e[0] for e in g.in_edges(last)]
    clean = clean and all(b in vs for b in back)
    for v in vs:
        if v == x // S or v == last // S:
            continue
        clean = clean and all(n in vs for n in g.neighbours(v))
    return walks if clean else []


def within_limits(kept, other, o):
    if not kept or not other:
        ln = max(len(kept), len(other))
        return ln == 0 or (1.0 <= o["maxdiv"] and 1.0 <= o["maxgapdiv"])
    a, b = affine_global(kept, other)
    cols = len(a)
    diff = sum(1 for p, q in zip(a, b) if p == "-" or q == "-" or p != q)
    gaps = sum(1 for p, q in zip(a, b) if p == "-" or q == "-")
    run_a = run_b = longest = 0
    for p, q in zip(a, b):
        run_a = run_a + 1 if p == "-" else 0
        run_b = run_b + 1 if q == "-" else 0
        longest = max(longest, run_a, run_b)
    indel = gaps if o["cumulative"] else longest
    return diff / cols <= o["maxdiv"] and gaps / cols <= o["maxgapdiv"] and indel <= o["maxindel"]


def smooth_vertex(g, u, o, red, cnt):
    S = g.S
    if g.dead[u] or u in red:
        return
    for d in range(S):
        x = u * S + d
        edges = g.out[x]
        if len(edges) <= 1:
            continue
        if any(e[1] // S in red for e in edges):
            return
        walks = variant_walks(g, x, o)
        if not walks:
            continue
        degenerate, sel, selcov = False, -1, 0
        mox, moy = 10 ** 9, 10 ** 9
        for i, w in enumerate(walks):
            if len(w) <= 1:
                degenerate = True
            cov = sum(g.cov[w[j][1] // S] for j in range(len(w) - 1))
            if cov > selcov or selcov == 0:
                sel, selcov = i, cov
            mox = min(mox, w[0][3])
            moy = min(moy, w[-1][4])
        inter = []
        for w in walks:
            full = g.seq[x]
            for e in w:
                full += g.seq[e[1]][len(g.seq[e[1]]) - e[2]:]
            ps = len(g.seq[x]) - mox
            pe = len(full) - (len(g.seq[w[-1][1]]) - moy)
            inter.append(full[ps:pe] if pe > ps else "")
        fail = degenerate
        for i in range(len(walks)):
            if i != sel and not within_limits(inter[sel], inter[i], o):
                fail = True
        if fail:
            continue
        onsel = {e[1] // S for e in walks[sel]}
        for i, w in enumerate(walks):
            if i == sel:
                continue
            for j in range(len(w) - 1):
                un = w[j][1] // S
                if un not in onsel:
                    red.add(un)
        cnt["complex" if len(walks) > 2 else "simple"] += 1


def cleanup(seqs, edges, cov, ds, o):
    S = 2 if ds else 1
    reads = len(seqs) // S
    removed = set()
    edges, sup = edge_cap(edges, reads, S, o["maxedges"])
    g = Compact(seqs, edges, removed, S, cov)
    tip = 0
    if o["mintip"] > 0:
        for _ in range(o["tiprounds"]):
            doomed = []
            for u in range(g.units):
                if g.dead[u]:
                    continue
                if S == 2:
                    dead_end = not g.out[2 * u] or not g.out[2 * u + 1]
                else:
                    dead_end = not g.out[u] or not g.in_edges(u)
                if dead_end and len(g.seq[u * S]) < o["mintip"]:
                    doomed.append(u)
            if not doomed:
                break
            for u in doomed:
                tip += g.kill(u, removed)
            g.prune()
    deleted, small = set(), 0
    if o["small"] > 0:
        changed = True
        while changed:
            changed = False
            for u in range(g.units):
                if not g.dead[u]:
                    c, n = small_repeat(g, u, o["small"], deleted)
                    changed = changed or c
                    small += n
    edges = [e for e in edges if e[0] // S not in removed and e[1] // S not in removed and (e[0], e[1]) not in deleted]
    bub = cx = bread = 0
    if o["rounds"] > 0:
        g = Compact(seqs, edges, removed, S, cov)
        for _ in range(o["rounds"]):
            red, cnt = set(), {"simple": 0, "complex": 0}
            for u in range(g.units):
                smooth_vertex(g, u, o, red, cnt)
            for u in sorted(red):
                bread += g.kill(u, removed)
            g.prune()
            bub += cnt["simple"] + cnt["complex"]
            cx += cnt["complex"]
            if cnt["simple"] + cnt["complex"] == 0:
                break
        edges = [e for e in edges if e[0] // S not in removed and e[1] // S not in removed]
    return sorted(removed), sorted((e[0], e[1]) for e in edges), [sup, tip, small, bub, cx, bread]


def overlaps_edges(seqs, S, minov):
    pre = {}
    for v, t in enumerate(seqs):
        for k in range(minov, len(t)):
            pre.setdefault(t[:k], []).append(v)
    edges = []
    for u, a in enumerate(seqs):
        for k in range(minov, len(a)):
            for v in pre.get(a[-k:], []):
                if u // S != v // S and len(seqs[v]) > k:
                    edges.append([u, v, len(seqs[v]) - k, k])
    return edges


def mutate(rng, seq, pos):
    kind = rng.choice(["snp", "snp", "ins", "del"])
    if kind == "snp":
        return seq[:pos] + rng.choice([c for c in "ACGT" if c != seq[pos]]) + seq[pos + 1:]
    n = rng.randint(1, 3)
    if kind == "ins":
        return seq[:pos] + "".join(rng.choice("ACGT") for _ in range(n)) + seq[pos:]
    return seq[:pos] + seq[pos + n:]


def cleanup_case(rng):
    ds = rng.random() < 0.7
    S = 2 if ds else 1
    rl = rng.randint(18, 30)
    glen = rng.randint(90, 170)
    g = "".join(rng.choice("ACGT") for _ in range(glen))
    haps = [g]
    mode = rng.choice(["bubble", "bubble", "complex", "repeat", "repeat", "tip"])
    if mode in ("bubble", "complex", "tip"):
        pos = rng.randint(rl + 2, glen - rl - 8)
        for _ in range(3 if mode == "complex" else 1):
            h = mutate(rng, g, pos)
            haps.append(h)
        if rng.random() < 0.4:
            haps.append(mutate(rng, g, rng.randint(rl + 2, glen - rl - 8)))
    else:
        blk = "".join(rng.choice("ACGT") for _ in range(rng.randint(rl // 2, rl - 3)))
        cut = sorted(rng.sample(range(10, glen - 10), 2))
        g = g[:cut[0]] + blk + g[cut[0]:cut[1]] + blk + g[cut[1]:]
        haps = [g]
    reads = set()
    for hi, h in enumerate(haps):
        stride = rng.randint(2, 4) if hi == 0 else rng.randint(2, 6)
        for p in range(0, len(h) - rl + 1, stride):
            reads.add(h[p:p + rl])
        reads.add(h[-rl:])
    if mode == "tip":
        reads.add("".join(rng.choice("ACGT") for _ in range(rl - 2)))
    reads = sorted(reads)
    rng.shuffle(reads)
    seqs = []
    for r in reads:
        seqs.append(r)
        if ds:
            seqs.append(revcomp(r))
    minov = rng.randint(7, 11)
    edges = overlaps_edges(seqs, S, minov)
    keep = set(transitive_reduce(len(seqs), edges, rng.choice([0, 10]), ds))
    edges = [e for e in edges if (e[0], e[1]) in keep]
    cov = [rng.randint(1, 4) for _ in reads]
    o = {
        "mintip": rng.choice([0, 0, 0, 40, 100]), "tiprounds": rng.choice([1, 3, 10]),
        "small": rng.choice([0, 0, 1, 3, 8]), "maxedges": rng.choice([128, 128, 128, 2, 3, 5]),
        "rounds": rng.choice([3, 3, 1, 0]), "maxdiv": rng.choice([0.05, 0.05, 0.2]),
        "maxgapdiv": rng.choice([0.01, 0.1, 0.3]), "maxindel": rng.choice([20, 20, 2, 1]),
        "cumulative": rng.random() < 0.6, "maxwalks": rng.choice([10, 10, 2, 3]),
        "maxdist": rng.choice([5000, 5000, 60]),
    }
    removed, keep_e, stats = cleanup(seqs, edges, cov, ds, o)
    return {"ds": ds, "nodes": seqs, "cov": cov, "edges": edges, "opt": o, "removed": removed, "keep": keep_e, "stats": stats}


def main():
    mode, seed, n, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    rng = random.Random(seed)
    with open(out, "w") as fh:
        for i in range(n):
            if mode == "cleanup":
                fh.write(json.dumps(cleanup_case(rng)) + "\n")
            elif mode == "tr":
                c = random_graph_case(rng) if i % 2 == 0 else genome_graph_case(rng)
                c["keep"] = transitive_reduce(c["nodes"], c["edges"], c["fuzz"], c["ds"])
                fh.write(json.dumps(c) + "\n")
            elif mode == "genome":
                while True:  # repeat-free genome: all 10-mers distinct on both strands
                    g = "".join(rng.choice("ACGT") for _ in range(rng.randint(80, 200)))
                    ks = [g[i:i + 10] for i in range(len(g) - 9)]
                    ks += [revcomp(k) for k in ks]
                    if len(set(ks)) == len(ks):
                        break
                rl = rng.randint(30, 50)
                starts = list(range(0, len(g) - rl + 1, rng.randint(5, 15))) + [len(g) - rl]
                reads = [g[p:p + rl] for p in sorted(set(starts))]
                reads = [revcomp(r) if rng.random() < 0.5 else r for r in reads]
                rng.shuffle(reads)
                fh.write(json.dumps({"genome": g, "reads": reads, "min": 15, "contig": min(g, revcomp(g))}) + "\n")


if __name__ == "__main__":
    main()
