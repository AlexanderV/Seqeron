#!/usr/bin/env python3
"""Independent oracle for SGA SGSmoothingVisitor on the ProcessSgaStringGraph model (R8-WP2, F745): sga assemble order after the containment rounds (assemble.cpp l.196-209):
Bigraph::simplify(); `while (numSmooth-- > 0) visit(SGSmoothingVisitor)` (previsit: all white; visit per vertex in id order; postvisit: sweepVertices(GC_RED) = removeConnectedVertex);
Bigraph::simplify(). The search / walk / divergence logic (SGSearch::findVariantWalks over GraphSearchTree, SGSmoothingVisitor::visit; jts/sga master, read as text) is the
transcription of string_graph_oracle.py (smooth_vertex, Tree, variant_walks, within_limits) -- here it runs on the model graph of sga_remodel_oracle.py / sga_simplify_oracle.py,
mapped to oriented units: vertex v = unit u, node 2u = forward, 2u+1 = reverse complement; an edge (dir, comp) leaves node 2u+dir and enters node 2w+(dir xor comp); compact edge
[from, to, seqlen of the end vertex's unmatched part, match length at the start, match length at the end, from, to] in adjacency order. The default thresholds are the doubles of the
float literals of assemble.cpp (maxBubbleDivergence = 0.05f, maxBubbleGapDivergence = 0.01f).

usage: sga_smooth_oracle.py <seed> <n_cases> <out.jsonl>
"""
import json
import os
import random
import struct
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sga_remodel_oracle as R  # noqa: E402
import sga_simplify_oracle as P  # noqa: E402
import string_graph_oracle as S  # noqa: E402


def f32(x):
    return struct.unpack('f', struct.pack('f', x))[0]


class ModelUnits:
    """The duck-typed graph of string_graph_oracle.smooth_vertex built from the model."""

    def __init__(self, g):
        self.S = 2
        vs = [g.V[k] for k in sorted(g.V)]
        self.vs = vs
        idx = {v.id: i for i, v in enumerate(vs)}
        self.units = len(vs)
        self.dead = [False] * self.units
        self.cov = [v.cov for v in vs]
        self.seq = []
        for v in vs:
            self.seq += [v.seq, R.rc(v.seq)]
        self.out = [[] for _ in range(2 * self.units)]
        for i, v in enumerate(vs):
            for e in v.edges:
                frm = 2 * i + e.dir
                to = 2 * idx[e.end.id] + (e.dir ^ e.comp)
                self.out[frm].append([frm, to, e.seqlen(), e.coord.length(), e.twin.coord.length(), frm, to])

    def in_edges(self, node):
        return [e for l in self.out for e in l if e[1] == node]

    def neighbours(self, u):
        res = []
        for d in range(2):
            res += [e[1] // 2 for e in self.out[u * 2 + d]]
        return res


def smoothing_visit(g, o, cnt):
    mu = ModelUnits(g)
    red = set()
    for u in range(mu.units):
        S.smooth_vertex(mu, u, o, red, cnt)
    for u in sorted(red):
        v = mu.vs[u]
        for e in list(v.edges):
            e.end.edges.remove(e.twin)
        v.edges = []
        del g.V[v.id]


def run(c):
    g = P.load(c)
    P.simplify(g)
    o = dict(maxdist=5000, maxwalks=10, maxdiv=f32(0.05), maxgapdiv=f32(0.01), maxindel=20, cumulative=True)
    cnt = dict(simple=0, complex=0)
    for _ in range(c['rounds']):
        smoothing_visit(g, o, cnt)
    P.simplify(g)
    return dict(vertices=P.dump(g), simple=cnt['simple'], complex=cnt['complex'])


def mutate_variant(rng, v):
    k = rng.random()
    v = list(v)
    if k < 0.55:
        i = rng.randrange(8, len(v) - 8)
        v[i] = rng.choice([x for x in 'ACGT' if x != v[i]])
    elif k < 0.75:
        i = rng.randrange(8, len(v) - 8)
        for _ in range(rng.randint(1, 3)):
            del v[i]
    elif k < 0.9:
        i = rng.randrange(8, len(v) - 8)
        for _ in range(rng.randint(1, 3)):
            v.insert(i, rng.choice('ACGT'))
    else:
        for _ in range(2):
            i = rng.randrange(8, len(v) - 8)
            v[i] = rng.choice([x for x in 'ACGT' if x != v[i]])
    return ''.join(v)


def finish(rng, reads, er, min_ol):
    """Brute-force overlap records of all reads (the tail of sga_remodel_oracle.gen_case)."""
    ids = ['r%02d' % i for i in range(len(reads))]
    recs, cont_done = [], set()
    gtmp = R.Graph(er, min_ol, False, False)
    for i in range(len(reads)):
        gtmp.V[ids[i]] = R.Vertex(ids[i], reads[i])
    for i in range(len(reads)):
        omap = {}
        for j in range(len(reads)):
            if i == j:
                continue
            for rc_ in (False, True):
                p = R.perspective(reads, i, j, rc_, er, min_ol)
                for kind in ('suf', 'pre'):
                    if p[kind] is not None:
                        s1, e1, s2, e2, nd = p[kind]
                        o = R.Overlap(ids[i], ids[j], R.Match(R.Coord(s1, e1, len(reads[i])), R.Coord(s2, e2, len(reads[j])), rc_, nd))
                        if o.m.containment():
                            continue
                        d = (gtmp.V[ids[j]], 1 if o.m.c[0].left() else 0, 1 if rc_ else 0)
                        if R.kfind(omap, d) is None:
                            omap[d] = o
                if p['cont'] is not None and (min(i, j), max(i, j), rc_) not in cont_done:
                    cont_done.add((min(i, j), max(i, j), rc_))
                    s1, e1, s2, e2, nd = p['cont']
                    recs.append((ids[i], ids[j], s1, e1, len(reads[i]), s2, e2, len(reads[j]), rc_, nd))
        R.partition_transitive(omap, R.f32(er), min_ol)
        for k in sorted(omap, key=R.dkey):
            o = omap[k]
            recs.append((o.id[0], o.id[1], o.m.c[0].s, o.m.c[0].e, o.m.c[0].l, o.m.c[1].s, o.m.c[1].e, o.m.c[1].l, o.m.rc, o.m.nd))
    rng.shuffle(recs)
    return dict(vertices=[[ids[i], reads[i], False] for i in range(len(reads))], overlaps=[list(r) for r in recs], errorRate=er, minOverlap=min_ol,
                hasTransitive=False, exact=False, loadMinOverlap=0, maxEdges=128, removeIdentical=False, removeContained=True)


def gen_case(rng):
    rnd = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
    left, right = rnd(rng.randint(50, 80)), rnd(rng.randint(50, 80))
    nvar = rng.choice([2, 2, 2, 3])
    v1 = rnd(rng.randint(30, 60))
    variants = [v1]
    while len(variants) < nvar:
        variants.append(mutate_variant(rng, rng.choice(variants)))
    rl = rng.randint(22, 34)
    step = rng.randint(7, 12)
    reads = []
    for v in variants:
        h = left + v + right
        for st in range(rng.randrange(0, step), len(h) - rl + 1, step):
            reads.append(h[st:st + rl])
    reads = [R.rc(r) if rng.random() < 0.5 else r for r in reads]
    rng.shuffle(reads)
    reads = reads[:60]
    return finish(rng, reads, 0.0, rng.choice([9, 10, 12]))


def main():
    seed, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    rows, tries = [], 0
    while len(rows) < n and tries < n * 20:
        tries += 1
        try:
            c = gen_case(rng)
            c['rounds'] = rng.choice([3, 3, 1, 2])
            c['exp'] = run(c)
        except (AssertionError, KeyError, ValueError):
            continue
        rows.append(c)
    with open(out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r) + '\n')
    print(len(rows), 'cases', tries, 'tries;', sum(1 for r in rows if r['exp']['simple'] + r['exp']['complex'] > 0), 'with a removed bubble;',
          sum(r['exp']['simple'] for r in rows), 'simple', sum(r['exp']['complex'] for r in rows), 'complex', file=sys.stderr)


if __name__ == '__main__':
    main()
