#!/usr/bin/env python3
"""Independent oracle for SGA Bigraph::simplify (R8-WP2, F744): Bigraph::simplify(), simplify(EdgeDir), merge(Vertex*, Edge*), Vertex::merge(Edge*), Edge::join / extend / getLabel /
extendMatch / extendMatchFullLength / updateSeqLen / offsetMatch, Match::inverseTranslate / calculateInverseTranslation (jts/sga master, Bigraph/Bigraph.cpp l.132-285, Bigraph/Vertex.cpp
l.28-70, Bigraph/Edge.cpp l.19-110, Util/Match.cpp l.73-117, Vertex.h: coverage is a uint16_t initialised to 1), read via curl as TEXT; nothing compiled or run.
The graph before simplification (loadASQG, super repeats, duplicates, containment rounds, optional --resolve-small) is the model of sga_remodel_oracle.py (same directory).

usage: sga_simplify_oracle.py <seed> <n_cases> <out.jsonl>
"""
import json
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sga_remodel_oracle as R  # noqa: E402


def inverse_translate(m, c):
    """Match::inverseTranslate(SeqCoord): frame of coord[1] -> coord[0]."""
    if not m.rc:
        t = m.c[0].s - m.c[1].s
    else:
        f = m.c[0].cp()
        f.flip()
        t = f.s - m.c[1].s
    o = R.Coord(c.s + t, c.e + t, m.c[0].l, False)
    if m.rc:
        o.flip()
    return o


def get_match(e):
    return R.Match(e.coord.cp(), e.twin.coord.cp(), e.comp == 1, -1)


def label(e):
    seq = e.twin.coord.complement().sub(e.end.seq)
    return R.rc(seq) if e.comp == 1 else seq


def edge_join(e, p):
    m12 = get_match(p)
    m23 = get_match(e)
    e.coord = inverse_translate(m12, m23.c[0])
    if p.comp == 1:
        e.comp = 1 - e.comp
        e.dir = 1 - e.dir
    edge_extend(e.twin, p.twin)


def edge_extend(e, p):
    if p.comp == 1:
        e.comp = 1 - e.comp
    e.end = p.end


def extend_full(e):
    if e.coord.left():
        e.coord.e = e.coord.l - 1
    else:
        e.coord.s = 0


def vertex_merge(v, edge):
    twin = edge.twin
    lab = label(edge)
    ll = len(lab)
    edge.coord.l = len(v.seq) + ll
    prepend = False
    if edge.dir == 0:
        v.seq = v.seq + lab
    else:
        v.seq = lab + v.seq
        prepend = True
    v.cov = (v.cov + edge.end.cov) & 0xFFFF
    edge.coord.e += ll
    extend_full(twin)
    n = len(v.seq)
    for e in v.edges:
        e.coord.l = n
        if prepend and e.dir == 0 and e is not edge:
            e.coord.s += ll
            e.coord.e += ll


def merge(g, v1, edge):
    v2 = edge.end
    vertex_merge(v1, edge)
    twin = edge.twin
    trans = [e for e in v2.edges if e.dir == (1 - twin.dir)]
    for t in trans:
        v2.edges.remove(t)
        edge_join(t, edge)
        assert t.dir == edge.dir
        v1.edges.append(t)
    v1.edges.remove(edge)
    v2.edges.remove(twin)
    del g.V[v2.id]


def simplify_dir(g, d):
    changed = True
    while changed:
        changed = False
        for vid in sorted(g.V):
            v = g.V.get(vid)
            if v is None:
                continue
            edges = [e for e in v.edges if e.dir == d]
            if len(edges) == 1 and edges[0].start() is not edges[0].end:
                single = edges[0]
                if sum(1 for e in single.end.edges if e.dir == single.twin.dir) == 1:
                    merge(g, v, single)
                    changed = True


def load(c):
    """loadASQG + super repeats + duplicates + containment rounds (sga_remodel_oracle model); the graph is ready for simplify()."""
    g = R.Graph(c['errorRate'], c['minOverlap'], c['hasTransitive'], c['exact'])
    for vid, seq, ss in c['vertices']:
        v = R.Vertex(vid, seq)
        v.cov = 1
        if ss:
            v.contained = True
            g.has_containment = True
        g.V[vid] = v
    for (i1, i2, s1, e1, l1, s2, e2, l2, rc_, nd) in c['overlaps']:
        o = R.Overlap(i1, i2, R.Match(R.Coord(s1, e1, l1), R.Coord(s2, e2, l2), rc_, nd))
        if o.m.min_len() >= c['loadMinOverlap']:
            g.create_edges(o, True, c['maxEdges'])
    g.super_repeat()
    g.duplicate()
    while g.has_containment:
        g.contain_remove()
    return g


def simplify(g):
    simplify_dir(g, 0)
    simplify_dir(g, 1)


def dump(g):
    out = []
    for v in (g.V[k] for k in sorted(g.V)):
        out.append([v.id, v.contained, [[e.end.id, bool(e.dir), bool(e.comp), e.coord.s, e.coord.e, e.coord.l] for e in v.edges], v.seq, v.cov])
    return out


def run(c):
    g = load(c)
    n_before = len(g.V)
    simplify(g)
    return dict(vertices=dump(g), before=n_before)


def main():
    seed, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    rows, tries, merged = [], 0, 0
    while len(rows) < n and tries < n * 20:
        tries += 1
        try:
            c = R.gen_case(rng)
            c['removeContained'] = True
            c['removeIdentical'] = False
            c['exp'] = run(c)
        except (AssertionError, KeyError, ValueError):
            continue
        if c['exp']['before'] > len(c['exp']['vertices']):
            merged += 1
        c['simplify'] = True
        rows.append(c)
    with open(out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r) + '\n')
    print(len(rows), 'cases', tries, 'tries;', merged, 'graphs changed by simplify;', sum(c['exp']['before'] - len(c['exp']['vertices']) for c in rows), 'merges', file=sys.stderr)


if __name__ == '__main__':
    main()
