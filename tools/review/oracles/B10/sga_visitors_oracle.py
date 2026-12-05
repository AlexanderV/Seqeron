#!/usr/bin/env python3
"""Independent Python transcription of SGA SGVisitors.cpp SGGraphStatsVisitor::visit, SGDuplicateVisitor + Vertex::markDuplicateEdges,
SGContainRemoveVisitor (complete-graph branch) on bidirected graphs. Vertex v = nodes 2v (sense side) / 2v+1 (antisense side);
an oriented edge (u, w, len) is stored at vertex u//2 in direction u%2 with neighbour w//2; its twin is (w^1, u^1).
  python3 sga_visitors_oracle.py gen <seed> <count>   -> jsonl
"""
import json, random, sys


def stats(n, edges):
    s = [0] * n
    a = [0] * n
    total = 0
    for (u, w, ln) in edges:
        (a if u % 2 else s)[u // 2] += 1
        total += ln
    isl = term = mono = di = simple = ne = 0
    for v in range(n):
        if s[v] == 0 and a[v] == 0: isl += 1
        elif s[v] == 0 or a[v] == 0: term += 1
        if s[v] > 1 and a[v] > 1: di += 1
        elif s[v] > 1 or a[v] > 1: mono += 1
        if s[v] == 1 or a[v] == 1: simple += 1
        ne += s[v] + a[v]
    return [n, ne, isl, term, mono, di, simple, total]


def dedup(n, edges):
    red = set()
    index = {(u, w): i for i, (u, w, ln) in enumerate(edges)}
    for v in range(n):
        mine = sorted([i for i, e in enumerate(edges) if e[0] // 2 == v], key=lambda i: edges[i][2])  # sortAdjListByLen (stable)
        for d in (0, 1):
            black = set()
            for i in mine:
                u, w, ln = edges[i]
                if u % 2 != d: continue
                y = w // 2
                if y in black:
                    red.add(i)
                    red.add(index[(w ^ 1, u ^ 1)])
                else:
                    black.add(y)
    return [list(e) for i, e in enumerate(edges) if i not in red]


def gen(seed, count):
    rnd = random.Random(seed)
    for _ in range(count):
        n = rnd.randint(1, 9)
        edges = []
        keys = set()
        for _ in range(rnd.randint(0, 3 * n + 4)):
            u = rnd.randrange(2 * n)
            w = rnd.randrange(2 * n)
            if u // 2 == w // 2 and rnd.random() < 0.7: continue
            if (u, w) in keys or (w ^ 1, u ^ 1) in keys or (u, w) == (w ^ 1, u ^ 1): continue
            l1, l2 = rnd.randint(1, 30), rnd.randint(1, 30)
            keys.add((u, w)); keys.add((w ^ 1, u ^ 1))
            edges.append((u, w, l1)); edges.append((w ^ 1, u ^ 1, l2))
        contained = [rnd.random() < 0.25 for _ in range(n)]
        dd = dedup(n, edges)
        keep = [list(e) for e in edges if not contained[e[0] // 2] and not contained[e[1] // 2]]
        print(json.dumps(dict(n=n, edges=[list(e) for e in edges], stats=stats(n, edges), dedup=dd,
                              dedupStats=stats(n, [tuple(e) for e in dd]), contained=contained, afterContain=keep)))


if __name__ == '__main__':
    gen(int(sys.argv[2]), int(sys.argv[3]))
