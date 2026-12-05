"""Independent oracle for ASSEMBLY-SCAFFOLD-001 R4-WP8 (A21-30): Huson biconnected pruning of the transitive reduction.

Huson, Reinert & Myers 2002 (J ACM 49:603), section 2.3: transitive reduction of mate-edges by alternating
paths P = (m1, b1, ..., mk) (k >= 2, at most 5 mate-edges), |l(e) - l(P)| <= C max{sigma(e), sigma(P)}; "A simple
branch-and-bound enumeration of all reduction paths containing up to 5 mate-edges works well ... if we first compute
the set of biconnected components of the graph and then only consider paths that stay within the same component".
Hopcroft & Tarjan 1973 (CACM 16:372, Algorithm 447) is the block algorithm.

This script is a recursive transcription (the C# is iterative): graph nodes = contig ends (2c = 5' end, 2c+1 = 3' end,
a contig edge joins them), blocks by the recursive Hopcroft-Tarjan edge-stack algorithm and cross-checked, on every
case, against the definition (two edges are in one block iff they lie on a common simple cycle; brute force).
For every case the reduction is run twice, with and without the block restriction; the results must agree
(pruning is pure speed-up) and the counts of explored path extensions are recorded (the pruned count is <= the plain count).
Usage: python3 huson_biconnected_oracle.py <seed> <n_cases> > out.jsonl
"""
import json, math, random, sys

C = 3.0
MAXM = 5

def ends(l):
    c1, c2, gap, r1, r2, w, sd = l
    return 2 * c1 + (0 if r1 else 1), 2 * c2 + (1 if r2 else 0)

def blocks_ht(nv, edges):
    """Recursive Hopcroft-Tarjan; returns block id per edge (-1 for a self loop)."""
    adj = [[] for _ in range(nv)]
    for i, (a, b) in enumerate(edges):
        if a != b:
            adj[a].append(i); adj[b].append(i)
    num = [-1] * nv; low = [0] * nv; blk = [-1] * len(edges)
    st = []; cnt = [0, 0]
    sys.setrecursionlimit(10000)
    def dfs(u, pe):
        num[u] = low[u] = cnt[0]; cnt[0] += 1
        for ei in adj[u]:
            if ei == pe: continue
            a, b = edges[ei]; v = b if a == u else a
            if num[v] < 0:
                st.append(ei)
                dfs(v, ei)
                low[u] = min(low[u], low[v])
                if low[v] >= num[u]:
                    while True:
                        x = st.pop(); blk[x] = cnt[1]
                        if x == ei: break
                    cnt[1] += 1
            elif num[v] < num[u]:
                st.append(ei); low[u] = min(low[u], num[v])
    for r in range(nv):
        if num[r] < 0: dfs(r, -1)
    return blk

def blocks_by_cycles(nv, edges):
    """Definition: edges e, f share a block iff e == f or a simple cycle contains both (brute force)."""
    adj = [[] for _ in range(nv)]
    for i, (a, b) in enumerate(edges):
        if a != b:
            adj[a].append((i, b)); adj[b].append((i, a))
    on_cycle = set()   # pairs
    def walk(start, u, used_e, used_v):
        for ei, v in adj[u]:
            if ei in used_e: continue
            if v == start and len(used_e) >= 1:
                cyc = used_e | {ei}
                for x in cyc:
                    for y in cyc: on_cycle.add((x, y))
            elif v not in used_v:
                walk(start, v, used_e | {ei}, used_v | {v})
    for s in range(nv): walk(s, s, frozenset(), frozenset({s}))
    parent = list(range(len(edges)))
    def f(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for (x, y) in on_cycle: parent[f(x)] = f(y)
    ids = {}; out = []
    for i, (a, b) in enumerate(edges):
        if a == b: out.append(-1); continue
        out.append(ids.setdefault(f(i), len(ids)))
    return out

def same_partition(p, q):
    m = {}; r = {}
    for a, b in zip(p, q):
        if (a < 0) != (b < 0): return False
        if a < 0: continue
        if m.setdefault(a, b) != b or r.setdefault(b, a) != a: return False
    return True

def reduce(lengths, links, prune):
    n = len(lengths); L = [list(l) for l in links]
    ea = []; eb = []
    adj = [[] for _ in range(2 * n)]
    for i, l in enumerate(L):
        a, b = ends(l); ea.append(a); eb.append(b)
        adj[a].append(i)
        if b != a: adj[b].append(i)
    edges = list(zip(ea, eb)) + [(2 * j, 2 * j + 1) for j in range(n)]
    blk = blocks_ht(2 * n, edges)
    if not same_partition(blk, blocks_by_cycles(2 * n, edges)):
        raise SystemExit("block mismatch")
    removed = [False] * len(L); weight = [l[5] for l in L]
    ext = [0]
    order = sorted(range(len(L)), key=lambda i: (-L[i][2], i))
    for e in order:
        eb_ = blk[e]
        if prune and eb_ < 0: continue
        found = []
        def search(node, target, used, length, var, visited, path):
            for m in adj[node]:
                if m == e or removed[m]: continue
                if prune and blk[m] != eb_: continue
                other = ea[m] if eb[m] == node else eb[m]
                if ea[m] == node: other = eb[m]
                if other == node or other in visited: continue
                ln = length + L[m][2]; v = var + L[m][6] * L[m][6]
                ext[0] += 1
                path.append(m)
                if other == target:
                    if used + 1 >= 2 and abs(L[e][2] - ln) <= C * max(L[e][6], math.sqrt(v)):
                        found.append(list(path)); return True
                elif used + 1 < MAXM:
                    far = other ^ 1
                    if far not in visited and far != target and (not prune or blk[len(L) + other // 2] == eb_):
                        if search(far, target, used + 1, ln + lengths[other // 2], v, visited | {other, far}, path): return True
                path.pop()
            return False
        if search(ea[e], eb[e], 0, 0.0, 0.0, frozenset({ea[e]}), []):
            removed[e] = True
            for m in found[0]: weight[m] += weight[e]   # w(e) at this time (it may have grown before)
    out = [L[i][:5] + [weight[i], L[i][6]] for i in range(len(L)) if not removed[i]]
    return out, ext[0]

def gen(rng):
    n = rng.randint(3, 8)
    lengths = [rng.randint(5, 40) for _ in range(n)]
    pos = [0] * n
    x = 0
    for i in range(n):
        pos[i] = x; x += lengths[i] + rng.randint(0, 25)
    m = rng.randint(3, 16); links = []
    for _ in range(m):
        a, b = rng.sample(range(n), 2) if rng.random() < 0.95 else (rng.randrange(n), rng.randrange(n))
        if a > b and rng.random() < 0.8: a, b = b, a
        gap = pos[b] - (pos[a] + lengths[a]) if rng.random() < 0.75 else rng.randint(-5, 120)
        gap += rng.randint(-2, 2)
        links.append([a, b, gap, rng.random() < 0.15, rng.random() < 0.15, rng.randint(1, 4), rng.choice([0, 0.5, 1, 2, 5])])
    return lengths, links

if __name__ == '__main__':
    seed, ncase = int(sys.argv[1]), int(sys.argv[2])
    rng = random.Random(seed)
    changed = 0; fewer = 0
    for _ in range(ncase):
        lengths, links = gen(rng)
        plain, ext_plain = reduce(lengths, links, False)
        pruned, ext_pruned = reduce(lengths, links, True)
        assert plain == pruned, (lengths, links)
        assert ext_pruned <= ext_plain
        changed += len(plain) != len(links); fewer += ext_pruned < ext_plain
        print(json.dumps({"lengths": lengths, "links": links, "reduced": plain, "extPlain": ext_plain, "extPruned": ext_pruned}))
    print(f"cases={ncase} reductionChanged={changed} prunedSearchSmaller={fewer}", file=sys.stderr)
