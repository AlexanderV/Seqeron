"""ONCO-SV-001 oracle: independent transcription of ChainFinder (Baca et al. 2013, Cell 153:666-677, Extended Experimental
Procedures, "Detection of Chained Rearrangements and Deletions"). The authors' MATLAB program is not obtainable.
Unlike the C# it enumerates ALL simple cycles (networkx) and ALL permissible bridge sets, with Holm / BH of statsmodels.
usage: python3 sv_chainfinder_oracle.py gen <n> <seed> > cases.txt | python3 sv_chainfinder_oracle.py run cases.txt > expected.txt
case line (json): lengths, svs [c1,p1,s1,c2,p2,s2], others [[sv..]..] or null, segs [c,start,end,level], tol
Needs networkx, statsmodels, mpmath."""
import itertools, json, random, sys
import networkx as nx
from mpmath import mp, mpf
from statsmodels.stats.multitest import multipletests
mp.dps = 50
W, NEAR, FDR, FWER = 10**6, 10**6, .01, .01

def run(c):
    ln, svs = c["lengths"], c["svs"]
    ends = lambda l: [(i, e + 1, s[3 * e], s[3 * e + 1], s[3 * e + 2]) for i, s in enumerate(l) for e in (0, 1)]
    bp = ends(svs); G = sum(ln.values()); mu = mpf(len(bp)) / G
    win = lambda b: (b[2], max(0, b[3] - 1) // W)
    if c["others"] is None: rate = lambda b: mu
    else:
        tumours = [ends(t) for t in c["others"]] + [bp]
        rho = {}
        for t in tumours:
            for w in {win(b) for b in t}: rho[w] = rho.get(w, 0) + 1
        mean = sum(mpf(r) * min(W, ln[ch] - k * W) for (ch, k), r in rho.items()) / G   # mean of mu_local over the genome = mu_global
        rate = lambda b: mu * rho[win(b)] / mean
    order = sorted(bp, key=lambda b: (list(ln).index(b[2]), b[3], b[0], b[1]))
    pairs = [(a, b) for a, b in zip(order, order[1:]) if a[2] == b[2] and a[0] != b[0] and b[3] - a[3] <= NEAR]
    P = {}
    for a, b in pairs: P[a, b] = float(min(mpf(1), 1 - (1 - 2 * max(rate(a), rate(b))) ** (b[3] - a[3])))
    q = multipletests(list(P.values()), method="fdr_bh")[1] if P else []
    # candidate bridges
    cand = {}
    for ch in ln:
        s = sorted(x[1:] for x in c["segs"] if x[0] == ch); m = []
        for st, en, lv in s:
            if m and m[-1][2] == lv: m[-1][1] = en
            else: m.append([st, en, lv])
        lv = [x[2] for x in m]
        dist = lambda b, k: 0 if m[k-1][1] <= b[3] <= m[k][0] else min(abs(b[3] - m[k-1][1]), abs(b[3] - m[k][0]))
        for i in range(1, len(m)):
            for j in range(i + 1, len(m)):
                if not (lv[i] < lv[i-1] and lv[j] > lv[j-1] and max(lv[i:j]) < max(lv[i-1], lv[j])): continue
                for a in bp:
                    for b in bp:
                        if a[2] == b[2] == ch and a[4] == "+" and b[4] == "-" and a[0] != b[0] and a[3] < b[3]:
                            da, db = dist(a, i), dist(b, j)
                            if da <= c["tol"] and db <= c["tol"]:
                                if (a, b) not in cand or da + db < cand[a, b][0]: cand[a, b] = (da + db, set(range(i, j)), lv)
    def ok(x, y):
        if x[0] == y[0] or x[1] == y[1]: return False
        if x[0][2] != y[0][2]: return True
        A, B, lv = cand[x][1], cand[y][1], cand[x][2]; o = A & B
        return not o or all(lv[k] < lv[l] for k in o for l in (A | B) - o)
    keys = list(cand); H = nx.Graph(); H.add_nodes_from(keys)
    H.add_edges_from((x, y) for x, y in itertools.combinations(keys, 2) if not ok(x, y))
    selected = set()
    for comp in nx.connected_components(H):
        sols = [set(s) for s in nx.find_cliques(nx.complement(H.subgraph(comp)))]   # maximal permissible sets
        sols = [s for s in sols if len(s) == max(map(len, sols))]
        selected |= set.intersection(*sols)
    g = nx.Graph()
    for i in range(len(svs)): g.add_edge(bp[2*i], bp[2*i+1], p=None)
    for a, b in selected: g.add_edge(a, b, p=None)
    for (a, b), p in P.items():
        if not g.has_edge(a, b): g.add_edge(a, b, p=p)
    keep = nx.Graph(); keep.add_nodes_from(bp)
    keep.add_edges_from((bp[2*i], bp[2*i+1]) for i in range(len(svs)))
    keep.add_edges_from(k for k, x in zip(P, q) if x <= FDR)
    ncyc = nok = 0
    for cyc in nx.simple_cycles(g):
        ncyc += 1; es = list(zip(cyc, cyc[1:] + cyc[:1]))
        ps = [g.edges[e]["p"] for e in es if g.edges[e]["p"] is not None]
        prod = [x * y for x, y in itertools.combinations(ps, 2)]
        if not prod or multipletests(prod, FWER, "holm")[0].all(): keep.add_edges_from(es); nok += 1
    def comps():
        return [{b[0] for b in cc} for cc in nx.connected_components(keep)]
    size = {i: len(cc) for cc in comps() for i in cc}
    keep.add_edges_from([(a, b) for a, b in selected if size[a[0]] >= 3 and size[b[0]] >= 3])
    group = {i: n for n, cc in enumerate(comps()) for i in cc}; same = lambda a, b: group[a[0]] == group[b[0]]
    return dict(chains=sorted(sorted(x) for x in comps() if len(x) >= 3),
                pairs=[[a[0], a[1], b[0], b[1], P[a, b], same(a, b)] for a, b in P],
                bridges=sorted([a[0], a[1], b[0], b[1], (a, b) in selected, (a, b) in selected and same(a, b)] for a, b in cand)), ncyc, nok

def gen(n, seed):
    r = random.Random(seed)
    for _ in range(n):
        ln = {"1": 400_000_000, "2": 300_000_000, "3": 300_000_000}
        hot = [(r.choice(list(ln)), r.randrange(5_000_000, 290_000_000)) for _ in range(r.randint(1, 5))]
        def sv(k):
            out = []
            for _ in range(k):
                e = []
                for _ in range(2):
                    if r.random() < .85:
                        ch, p = r.choice(hot); p += int(r.choice([-1, 1]) * 10 ** r.uniform(2, 6))
                    else: ch = r.choice(list(ln)); p = r.randrange(1, ln[ch])
                    e += [ch, max(1, p), r.choice("+-")]
                out.append(e)
            return out
        svs = sv(r.randint(2, 9))
        others = None if r.random() < .4 else [sv(r.randint(1, 6)) for _ in range(r.randint(0, 6))]
        segs = []
        if r.random() < .8:
            for ch in ln:
                cuts = sorted({s[k + 1] + r.randint(-6000, 6000) for s in svs for k in (0, 3) if s[k] == ch and r.random() < .8} | {r.randrange(1, ln[ch])})
                cuts = [x for x in cuts if 1000 < x < ln[ch] - 1000]
                edges = [1] + cuts + [ln[ch]]; lv = 0
                for a, b in zip(edges, edges[1:]):
                    if b - a < 2: continue
                    lv = r.choice([0, -1, -.5, .5, lv]); segs.append([ch, a + (a != 1), b, lv])
        yield dict(lengths=ln, svs=svs, others=others, segs=segs, tol=5000)

if __name__ == "__main__":
    if sys.argv[1] == "gen":
        for c in gen(int(sys.argv[2]), int(sys.argv[3])): print(json.dumps(c))
    else:
        tot = [0, 0]
        for l in open(sys.argv[2]):
            res, a, b = run(json.loads(l)); tot[0] += a; tot[1] += b; print(json.dumps(res))
        print("cycles %d accepted %d" % tuple(tot), file=sys.stderr)
