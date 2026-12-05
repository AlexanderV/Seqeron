#!/usr/bin/env python3
"""Independent transcription of Velvet 1.2.10 arc construction (R2-WP4, A19-14).
Sources opened: src/preGraphConstruction.c (connectPreNodes, connectPreNodeToTheNext: createPreArc_pg(current, next) along each
read), src/concatenatedPreGraph.c (concatenatePreGraph_pg: A and B merge when A has one outgoing arc, to B, and B one incoming arc,
from A), src/graphStats.c (removeLowCoverageNodesAndDenounceDubiousReads: coverage / length integer quotient, two passes).
Model: node = k-mer (both strands), arc a->b only when a,b are consecutive k-mers of a read (i.e. a (k+1)-mer of the read; the
twin arc is the reverse complement). Node-centric adjacency (explicit out/in dictionaries), unlike the C# vertex-path form.
Output contigs = chains spelled; one of {chain, rc(chain)} reported (the ordinally smaller of the first emitted one, as the C#
SpellStrandPairsOnce). Variants: double-stranded or single-strand, optional -cov_cutoff (clip/bubble off).
Usage: dbg_read_arcs_oracle.py N seed > cases.jsonl"""
import json, random, sys

COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s[::-1].translate(COMP)


def graph(reads, k, dbl):
    cnt, arcs = {}, set()
    for r in reads:
        for i in range(len(r) - k + 1):
            km = r[i:i + k]
            cnt[km] = cnt.get(km, 0) + 1
        for i in range(len(r) - k):
            arcs.add(r[i:i + k + 1])
    kmers = set(cnt)
    if dbl:
        kmers |= {rc(x) for x in cnt}
        arcs |= {rc(x) for x in arcs}
    return kmers, arcs, cnt


def chains(kmers, arcs, k, cyc=None):
    cyc = cyc if cyc is not None else set()
    out = {a: [] for a in kmers}
    inn = {a: [] for a in kmers}
    for w in arcs:
        a, b = w[:k], w[1:]
        if a in kmers and b in kmers:
            out[a].append(b)
            inn[b].append(a)
    nxt = {}
    for a in kmers:
        if len(out[a]) == 1 and len(inn[out[a][0]]) == 1:
            nxt[a] = out[a][0]
    prv = {b: a for a, b in nxt.items()}
    res, seen = [], set()
    for a in sorted(kmers):
        if a in prv:
            continue
        c = [a]
        seen.add(a)
        while c[-1] in nxt:
            c.append(nxt[c[-1]])
            seen.add(c[-1])
        res.append(c)
    for a in sorted(kmers):
        if a in seen:
            continue
        c = [a]
        seen.add(a)
        while nxt[c[-1]] != a:
            c.append(nxt[c[-1]])
            seen.add(c[-1])
        res.append(c)
        cyc.add(id(c))
    return res


def spell(c):
    return c[0] + "".join(x[-1] for x in c[1:])


def contigs(kmers, k, arcs, dbl):
    covered, res = set(), []
    for c in chains(kmers, arcs, k):
        s = spell(c)
        if not dbl:
            res.append(s)
            continue
        if s[:k] in covered:
            continue
        for i in range(len(s) - k + 1):
            covered.add(s[i:i + k])
            covered.add(rc(s[i:i + k]))
        res.append(min(s, rc(s)))
    return res


def nodes(kmers, arcs, k, dbl):
    """Velvet never concatenates across a hairpin arc (concatenatePreGraph_pg: isLoop_pg): a chain is cut before every
    k-mer whose (k-1)-prefix vertex is its own reverse complement; an isolated cycle is first rotated to start at such a vertex."""
    cyc = set()
    out = []
    for c in chains(kmers, arcs, k, cyc):
        if dbl:
            sc = lambda x: rc(x[:k - 1]) == x[:k - 1]
            if id(c) in cyc:
                j = next((i for i, x in enumerate(c) if sc(x)), 0)
                c = c[j:] + c[:j]
            piece = [c[0]]
            for x in c[1:]:
                if sc(x):
                    out.append(piece)
                    piece = [x]
                else:
                    piece.append(x)
            out.append(piece)
        else:
            out.append(c)
    return out


def cov_cut(kmers, arcs, cnt, k, dbl, cutoff):
    def kc(x):
        c = cnt.get(x, 0)
        if dbl and rc(x) != x:
            c += cnt.get(rc(x), 0)
        return c

    cur = set(kmers)
    for _ in range(2):
        for c in nodes(cur, arcs, k, dbl):
            if sum(kc(x) for x in c) // len(c) < cutoff:
                for x in c:
                    cur.discard(x)
                    if dbl:
                        cur.discard(rc(x))
    return cur


def rnd(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def case(rng):
    k = rng.choice([5, 7, 9, 11, 13])
    glen = rng.randint(50, 160)
    g = rnd(glen, rng)
    if rng.random() < 0.6:  # repeat
        rl = rng.randint(k, k + 8)
        r = rnd(rl, rng)
        p1 = rng.randint(0, glen // 2)
        p2 = rng.randint(glen // 2, glen - rl)
        g = g[:p1] + r + g[p1 + rl:p2] + r + g[p2 + rl:]
    mode = rng.choice(["exact", "short", "mixed"])
    n = rng.randint(max(4, glen // 6), glen // 2 + 6)
    reads = []
    for _ in range(n):
        if mode == "exact":
            L = k
        elif mode == "short":
            L = rng.randint(k, k + 3)
        else:
            L = rng.choice([k, k + 1, rng.randint(k, 3 * k)])
        L = min(L, glen)
        p = rng.randint(0, glen - L)
        s = g[p:p + L]
        if rng.random() < 0.08:
            q = rng.randrange(L)
            s = s[:q] + rng.choice("ACGT".replace(s[q], "")) + s[q + 1:]
        if rng.random() < 0.5:
            s = rc(s)
        reads.append(s)
    if rng.random() < 0.15:
        reads += [reads[rng.randrange(len(reads))] for _ in range(rng.randint(1, 6))]
    dbl = rng.random() < 0.8
    cut = rng.choice([0, 0, 0, 2, 3]) 
    kmers, arcs, cnt = graph(reads, k, dbl)
    if cut:
        kmers = cov_cut(kmers, arcs, cnt, k, dbl, cut)
    got = sorted(contigs(kmers, k, arcs, dbl))
    return {"k": k, "dbl": dbl, "cut": cut, "reads": reads, "contigs": got}


if __name__ == "__main__":
    n, seed = int(sys.argv[1]), int(sys.argv[2])
    rng = random.Random(seed)
    for _ in range(n):
        print(json.dumps(case(rng)))
