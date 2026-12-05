#!/usr/bin/env python3
"""Independent oracle for ASSEMBLY-OLC-001 opt-in tip pruning (B10 R4-WP11b, A21-42).

Reference model: Langmead OLC notes p.26 ("error-induced dead-end branches should be pruned"); the precise rule is SGA `assemble`
(Simpson & Durbin 2012; Myers 2005): transitive reduction of the overlap graph (SGTransitiveReductionVisitor, fuzz 10), compaction of
the unbranched chains and SGTrimVisitor (unit with no edge at one end and spelled length < trimLengthThreshold = 300, up to 10 rounds).
Those two stages are taken from string_graph_oracle.py (a literal transcription of the SGA visitors, written without the C# code);
everything else here is written from scratch on plain Python strings: containment test, longest suffix-prefix overlap per ordered
pair, GREEDY edge selection (Blum et al. 1994: non-increasing overlap, out(u) = 0, in(v) = 0, no cycle, twin edges together) and the
column-wise majority consensus (Biopython dumb_consensus, threshold 0.5, tie -> N).

Usage (run with python3 -I): olc_tip_oracle.py <seed> <n> <out.jsonl>
JSONL line: {"reads":[...],"ds":bool,"minOverlap":L,"minTip":T,"contigs":[sorted contigs],"assembled":N,"pruned":[read indices],
             "noPrune":[sorted contigs without pruning]}
"""
import importlib.util
import json
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("sgo", os.path.join(HERE, "string_graph_oracle.py"))
sgo = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sgo)

COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


def longest_overlap(a, b, l):
    for k in range(min(len(a), len(b)) - 1, l - 1, -1):
        if a[-k:] == b[:k]:
            return k
    return 0


def contained(reads):
    for i, r in enumerate(reads):
        for j, h in enumerate(reads):
            if i != j and (r in h or rc(r) in h):
                return True
    return False


def consensus(rows):
    width = max(o + len(r) for r, o in rows)
    out = []
    for c in range(width):
        cnt = {}
        for r, o in rows:
            if o <= c < o + len(r):
                cnt[r[c - o]] = cnt.get(r[c - o], 0) + 1
        n = sum(cnt.values())
        mx = max(cnt.values())
        top = [x for x, v in cnt.items() if v == mx]
        out.append(top[0] if len(top) == 1 and mx / n >= 0.5 else "N")
    return "".join(out)


def greedy(reads, ds, l, dead):
    """reads: list of non-contained reads (in input order); dead: set of read indices removed from the layout."""
    S = 2 if ds else 1
    seqs = []
    for r in reads:
        seqs.append(r)
        if ds:
            seqs.append(rc(r))
    total = len(seqs)
    edges = []
    for u in range(total):
        for v in range(total):
            if u // S == v // S or u // S in dead or v // S in dead:
                continue
            k = longest_overlap(seqs[u], seqs[v], l)
            if k:
                edges.append((-k, u, v))
    edges.sort()
    succ, ovl, haspred = {}, {}, set()
    comp = list(range(len(reads)))

    def find(x):
        while comp[x] != x:
            x = comp[x]
        return x
    for nk, u, v in edges:
        if u in succ or v in haspred:
            continue
        ru, rv = find(u // S), find(v // S)
        if ru == rv:
            continue
        succ[u], ovl[u] = v, -nk
        haspred.add(v)
        if ds:
            succ[v ^ 1], ovl[v ^ 1] = u ^ 1, -nk
            haspred.add(u ^ 1)
        comp[rv] = ru
    visited, contigs, assembled = set(), [], 0
    for start in range(total):
        if start in haspred or start // S in visited or start // S in dead:
            continue
        rows, off, cur = [], 0, start
        while True:
            visited.add(cur // S)
            rows.append((seqs[cur], off))
            if cur not in succ:
                break
            off += len(seqs[cur]) - ovl[cur]
            cur = succ[cur]
        c = consensus(rows)
        contigs.append((min(c, rc(c)) if ds else c, len(rows)))
    return contigs


def pruned_reads(reads, ds, l, min_tip):
    S = 2 if ds else 1
    seqs = []
    for r in reads:
        seqs.append(r)
        if ds:
            seqs.append(rc(r))
    edges = []
    for u, a in enumerate(seqs):
        for v, b in enumerate(seqs):
            if u // S == v // S:
                continue
            k = longest_overlap(a, b, l)
            if k:
                edges.append([u, v, len(b) - k, k])
    keep = set(map(tuple, sgo.transitive_reduce(len(seqs), edges, 10, ds)))
    edges = [e for e in edges if (e[0], e[1]) in keep]
    opt = {"maxedges": 10 ** 9, "mintip": min_tip, "tiprounds": 10, "small": 0, "rounds": 0}
    removed, _, _ = sgo.cleanup(seqs, edges, [1] * len(reads), ds, opt)
    return set(removed)


def make_case(rng):
    while True:
        g = "".join(rng.choice("ACGT") for _ in range(rng.randint(150, 420)))
        ks = [g[i:i + 10] for i in range(len(g) - 9)]
        ks += [rc(k) for k in ks]
        if len(set(ks)) != len(ks):
            continue
        reads, starts, pos = [], set(), 0
        while pos < len(g):
            ln = rng.randint(25, 40)
            reads.append(g[pos:pos + ln])
            starts.add(pos)
            pos += rng.randint(max(ln - 20, 12), ln - 12)
        for _ in range(rng.randint(1, 5)):  # error-induced dead-end reads: an error within 8 bases of one end
            st = rng.randrange(len(g) - 30)
            if st in starts:
                continue
            ln = rng.randint(25, 40)
            r = list(g[st:st + ln])
            if len(r) < 25:
                continue
            p = rng.randrange(8) if rng.random() < 0.5 else len(r) - 1 - rng.randrange(8)
            r[p] = rng.choice([c for c in "ACGT" if c != r[p]])
            starts.add(st)
            reads.append("".join(r))
        ds = rng.random() < 0.5
        reads = [rc(r) if ds and rng.random() < 0.5 else r for r in reads]
        if contained(reads) or len(set(reads)) != len(reads):
            continue
        rng.shuffle(reads)
        return reads, ds


def main():
    seed, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    l = 12
    stats = {"cases": 0, "withPruned": 0, "changed": 0}
    with open(out, "w") as f:
        for _ in range(n):
            reads, ds = make_case(rng)
            min_tip = rng.choice([40, 80, 150, 300, 300])
            dead = pruned_reads(reads, ds, l, min_tip)
            base = sorted(c for c, _ in greedy(reads, ds, l, set()))
            res = greedy(reads, ds, l, dead)
            contigs = sorted(c for c, _ in res)
            stats["cases"] += 1
            stats["withPruned"] += bool(dead)
            stats["changed"] += contigs != base
            f.write(json.dumps({"reads": reads, "ds": ds, "minOverlap": l, "minTip": min_tip, "contigs": contigs,
                                "assembled": sum(k for _, k in res), "pruned": sorted(dead), "noPrune": base}) + "\n")
    print(stats)


if __name__ == "__main__":
    main()
