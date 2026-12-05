#!/usr/bin/env python3
"""Independent oracle for ASSEMBLY-STRINGGRAPH-001 (Myers string graph, transitive reduction).

Transcribed from the SGA source `src/StringGraph/SGVisitors.cpp` `SGTransitiveReductionVisitor::visit`
(Myers 2005 Algorithm 1 with fuzz; FUZZ is a parameter here) -- written independently of the C# port:
dict-based adjacency, edges of a vertex sorted by (overhang, target).

Usage (python3 -I):
  string_graph_oracle.py tr <seed> <n> <out.jsonl>   random string graphs + expected remaining edges
  string_graph_oracle.py genome <seed> <n> <out.jsonl>   error-free reads of a random genome (both strands)
                                                      + expected single canonical contig
JSONL line (tr):  {"nodes":N,"ds":bool,"fuzz":F,"edges":[[from,to,overhang,overlap],...],"keep":[[from,to],...]}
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


def main():
    mode, seed, n, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    rng = random.Random(seed)
    with open(out, "w") as fh:
        for i in range(n):
            if mode == "tr":
                c = random_graph_case(rng) if i % 2 == 0 else genome_graph_case(rng)
                c["keep"] = transitive_reduce(c["nodes"], c["edges"], c["fuzz"], c["ds"])
                fh.write(json.dumps(c) + "\n")
            else:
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
