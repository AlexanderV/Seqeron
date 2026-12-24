#!/usr/bin/env python3
"""B19 CHROM-HOR-001 oracle for AnnotateHigherOrderRepeats: hierarchical tandem repeat mining written from the text and
the pseudocode (Algorithm 1 and 2) of Gao et al. 2023, Genome Biol 24:58, Additional file 1 (CC BY 4.0). The HiCAT program
(GPL-2.0) is neither used nor read. Types: networkx louvain_communities on the graph of monomers with
1 - edit distance / longer length above the threshold (edlib).

  hor_mining_oracle.py AlphaSatelliteFamilyReference.fasta chm13_v2_censat_slices.fasta   expected values of the unit tests
  hor_mining_oracle.py --table 13059_2023_2900_MOESM5_ESM.xlsx library_output.txt         published repeat numbers

library_output.txt: lines "## chrN" followed by "L<unit length> n=<repeats> ... unit=<types joined by _>" per HOR.
"""
import re
import sys
from collections import Counter


def smallest_rotation(unit):
    return min(tuple(unit[k:] + unit[:k]) for k in range(len(unit)))


def monomer_types(monomers, threshold):
    import edlib
    import networkx as nx
    nodes = list(dict.fromkeys(monomers))
    graph = nx.Graph()
    graph.add_nodes_from(range(len(nodes)))
    for i, a in enumerate(nodes):
        for j in range(i):
            if 1 - edlib.align(a, nodes[j])["editDistance"] / max(len(a), len(nodes[j])) > threshold:
                graph.add_edge(i, j)
    of = {n: k for k, c in enumerate(nx.community.louvain_communities(graph, seed=1)) for n in c}
    number = {}
    return [number.setdefault(of[nodes.index(m)], len(number) + 1) for m in monomers]


def tandem_repeats(seq, unit):
    """Algorithm 2: maximal ranges of whole units; ranges of the same unit length may overlap."""
    same = [i for i in range(len(seq) - unit) if seq[i] == seq[i + unit]]
    ranges, start = [], None
    for k, i in enumerate(same):
        start = i if start is None else start
        if k + 1 == len(same) or same[k + 1] != i + 1:
            ranges.append((start, i + 1 + unit))
            start = None
    return ranges


def mine(types, longest=40):
    """Algorithm 1. Items are (type, original indexes covered, id of the repeat or None)."""
    items = [(t, [i], None) for i, t in enumerate(types)]
    all_layer, top = [], {}
    unit = 1
    while unit <= min(longest, len(items) // 2):
        saved = []
        for s, e in tandem_repeats([x[0] for x in items], unit):
            if saved:
                s = max(s, saved[-1][1])
            ids = [x[2] for x in items]
            while s < e and s > 0 and ids[s] is not None and ids[s] == ids[s - 1]:
                s += 1                                   # partial overlap on the left
            e = s + max(0, e - s) // unit * unit
            while e - s >= 2 * unit and e < len(ids) and ids[e] is not None and ids[e] == ids[e - 1]:
                e -= unit                                # partial overlap on the right
            if e - s < 2 * unit or (ids[s] is not None and ids[s] == ids[e - 1]):
                continue                                 # nothing left, or part of a known repeat
            saved.append((s, e))
        if not saved:
            unit += 1
            continue
        for s, e in reversed(saved):
            copies = [[i for x in items[k:k + unit] for i in x[1]] for k in range(s, e, unit)]
            number = len(all_layer)
            all_layer.append(([x[0] for x in items[s:s + unit]], items[s:e], copies))
            for x in items[s:e]:
                top.pop(x[2], None)
            top[number] = copies
            block = [(t, list(i), number) for t, i, _ in items[s:s + unit]]
            block[-1][1].extend(i for x in items[s + unit:e] for i in x[1])
            items[s:e] = block
        unit = 1
    return all_layer, [all_layer[k] for k in top]


def annotate(types):
    everything, top = mine(types)
    coverage = sum(len(c) for u, _, copies in top if len(u) > 1 for c in copies) / len(types)
    hors = {}
    for unit, items, copies in everything:
        if len(unit) > 1:
            hors.setdefault(smallest_rotation(unit), []).append((unit, items, copies))
    rows = []
    for unit, runs in hors.items():
        n = sum(len(c) for _, _, c in runs)
        written = Counter()
        for u, items, _ in runs:
            shift = next(k for k in range(len(u)) if tuple(u[k:] + u[:k]) == unit)
            for k in range(shift, len(items) - len(u) + 1, len(u)):
                written[tuple(types[i] for x in items[k:k + len(u)] for i in x[1])] += 1
        most = max(written.values())
        rows.append((n * len(unit) / len(types), n, unit, min((c for c in written if written[c] == most), key=len)))
    return coverage, sorted(rows, key=lambda r: -r[0])


def cut_as_hicat(monomer):
    """The monomer rotated to the start of the alpha-satellite template published with HiCAT (AATCTGCAAGTGGACATTTGG...).
    The site is matched with the 21 bases before it, as in the D1 consensus of the library."""
    import edlib
    ends = edlib.align("TTTGAAACACTCTTTTTGTAGAATCTGCAAGTGGA", monomer * 2, mode="HW")["locations"]
    start = max(e for _, e in ends) + 1 - 14
    return (monomer * 2)[start % len(monomer):][:len(monomer)]


def slices(reference, fasta):
    from monomer_decomposition import aai, decompose, rc, read_fasta
    ref = [(name, cut_as_hicat(monomer)) for name, monomer in read_fasta(reference)]
    seqs = dict(ref)
    for name, s in read_fasta(fasta):
        mons = []
        for n, a, b in decompose(s, ref):
            piece = rc(s[a:b + 1]) if n.endswith("'") else s[a:b + 1]
            mons.append((piece, n.endswith("'"), aai(piece, seqs[n.rstrip("'")]) >= 65))
        good = [i for i, m in enumerate(mons) if m[2]]
        if not good:
            continue
        arr = mons[good[0]:good[-1] + 1]
        if 2 * sum(m[1] for m in arr) > len(arr):
            arr = arr[::-1]
        best = None
        for step in range(12):
            threshold = 94 + 0.5 * step
            types = monomer_types([m[0] for m in arr], threshold / 100)
            coverage, rows = annotate(types)
            if best is None or coverage > best[0]:
                best = (coverage, threshold, max(types), rows)
        print(f"{name:14} monomers {len(arr)} threshold {best[1]} types {best[2]} coverage {best[0]:.4f}")
        for score, n, unit, written in best[3][:3]:
            print(f"      {len(unit)}-mer x{n} score {score:.4f} unit {unit} canonical {written if written != unit else '='}")


def table(xlsx, output):
    import openpyxl
    published, chrom = {}, None
    for r in list(openpyxl.load_workbook(xlsx).active.iter_rows(values_only=True))[2:]:
        chrom = str(r[0]) if r[0] is not None else chrom
        if r[1]:
            published.setdefault(chrom, []).append((r[1], int(r[2]), int(r[4])))
    ours, chrom = {}, None
    for line in open(output):
        if line.startswith("##"):
            chrom = re.search(r"chr(\w+)", line)[1]
        else:
            m = re.search(r"L(\d+) n=(\d+)", line)
            ours.setdefault(chrom, []).append((int(m[1]), int(m[2])))
    for c in ours:
        found = "; ".join(f"{n} x{k}: {', '.join('x%d' % o[1] for o in ours[c] if o[0] == length) or '-'}"
                          for n, length, k in published.get(c, []))
        print(f"chr{c}: published: library | {found}")


if __name__ == "__main__":
    if sys.argv[1] == "--table":
        table(*sys.argv[2:4])
    else:
        slices(*sys.argv[1:3])
