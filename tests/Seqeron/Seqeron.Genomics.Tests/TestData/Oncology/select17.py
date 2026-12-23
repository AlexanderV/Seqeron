"""Selects the cases of arriba_find_fusions_oracle.txt.gz from the output of run17.sh: greedily (new effects per byte) until every effect that occurs is covered.  An effect is a combination of the values
that decide a branch: per alignment the kind of fragment, exonic, strand and number of genes; per event the directions, strands and dummy genes, exonic and spliced sides, kinds of reads, predicted strands
and transcript start; and the results of the functions that have one value per case.  The case numbers on the command line are taken as well: boundary cases (a distance equal to its limit and the like), found by
comparing Arriba with variants of the C# code in which one condition was changed.
usage: run17.sh <arriba> <build> 0 1350 | python3 select17.py <out.txt.gz> [case ...]"""
import gzip, sys
cases, block = [], []
for line in sys.stdin:
    block.append(line)
    if line.startswith("ENDCASE"): cases.append(block); block = []
def effects(block):
    found, gene, kind, par, count = set(), {}, [], {}, 0
    for line in block:
        f = line.split()
        if f[0] == "FRAG": kind.append(("single" if f[2] == "1" else "split") if f[4] == "3" else "pair")
        elif f[0] == "GENE": gene[f[1]] = (f[5], f[7])
        elif f[0] == "PAR": par[f[1]] = int(f[2]); found.add(f[1]) if f[1] != "strandedness" else found.add((f[1], f[2]))
        elif f[0] == "STRANDED": found.add((f[0], f[1]))
        elif f[0] == "LENGTH": found.add((f[0], f[2], int(f[1]) > 100000 and f[2] == "1"))
        elif f[0] == "FSTAGE" and f[1] != "random": found |= {(f[1], x.split(":")[1]) for x in f[3:]}
        elif f[0] == "ANN":
            for i in range(2, len(f), 3): found.add(("ANN", kind[int(f[1])], (i - 2) // 3, f[i], f[i + 1], min(3, f[i + 2].count(",") + 1), gene[f[i + 2].split(",")[0]][1]))
        elif f[0] == "FUS":
            count += 1; splits, mates = int(f[9]) + int(f[10]), int(f[11]); known = (gene[f[1]], gene[f[2]])
            found.add(("FUS", f[7], f[8], known, f[14], f[15], f[19], f[20])); found.add(("spliced", f[7], f[8], f[12], f[13], known[0][0], known[1][0], f[19]))
            found.add(("strands", f[21:], f[7] == f[8], splits > 0, mates > 0).__repr__()); found.add(("filter", f[18]))
            if max(int(f[9]), int(f[10]), mates) == par["subsampling_threshold"]: found.add(("subsampled", mates == par["subsampling_threshold"]))
        elif f[0] == "MARGINAL": found.add((f[0], "1" in "".join(f[2:])))
    return found | {("events", count > 127)}
effect = [effects(c) for c in cases]
size = [len(gzip.compress("".join(c).encode())) for c in cases]
chosen = [i for i in range(len(cases)) if cases[i][0].split()[1] in sys.argv[2:]]
missing = set().union(*effect) - set().union(*(effect[i] for i in chosen))
while missing:
    best = max((i for i in range(len(cases)) if i not in chosen), key=lambda i: len(effect[i] & missing) / size[i])
    chosen.append(best); missing -= effect[best]
header = "# Arriba v2.5.1 (suhrig/arriba 02bfd7d), from GTF file and chimeric alignments to events on random cases: run17.sh compiles the unmodified sources with harness17.cpp (format there), select17.py chose the cases.\n"
with open(sys.argv[1], "wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as g:
    g.write(header.encode())
    for i in sorted(chosen): g.write("".join(cases[i]).encode())
print(len(chosen), "cases,", len(set().union(*effect)), "effects,", sum(size[i] for i in chosen), "bytes")
