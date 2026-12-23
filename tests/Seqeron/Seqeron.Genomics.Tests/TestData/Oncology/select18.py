"""Selects the cases of arriba_pipeline_oracle.txt.gz from the output of run18.sh: greedily (new effects per byte) until every effect that occurs is covered.  An effect is a combination of the values that
decide a branch: the errors and warnings of Arriba, its options and optional input files, the shapes of the chimeric reads, the final filters of reads and events, the stages that change the number of
events, confidences and genomic breakpoints.  The case numbers on the command line are taken as well: cases that tell Arriba from variants of the C# code in which one condition was changed.
usage: run18.sh <arriba> <htslib> <hat-trie> <build> 0 1000 | python3 select18.py <out.txt.gz> [case ...]"""
import gzip, re, sys
cases, block = [], []
for line in sys.stdin:
    block.append(line)
    if line.startswith("ENDCASE"): cases.append(block); block = []
def effects(block):
    found, stages, single, separate = set(), [], any(l.startswith("FRAG ") and l.split()[2] == "1" for l in block), any(l.startswith("CHIM") for l in block)
    found |= {("reads", single, separate)}
    for line in block:
        f = line.split()
        if f[0] == "ARG" and re.fullmatch("-[A-Za-z]", f[1]): found.add(f[1])
        elif f[0] == "ERR" and f[1] in ("ERROR:", "WARNING:"): found.add(re.sub(r"\d+|'.*?'", "", line))
        elif f[0] in ("BLACK", "KNOWN", "SV", "REPEAT"): found.add(f[0])
        elif f[0] == "SAM" and not f[1].startswith("@"):
            found |= {("tag", x[:4]) for x in f[12:]} | {("flag", b, separate) for b in range(12) if int(f[2]) >> b & 1}
        elif f[0] == "FRAG":
            a = [f[4 + 7 * i:11 + 7 * i] for i in range((len(f) - 4) // 7)]; kind = "ITD" if f[1].endswith("ITD") else "split" if len(a) == 3 else "pair"
            found |= {(kind, single, tuple(x[3] for x in a)), (kind, a[-1][0] == a[0][0]), (kind, f[3])} | {(kind, i, c) for i, x in enumerate(a) for c in re.sub(r"\d", "", x[5])}
        elif f[0] == "STAGE":
            if f[1] in ("mark_multimappers", "mark_genomic_support"): found.add((f[1], f[2] == "0"))
            else:
                if stages and f[1] != "find_fusions": found.add((f[1], (int(f[2]) > stages[-1]) - (int(f[2]) < stages[-1])))
                stages.append(int(f[2]))
        elif f[0] == "STRANDED": found.add((f[0], f[1], single))
        elif f[0] == "LENGTH": found.add((f[0], f[1] == "-"))
        elif f[0] == "READS" and len(f) > 1: found |= {("read", re.sub(r"\*.*", "", x)) for x in f[1].split(",")}
        elif f[0] == "FUS": found.add(("filter", f[18])); found.add(("confidence", f[19], f[18] == "0")); found.add(("genomic", f[21] != "-1", f[18] == "0"))
    return found
effect = [effects(c) for c in cases]
size = [len(gzip.compress("".join(c).encode())) for c in cases]
chosen = [i for i in range(len(cases)) if cases[i][0].split()[1] in sys.argv[2:]]
missing = set().union(*effect) - set().union(*(effect[i] for i in chosen))
while missing:
    best = max((i for i in range(len(cases)) if i not in chosen), key=lambda i: len(effect[i] & missing) / size[i])
    chosen.append(best); missing -= effect[best]
for i in sorted(chosen, key=lambda i: size[i]): # those that the others make superfluous
    if cases[i][0].split()[1] not in sys.argv[2:] and effect[i] <= set().union(*(effect[k] for k in chosen if k != i)): chosen.remove(i)
header = "# Arriba v2.5.1 (suhrig/arriba 02bfd7d), the whole program on random SAM files: run18.sh compiles the unmodified sources with harness18.cpp (format there), select18.py chose the cases.\n"
with open(sys.argv[1], "wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as g:
    g.write(header.encode())
    for i in sorted(chosen): g.write("".join(cases[i]).encode())
print(len(chosen), "cases,", len(set().union(*effect)), "effects,", sum(size[i] for i in chosen), "bytes:", *(cases[i][0].split()[1] for i in sorted(chosen)))
