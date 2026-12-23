"""Selects the cases of arriba_chain_oracle.txt.gz from the output of run15.sh: greedily (new effects per byte) until every effect that occurs is covered, then the cases with the most
merged read lists, up to the wanted number.  An effect is a stage together with a filter it sets on a fragment or an event, or a stage that recovers an event.
usage: run15.sh <arriba> <build> 0 400 small | python3 select15.py <number of cases> <out.txt.gz>"""
import gzip, sys
wanted, out = int(sys.argv[1]), sys.argv[2]
cases, block = [], []
for line in sys.stdin:
    if line.startswith("#"): continue
    block.append(line)
    if line.startswith("ENDCASE"): cases.append(block); block = []
def effects(block):
    found, state, stage = set(), {}, None
    for line in block:
        f = line.split()
        if f[0] == "FSTAGE": found |= {(f[1], "read", x.split(":")[1]) for x in f[3:]}
        elif f[0] == "FUS": state[f[1]] = f[19]
        elif f[0] == "ESTAGE": stage = f[1]
        elif f[0] == "S":
            if f[2] != state[f[1]]: found.add((stage, "event", f[2] if state[f[1]] == "0" or f[2] != "0" else "recovered"))
            state[f[1]] = f[2]
        elif f[0] == "R": found |= {(stage, "read", x.split(":")[1]) for x in f[1:]}
        elif f[0] == "LEND": found.add(("merge_adjacent", "lists", ""))
    return found
effect = [effects(c) for c in cases]
size = [len(gzip.compress("".join(c).encode())) for c in cases]
missing, chosen = set().union(*effect), []
while missing:
    best = max((i for i in range(len(cases)) if i not in chosen), key=lambda i: len(effect[i] & missing) / size[i])
    chosen.append(best); missing -= effect[best]
merged = sorted(range(len(cases)), key=lambda i: -sum(l.startswith("LEND") for l in cases[i]))
chosen += [i for i in merged if i not in chosen][:max(0, wanted - len(chosen))]
header = ("# Arriba v2.5.1 (suhrig/arriba 02bfd7d), all stages of main() in their order on random cases: run15.sh compiles the unmodified sources with harness15.cpp (format there), select15.py chose the cases.\n")
with open(out, "wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as g:
    g.write(header.encode())
    for i in sorted(chosen): g.write("".join(cases[i]).encode())
print(len(chosen), "cases,", len(set().union(*effect)), "effects,", sum(size[i] for i in chosen), "bytes")
