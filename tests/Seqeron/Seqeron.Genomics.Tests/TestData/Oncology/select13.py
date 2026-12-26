"""Selects the embedded cases from two runs of gen13.py on the same genes (random and LANDMARKS=1): the first random cases plus cases that cover every location pair AGFusion can assign to
two transcripts with start and stop codon (10 x 10: a 5' junction is never "CDS (end)", a 3' junction never "CDS (start)", model.py tests the UTRs first), isoform choices other than the largest isoform and in-frame results.  usage: select13.py <random dir> <landmark dir> <outdir>"""
import collections, os, random, shutil, sys
a, b, out = sys.argv[1:]; os.makedirs(out, exist_ok=True); rng = random.Random(13)
for f in ("genome.fa", "genes.gtf", "domains.gff3", "agf.gtf", "transcripts.fa"): shutil.copy(f"{a}/{f}", out)
size = collections.Counter(); feats = collections.defaultdict(set)
for l in open(f"{a}/agf.gtf"):
    f = l.split("\t")
    if f[2] != "gene": feats[f[8].split('transcript_id "')[1].split('"')[0]].add(f[2])
complete = {t for t, r in feats.items() if {"CDS", "start_codon", "stop_codon"} <= r}
for l in open(f"{a}/genes.gtf"):
    f = l.split("\t")
    if f[2] == "CDS": size[f[8].split('transcript_id "')[1].split('"')[0]] += int(f[4]) - int(f[3]) + 1
largest = {}
for t, n in size.items():
    g = t.split("x")[0]
    if not t.endswith("i"): largest[g] = max(largest.get(g, 0), n)
keep, rows = [], collections.defaultdict(list)
for tag, d in (("r", a), ("m", b)):
    cases = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(f"{d}/cases.tsv")}
    S, A = {}, collections.defaultdict(set)
    for l in open(f"{d}/sorted.txt"):
        f = l.rstrip("\n").split("\t")
        if f[0] == "S": S[f[1]] = f
        rows[tag + f[1]].append([f[0], tag + f[1]] + f[2:])
    for l in open(f"{d}/agf.txt"):
        f = l.rstrip("\n").split("\t")
        if f[4] != "ERROR": rows[tag + f[1]].append([f[0], tag + f[1]] + f[2:])
        if f[0] == "A" and f[4] not in ("ERROR", "outside") and f[2] in complete and f[3] in complete: A[f[1]].add((f[4], f[5]))
    small = lambda t: t != "." and size[t] < largest.get(t.split("x")[0], 0)
    want = list(cases)[:160] if tag == "r" else []
    pool = list(cases); rng.shuffle(pool)
    want += [c for c in pool if S[c][6] == "in-frame" and (small(S[c][4]) or small(S[c][5]))][:60]
    want += [c for c in pool if small(S[c][4]) or small(S[c][5])][:60]
    want += [c for c in pool if S[c][6] == "in-frame"][:25]
    seen = collections.Counter(p for c in set(want) for p in A[c]) + collections.Counter(p for _, _, ps in keep for p in ps)
    for c in pool:
        if any(seen[p] < 2 for p in A[c]): want.append(c); seen.update(A[c])
    keep += [(tag, cases[c], A[c]) for c in dict.fromkeys(want)]
open(f"{out}/cases.tsv", "w").write("".join("\t".join([t + c[0]] + c[1:]) + "\n" for t, c, _ in keep))
ids = [t + c[0] for t, c, _ in keep]
open(f"{out}/sorted.txt", "w").write("".join("\t".join(r) + "\n" for i in ids for r in rows[i] if r[0] not in "AC"))
open(f"{out}/agf.txt", "w").write("".join("\t".join(r) + "\n" for i in ids for r in rows[i] if r[0] in "AC"))
print(len(ids), "cases,", len({p for _, _, ps in keep for p in ps}), "location pairs")
