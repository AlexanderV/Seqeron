"""Selects the cases of arriba_output_oracle.txt.gz from the output of `run18.sh ... rows`: the cases that the command line names (below 2000000: only what "rows" adds, because the input is in
arriba_pipeline_oracle.txt.gz) and, among those from 2000000 on, as many as are needed (greedily: new effects per byte) until every effect that occurs is covered.  An effect is a value of a column of the output
files, or a kind of value: the control characters of the transcript, the shape of the peptide, of the gene names and of the lists.  The state of the program between reading and writing is left out.
A case that comes twice on the standard input (from the unmodified program and from the variant that visits isoforms by transcript id) is used only if both texts are the same.
A case with a plus sign (+2000142) is added after the selection and does not change it.
usage: run18.sh <arriba> <htslib> <hat-trie> <build> 2000000 500 rows | python3 select19.py <out.txt.gz> [[+]case ...]"""
import gzip, hashlib, re, sys
LEFT_OUT = ("FRAG", "FRAGS", "COV", "FUS", "LIST", "DUMMY", "READS", "PAR", "NAMES")
sys.stdin.reconfigure(errors="surrogateescape")
wanted, added, seen, block, text_hash = [int(x) for x in sys.argv[2:] if x[0] != "+"], [int(x) for x in sys.argv[2:] if x[0] == "+"], {}, [], hashlib.sha256()
for line in sys.stdin:
    text_hash.update(line.encode(errors="surrogateescape"))
    if line.split(" ", 1)[0] not in LEFT_OUT: block.append(line)
    if line.startswith("ENDCASE"): seen.setdefault(int(block[0].split()[1]), []).append((text_hash.digest(), block)); block, text_hash = [], hashlib.sha256()
cases = [runs[0][1] for n, runs in sorted(seen.items()) if (n >= 2000000 or n in wanted + added) and all(r[0] == runs[0][0] for r in runs)]
def effects(block):
    found, options, header, viral = set(), [l.split()[1] for l in block if l.startswith("ARG -")], None, {}
    gaps = "-I" in options
    for line in block:
        kind = line.split(" ", 1)[0]
        if kind in ("ABORT", "ERR") and "WARNING" not in line: found.add((kind, re.sub(r"\d+", "", line)))
        if kind == "SAM" and not line.startswith("SAM @"):
            f = line.split("\t")
            if int(f[1]) & 0x903 == 3: viral.setdefault(f[0], set()).add("_" in f[2])
        if kind not in ("ROW", "DROW"): continue
        row = line[len(kind) + 1:].rstrip("\n").split("\t")
        if row[0].startswith("#"): header = [row[0][1:]] + row[1:]; continue
        r = dict(zip(header, row)); transcript, peptide = r["fusion_transcript"], r["peptide_sequence"]
        for name in ("site1", "site2", "type", "confidence", "reading_frame", "strand1(gene/fusion)", "strand2(gene/fusion)"): found.add((name, r[name]))
        found.add(("joined", r["type"].split("/")[0], r["strand1(gene/fusion)"][0], r["strand2(gene/fusion)"][0], r["direction1"], r["direction2"]))
        for name in ("transcript_id1", "transcript_id2", "coverage1", "coverage2", "closest_genomic_breakpoint1", "gene_id1", "gene_id2"): found.add((name, r[name] == "."))
        for name in ("gene1", "gene2"): found.add((name, re.sub(r"\w+", "N", r[name])[:9]))
        found |= {("tag", t) for t in r["tags"].split(",")} | {("tags", r["tags"].count(",") > 0)} | {("filter", re.sub(r"\(.*", "", t)) for t in r["filters"].split(",")}
        found.add(("domains", *(min(2, d.count("%")) for d in r["retained_protein_domains"].split("|"))))
        parts = transcript.split("|")
        found |= {("transcript", len(parts), i, c) for i, p in enumerate(parts) for c in re.findall(r"\.\.\.|___|[][()^$?-]|[acgt]", p)}
        found |= {("around the gaps", gaps, m) for m in re.findall(r"[|)]?(?:\.\.\.|___)+[|(]?", transcript)}
        found |= {("peptide", len(peptide.split("|")), i, bool(re.search("[A-Z]", p)), bool(re.search("[a-z]", p))) for i, p in enumerate(peptide.split("|"))} | {("peptide", gaps, c) for c in "*?" if c in peptide}
        found |= {("reads", r["read_identifiers"] == "."), ("names", "R:7" in r["read_identifiers"])}
    found |= {("proper pair", len(v)) for v in viral.values()}
    return found
number = [int(c[0].split()[1]) for c in cases]
effect = [effects(c) for c in cases]
def text(i): return "".join(l for l in cases[i] if number[i] >= 2000000 or l.split(" ", 1)[0] in ("CASE", "TAG", "DOMAIN", "ABORT", "ROW", "DROW", "ENDCASE\n") or l in ("ARG -X\n", "ARG -I\n")).encode(errors="surrogateescape")
size = [len(gzip.compress(text(i))) for i in range(len(cases))]
pool = [i for i in range(len(cases)) if number[i] not in added]
chosen = [i for i in pool if number[i] in wanted]
missing = set().union(*(effect[i] for i in pool)) - set().union(set(), *(effect[i] for i in chosen))
while missing:
    best = max((i for i in pool if i not in chosen), key=lambda i: len(effect[i] & missing) / size[i])
    chosen.append(best); missing -= effect[best]
for i in sorted(chosen, key=lambda i: -size[i]): # those that the others make superfluous
    if number[i] not in wanted and effect[i] <= set().union(*(effect[k] for k in chosen if k != i)): chosen.remove(i)
chosen += [i for i in range(len(cases)) if number[i] in added]
header = "# Arriba v2.5.1 (suhrig/arriba 02bfd7d), the two output files for random SAM files: run18.sh ... rows compiles the unmodified sources with harness18.cpp (format there), select19.py chose the cases.\n"
with open(sys.argv[1], "wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as g:
    g.write(header.encode())
    for i in sorted(chosen, key=lambda i: number[i]): g.write(text(i))
print(len(chosen), "cases,", len(set().union(*effect)), "effects,", sum(size[i] for i in chosen), "bytes:", *(f"{number[i]}:{size[i]}" for i in sorted(chosen, key=lambda i: number[i])))
