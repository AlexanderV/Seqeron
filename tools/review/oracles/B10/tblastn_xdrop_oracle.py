"""B10 R3-WP6a (A20-10 remainder) oracle: tblastn HSP lists (X-drop pipeline) vs real NCBI BLAST+ 2.12.0 on NEW cases.

Scenarios: multi-exon spliced subjects (2-4 exons, random introns), tandem repeats of a marker segment, divergent
homologs (substitution rate 0.3-0.5 with short indels), and plain single-exon copies; 1-3 contigs, either strand.
Every case is run with `-comp_based_stats 0 -seg no -sum_stats true` and `-sum_stats false` ("on"/"off") and with
`-comp_based_stats 0 -seg no -evalue 10` defaults of the remaining flags; additionally the real default flags
(`-comp_based_stats 2`, recorded as "defaults"). Each run records every HSP
(sseqid qstart qend sstart send score bitscore evalue nident length).
Usage: tblastn_xdrop_oracle.py OUT.jsonl SEED N   (needs blast+ on PATH and Biopython)."""
import json, random, subprocess, sys, tempfile, os
from Bio.Seq import Seq
from Bio.Data import CodonTable

AA = "ACDEFGHIKLMNPQRSTVWY"
CODON = {}
for c, a in CodonTable.unambiguous_dna_by_id[1].forward_table.items():
    CODON.setdefault(a, []).append(c)

def revcomp(s):
    return str(Seq(s).reverse_complement())

def rnd(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))

def back(rng, prot):
    return "".join(rng.choice(CODON[a]) for a in prot)

def mutate(rng, seg, sub, indel):
    out = []
    for ch in seg:
        r = rng.random()
        if r < indel / 2:
            continue
        if r < indel:
            out.append(ch)
            out.extend(rng.choice(AA) for _ in range(rng.randint(1, 4)))
            continue
        out.append(rng.choice(AA) if rng.random() < sub else ch)
    return "".join(out)

def make_case(rng):
    m = rng.randint(90, 260)
    marker = "".join(rng.choice(AA) for _ in range(m))
    kind = rng.choice(["spliced", "spliced", "repeat", "divergent", "divergent", "single"])
    if kind == "spliced":
        nex = rng.choice([2, 3, 4])
        cuts = sorted(rng.sample(range(20, m - 20), nex - 1))
        bounds = [0] + cuts + [m]
        parts = []
        for i in range(nex):
            lo, hi = bounds[i], bounds[i + 1]
            if i > 0:
                lo += rng.randint(-6, 8)
            parts.append(back(rng, mutate(rng, marker[lo:hi], rng.choice([0.0, 0.1, 0.25]), 0.0)))
        gene = parts[0]
        for p in parts[1:]:
            gene += rnd(rng, rng.randint(12, 200)) + p
    elif kind == "repeat":
        lo = rng.randint(0, m // 2)
        hi = rng.randint(lo + 30, min(m, lo + 90))
        seg = marker[lo:hi]
        copies = rng.randint(2, 4)
        gene = ""
        for _ in range(copies):
            gene += back(rng, mutate(rng, seg, 0.1, 0.0)) + rnd(rng, rng.randint(0, 120))
        if rng.random() < 0.5:
            gene += back(rng, marker)
    elif kind == "divergent":
        gene = back(rng, mutate(rng, marker, rng.choice([0.3, 0.4, 0.5]), rng.choice([0.0, 0.03, 0.06])))
    else:
        gene = back(rng, marker)
    if rng.random() < 0.5:
        gene = revcomp(gene)
    k = rng.randint(1, 3)
    host = rng.randrange(k)
    contigs = []
    for i in range(k):
        left, right = rnd(rng, rng.randint(30, 300)), rnd(rng, rng.randint(30, 300))
        contigs.append((f"c{i}", left + gene + right if i == host else left + right))
    return kind, marker, contigs

FMT = "6 sseqid qstart qend sstart send score bitscore evalue nident length"

def run(marker, contigs, d, extra):
    fa, qa, db = os.path.join(d, "s.fa"), os.path.join(d, "q.fa"), os.path.join(d, "db")
    open(fa, "w").write("".join(f">{i}\n{s}\n" for i, s in contigs))
    open(qa, "w").write(f">q\n{marker}\n")
    subprocess.run(["makeblastdb", "-in", fa, "-dbtype", "nucl", "-out", db], check=True, capture_output=True)
    out = subprocess.run(["tblastn", "-query", qa, "-db", db, "-evalue", "10", "-outfmt", FMT] + extra,
                         check=True, capture_output=True, text=True).stdout.strip().splitlines()
    hsps = []
    for line in out:
        f = line.split("\t")
        hsps.append(dict(sseqid=f[0], qstart=int(f[1]), qend=int(f[2]), sstart=int(f[3]), send=int(f[4]), score=int(f[5]),
                         bitscore=float(f[6]), evalue=float(f[7]), nident=int(f[8]), length=int(f[9])))
    return hsps

def main():
    out, seed, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    rng = random.Random(seed)
    cases = []
    with tempfile.TemporaryDirectory() as d:
        while len(cases) < n:
            kind, marker, contigs = make_case(rng)
            base = ["-comp_based_stats", "0", "-seg", "no"]
            on = run(marker, contigs, d, base + ["-sum_stats", "true"])
            if not on:
                continue
            off = run(marker, contigs, d, base + ["-sum_stats", "false"])
            dflt = run(marker, contigs, d, [])
            cases.append(dict(kind=kind, marker=marker, contigs=contigs, sum_on=on, sum_off=off, defaults=dflt))
    with open(out, "w") as fh:
        for c in cases:
            fh.write(json.dumps(c) + "\n")

main()
