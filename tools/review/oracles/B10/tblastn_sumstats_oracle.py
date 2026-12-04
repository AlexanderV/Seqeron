"""B10 R3-WP4a (A20-10) oracle: tblastn HSP sum statistics (BLAST_LinkHsps / BLAST_UnevenGapSumE) vs real NCBI BLAST+ 2.12.0.

Cases: random protein marker, 1-3 contigs, one contig carries a planted multi-exon gene (2-3 exons back-translated from
consecutive marker segments separated by random introns of 15-150 nt and optional skipped/overlapping marker residues,
forward or reverse strand) or a single-exon copy. For every case tblastn is run three times with
`-comp_based_stats 0 -seg no -evalue 10` and `-sum_stats true` (the tblastn default), `-sum_stats false`
(plain, per-HSP Spouge E-values) and the real default flags (`-comp_based_stats 2`, recorded for the report only).
Each run records every HSP (sseqid qstart qend sstart send score bitscore evalue nident length).
Usage: tblastn_sumstats_oracle.py OUT.jsonl SEED N  (needs blast+ on PATH and Biopython)."""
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

def make_case(rng):
    m = rng.randint(80, 240)
    marker = "".join(rng.choice(AA) for _ in range(m))
    nex = rng.choice([1, 2, 2, 3])
    cuts = sorted(rng.sample(range(25, m - 25), nex - 1)) if nex > 1 else []
    bounds = [0] + cuts + [m]
    parts = []
    for i in range(nex):
        lo, hi = bounds[i], bounds[i + 1]
        if i > 0:
            lo += rng.randint(-4, 6)  # overlap (<=4) or skipped residues (<=6) in the query
        seg = marker[lo:hi]
        rate = rng.choice([0.0, 0.0, 0.1, 0.2])
        seg = "".join(rng.choice(AA) if rng.random() < rate else ch for ch in seg)
        parts.append("".join(rng.choice(CODON[a]) for a in seg))
    gene = parts[0]
    for p in parts[1:]:
        gene += rnd(rng, rng.randint(15, 150)) + p
    if rng.random() < 0.5:
        gene = revcomp(gene)
    k = rng.randint(1, 3)
    host = rng.randrange(k)
    contigs = []
    for i in range(k):
        left, right = rnd(rng, rng.randint(30, 300)), rnd(rng, rng.randint(30, 300))
        contigs.append((f"c{i}", left + gene + right if i == host else left + right))
    return marker, contigs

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
            marker, contigs = make_case(rng)
            base = ["-comp_based_stats", "0", "-seg", "no"]
            on = run(marker, contigs, d, base + ["-sum_stats", "true"])
            if not on:
                continue
            off = run(marker, contigs, d, base + ["-sum_stats", "false"])
            dflt = run(marker, contigs, d, [])
            cases.append(dict(marker=marker, contigs=contigs, sum_on=on, sum_off=off, defaults=dflt))
    with open(out, "w") as fh:
        for c in cases:
            fh.write(json.dumps(c) + "\n")

main()
