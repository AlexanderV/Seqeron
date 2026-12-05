"""B10 R1-WP22 A11-2 oracle: translated protein marker search vs real NCBI BLAST+ tblastn 2.12.0 and Biopython.

Cases: random protein marker, assembly of random contigs with a planted back-translated, mutated copy of the marker
(forward or reverse strand, optional indel). Expected values come from `tblastn -comp_based_stats 0 -seg no`
(Karlin-Altschul BLOSUM62 11/1 statistics, no composition adjustment, no sum statistics: default tblastn links
consistent HSPs of one subject and reports a smaller combined E-value) - the best HSP: raw score, bit score, E-value,
1-based subject coordinates, identities, alignment length; plus Biopython PairwiseAligner BLOSUM62 local score
(open_gap_score -12, extend_gap_score -1 = BLAST gap existence 11 + k*1) against the HSP's frame translation window.
Usage: tblastn_protein_oracle.py OUT.jsonl SEED N   (writes cases; needs blast+ installed)."""
import json, random, subprocess, sys, tempfile, os
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Seq import Seq

AA = "ACDEFGHIKLMNPQRSTVWY"
CODON = {}
from Bio.Data import CodonTable
for c, a in CodonTable.unambiguous_dna_by_id[1].forward_table.items():
    CODON.setdefault(a, []).append(c)

def aligner():
    a = PairwiseAligner()
    a.substitution_matrix = substitution_matrices.load("BLOSUM62")
    a.mode = "local"
    a.open_gap_score = -12
    a.extend_gap_score = -1
    return a

def mutate(prot, rng, rate, indel):
    out = []
    for ch in prot:
        out.append(rng.choice(AA) if rng.random() < rate else ch)
    s = "".join(out)
    if indel and len(s) > 40:
        p = rng.randrange(10, len(s) - 20)
        s = s[:p] + s[p + rng.randint(1, 4):] if rng.random() < 0.5 else s[:p] + "".join(rng.choice(AA) for _ in range(rng.randint(1, 4))) + s[p:]
    return s

def revcomp(s):
    return str(Seq(s).reverse_complement())

def make_case(rng):
    m = rng.randint(60, 220)
    marker = "".join(rng.choice(AA) for _ in range(m))
    rate = rng.choice([0.0, 0.1, 0.25, 0.4])
    planted = mutate(marker, rng, rate, rng.random() < 0.5)
    dna = "".join(rng.choice(CODON[a]) for a in planted)
    if rng.random() < 0.5:
        dna = revcomp(dna)
    contigs = []
    k = rng.randint(1, 3)
    host = rng.randrange(k)
    for i in range(k):
        left = "".join(rng.choice("ACGT") for _ in range(rng.randint(30, 400)))
        right = "".join(rng.choice("ACGT") for _ in range(rng.randint(30, 400)))
        contigs.append((f"c{i}", left + dna + right if i == host else left + right))
    return marker, contigs

def run_tblastn(marker, contigs, d):
    fa, qa, db = os.path.join(d, "s.fa"), os.path.join(d, "q.fa"), os.path.join(d, "db")
    open(fa, "w").write("".join(f">{i}\n{s}\n" for i, s in contigs))
    open(qa, "w").write(f">q\n{marker}\n")
    subprocess.run(["makeblastdb", "-in", fa, "-dbtype", "nucl", "-out", db], check=True, capture_output=True)
    out = subprocess.run(["tblastn", "-query", qa, "-db", db, "-comp_based_stats", "0", "-seg", "no", "-evalue", "10", "-sum_stats", "false",
                          "-outfmt", "6 sseqid qstart qend sstart send score bitscore evalue nident length"],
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
    al = aligner()
    cases = []
    with tempfile.TemporaryDirectory() as d:
        while len(cases) < n:
            marker, contigs = make_case(rng)
            hsps = run_tblastn(marker, contigs, d)
            if not hsps:
                continue
            best = max(hsps, key=lambda h: h["score"])
            # Biopython: best local BLOSUM62 score of the marker vs the six-frame translations (whole contig, '*' = -4)
            seq = dict(contigs)[best["sseqid"]]
            bp = 0
            for strand in (seq, revcomp(seq)):
                for off in range(3):
                    sub = str(Seq(strand[off:len(strand) - ((len(strand) - off) % 3)]).translate())
                    bp = max(bp, int(al.score(marker, sub)))
            cases.append(dict(marker=marker, contigs=contigs, best=best, nhsp=len(hsps), biopython_best_score=bp))
    with open(out, "w") as fh:
        for c in cases:
            fh.write(json.dumps(c) + "\n")

main()
