"""B10 R3-WP12 oracle: tblastn -comp_based_stats 0/1/2/3 on UNBIASED and near-identical cases (complements tblastn_cbs_oracle.py, which is biased).

Marker = random protein with the Robinson-Robinson composition (kind 'plain') or with a mild bias (kind 'mild'); the contig carries the marker
back-translated with 0 / 2 / 10 / 30 / 50 % substitutions, optional indels and optional decoy genes; near-identical copies (0-5 % substitutions) exercise
s_TestNearIdentical (SEG is skipped for the subject window).  Real tblastn `-seg no -evalue 10 -comp_based_stats {0,1,2,3}`; every HSP is recorded
(sseqid qstart qend sstart send score bitscore evalue nident length) under keys cbs0..cbs3.
Usage: tblastn_cbs_oracle2.py OUT.jsonl SEED N   (needs blast+ on PATH and Biopython)."""
import json, random, subprocess, sys, tempfile, os
from Bio.Seq import Seq
from Bio.Data import CodonTable

AA = "ACDEFGHIKLMNPQRSTVWY"
ROB = dict(A=78.05, C=19.25, D=53.64, E=62.95, F=38.56, G=73.77, H=21.99, I=51.42, K=57.44, L=90.19,
           M=22.43, N=44.87, P=52.03, Q=42.64, R=51.29, S=71.20, T=58.41, V=64.41, W=13.30, Y=32.16)
CODON = {}
for c, a in CodonTable.unambiguous_dna_by_id[1].forward_table.items():
    CODON.setdefault(a, []).append(c)

def revcomp(s): return str(Seq(s).reverse_complement())
def rnd(rng, n): return "".join(rng.choice("ACGT") for _ in range(n))
def back(rng, prot): return "".join(rng.choice(CODON[a]) for a in prot)
def protein(rng, n, bias=None):
    w = dict(ROB)
    if bias:
        for a in bias: w[a] *= 3
    return "".join(rng.choices(AA, weights=[w[a] for a in AA], k=n))

def mutate(rng, seg, sub, indel):
    out = []
    for ch in seg:
        r = rng.random()
        if r < sub: out.append(rng.choice(AA))
        elif r < sub + indel / 2: continue
        elif r < sub + indel: out.append(ch); out.append(rng.choice(AA))
        else: out.append(ch)
    return "".join(out)

def make_case(rng):
    kind = rng.choice(["plain", "plain", "mild"])
    m = rng.randint(70, 300)
    bias = rng.sample(AA, 2) if kind == "mild" else None
    marker = protein(rng, m, bias)
    sub = rng.choice([0.0, 0.0, 0.02, 0.05, 0.1, 0.3, 0.5])
    indel = rng.choice([0.0, 0.0, 0.01, 0.03])
    partial = rng.random() < 0.3
    seg = marker[rng.randint(0, m // 3): rng.randint(2 * m // 3, m)] if partial else marker
    contigs = []
    k = rng.randint(1, 3)
    host = rng.randrange(k)
    for i in range(k):
        parts = [rnd(rng, rng.randint(30, 200))]
        if i == host:
            gene = back(rng, mutate(rng, seg, sub, indel))
        else:
            gene = back(rng, protein(rng, rng.randint(60, 220), bias))
        parts.append(revcomp(gene) if rng.random() < 0.5 else gene)
        parts.append(rnd(rng, rng.randint(30, 200)))
        contigs.append((f"c{i}", "".join(parts)))
    return kind, marker, contigs

FMT = "6 sseqid qstart qend sstart send score bitscore evalue nident length"

def run(marker, contigs, d, extra):
    fa, qa, db = os.path.join(d, "s.fa"), os.path.join(d, "q.fa"), os.path.join(d, "db")
    open(fa, "w").write("".join(f">{i}\n{s}\n" for i, s in contigs))
    open(qa, "w").write(f">q\n{marker}\n")
    subprocess.run(["makeblastdb", "-in", fa, "-dbtype", "nucl", "-out", db], check=True, capture_output=True)
    out = subprocess.run(["tblastn", "-query", qa, "-db", db, "-evalue", "10", "-seg", "no", "-outfmt", FMT] + extra,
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
            res = {f"cbs{c}": run(marker, contigs, d, ["-comp_based_stats", str(c)]) for c in range(4)}
            if not any(res.values()):
                continue
            cases.append(dict(kind=kind, marker=marker, contigs=contigs, **res))
    with open(out, "w") as fh:
        for c in cases:
            fh.write(json.dumps(c) + "\n")

main()
