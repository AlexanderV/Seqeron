"""B10 R3-WP7 (A20-10 remainder) oracle: composition-biased tblastn cases for -comp_based_stats 0/1/2/3.

Biased marker/subject composition (a few residues carry 40-70 % of the sequence, or low-complexity runs), planted homologs with
substitutions drawn from the same biased distribution, decoy contigs back-translated from unrelated proteins of the same bias,
1-3 contigs, either strand.  Every case is run with real BLAST+ tblastn `-seg no -evalue 10 -comp_based_stats {0,1,2,3}`
(keys cbs0..cbs3; cbs2 is the tblastn default; cbs0_nosum = cbs0 with -sum_stats false, added in R3-WP11) and records every HSP
(sseqid qstart qend sstart send score bitscore evalue nident length).
Usage: tblastn_cbs_oracle.py OUT.jsonl SEED N   (needs blast+ on PATH and Biopython)."""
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

def biased_protein(rng, n, favoured, strength, runs):
    out = []
    while len(out) < n:
        if runs and rng.random() < 0.04:
            out.extend(rng.choice(favoured) * rng.randint(4, 12))
        elif rng.random() < strength:
            out.append(rng.choice(favoured))
        else:
            out.append(rng.choice(AA))
    return "".join(out[:n])

def mutate(rng, seg, sub, favoured, strength):
    return "".join((rng.choice(favoured) if rng.random() < strength else rng.choice(AA)) if rng.random() < sub else ch for ch in seg)

def make_case(rng):
    m = rng.randint(80, 240)
    favoured = rng.sample(AA, rng.choice([3, 4, 5, 6]))
    strength = rng.choice([0.4, 0.55, 0.7])
    runs = rng.random() < 0.4
    marker = biased_protein(rng, m, favoured, strength, runs)
    kind = rng.choice(["homolog", "homolog", "decoy", "partial"])
    k = rng.randint(1, 3)
    contigs = []
    host = rng.randrange(k)
    for i in range(k):
        parts = [rnd(rng, rng.randint(30, 200))]
        if i == host and kind in ("homolog", "partial"):
            seg = marker if kind == "homolog" else marker[rng.randint(0, m // 3): rng.randint(2 * m // 3, m)]
            gene = back(rng, mutate(rng, seg, rng.choice([0.2, 0.35, 0.5]), favoured, strength))
            parts.append(revcomp(gene) if rng.random() < 0.5 else gene)
        else:
            gene = back(rng, biased_protein(rng, rng.randint(60, 220), favoured, strength, runs))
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
            # R3-WP11: the same -comp_based_stats 0 run with HSP sum statistics off (tblastn -sum_stats false) next to cbs0 (sum statistics on)
            res["cbs0_nosum"] = run(marker, contigs, d, ["-comp_based_stats", "0", "-sum_stats", "false"])
            if not any(res.values()):
                continue
            cases.append(dict(kind=kind, marker=marker, contigs=contigs, **res))
    with open(out, "w") as fh:
        for c in cases:
            fh.write(json.dumps(c) + "\n")

main()
