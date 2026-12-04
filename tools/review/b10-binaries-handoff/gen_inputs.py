#!/usr/bin/env python3
"""Deterministic inputs for the B10 binary-parity run (standard library only).

  gen_inputs.py musket  OUTDIR      reads + parameter table for Musket
  gen_inputs.py bowtie2 OUTDIR      reference + reads (mismatches, indels, junk ends, repeats) for Bowtie 2
  gen_inputs.py miniprot OUTDIR     genome with spliced genes + their proteins for miniprot
"""
import json, os, random, sys

CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, c in enumerate(_aa):
    CODON[_b[i // 16] + _b[(i // 4) % 4] + _b[i % 4]] = c
RC = str.maketrans("ACGT", "TGCA")

def rnd(r, n): return "".join(r.choice("ACGT") for _ in range(n))
def rc(s): return s.translate(RC)[::-1]
def mutate(r, s, sub=0.0):
    return "".join(r.choice([x for x in "ACGT" if x != c]) if r.random() < sub else c for c in s)

def musket(out):
    os.makedirs(out, exist_ok=True)
    cases = []
    for seed in range(1, 7):
        for k in (11, 15, 21):
            r = random.Random(seed * 100 + k)
            genome = rnd(r, 1500)
            reads = []
            for i in range(int(1500 * 30 / 60)):
                p = r.randrange(0, len(genome) - 60 + 1)
                s = genome[p:p + 60]
                if r.random() < 0.5: s = rc(s)
                reads.append(mutate(r, s, 0.01))
            name = f"musket_s{seed}_k{k}"
            with open(f"{out}/{name}.fq", "w") as f:
                for i, s in enumerate(reads):
                    f.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")
            cases.append({"name": name, "k": k, "reads": len(reads)})
    json.dump(cases, open(f"{out}/musket_cases.json", "w"), indent=1)

def bowtie2(out):
    os.makedirs(out, exist_ok=True)
    r = random.Random(20261204)
    ref = rnd(r, 3000)
    ref = ref[:1200] + ref[1000:1100] + ref[1200:]        # a 100 bp repeat -> second-best alignments (XS:i)
    open(f"{out}/ref.fa", "w").write(">ref\n" + ref + "\n")
    reads, meta = [], []
    for i in range(600):
        p = r.randrange(0, len(ref) - 100)
        s = ref[p:p + 100]
        kind = r.choice(["exact", "sub", "sub", "del", "ins", "junk", "repeat"])
        if kind == "sub": s = mutate(r, s, 0.04)
        elif kind == "del": q = r.randrange(20, 80); s = s[:q] + s[q + r.randint(1, 3):]
        elif kind == "ins": q = r.randrange(20, 80); s = s[:q] + rnd(r, r.randint(1, 3)) + s[q:]
        elif kind == "junk": s = rnd(r, 12) + s[12:88] + rnd(r, 12)
        elif kind == "repeat": p = r.randrange(1000, 1100 - 60); s = ref[p:p + 80]
        if r.random() < 0.5: s = rc(s)
        qual = "".join(chr(33 + r.choice([10, 20, 30, 40])) for _ in s)
        reads.append((f"r{i}_{kind}", s, qual))
    with open(f"{out}/reads.fq", "w") as f:
        for n, s, q in reads: f.write(f"@{n}\n{s}\n+\n{q}\n")

def miniprot(out):
    os.makedirs(out, exist_ok=True)
    r = random.Random(7)
    genome, prots, truth = "", [], []
    for g in range(6):
        nexon = r.choice([1, 2, 3, 4])
        exons = []
        for e in range(nexon):
            L = r.randrange(30, 90) // 3 * 3 + (0 if e == nexon - 1 else r.choice([0, 1, 2]))
            exons.append(rnd(r, L))
        cds = "ATG" + "".join(exons)
        cds += "TAA"
        cds = cds[:len(cds) // 3 * 3]
        # protein from the concatenated CDS; ensure no internal stop by re-rolling stops
        cdsl = [cds[i:i + 3] for i in range(0, len(cds) - 3, 3)]
        cdsl = [c if CODON[c] != "*" else "GCT" for c in cdsl]
        cds = "".join(cdsl) + "TAA"
        prot = "".join(CODON[c] for c in cdsl)
        # split CDS at random positions into exons, join with GT..AG introns
        cuts = sorted(r.sample(range(15, len(cds) - 15), nexon - 1)) if nexon > 1 else []
        parts, last = [], 0
        for c in cuts: parts.append(cds[last:c]); last = c
        parts.append(cds[last:])
        gene = parts[0]
        for p in parts[1:]:
            gene += "GT" + rnd(r, r.randrange(40, 120)) + "AG" + p
        strand = r.choice("+-")
        genome += rnd(r, r.randrange(200, 600)) + (gene if strand == "+" else rc(gene))
        prots.append(prot)
        truth.append({"gene": g, "strand": strand, "exons": len(parts)})
    genome += rnd(r, 300)
    open(f"{out}/genome.fa", "w").write(">chr\n" + genome + "\n")
    with open(f"{out}/proteins.fa", "w") as f:
        for i, p in enumerate(prots): f.write(f">p{i}\n{p}\n")
    json.dump(truth, open(f"{out}/truth.json", "w"), indent=1)

def cutadapt(out):
    """300 reads carrying a 3' adapter (with substitutions / partial overlaps), plus the same reads for 5' (-g) runs."""
    os.makedirs(out, exist_ok=True)
    r = random.Random(5)
    adapters = {"a1": "AGATCGGAAGAGC", "a2": "TGGAATTCTCGGGTGCCAAGG", "a3": "CTGTCTCTTATACACATCT"}
    cases = []
    with open(f"{out}/reads3.fq", "w") as f3, open(f"{out}/reads5.fq", "w") as f5:
        for i in range(300):
            name = r.choice(list(adapters)); ad = adapters[name]
            ins = rnd(r, r.randrange(15, 60))
            k = r.randrange(3, len(ad) + 1)
            piece = mutate(r, ad[:k], 0.08)
            s3 = ins + piece + rnd(r, r.randrange(0, 5)) if r.random() < 0.8 else ins
            s5 = (mutate(r, ad[len(ad) - k:], 0.08) + ins) if r.random() < 0.8 else ins
            q3 = "".join(chr(33 + r.choice([20, 30, 40])) for _ in s3)
            q5 = "".join(chr(33 + r.choice([20, 30, 40])) for _ in s5)
            f3.write(f"@r{i}_{name}\n{s3}\n+\n{q3}\n"); f5.write(f"@r{i}_{name}\n{s5}\n+\n{q5}\n")
            cases.append({"i": i, "adapter": name})
    json.dump({"adapters": adapters, "cases": cases}, open(f"{out}/cutadapt_cases.json", "w"), indent=1)

if __name__ == "__main__":
    {"musket": musket, "bowtie2": bowtie2, "miniprot": miniprot, "cutadapt": cutadapt}[sys.argv[1]](sys.argv[2])
