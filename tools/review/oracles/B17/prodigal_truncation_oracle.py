#!/usr/bin/env python3
"""Oracle for Prodigal's training truncation (read_seq_training, MAX_SEQ = 32,000,000; B17 WP27).

Reference: Prodigal 2.6.3 (`prodigal -m -n -p single`), which prints "<n> bp seq created, <gc> pct GC" after reading the
training input. FASTA inputs longer than 32 Mb are generated with random record layouts and line widths; the process is
terminated after that line. prodigal_truncation_driver.cs computes the same two numbers with ProdigalEngine.TrainingInput.

  prodigal_truncation_oracle.py <work dir> <cases> <seed>
  prodigal_truncation_oracle.py genes <work dir>   (gene calls after training on a 45 Mb input; driver: genes <fa> <tsv>)
The FASTA files are removed again; a case is kept as its recipe (lengths, width, block seed) in <work dir>/cases.tsv.
"""
import os
import random
import re
import subprocess
import sys
from pathlib import Path

LIMIT = 32_000_000 - 10_000


def block(seed):
    """A 4099-nt repeat unit, so that the driver can rebuild a record from the recipe."""
    state, out = seed, []
    for _ in range(4099):
        state = (state * 1103515245 + 12345) % (1 << 31)
        out.append("ACGT"[(state >> 16) % 4])
    return "".join(out)


def record(seed, length):
    unit = block(seed)
    return (unit * (length // len(unit) + 1))[:length]


def layout(rng, index):
    kind = index % 6
    if kind == 0:  # one record
        return [rng.randrange(32_000_000, 33_000_000)]
    if kind == 1:  # a header falls just below / above the limit
        first = LIMIT - rng.randrange(0, 30)
        return [first, rng.randrange(1000, 500_000), rng.randrange(1000, 500_000)]
    if kind == 2:  # a record ends just below the limit after several records
        lengths = [rng.randrange(1_000_000, 4_000_000) for _ in range(7)]
        lengths.append(LIMIT - sum(lengths) - 12 * len(lengths) + rng.randrange(-20, 20))
        lengths.append(rng.randrange(1000, 100_000))
        return [x for x in lengths if x > 0]
    if kind == 3:  # many small records
        lengths = []
        while sum(lengths) < 32_200_000:
            lengths.append(rng.randrange(50, 40_000))
        return lengths
    if kind == 4:  # not truncated
        return [rng.randrange(10_000_000, 15_000_000), rng.randrange(1000, 10_000_000)]
    return [rng.randrange(20_000_000, 31_000_000), rng.randrange(2_000_000, 6_000_000)]


def genome(path):
    """46 records, 45 Mb: high-GC genes (RBS AGGAGG) up to 32 Mb, then low-GC genes, so that the cut changes the model."""
    rng = random.Random(5)
    stops = ["TAA", "TAG", "TGA"]

    def codons(weights):
        cs = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in stops]
        return cs, [(weights[0] if c[2] in "GC" else weights[1]) * rng.random() for c in cs]

    def contig(n, table, rbs, spacer_gc):
        cs, w = table
        parts, length = [], 0
        while length < n:
            gene = rng.choice(["ATG"] * 8 + ["GTG", "TTG"]) + "".join(rng.choices(cs, w, k=rng.randrange(40, 400))) + rng.choice(stops)
            up = (rbs + "".join(rng.choices("ACGT", k=rng.randrange(4, 9)))) if rng.random() < 0.8 else ""
            inter = "".join(rng.choices("ACGT", weights=[1 - spacer_gc, spacer_gc, spacer_gc, 1 - spacer_gc], k=rng.randrange(5, 150)))
            g = inter + up + gene
            if rng.random() < 0.5:
                g = g[::-1].translate(str.maketrans("ACGT", "TGCA"))
            parts.append(g)
            length += len(g)
        return "".join(parts)[:n]

    hi, lo = codons((1.0, 0.2)), codons((0.15, 1.0))
    records = [contig(1_000_000, hi, "AGGAGG", 0.65) for _ in range(32)]
    records += [contig(1_000_000, lo, "TATAAT", 0.3) for _ in range(12)]
    records += [contig(200_000, hi, "AGGAGG", 0.65), contig(200_000, lo, "GGAG", 0.4)]
    with open(path, "w") as out:
        for i, s in enumerate(records):
            out.write(f">c{i}\n" + "\n".join(s[k:k + 70] for k in range(0, len(s), 70)) + "\n")


def genes(work):
    """Genes `prodigal -m -n -p single` predicts on the last six records of the 45 Mb input (model of the first 32 Mb)."""
    genome(work / "big.fa")
    subprocess.run(["prodigal", "-q", "-m", "-n", "-p", "single", "-i", str(work / "big.fa"), "-f", "gff", "-o", str(work / "ref.gff")],
                   check=True)
    rows = [l.split("\t") for l in open(work / "ref.gff") if not l.startswith("#")]
    chosen = ["\t".join([f[0], f[3], f[4], f[6]]) for f in rows if int(f[0][1:]) >= 40]
    (work / "ref.tsv").write_text("\n".join(chosen) + "\n")
    print(f"{len(chosen)} reference genes; {work / 'big.fa'} {work / 'ref.tsv'}")


def main():
    if sys.argv[1] == "genes":
        directory = Path(sys.argv[2])
        directory.mkdir(parents=True, exist_ok=True)
        genes(directory)
        return
    work = Path(sys.argv[1])
    work.mkdir(parents=True, exist_ok=True)
    cases, rng = int(sys.argv[2]), random.Random(int(sys.argv[3]))
    lines = []
    for i in range(cases):
        lengths = layout(rng, i)
        width = rng.choice([60, 70, 80, 997, 9998, 9999, 10000, 25000, 10**9])
        seed = rng.randrange(1, 10**6)
        path = work / "case.fa"
        with open(path, "w") as out:
            for r, length in enumerate(lengths):
                seq = record(seed + r, length)
                out.write(f">r{r}\n")
                out.write("\n".join(seq[k:k + width] for k in range(0, length, width)) + "\n")
        process = subprocess.Popen(["prodigal", "-m", "-n", "-p", "single", "-i", str(path), "-o", os.devnull],
                                   stderr=subprocess.PIPE, stdout=subprocess.DEVNULL, text=True)
        found = None
        for line in process.stderr:
            found = re.search(r"(\d+) bp seq created, ([\d.]+) pct GC", line)
            if found:
                break
        process.kill()
        process.wait()
        assert found, (i, lengths, width)
        lines.append("\t".join([",".join(map(str, lengths)), str(width), str(seed), found[1], found[2]]))
        path.unlink()
        print(i, len(lengths), width, found[1], found[2], flush=True)
    (work / "cases.tsv").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
