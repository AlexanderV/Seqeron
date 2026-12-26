#!/usr/bin/env python3
"""Oracle for the StxTyper port (B17 WP23): the unmodified `stxtyper` 1.0.45 (ncbi/stxtyper; the binary of the AMRFinderPlus 4.2.22
package) is run as AMRFinderPlus does, `stxtyper -n dna.fa --amrfinder --print_node`, on random contigs built from the 160 reference
proteins of stx.prot: operons (two subunits, either strand, 0-40 nt apart), single subunits, substitutions, frame shifts, internal
stops, truncated subunits and contig-edge genes, several operons per contig.

  stxtyper_oracle.py <stxtyper dir (with stxtyper and stx.prot)> <work dir> <cases> <seed> [seed ...]
Run with `python3 -I`; the C# side is amrfinder_driver.cs in mode `stx` (the rows of the library against stxtyper.tsv).
"""
import importlib.util
import random
import subprocess
import sys
from pathlib import Path

spec = importlib.util.spec_from_file_location("amrfinder_oracle", Path(__file__).resolve().parent / "amrfinder_oracle.py")
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)

AA = base.AA


def gene(rng, protein, rate, frame_events):
    protein = list(protein)
    for i in range(1, len(protein) - 1):
        if rng.random() < rate:
            protein[i] = rng.choice(AA)
    codons = []
    for a in protein:
        if a == "*":
            codons.append("TAA")
        elif a not in base.BACK:  # an ambiguity code of a reference protein
            codons.append("NNN")
        else:
            codons.append(rng.choice(base.BACK[a]) if rng.random() < 0.3 else base.BACK[a][0])
    dna = "".join(codons)
    for _ in range(frame_events):
        k = rng.randrange(30, max(31, len(dna) - 30))
        if rng.random() < 0.5:
            dna = dna[:k] + base.rand_dna(rng, rng.choice([1, 2, 4])) + dna[k:]
        else:
            dna = dna[:k] + dna[k + rng.choice([1, 2, 4]):]
    return dna


def main():
    stx, work, cases = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), int(sys.argv[3])
    seeds = [int(s) for s in sys.argv[4:]] or [1]
    refs = list(base.read_fasta(stx / "stx.prot"))
    by = {}
    for name, seq in refs:
        by.setdefault(name.split("|")[1], []).append(seq)
    types = sorted({k[4:] for k in by})
    dirs = []
    for seed in seeds:
        rng = random.Random(seed)
        for case in range(cases):
            d = work / f"stx_{seed}_{case}"
            d.mkdir(parents=True, exist_ok=True)
            contigs = []
            for c in range(rng.choice([1, 1, 2, 3])):
                parts = [base.rand_dna(rng, rng.choice([0, 3, 20, 150, 400]))]
                for _ in range(rng.choice([1, 1, 1, 2])):
                    ta = rng.choice(types)
                    tb = ta if rng.random() < 0.8 else rng.choice(types)
                    a = rng.choice(by.get(f"stxA{ta}") or by["stxA2a"])
                    b = rng.choice(by.get(f"stxB{tb}") or by["stxB2a"])
                    rate = rng.choice([0, 0, 0, 0.003, 0.01, 0.03, 0.08, 0.2])
                    ga = gene(rng, a, rate, rng.choice([0, 0, 0, 0, 1]))
                    gb = gene(rng, b, rate, rng.choice([0, 0, 0, 0, 1]))
                    if rng.random() < 0.06:
                        k = rng.randrange(10, len(ga) // 3) * 3
                        ga = ga[:k] + "TAG" + ga[k + 3:]
                    if rng.random() < 0.1:
                        ga = ga[rng.randrange(0, len(ga) // 3):]
                    if rng.random() < 0.1:
                        gb = gb[:rng.randrange(len(gb) // 2, len(gb))]
                    mode = rng.random()
                    if mode < 0.12:
                        operon = ga
                    elif mode < 0.22:
                        operon = gb
                    else:
                        operon = ga + base.rand_dna(rng, rng.choice([0, 1, 6, 12, 20, 35, 40, 70])) + gb
                    if rng.random() < 0.5:
                        operon = base.revcomp(operon)
                    parts += [operon, base.rand_dna(rng, rng.choice([0, 3, 40, 200, 500]))]
                seq = "".join(parts)
                if rng.random() < 0.2:
                    seq = seq[rng.randrange(0, 60):]
                if rng.random() < 0.2:
                    seq = seq[:len(seq) - rng.randrange(0, 60)]
                contigs.append((f"c{c}", seq))
            (d / "dna.fa").write_text("".join(f">{n}\n{s}\n" for n, s in contigs))
            p = subprocess.run([str(stx / "stxtyper"), "-n", str(d / "dna.fa"), "--amrfinder", "--print_node"],
                               capture_output=True, text=True)
            if p.returncode:
                raise RuntimeError(p.stderr[-2000:])
            (d / "stxtyper.tsv").write_text(p.stdout)
            dirs.append(d)
    (work / "cases_stx.txt").write_text("".join(f"{d}\n" for d in dirs))
    print(len(dirs), "cases written")


if __name__ == "__main__":
    main()
