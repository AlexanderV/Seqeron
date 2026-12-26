"""FindHeterochromatinRegions oracle.

1. Expected regions of the unit tests, from the independent Python decomposition and edlib identities (monomer_decomposition.py)
   with the rules of docs/algorithms/Chromosome_Analysis/Heterochromatin_Regions.md:

     python3 heterochromatin_oracle.py regions AlphaSatelliteFamilyReference.fasta SatelliteReference.fasta slices.fasta NAME...

   The named slices are joined, separated by 200 N.

2. Agreement of predicted regions (TSV: start, end, type, repeat length) with the T2T centromere/satellite annotation, per class
   in bp. bigBed text dump: chm13v2.0_censat_v2.1.bed of the T2T-CHM13 S3 bucket (CC0).

     python3 -I heterochromatin_oracle.py evaluate chm13v2.0_censat_v2.1.bed chr21=regions.tsv [chr22=...]
"""
import os
import re
import sys
from collections import Counter

CLASSES = {
    "hor": "AlphaSatellite", "dhor": "AlphaSatellite", "mon": "AlphaSatellite", "hsat1A": "HumanSatellite1A",
    "hsat1B": "HumanSatellite1B", "hsat2": "HumanSatellite2", "hsat3": "HumanSatellite3", "bsat": "BetaSatellite",
    "gsat": "GammaSatellite", "censat": "OtherCentromericSatellite",
}


def regions(argv):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from monomer_decomposition import aai, decompose, rc, read_fasta

    monomers = [(f"alpha{i}", s, "AlphaSatellite") for i, (_, s) in enumerate(read_fasta(argv[0]))]
    header = None
    for line in open(argv[1]):
        if line[0] == ">":
            header = line
            continue
        sequence = line.strip()
        count = -(-len(sequence) // 200)
        for i in range(count):
            piece = sequence[i * len(sequence) // count:(i + 1) * len(sequence) // count]
            monomers.append((f"{header[1:].split()[0]}.{i}", piece, re.search(r"type=(\S+)", header)[1]))
    slices = dict(read_fasta(argv[2]))
    sequence = ("N" * 200).join(slices[n] for n in argv[3:])
    lookup = {n: (s, t) for n, s, t in monomers}
    copies = {}
    for name, a, b in decompose(sequence, [(n, s) for n, s, _ in monomers]):
        reference, kind = lookup[name.rstrip("'")]
        piece = sequence[a:b + 1]
        limit = 72.5 if kind == "HumanSatellite1A" else 65
        if piece.count("N") <= (1 - limit / 100) * len(piece) and aai(rc(piece) if name.endswith("'") else piece, reference) >= limit:
            # undetermined bases at the ends of a copy (next to a gap) are not part of it
            a, b = a + len(piece) - len(piece.lstrip("N")), b - len(piece) + len(piece.rstrip("N"))
            copies.setdefault(kind, []).append((a, b + 1))
    out = []
    for kind, blocks in copies.items():
        region = None
        for a, b in blocks:
            if region and a - region[1] <= 5000:
                region = (region[0], b, region[2] + b - a)
            else:
                if region and region[2] >= max(2000, 0.3 * (region[1] - region[0])):
                    out.append((*region[:2], kind, region[2]))
                region = (a, b, b - a)
        if region[2] >= max(2000, 0.3 * (region[1] - region[0])):
            out.append((*region[:2], kind, region[2]))
    for row in sorted(out):
        print(*row)


def evaluate(argv):
    truth = {}
    for line in open(argv[0]):
        f = line.split("\t")
        if len(f) > 3:
            kind = re.match(r"[A-Za-z0-9]+", f[3]).group()
            # Tandem arrays of genes (TSPY, RBMY, DAZ on chrY) are no satellites.
            gene = kind == "censat" and re.search("TSPY|RBMY|DAZ|CDY", f[3])
            truth.setdefault(f[0], []).append((int(f[1]), int(f[2]), "gene array" if gene else CLASSES.get(kind, kind)))
    predicted, annotated, both, elsewhere = Counter(), Counter(), Counter(), {}
    for item in argv[1:]:
        chrom, path = item.split("=")
        for start, end, kind in truth[chrom]:
            annotated[kind] += end - start
        for line in open(path):
            start, end, kind, _ = line.split()
            start, end = int(start), int(end)
            predicted[kind] += end - start
            rest = end - start
            for s, e, k in truth[chrom]:
                overlap = min(end, e) - max(start, s)
                if overlap > 0:
                    rest -= overlap
                    if k == kind:
                        both[kind] += overlap
                    else:
                        elsewhere.setdefault(kind, Counter())[k] += overlap
            elsewhere.setdefault(kind, Counter())["not annotated"] += rest
    print("class\tpredicted\tannotated\tsensitivity\tprecision\tpredicted elsewhere")
    for kind in sorted(set(predicted) | set(CLASSES.values())):
        print(kind, predicted[kind], annotated[kind], *(f"{both[kind] / n:.4f}" if n else "-" for n in (annotated[kind], predicted[kind])),
              {k: v for k, v in elsewhere.get(kind, {}).items() if v}, sep="\t")


if __name__ == "__main__":
    {"regions": regions, "evaluate": evaluate}[sys.argv[1]](sys.argv[2:])
