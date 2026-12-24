"""CHROM-CENT-001 oracle: centromere candidates from the output of the original Tandem Repeats Finder.

Independent implementation of the rules of docs/algorithms/Chromosome_Analysis/Centromere_Analysis.md (section 4) on the
.dat file of TRF (Benson 1999), compared with the CHM13v2.0 centromere/satellite track (censat, CC0) of the UCSC API.
TRF and quarTeT CentroMiner (MIT) are only run, no code of them is used.

  trf chr.fa 2 7 7 80 10 50 200 -l 3 -d -h
  curl 'https://api.genome.ucsc.edu/getData/track?genome=hs1;track=censat;chrom=chr21' -o chr21.json
  python3 -I cent_candidates_oracle.py --censat chr21.json --offset 0 --fasta chr21.fa chr21.fa.*.dat

With --fasta, copies of the family monomer outside the arrays are added to the regions (edlib, best hit of every window).
"""
import argparse
import json

import edlib

RC = str.maketrans("ACGTN", "TGCAN")


def union(intervals):
    out = []
    for start, end in sorted(intervals):
        if out and start <= out[-1][1]:
            out[-1][1] = max(out[-1][1], end)
        else:
            out.append([start, end])
    return out


def covered(kept, start, end):
    return sum(e - s for s, e in union([max(s, start), min(e, end)] for s, e in kept if s < end and e > start))


def arrays(path, min_period, max_period):
    rows = []
    for line in open(path):
        f = line.split()
        if len(f) == 15:
            rows.append((int(f[4]), int(f[0]) - 1, int(f[1]), f[13]))
    kept, out = [], []
    for size, start, end, consensus in sorted(rows, key=lambda r: r[0]):
        if covered(kept, start, end) >= 0.9 * (end - start):
            continue
        kept.append((start, end))
        if min_period <= size <= max_period:
            out.append((start, end, consensus))
    return out


def same_family(monomer, representative, identity, delta):
    if abs(len(monomer) - len(representative)) > delta:
        return False
    edits = int((1 - identity) * len(monomer) + 1e-9)
    return any(edlib.align(m, representative * 2, mode="HW", k=edits)["editDistance"] >= 0
               for m in (monomer, monomer.translate(RC)[::-1]))


def copies(bases, monomer, identity):
    """Union of the copies with at least this identity: the best infix match in windows of two monomers."""
    size, out = len(monomer), []
    edits = int((1 - identity) * size + 1e-9)
    for pattern in (monomer, monomer.translate(RC)[::-1]):
        for at in range(0, max(1, len(bases) - size), size // 4):
            hit = edlib.align(pattern, bases[at:at + 2 * size], mode="HW", task="locations", k=edits)
            if hit["editDistance"] >= 0:
                start, end = hit["locations"][0]
                out.append((at + start, at + end + 1))
    return out


def merge(parts, gap, length):
    out = []
    for start, end in parts:
        if out and start - out[-1][1] <= gap:
            out[-1][1:] = [end, out[-1][2] + end - start]
        else:
            out.append([start, end, end - start])
    return [r for r in out if r[1] - r[0] >= length]


def candidates(rows, a, bases=None):
    families = []
    for row in sorted(rows, key=lambda r: (r[0] - r[1], r[0])):
        for family in families:
            if same_family(row[2], family[0][2], a.identity, a.delta):
                family.append(row)
                break
        else:
            families.append([row])
    out = []
    for family in families:
        parts = union((s, e) for s, e, _ in family)
        total = sum(e - s for s, e in parts)
        regions = merge(parts, a.gap, a.length)
        if bases and regions:
            arrays_only = parts
            for start, end, _ in regions:
                first = max(0, start - a.gap)
                # a copy lying half or more in an array is the array's end run into the flank, not a copy outside it
                parts = union(parts + [[first + s, first + e] for s, e in
                                       copies(bases[first:end + a.gap], family[0][2], a.identity)
                                       if 2 * covered(arrays_only, first + s, first + e) < e - s])
            regions = merge(parts, a.gap, a.length)
        out += [(total, repeat, start, end, len(family[0][2])) for start, end, repeat in regions]
    return sorted(out, reverse=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("dat")
    p.add_argument("--censat")
    p.add_argument("--offset", type=int, default=0, help="chromosome position of the first base")
    p.add_argument("--min-period", type=int, default=100)
    p.add_argument("--max-period", type=int, default=200)
    p.add_argument("--identity", type=float, default=0.8)
    p.add_argument("--delta", type=int, default=10)
    p.add_argument("--gap", type=int, default=50000)
    p.add_argument("--length", type=int, default=100000)
    p.add_argument("--fasta", help="the sequence given to TRF")
    a = p.parse_args()

    track = json.load(open(a.censat))["censat"] if a.censat else []
    bases = "".join(line.strip() for line in open(a.fasta) if line[0] != ">").upper() if a.fasta else None
    for total, repeat, start, end, period in candidates(arrays(a.dat, a.min_period, a.max_period), a, bases):
        start, end = start + a.offset, end + a.offset
        classes = {}
        for t in track:
            overlap = min(end, t["chromEnd"]) - max(start, t["chromStart"])
            if overlap > 0:
                name = t["name"].split("_")[0] + (" live" if "L" in t["name"].partition("(")[2] else "")
                classes[name] = classes.get(name, 0) + overlap
        top = ", ".join(f"{n} {b / (end - start):.1%}" for n, b in sorted(classes.items(), key=lambda x: -x[1])[:4])
        print(f"{start}\t{end}\tperiod={period}\tcoverage={repeat / (end - start):.3f}\trepeat={repeat}\tfamily={total}\t{top}")


main()
