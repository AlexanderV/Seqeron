"""Derive suprachromosomal-family-resolved alpha-satellite consensus monomers from T2T-CHM13v2.0.

Input data (all CC0): 20-kb slices of the CHM13v2.0 (UCSC hs1) active/inactive HOR arrays, fetched from
https://api.genome.ucsc.edu/getData/sequence at the coordinates in TRAIN; the family of each array is the one in the
name of the CHM13 Cen/Sat annotation (UCSC hs1 track "censat", e.g. hor_7_2(S1C7H1L) = SF1); the Dfam CC0 consensus
monomers ALR/ALRa/ALRb frame the monomers.

Method: StringDecomposer (port in monomer_decomposition.py) cuts each array into monomers; for a family with k monomer
classes, k-means (Lloyd) on percent identity, started from every run of k consecutive monomers of the first array;
class consensus = majority base per column of the monomer-to-consensus global alignments (majority insertions kept).
Class names follow the published composition (McNulty & Sullivan 2018, PMC6121732): the CENP-B-box class is the B
type (J2, D1, W1-W3, R1), the other the A type (J1, D2, W4, W5, M1, R2); W1..W5 follow the 5'->3' order in the array.

Archaic families SF01 and SF02 (annotation names S01.., S02..): 4 and 7 classes (J3-J6, D3-D9: Logsdon et al. 2024, PMC11062924,
Methods). Their arrays also hold monomers of the parental SF5 classes, so the k-means has the classes of SF1, SF2, SF4 and SF5 as
fixed centres and k free ones; best mean identity of 40 seeded random starts. The clusters are numbered (SF01-1 ..): which of J3-J6
or D3-D9 each one is, is not claimed.

Old monomeric layers SF4 and SF6-SF17: the published class consensus monomers of Altemose et al. 2022 (PMC9233505, fig. S22;
alignment doi:10.6084/m9.figshare.19299857, CC BY 4.0), class to family as listed by Logsdon et al. 2024. The alignment starts in the
middle of the monomer; the halves are exchanged so that they start at the same base as the others. SF8 is a dimer of Oa and Na, so
there the second half of one class continues with the first half of the other.

  python3 derive_sf_consensus.py ALPHA_REF.fasta CACHE_DIR OUT.fasta        ALPHA_REF: Resources/AlphaSatelliteReference.fasta
"""
import hashlib
import json
import os
import random
import sys
import time
import urllib.request
from collections import Counter

import edlib
import re

from monomer_decomposition import aai, decompose, rc, read_fasta

TRAIN = {
    "SF1": (2, ["chr7:62054435-62074435", "chr10:40639191-40659191", "chr16:36813940-36833940", "chr12:35901664-35921664"]),
    "SF2": (2, ["chr2:93493283-93513283", "chr8:45274313-45294313", "chr18:18345940-18365940", "chr14:11390261-11410261",
                "chr20:28002753-28022753"]),
    "SF3": (5, ["chr11:52727716-52747716", "chr17:25679679-25699679", "chrX:59363479-59383479"]),
    "SF4": (1, ["chr15:16266119-16286119", "chrY:10714417-10734417"]),
    "SF5": (2, ["chr14:7474949-7494949", "chr7:59704920-59724920", "chr5:50275504-50295504"]),
}
ARCHAIC = {
    "SF01": (4, ["chr6:59662548-59682548", "chr3:91132525-91152525", "chr3:90687493-90707493",
                 "chr6:62535698-62555698", "chr12:34579235-34589265", "chr3:90571008-90590286"]),
    "SF02": (7, ["chr20:29300353-29320353", "chr16:35801952-35821952", "chr19:25664815-25672228",
                 "chr5:50467777-50474605", "chr2:95013880-95020363", "chr18:15611197-15617513"]),
}
OLD_LAYERS_URL = "https://ndownloader.figshare.com/files/34278095"
OLD_LAYERS_SHA256 = "e8acadc7d3dca2aac1eb88c9a2dfa857113579df860fe784326dce81062d3c78"
OLD_LAYERS = {"Ga": "Sf4", "Ha": "Sf6", "Ka": "Sf7", "Oa": "Sf8", "Na": "Sf8", "Ca": "Sf9", "Ba": "Sf10", "Ja": "Sf11", "Aa": "Sf12",
              "Ia": "Sf13", "La": "Sf14", "Fa": "Sf15", "Ea": "Sf16", "Qa": "Sf17"}
BOX = "YTTCGTTGGAARCGGGA"
IUPAC = {"Y": "CT", "R": "AG"}


def fetch(region, cache):
    path = os.path.join(cache, region.replace(":", "_").replace("-", "_") + ".fa")
    if not os.path.exists(path):
        chrom, span = region.split(":")
        start, end = span.split("-")
        url = f"https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom={chrom};start={start};end={end}"
        req = urllib.request.Request(url, headers={"User-Agent": "Seqeron-review/1.0"})
        open(path, "w").write(f">{region}\n" + json.load(urllib.request.urlopen(req, timeout=60))["dna"] + "\n")
        time.sleep(1)
    return read_fasta(path)[0][1]


def monomers(seq, ref):
    """Full-length monomers in alpha-satellite 5'->3' orientation."""
    by = {n: s for n, s in ref}
    out = []
    for name, s, e in decompose(seq, ref):
        m = seq[s:e + 1]
        if name.endswith("'"):
            m = rc(m)
        out.append((name.endswith("'"), m, aai(m, by[name.rstrip("'")])))
    rev = sum(x[0] for x in out) * 2 > len(out)
    if rev:
        out.reverse()
    return [m for r, m, i in out if r == rev and i >= 60 and 160 <= len(m) <= 180]


def consensus(members, centre):
    for _ in range(5):
        cols = [Counter() for _ in centre]
        ins = [Counter() for _ in range(len(centre) + 1)]
        for m in members:
            cigar = edlib.align(m, centre, mode="NW", task="path")["cigar"]
            i = j = 0
            for n, o in re.findall(r"(\d+)(.)", cigar):
                n = int(n)
                if o in "=X":
                    for _k in range(n):
                        cols[j][m[i]] += 1
                        i, j = i + 1, j + 1
                elif o == "I":
                    ins[j][m[i:i + n]] += 1
                    i += n
                else:
                    for _k in range(n):
                        cols[j]["-"] += 1
                        j += 1
        new = ""
        for j in range(len(centre) + 1):
            if ins[j] and sum(ins[j].values()) * 2 > len(members):
                new += min(ins[j].items(), key=lambda x: (-x[1], x[0]))[0]
            if j < len(centre):
                b = min(cols[j].items(), key=lambda x: (-x[1], x[0]))[0]
                new += "" if b == "-" else b
        if new == centre:
            break
        centre = new
    return centre


def lloyd(mons, seeds):
    cent, prev = list(seeds), None
    for _ in range(30):
        ids = [[aai(m, c) for c in cent] for m in mons]
        lab = [max(range(len(cent)), key=lambda c: (r[c], -c)) for r in ids]
        if lab == prev:
            break
        prev = lab
        cent = [consensus([m for m, l in zip(mons, lab) if l == c], cent[c]) if c in lab else cent[c] for c in range(len(cent))]
    return cent, lab, sum(max(r) for r in ids) / len(ids)


def archaic(mons, fixed, k):
    """k-means with fixed centres; the k free ones start from random monomers."""
    memo = {}

    def ident(a, b):
        if (a, b) not in memo:
            memo[a, b] = aai(a, b)
        return memo[a, b]

    mons = [m for m in mons if max(ident(m, c) for c in fixed) >= 80]
    rng = random.Random(1)
    best = None
    for _ in range(40):
        cent, prev = rng.sample(mons, k), None
        for _it in range(30):
            ids = [[ident(m, c) for c in cent + fixed] for m in mons]
            lab = [max(range(len(r)), key=lambda c: (r[c], -c)) for r in ids]
            if lab == prev:
                break
            prev = lab
            cent = [consensus([m for m, l in zip(mons, lab) if l == c], cent[c]) if c in lab else cent[c] for c in range(k)]
        score = sum(max(r) for r in ids) / len(ids)
        if best is None or score > best[0] + 1e-9:
            best = score, cent, lab
    score, cent, lab = best
    order = sorted(range(k), key=lambda c: -lab.count(c))
    return [cent[c] for c in order], [lab.count(c) for c in order], score


def old_layers(cache):
    path = os.path.join(cache, "S22_tree.mas")
    if not os.path.exists(path):
        req = urllib.request.Request(OLD_LAYERS_URL, headers={"User-Agent": "Seqeron-review/1.0"})
        open(path, "wb").write(urllib.request.urlopen(req, timeout=60).read())
    raw = open(path, "rb").read()
    assert hashlib.sha256(raw).hexdigest() == OLD_LAYERS_SHA256
    rows = {m[1].decode(): m[2].decode() for m in re.finditer(rb"([A-Z][a-z0-9])_cons.{0,12}?([ACGTN-]{175})", raw, re.S)}
    start = rows["R1"].index("CATTCTCAGA")
    other = {"Oa": "Na", "Na": "Oa"}
    return {n: (rows[other.get(n, n)][start:] + rows[n][:start]).replace("-", "") for n in OLD_LAYERS}


def box_score(c):
    return max(sum(b in IUPAC.get(p, p) for b, p in zip(c[i:i + 17], BOX)) for i in range(115, 135))


def main():
    ref = read_fasta(sys.argv[1])
    os.makedirs(sys.argv[2], exist_ok=True)
    old = old_layers(sys.argv[2])
    records = []
    for sf, (k, regions) in TRAIN.items():
        arrays = [monomers(fetch(r, sys.argv[2]), ref) for r in regions]
        mons = [m for a in arrays for m in a]
        runs = [lloyd(mons, arrays[0][i:i + k]) for i in range(0, 1 if k == 1 else 12)]
        cent, lab, score = max(runs, key=lambda r: r[2])
        boxes = [box_score(c) for c in cent]
        trans = Counter()
        p = 0
        for a in arrays:
            l = lab[p:p + len(a)]
            p += len(a)
            trans.update(zip(l, l[1:]))
        print(sf, "monomers", len(mons), "sizes", Counter(lab), "mean identity %.1f" % score, "box", boxes, "len", [len(c) for c in cent], file=sys.stderr)
        if k == 1:
            order = [0]
            names = [("M1", "A")]
        elif k == 2:
            b = max(range(2), key=lambda c: boxes[c])
            order = [1 - b, b]
            names = {"SF1": [("J1", "A"), ("J2", "B")], "SF2": [("D2", "A"), ("D1", "B")], "SF5": [("R2", "A"), ("R1", "B")]}[sf]
        else:
            nxt = {c: max((d for d in range(k) if d != c), key=lambda d: trans[c, d]) for c in range(k)}
            cyc = [0]
            while nxt[cyc[-1]] != 0 and len(cyc) < k:
                cyc.append(nxt[cyc[-1]])
            print("cycle", cyc, [boxes[c] for c in cyc], file=sys.stderr)
            rot = max(range(k), key=lambda r: sum(boxes[c] for c in (cyc * 2)[r:r + 3]))
            order = (cyc * 2)[rot:rot + k]
            names = [("W1", "B"), ("W2", "B"), ("W3", "B"), ("W4", "A"), ("W5", "A")]
        for c, (n, box) in zip(order, names):
            records.append((n, cent[c], box, sf.capitalize(), "T2T-CHM13v2.0"))
        if sf == "SF4":
            records.append(("Ga", old["Ga"], "A", "Sf4", "10.6084/m9.figshare.19299857"))
    seqs = {r[0]: r[1] for r in records}
    fixed = [seqs[n] for n in ("J1", "J2", "D1", "D2", "R1", "R2", "M1", "Ga")]
    for sf, (k, regions) in ARCHAIC.items():
        mons = [m for r in regions for m in monomers(fetch(r, sys.argv[2]), ref)]
        cent, sizes, score = archaic(mons, fixed, k)
        print(sf, "monomers", len(mons), "sizes", sizes, "mean identity %.1f" % score, "box", [box_score(c) for c in cent], file=sys.stderr)
        for i, c in enumerate(cent):
            records.append((f"{sf}-{i + 1}", c, "B" if box_score(c) >= 16 else "A", sf.capitalize(), "T2T-CHM13v2.0"))
    records += [(n, s, "A", OLD_LAYERS[n], "10.6084/m9.figshare.19299857") for n, s in old.items() if n != "Ga"]
    with open(sys.argv[3], "w") as out:
        for n, s, box, fam, acc in records:
            out.write(f">{n} length={len(s)} boxtype={box} family={fam} acc={acc}\n{s}\n")


if __name__ == "__main__":
    main()
