"""Expected values for the alpha-satellite unit tests, computed with edlib and the Python decomposition.

  python3 alpha_satellite_oracle.py AlphaSatelliteFamilyReference.fasta chm13_v2_censat_slices.fasta

Per slice: alpha-satellite coverage and monomer count (>= 65 % identity), family of the most monomers, forward and
reverse CENP-B boxes, HOR period (most frequent distance to the next >= 95 % identical monomer), its support and unit bp.
"""
import re
import statistics
import sys
from collections import Counter

from monomer_decomposition import aai, decompose, rc, read_fasta

names = {l[1:].split()[0]: re.search(r"family=(\S+)", l)[1] for l in open(sys.argv[1]) if l[0] == ">"}
ref = read_fasta(sys.argv[1])
seqs = dict(ref)
box = "(?=[CT]TTCGTTGGAA[AG]CGGGA)"
for name, s in read_fasta(sys.argv[2]):
    mons = []
    for n, a, b in decompose(s, ref):
        piece = s[a:b + 1]
        if n.endswith("'"):
            piece = rc(piece)
        mons.append((n.rstrip("'"), a, b, piece, aai(piece, seqs[n.rstrip("'")])))
    good = [i for i, m in enumerate(mons) if m[4] >= 65]
    cov = sum(mons[i][2] + 1 - mons[i][1] for i in good) / len(s)
    fam = Counter(names[mons[i][0]] for i in good).most_common(2)
    line = f"{name:12} coverage {cov:.4f} monomers {len(good):3} {fam} boxes {len(re.findall(box, s))}/{len(re.findall(box, rc(s)))}"
    if cov >= 0.5:
        arr = mons[good[0]:good[-1] + 1]
        count = len(arr)
        dist = [next((k for k in range(1, min(count // 2, count - 1 - i) + 1) if aai(arr[i][3], arr[i + k][3]) >= 95), 0)
                for i in range(count)]
        top = Counter(d for d in dist if d).most_common(1)
        if top and sum(d > 0 for d in dist[:count - top[0][0]]) * 2 >= count - top[0][0]:
            k, v = top[0]
            unit = statistics.median(arr[i + k][1] - arr[i][1] for i in range(count - k))
            line += f" | array {count} period {k} support {v / (count - k):.4f} unit {unit}"
        else:
            line += f" | array {count} no HOR"
    print(line)
