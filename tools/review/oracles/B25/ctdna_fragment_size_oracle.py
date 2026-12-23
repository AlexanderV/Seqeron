"""Oracle for the ctDNA fragment-size features of ONCO-CTDNA-001 (audit A3).

Mean, median, SD, minimum, maximum and short fraction: unmodified finaletoolkit 1.1.0 (_frag_length_stats, _find_median).
Proportion windows and ratios: Mouliere et al. 2018 (PMC6483061), inclusive bounds. Amplitude and local extrema:
Mouliere et al. 2018 (PMC6284385, Methods). Both are transcribed here independently of the C#.
Usage: python -I ctdna_fragment_size_oracle.py <directory containing the finaletoolkit package>
"""
import sys

import numpy as np

sys.path.insert(0, sys.argv[1])
from finaletoolkit.frag import _frag_length as fl  # noqa: E402

counts = {length: 50 + length * length * 7919 % 97 for length in range(60, 341)}
fragments = [("1", 0, length) for length, n in counts.items() for _ in range(n)]
fl.frag_generator = lambda *a, **k: iter(fragments)
stats = fl._frag_length_stats("x", "1", 0, 1, "n", 0, None, 150, "midpoint", 30, False)
print("finaletoolkit", " ".join(f"{k}={getattr(stats, k)!r}" for k in fl.FragLengthStats._fields[4:]))
print("even-count median", fl._find_median({100: 2, 160: 2}))

lengths = np.repeat(list(counts), list(counts.values()))


def p(a, b):
    return np.mean((lengths >= a) & (lengths <= b))


for a, b in ((20, 150), (100, 150), (160, 180), (180, 220), (250, 320)):
    print(f"P({a}-{b}) = {p(a, b):.17g}")
print(f"P(20-150)/P(160-180) = {p(20, 150) / p(160, 180):.17g}")
print(f"P(100-150)/P(163-169) = {p(100, 150) / p(163, 169):.17g}")
print(f"P(20-150)/P(180-220) = {p(20, 150) / p(180, 220):.17g}")
print(f"P(100-150)/P(151-220) = {p(100, 150) / p(151, 220):.17g}")
height = {x: n / len(lengths) for x, n in counts.items()}
print(f"amplitude = {sum(height[x] for x in (81, 92, 102, 112, 122, 134, 144)) - sum(height[x] for x in (84, 96, 106, 116, 126, 137, 148)):.17g}")
for name, best in (("maxima", max), ("minima", min)):
    print(name, [y for y in range(75, 151) if height[y] == best(w := [height[z] for z in range(y - 2, y + 3)]) and w.count(height[y]) == 1])
print("mode", [x for x, n in counts.items() if n == max(counts.values())])
