"""IMMUNE-NUSVR-001 oracle input: a small, fully deterministic CIBERSORT case (fast enough for permutations) for the unit tests.

Signature  : 60 genes G01..G60 x 6 cell types A..F, value = floor(100 u)/4          (31-bit LCG, seed 101, gene-major order)
Mixtures   : P1 = 0.7 A + 0.3 B (no noise)                      noise-draw seed 301
             P2 = 0.2 A + 0.3 C + 0.5 D, noise 0.2              noise-draw seed 302      value = clean * (1 + noise (u - 0.5))
             N1, N2, N3 = uncorrelated noise floor(100 u)/4     seeds 201, 202, 203       (their P-values are not saturated)
             all values rounded to a multiple of 1/1024 and written with their exact decimal expansion (see cibersort_mixtures.py).
MIXLOG     : the same samples scaled to a maximum of 30 (as the raw values, all < 50: CIBERSORT takes them to be log2 values and applies 2^x).
MIX4       : the same samples times 4 (a multiple of 1/1024 again), so that the maximum is >= 50 and no anti-log is applied.
LCG        : state' = (1103515245 state + 12345) mod 2^31, u = state / 2^31 (exact integer arithmetic).

usage: python3 cibersort_small_case.py OUT_DIR       (writes sig.tsv, mix.tsv, mixlog.tsv, mix4.tsv)
"""
import os
import sys


def lcg(seed):
    s = seed
    while True:
        s = (1103515245 * s + 12345) % (1 << 31)
        yield s / float(1 << 31)


def q(v):
    return round(v * 1024.0) / 1024.0


GENES = ["G%02d" % i for i in range(1, 61)]
CELLS = ["A", "B", "C", "D", "E", "F"]

if __name__ == "__main__":
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    u = lcg(101)
    sig = [[int(100 * next(u)) / 4.0 for _ in CELLS] for _ in GENES]

    def planted(frac, noise, seed):
        uu = lcg(seed)
        col = []
        for row in sig:
            clean = 0
            for v, f in zip(row, frac):
                clean = clean + v * f
            col.append(q(clean * (1.0 + noise * (next(uu) - 0.5))))
        return col

    def noise_sample(seed):
        uu = lcg(seed)
        return [q(int(100 * next(uu)) / 4.0) for _ in GENES]

    mix = {
        "P1": planted([0.7, 0.3, 0.0, 0.0, 0.0, 0.0], 0.0, 301),
        "P2": planted([0.2, 0.0, 0.3, 0.5, 0.0, 0.0], 0.2, 302),
        "N1": noise_sample(201),
        "N2": noise_sample(202),
        "N3": noise_sample(203),
    }
    top = max(max(c) for c in mix.values())
    mixlog = {k: [q(v * 30.0 / top) for v in c] for k, c in mix.items()}
    mix4 = {k: [q(v * 4.0) for v in c] for k, c in mix.items()}

    with open(os.path.join(out, "sig.tsv"), "w") as o:
        o.write("Gene symbol\t" + "\t".join(CELLS) + "\n")
        for g, row in zip(GENES, sig):
            o.write(g + "\t" + "\t".join("%.2f" % v for v in row) + "\n")
    for name, m in (("mix.tsv", mix), ("mixlog.tsv", mixlog), ("mix4.tsv", mix4)):
        with open(os.path.join(out, name), "w") as o:
            o.write("Gene\t" + "\t".join(m) + "\n")
            for i, g in enumerate(GENES):
                o.write(g + "\t" + "\t".join("%.10f" % m[k][i] for k in m) + "\n")
