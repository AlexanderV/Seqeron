"""ONCO-IMMUNE-001 oracle input: deterministic tied-integer expression profiles for the ESTIMATE ssGSEA comparison.

Universe (in this order): the 141 immune + 141 stromal ESTIMATE signature genes - written with their CURRENT HGNC symbols
(FYB1, CCN4, ADGRA2, PLPPR4, NME8, TENM4: as modern annotations name them) - followed by 700 filler genes F0000..F0699.
Sample value of gene g = floor(40 * u_g) + bias, u_g from the 31-bit LCG  state' = (1103515245 * state + 12345) mod 2^31,
u = state / 2^31  (one draw per gene in universe order; seed 1, 2, 3 for S1, S2, S3):
    S1_immune_high   bias +15 for immune genes     S2_stromal_high  bias +15 for stromal genes     S3_flat   no bias
The values are integers 0..54 for 982 genes, i.e. massively tied - the case the old position-rank implementation got wrong.

usage: python3 estimate_inputs.py ImmuneAnalyzer.cs OUT_EXPR.tsv OUT_SETS.tsv
       (the default gene lists are read from the C# source so the oracle and the library cannot drift apart)
"""
import re
import sys

RENAMED = {"FYB": "FYB1", "WISP1": "CCN4", "GPR124": "ADGRA2", "LPPR4": "PLPPR4", "TXNDC3": "NME8", "ODZ4": "TENM4"}


def default_list(src, name):
    i = src.index(name)
    j = src.index("};", i)
    return [RENAMED.get(g, g) for g in re.findall(r'"([^"]+)"', src[i:j])]


def lcg(seed):
    s = seed
    while True:
        s = (1103515245 * s + 12345) % (1 << 31)
        yield s / float(1 << 31)


if __name__ == "__main__":
    src = open(sys.argv[1], encoding="utf-8").read()
    immune = default_list(src, "DefaultImmuneSignatureGenes = new[]")
    stromal = default_list(src, "DefaultStromalSignatureGenes = new[]")
    assert len(immune) == 141 and len(stromal) == 141
    universe = immune + stromal + ["F%04d" % i for i in range(700)]
    samples = {"S1_immune_high": (1, set(immune)), "S2_stromal_high": (2, set(stromal)), "S3_flat": (3, set())}
    cols = {}
    for name, (seed, boosted) in samples.items():
        u = lcg(seed)
        cols[name] = [int(40 * next(u)) + (15 if g in boosted else 0) for g in universe]
    with open(sys.argv[2], "w") as o:
        o.write("Gene\t" + "\t".join(cols) + "\n")
        for i, g in enumerate(universe):
            o.write(g + "\t" + "\t".join(str(cols[c][i]) for c in cols) + "\n")
    with open(sys.argv[3], "w") as o:
        o.write("StromalSignature\tImmuneSignature\n")
        for a, b in zip(stromal, immune):
            o.write(a + "\t" + b + "\n")
