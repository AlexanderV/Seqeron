"""IMMUNE-NUSVR-001 oracle input: deterministic synthetic mixtures built from the bundled ABIS-Seq matrix.

Mixture s  =  round_to_1/1024( (ABIS . f_s)_g  *  (1 + NOISE * (u_g - 0.5)) )      for every gene g (matrix row order),
where u_g is a 31-bit LCG stream (state' = (1103515245 * state + 12345) mod 2^31, u = state / 2^31, seed per
mixture) - exact integer arithmetic, so the C# tests rebuild bit-identical mixtures.

The values are rounded to multiples of 2^-10 and written with their exact 10-decimal expansion: such a decimal string
is read to the very same double by every parser (R's read.table uses R_strtod, which scales in 80-bit long double and
can differ by 1 ulp from the correctly rounded value for general decimals - that alone changes the solution path of
the tolerance-limited ν-SVR and would hide a faithful port behind 1e-5 differences).

usage: python3 cibersort_mixtures.py ABIS_TSV OUT_MIXTURES_TSV      (prints the specification of every mixture)
"""
import sys

# name -> (fractions {cell type: fraction}, noise amplitude, lcg seed)
MIXTURES = {
    "M01_NK_MonoC": ({"NK": 0.6, "Monocytes C": 0.4}, 0.0, 1),
    "M02_three": ({"T CD8 Memory": 0.5, "B Naive": 0.3, "Monocytes C": 0.2}, 0.0, 2),
    "M03_noise10": ({"NK": 0.5, "T CD4 Naive": 0.3, "Neutrophils LD": 0.2}, 0.10, 3),
    "M04_noise30": ({"B Memory": 0.4, "T CD8 Naive": 0.35, "mDCs": 0.25}, 0.30, 4),
    "M05_pbmc_like": ({"T CD4 Naive": 0.25, "T CD4 Memory": 0.2, "T CD8 Naive": 0.1, "T CD8 Memory": 0.1,
                       "NK": 0.1, "B Naive": 0.06, "B Memory": 0.04, "Monocytes C": 0.12, "Monocytes NC+I": 0.03}, 0.15, 5),
    "M06_all17": ({}, 0.20, 6),          # equal 1/17 for every type
    "M07_plasmablast": ({"Plasmablasts": 0.9, "B Naive": 0.1}, 0.05, 7),
    "M08_gd_MAIT": ({"T gd Vd2": 0.4, "MAIT": 0.3, "T gd non-Vd2": 0.3}, 0.25, 8),
    "M09_baso_pdc": ({"Basophils LD": 0.7, "pDCs": 0.3}, 0.40, 9),
    "M10_pure_noise": ({"T CD4 Memory": 1.0}, 0.60, 10),
    "M11_four": ({"Monocytes NC+I": 0.4, "mDCs": 0.3, "NK": 0.2, "pDCs": 0.1}, 0.20, 11),
    "M12_tpm_scale": ({"NK": 0.3, "T CD8 Memory": 0.3, "B Naive": 0.2, "Neutrophils LD": 0.2}, 0.10, 12),
}


def lcg(seed):
    s = seed
    while True:
        s = (1103515245 * s + 12345) % (1 << 31)
        yield s / float(1 << 31)


def read_abis(path):
    genes, cols, rows = [], None, []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if cols is None:
                cols = p[1:]
                continue
            genes.append(p[0])
            rows.append([float(x) for x in p[1:]])
    return genes, cols, rows


def build(genes, cols, rows):
    out = {}
    for name, (fr, noise, seed) in MIXTURES.items():
        f = [0.0] * len(cols)
        if not fr:
            f = [1.0 / len(cols)] * len(cols)
        for ct, v in fr.items():
            f[cols.index(ct)] = v
        u = lcg(seed)
        col = []
        for r in rows:
            clean = sum(a * b for a, b in zip(r, f))
            col.append(round(clean * (1.0 + noise * (next(u) - 0.5)) * 1024.0) / 1024.0)
        out[name] = col
    return out


if __name__ == "__main__":
    genes, cols, rows = read_abis(sys.argv[1])
    mix = build(genes, cols, rows)
    with open(sys.argv[2], "w") as o:
        o.write("Gene\t" + "\t".join(mix) + "\n")
        for i, g in enumerate(genes):
            o.write(g + "\t" + "\t".join("%.10f" % mix[m][i] for m in mix) + "\n")
    for n, (fr, nz, sd) in MIXTURES.items():
        print(n, fr or "uniform 1/17", "noise", nz, "seed", sd)
