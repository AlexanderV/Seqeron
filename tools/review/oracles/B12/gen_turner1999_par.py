#!/usr/bin/env python3
"""Generate the built-in Turner 1999 parameter resource of Seqeron (RNA-STRUCT-001 / RNA-ENERGY-001).

Output: a parameter file in the ViennaRNA "RNAfold parameter file v2.0" LAYOUT whose every number is taken or
derived from the Nearest Neighbor Database (NNDB, https://rna.urmc.rochester.edu/NNDB/), independent of the C# code.
No number is read from ViennaRNA's rna_turner1999.par, from mfold/UNAFold or from RNAstructure.

Sources
  dG37 (Mathews, Sabina, Zuker, Turner 1999, J Mol Biol 288:911): NNDB "turner_1999" plain-text tables (stacks,
  dangling ends, terminal mismatches, int11, int21, int22, loop initiation, tetraloop bonuses) and the scalars of the
  NNDB rna_1999 pages / turner_1999 html tables (terminal AU/GU 0.45, UU/GA first mismatch -0.8, asymmetry 0.48,
  AU/GU closure 0.65, internal-loop GA/AG -1.1 and UU -0.7, hairpin initiation 3..9).
  Multiloop a/b/c = 3.4 / 0 / 0.4, the values of the 1999 folding algorithm (Mathews et al. 1999), as quoted in
  Poznanovic et al., arXiv:2503.20977 ("T99 = (3.4, 0, 0.4)") and arXiv:1509.04090 (a99, b99, c99).
  dH: Watson-Crick stacks (Xia et al. 1998) and G-U stacks (Mathews et al. 1999), dangling ends and terminal
  mismatches (Serra & Turner 1995) and the terminal AU/GU dH 3.7 as tabulated on the NNDB "rna_2004" pages (these
  measured terms did not change between the two releases). No enthalpy was published in 1999 for loop initiation,
  internal-loop tables and closures, asymmetry, multiloop terms or tetraloop bonuses: they are 0 here.

Conventions
  * The 1999 tables are given to 0.1 kcal/mol; values NNDB prints with two decimals (0.45, 0.48, 0.65, -10.64 ...)
    are rounded half away from zero to 0.1.
  * d2 mismatch of exterior / multibranch helix ends = 5' dangle + 3' dangle.
  * Hairpin first mismatch = terminal mismatch + UU/GA bonus + terminal AU/GU penalty.
  * 1x(n-1) internal loops: AU/GU closure only (NNDB: no first-mismatch bonuses there).
  * Unknown base N: maximum over A, C, G, U.
  * Tetraloop entry = total hairpin energy = initiation(4) + first mismatch term + bonus.
  * NINIO maximum 3.0 is the cap of the ViennaRNA model (the NNDB page states none).

Usage: python3 gen_turner1999_par.py <cache_dir> <output.par>   (files missing from cache_dir are downloaded)
"""
import os
import re
import sys
import urllib.request
from decimal import Decimal, ROUND_HALF_UP

BASE_URL = "https://rna.urmc.rochester.edu/NNDB/parameter_tables/"
T99 = "turner_1999/tuner_1999_"
T04 = "turner_2004_rnastructure/turner_2004_"
INF = 10000000
BASES = "ACGU"
# ViennaRNA pair types 1..6 = CG GC GU UG AU UA; index 6 here (type 7) = non-standard.
PAIRS = [("C", "G"), ("G", "C"), ("G", "U"), ("U", "G"), ("A", "U"), ("U", "A")]
AU = {2, 3, 4, 5}  # indices (0-based) of GU, UG, AU, UA


def dcal(x):
    """kcal/mol -> dcal/mol at the 0.1 kcal/mol precision of the 1999 tables."""
    return int(Decimal(str(x)).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP) * 100)


def fetch(cache, rel):
    path = os.path.join(cache, rel.split("/")[-1])
    if not os.path.exists(path):
        req = urllib.request.Request(BASE_URL + rel, headers={"User-Agent": "Seqeron-review/1.0"})
        with urllib.request.urlopen(req) as r, open(path, "wb") as f:
            f.write(r.read())
    with open(path, encoding="utf-8", errors="replace") as f:
        return f.read()


def number_row(line):
    t = line.split()
    if t and all(x == "." or re.fullmatch(r"[-+]?\d*\.?\d+", x) for x in t):
        return [None if x == "." else x for x in t]
    return None


# ---------------------------------------------------------------- turner_1999 (16x16 and labelled formats)

def matrix16(text):
    """The 16x16 'STACKING ENERGIES' matrix: {(i, j, x, y): value} for the pair i-j followed by x-y."""
    rows, on = [], False
    for line in text.splitlines():
        if "STACKING" in line:
            on = True
            continue
        if not on:
            continue
        t = number_row(line)
        if t is not None and len(t) == 16:
            rows.append(t)
        if len(rows) == 16:
            break
    return {(i, j, x, y): rows[i * 4 + x][j * 4 + y]
            for i in range(4) for j in range(4) for x in range(4) for y in range(4) if rows[i * 4 + x][j * 4 + y] is not None}


def dangles99(text):
    rows = [t for t in (number_row(l) for l in text.splitlines()) if t is not None and len(t) == 16]
    assert len(rows) == 8
    d5, d3 = {}, {}
    for i, j, x in ((i, j, x) for i in range(4) for j in range(4) for x in range(4)):
        # 3' block: row = 5' base of the pair on the dangling strand, column group = its partner.
        if rows[i][j * 4 + x] is not None:
            d3[(BASES[i], BASES[j], x)] = rows[i][j * 4 + x]
        # 5' block: row = the base paired on the other strand, column group = the base the dangle is 5' of.
        if rows[4 + i][j * 4 + x] is not None:
            d5[(BASES[j], BASES[i], x)] = rows[4 + i][j * 4 + x]
    return d5, d3


def labelled_blocks(text, size, top_re, bottom_re):
    """int11 / int21 / int22 files: blocks labelled by the two closing pairs (and, for int21, the second 3' base)."""
    out, top, bottom, extra, rows = [], [], [], [], []
    for line in text.splitlines():
        t = number_row(line)
        if t is not None and len(t) % size == 0 and len(t) >= size:
            rows.append(t)
            if len(rows) == size:
                for c in range(len(rows[0]) // size):
                    out.append((top[c], bottom[c], extra[c] if extra else None, [r[c * size:(c + 1) * size] for r in rows]))
                rows, top, bottom, extra = [], [], [], []
            continue
        m = re.findall(top_re, line)
        if m and (not top or (bottom and not rows)):
            top, bottom = m, []
            continue
        m = re.findall(bottom_re, line)
        if m and top and not bottom:
            bottom = m
            continue
        m = re.findall(r"\bY([ACGTU])\b", line)
        if m:
            extra = m
    return out


def rna(c):
    return c.replace("T", "U")


# ---------------------------------------------------------------- turner_2004 enthalpy files (labelled 4x4 blocks)

def labelled_dh(text):
    """Yields (label_line_1, label_line_2, row_base_or_None, 4 values) for every data row."""
    labels = []
    for line in text.splitlines():
        s = line.strip()
        if s.startswith("#"):
            continue
        if re.fullmatch(r"[ACGU]{1,2}[XY]?", s):
            labels = (labels + [s])[-2:]
            continue
        parts = s.split()
        if len(labels) == 2 and len(parts) == 5 and parts[0] in BASES and number_row(" ".join(parts[1:])):
            yield labels[0], labels[1], parts[0], number_row(" ".join(parts[1:]))
        elif len(labels) == 2 and len(parts) == 4 and number_row(s):
            yield labels[0], labels[1], None, number_row(s)


def pair_dh(text):
    """{(i, j, x, y): dH} from the stack / terminal-mismatch files ('AX' over 'UY')."""
    out = {}
    for a, b, x, values in labelled_dh(text):
        if x is None:
            continue
        for y, v in enumerate(values):
            if v is not None:
                out[(a[0], b[0], BASES.index(x), y)] = v
    return out


def dangle_dh(text):
    d5, d3 = {}, {}
    for a, b, _, values in labelled_dh(text):
        for x, v in enumerate(values):
            if v is None:
                continue
            if len(a) == 2 and a[1] == "X":      # "PX" over "Q": 3' dangle X of P, pair P-Q
                d3[(a[0], b[0], x)] = v
            else:                                # "P" over "QX": 5' dangle X of Q, pair Q-P
                d5[(b[0], a[0], x)] = v
    return d5, d3


def main(cache, out_path):
    os.makedirs(cache, exist_ok=True)
    stack_g = matrix16(fetch(cache, T99 + "watson_crick_stack_dg.txt"))
    tm_g = matrix16(fetch(cache, T99 + "terminal_mismatch_dg.txt"))
    d5_g, d3_g = dangles99(fetch(cache, T99 + "dangle_dg.txt"))
    stack_h = pair_dh(fetch(cache, T04 + "watson_crick_stack_dh.txt"))
    tm_h = pair_dh(fetch(cache, T04 + "terminal_mismatch_dh.txt"))
    d5_h, d3_h = dangle_dh(fetch(cache, T04 + "dangle_dh.txt"))
    assert len(stack_g) == 36 and len(stack_h) == 36, (len(stack_g), len(stack_h))

    loops = {}
    for line in fetch(cache, T99 + "loop_dg.txt").splitlines():
        p = line.split()
        if len(p) == 4 and p[0].isdigit():
            loops[int(p[0])] = p[1:]
    tetra = []
    for line in fetch(cache, T99 + "tetraloop_dg.txt").splitlines():
        p = line.split()
        if len(p) == 2 and re.fullmatch(r"[ACGU]{6}", p[0]):
            tetra.append((p[0], p[1]))
    assert len(tetra) == 30, len(tetra)

    terminal_au_g, terminal_au_h = dcal("0.45"), dcal("3.72")
    uu_ga = dcal("-0.8")
    ga_ag, uu_int, closure, asym = dcal("-1.1"), dcal("-0.7"), dcal("0.65"), dcal("0.48")
    ninio_max = 300
    ml_a, ml_b, ml_c = dcal("3.4"), 0, dcal("0.4")
    # NNDB turner_1999 hairpin initiation table (the plain-text loop file prints the same values).
    hairpin_nndb = {3: "5.7", 4: "5.6", 5: "5.6", 6: "5.4", 7: "5.9", 8: "5.6", 9: "6.4"}
    for n, v in hairpin_nndb.items():
        assert dcal(loops[n][2]) == dcal(v), n

    lines = ["## RNAfold parameter file v2.0",
             "/* Turner 1999, generated from NNDB by tools/review/oracles/B12/gen_turner1999_par.py (Seqeron). */",
             "/* Cite: Mathews DH, Sabina J, Zuker M, Turner DH (1999) J Mol Biol 288:911; NNDB: Turner DH, Mathews DH",
             "   (2010) Nucleic Acids Res 38:D280. Research-grade. */"]

    def block(name, values, width):
        lines.append("")
        lines.append("# " + name)
        for k in range(0, len(values), width):
            lines.append(" ".join(("INF" if v >= INF else str(v)).rjust(6) for v in values[k:k + width]))

    def value(table, key):
        return dcal(table[key])

    # stack[type(i,j)][type(q,p)]: pair i-j followed by p-q.
    for name, table in (("stack", stack_g), ("stack_enthalpies", stack_h)):
        out = []
        for a in range(7):
            for c in range(7):
                if a == 6 or c == 6:
                    out.append(0)
                    continue
                i, j = PAIRS[a]
                q, p = PAIRS[c]
                key = ((BASES.index(i), BASES.index(j), BASES.index(p), BASES.index(q)) if table is stack_g
                       else (i, j, BASES.index(p), BASES.index(q)))
                out.append(value(table, key))
        block(name, out, 7)

    def with_n(cells):
        """cells: {(x, y): v} over A,C,G,U (1..4) -> flat 5x5 with the N row/column = maximum."""
        for x in range(1, 5):
            cells[(x, 0)] = max(cells[(x, y)] for y in range(1, 5))
        for y in range(0, 5):
            cells[(0, y)] = max(cells[(x, y)] for x in range(1, 5))
        return [cells[(x, y)] for x in range(5) for y in range(5)]

    def mismatch(fn):
        out = []
        for t in range(7):
            out += with_n({(x, y): (fn(t, BASES[x - 1], BASES[y - 1]) if t < 6 else 0)
                           for x in range(1, 5) for y in range(1, 5)})
        return out

    def hairpin_g(t, x, y):
        i, j = PAIRS[t]
        e = value(tm_g, (BASES.index(i), BASES.index(j), BASES.index(x), BASES.index(y)))
        e += uu_ga if (x, y) in (("U", "U"), ("G", "A")) else 0
        return e + (terminal_au_g if t in AU else 0)

    def hairpin_h(t, x, y):
        i, j = PAIRS[t]
        return value(tm_h, (i, j, BASES.index(x), BASES.index(y))) + (terminal_au_h if t in AU else 0)

    def interior_g(t, x, y):
        e = closure if t in AU else 0
        if (x, y) in (("G", "A"), ("A", "G")):
            e += ga_ag
        elif (x, y) == ("U", "U"):
            e += uu_int
        return e

    def interior_1n_g(t, x, y):
        return closure if t in AU else 0

    # d2: mismatch of the pair (i,j) seen from outside = 5' dangle on i plus 3' dangle on j.
    def outer(d5, d3):
        def fn(t, x, y):
            i, j = PAIRS[t]
            return value(d5, (i, j, BASES.index(x))) + value(d3, (j, i, BASES.index(y)))
        return fn

    zero = lambda t, x, y: 0
    for name, g, h in (("mismatch_hairpin", hairpin_g, hairpin_h),
                       ("mismatch_interior", interior_g, zero),
                       ("mismatch_interior_1n", interior_1n_g, zero),
                       ("mismatch_interior_23", interior_g, zero),
                       ("mismatch_multi", outer(d5_g, d3_g), outer(d5_h, d3_h)),
                       ("mismatch_exterior", outer(d5_g, d3_g), outer(d5_h, d3_h))):
        block(name, mismatch(g), 5)
        block(name + "_enthalpies", mismatch(h), 5)

    for name, table, five in (("dangle5", d5_g, True), ("dangle5_enthalpies", d5_h, True),
                              ("dangle3", d3_g, False), ("dangle3_enthalpies", d3_h, False)):
        out = []
        for t in range(7):
            if t == 6:
                out += [0] * 5
                continue
            i, j = PAIRS[t]
            row = [value(table, (i, j, x) if five else (j, i, x)) for x in range(4)]
            out += [max(row)] + row
        block(name, out, 5)

    pair_type = {p: k for k, p in enumerate(PAIRS)}
    plain = r"(?<![\w\\/])([ACGTU]) {1,2}([ACGTU])(?![\w\\/])"

    def types(top, bottom):
        i, p = map(rna, top)
        j, q = map(rna, bottom)
        return pair_type[(i, j)], pair_type[(q, p)]

    int11 = {}
    blocks11 = labelled_blocks(fetch(cache, T99 + "int11_dg.txt"), 4, plain, plain)
    assert len(blocks11) == 36
    for top, bottom, _, m in blocks11:
        a, c = types(top, bottom)
        for x in range(4):
            for y in range(4):
                int11[(a, c, x + 1, y + 1)] = dcal(m[x][y])

    def fill_n(table, a, c, dims):
        """Index 0 (N) on any axis = maximum over A,C,G,U."""
        import itertools
        for key in sorted(itertools.product(range(5), repeat=dims), key=lambda k: k.count(0)):
            if 0 in key:
                z = key.index(0)
                table[(a, c) + key] = max(table[(a, c) + key[:z] + (b,) + key[z + 1:]] for b in range(1, 5))

    out = []
    for a in range(7):
        for c in range(7):
            if a < 6 and c < 6:
                fill_n(int11, a, c, 2)
            out += [int11.get((a, c, x, y), 0) for x in range(5) for y in range(5)]
    block("int11", out, 5)
    block("int11_enthalpies", [0] * len(out), 5)

    int21 = {}
    blocks21 = labelled_blocks(fetch(cache, T99 + "int21_dg.txt"), 4, plain, plain)
    assert len(blocks21) == 144
    for top, bottom, second, m in blocks21:
        a, c = types(top, bottom)
        z = BASES.index(rna(second)) + 1
        for x in range(4):
            for y in range(4):
                int21[(a, c, x + 1, z, y + 1)] = dcal(m[x][y])
    out = []
    for a in range(7):
        for c in range(7):
            if a < 6 and c < 6:
                fill_n(int21, a, c, 3)
            out += [int21.get((a, c, x, y, z), 0) for x in range(5) for y in range(5) for z in range(5)]
    block("int21", out, 5)
    block("int21_enthalpies", [0] * len(out), 5)

    int22 = {}
    blocks22 = labelled_blocks(fetch(cache, T99 + "int22_dg.txt"), 16,
                               r"([ACGTU]) \\/ \\_/ ([ACGTU])", r"([ACGTU]) /\\ +\| +([ACGTU])")
    assert len(blocks22) == 36
    for top, bottom, _, m in blocks22:
        a, c = types(top, bottom)
        for r in range(16):
            for s in range(16):
                # rows: (base 3' of i, base 5' of j); columns: (base 5' of p, base 3' of q)
                i1, j1 = divmod(r, 4)
                p1, q1 = divmod(s, 4)
                int22[(a, c, i1, p1, q1, j1)] = dcal(m[r][s])
    out = [int22[(a, c, w, x, y, z)] for a in range(6) for c in range(6)
           for w in range(4) for x in range(4) for y in range(4) for z in range(4)]
    block("int22", out, 4)
    block("int22_enthalpies", [0] * len(out), 4)

    def loop(column, first, explicit=None):
        out = []
        for n in range(31):
            if n < first:
                out.append(INF)
            elif explicit and n in explicit:
                out.append(dcal(explicit[n]))
            else:
                out.append(dcal(loops[n][column]))
        return out

    for name, values in (("hairpin", loop(2, 3, hairpin_nndb)), ("bulge", loop(1, 1)), ("interior", loop(0, 4))):
        block(name, values, 10)
        block(name + "_enthalpies", [INF if v >= INF else 0 for v in values], 10)

    lines += ["", "# NINIO", "%6d %6d %6d" % (asym, 0, ninio_max),
              "", "# ML_params", "%6d %6d %6d %6d %6d %6d" % (ml_b, 0, ml_a, 0, ml_c, 0),
              "", "# Misc", "%6d %6d %6d %6d %10.6f %6d" % (dcal("4.09"), 0, terminal_au_g, terminal_au_h, 107.856, 0),
              "", "# Triloops", "", "# Tetraloops"]
    for seq, bonus in tetra:
        t = pair_type[(seq[0], seq[5])]
        g = dcal(hairpin_nndb[4]) + hairpin_g(t, seq[1], seq[4]) + dcal(bonus)
        h = hairpin_h(t, seq[1], seq[4])
        lines.append("%s %6d %6d" % (seq, g, h))
    lines += ["", "# Hexaloops", "", "#END", ""]
    with open(out_path, "w", newline="\n") as f:
        f.write("\n".join(lines))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
