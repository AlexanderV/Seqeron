"""ONCO-MHC-001 / MHC-MATRIX-001 oracle + converter: the BIMAS HLA class-I coefficient tables (Parker 1994).

Converts the 41 BIMAS matrices shipped in the epytope 4.0.1 wheel (BSD-3-Clause,
epytope/Data/pssms/bimas/mat/<LOCUS>_<ALLELE>_<LENGTH>.py) into the embedded resource
src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/Resources/bimas_hla_class1.tsv and prints every number the C#
tests lock (canonical-dump SHA-256, the Parker A*02:01 anchors, whole-peptide scores).

Each epytope file is ONE Python dict literal  <name> = {pos: {aa: ln(coefficient)}, ..., -1: {'con': ln(final constant)}}
with 0-based positions (epytope scores a peptide as  exp(sum_i ln c[i][aa_i] + ln con), see
epytope/EpitopePrediction/PSSM.py, class BIMAS: math.pow(math.e, score)). The files are parsed with
ast.literal_eval (never imported or executed).

usage:
  python3 -I bimas_tables.py --epytope <dir containing the unpacked wheel, i.e. the folder with 'epytope/'> \
      [--write <path of bimas_hla_class1.tsv>] [--verify <path of an existing bimas_hla_class1.tsv>]

Only the Python standard library is used. Deterministic: no randomness, no network.
"""
import argparse
import ast
import hashlib
import math
import os
import re
import sys
from decimal import Decimal

AA = "ACDEFGHIKLMNPQRSTVWY"

# epytope table name -> (IEDB-style allele, note). Everything not listed follows <locus>_<4 digits> -> HLA-<locus>*<2>:<2>.
SPECIAL = {
    # 'B_40_9' is a SECOND 9-mer table (different coefficients from B_4001_9) with a two-digit "allele" part.
    # epytope's supported-allele list labels both 'HLA-B*40:01'; epytope's own loader can only reach B_4001
    # (it builds the file name from locus + supertype + subtype). The group-level name HLA-B*40 is kept distinct here.
    "B_40_9": ("HLA-B*40", "two-digit table name (no field 2); differs from B_4001_9"),
    # 'B_0401_9' has no standard allele: IMGT/HLA has no B*04 gene group. epytope labels it 'HLA-B*04:01'.
    # The label of the BIMAS server entry could not be opened (www-bimas.cit.nih.gov is unreachable), so the
    # epytope label is kept verbatim for traceability; the matrix itself (Arg at P2, Leu at P9) looks like a B14-type motif.
    "B_0401_9": ("HLA-B*04:01", "epytope label; no such IMGT/HLA allele; BIMAS server label unverified"),
}


def sig2(x):
    """Round to 2 significant digits and return the plain decimal string (no exponent, no trailing zeros)."""
    d = Decimal("%.2g" % x)
    return format(d.normalize(), "f")


def allele_of(stem):
    locus, code, length = stem.split("_")
    if stem in SPECIAL:
        return SPECIAL[stem][0], int(length)
    assert re.fullmatch(r"\d{4}", code), stem
    return "HLA-%s*%s:%s" % (locus, code[:2], code[2:]), int(length)


def load_tables(root):
    mat_dir = os.path.join(root, "epytope", "Data", "pssms", "bimas", "mat")
    tables = {}
    for fn in sorted(os.listdir(mat_dir)):
        if not fn.endswith(".py") or fn == "__init__.py":
            continue
        stem = fn[:-3]
        src = open(os.path.join(mat_dir, fn), encoding="utf8").read()
        lhs, rhs = src.split("=", 1)
        assert lhs.strip() == stem, (lhs, stem)
        tables[stem] = ast.literal_eval(rhs.strip())
    return tables


def build(tables):
    """-> list of (allele, length, position (1-based; 0 = CONST), residue ('CONST' for the constant), coefficient string),
    sorted by (allele, length, position, residue order)."""
    rows = []
    max_rel_err = 0.0
    for stem, m in tables.items():
        allele, length = allele_of(stem)
        assert sorted(k for k in m if k >= 0) == list(range(length)), stem
        for pos in range(length):
            assert sorted(m[pos]) == sorted(AA), (stem, pos)
            for aa in AA:
                exact = math.exp(m[pos][aa])
                s = sig2(exact)
                # the rounding to 2 significant digits must reproduce epytope's ln value to its printed precision
                max_rel_err = max(max_rel_err, abs(math.log(float(s)) - m[pos][aa]))
                rows.append((allele, length, pos + 1, aa, s))
        exact = math.exp(m[-1]["con"])
        s = sig2(exact)
        max_rel_err = max(max_rel_err, abs(math.log(float(s)) - m[-1]["con"]))
        rows.append((allele, length, 0, "CONST", s))
    rows.sort(key=lambda r: (r[0], r[1], r[2], AA.index(r[3]) if r[3] in AA else -1))
    return rows, max_rel_err


def canonical_dump(rows):
    """The text hashed in the C# test = the data lines of the resource, one per value:
    allele, length, position, residue, coefficient (tab separated, '\\n' line ends, trailing newline).
    Order: allele (ordinal), length, then the CONST row (position 0) first, then positions 1..L with the residues in
    the order 'ACDEFGHIKLMNPQRSTVWY'."""
    return "\n".join("%s\t%d\t%d\t%s\t%s" % r for r in rows) + "\n"


def tsv_text(rows, tables, wheel_sha=None):
    head = [
        "# BIMAS HLA class I coefficient tables (8- and 9-mer), Parker KC, Bednarek MA, Coligan JE.",
        "# J Immunol 152(1):163-175 (1994); NIH BIMAS HLA peptide binding prediction (https://www-bimas.cit.nih.gov/molbio/hla_bind/).",
        "# Source of this file: epytope 4.0.1 (BSD-3-Clause, https://github.com/KohlbacherLab/epytope), epytope/Data/pssms/bimas/mat/*.py,",
        "# converted by tools/review/oracles/B26/bimas_tables.py (ln(coefficient) -> exp -> 2 significant digits; see Resources/BIMAS_NOTICE.txt).",
    ]
    if wheel_sha:
        head.append("# epytope-4.0.1-py3-none-any.whl sha256 %s" % wheel_sha)
    head += [
        "# Columns: allele <TAB> peptide length <TAB> position (1-based; 0 = final constant) <TAB> residue (CONST = the table's final constant) <TAB> coefficient.",
        "# Score of a peptide = CONST * product over positions of the coefficient of its residue (BIMAS half-time of dissociation, minutes, arbitrary scale).",
        "# Table -> allele mapping (epytope table name = allele label, length):",
    ]
    for stem in sorted(tables):
        allele, length = allele_of(stem)
        note = SPECIAL.get(stem, (None, ""))[1]
        head.append("#   %-9s -> %-12s %d%s" % (stem, allele, length, ("   (" + note + ")") if note else ""))
    head.append("allele\tlength\tposition\tresidue\tcoefficient")
    return "\n".join(head) + "\n" + "\n".join("%s\t%d\t%d\t%s\t%s" % r for r in rows) + "\n"


def score(tables, stem, peptide):
    m = tables[stem]
    return math.exp(sum(m[i][a] for i, a in enumerate(peptide)) + m[-1]["con"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--epytope", required=True, help="folder that contains the unpacked 'epytope/' package")
    ap.add_argument("--write")
    ap.add_argument("--verify")
    ap.add_argument("--wheel-sha256")
    a = ap.parse_args()

    tables = load_tables(a.epytope)
    rows, max_ln_err = build(tables)
    n_const = sum(1 for r in rows if r[3] == "CONST")
    n_coef = len(rows) - n_const
    print("tables: %d (8-mer %d, 9-mer %d); coefficients %d + constants %d = %d values"
          % (len(tables), sum(1 for s in tables if s.endswith("_8")), sum(1 for s in tables if s.endswith("_9")),
             n_coef, n_const, len(rows)))
    print("max |ln(2-sig-digit coefficient) - epytope ln value| = %.3e" % max_ln_err)

    # every value must be an exact 2-significant-digit decimal after exp(ln): measure the distance before rounding
    worst = 0.0
    for stem, m in tables.items():
        for pos, row in m.items():
            for aa, v in row.items():
                e = math.exp(v)
                worst = max(worst, abs(e - float(sig2(e))) / e)
    print("max relative distance of exp(ln) from its 2-significant-digit decimal = %.3e" % worst)
    print("values whose decimal representation has more than 2 significant digits: %d"
          % sum(1 for r in rows if len(Decimal(r[4]).normalize().as_tuple().digits) > 2))
    vals = [float(r[4]) for r in rows if r[3] != "CONST"]
    print("coefficient range: min %s max %s" % (min(vals), max(vals)))
    consts = sorted({float(r[4]) for r in rows if r[3] == "CONST"})
    print("distinct constants:", consts)

    dump = canonical_dump(rows)
    print("canonical dump: %d bytes, SHA-256 %s" % (len(dump.encode()), hashlib.sha256(dump.encode()).hexdigest()))

    text = tsv_text(rows, tables, a.wheel_sha256)
    if a.write:
        with open(a.write, "w", encoding="utf8", newline="\n") as f:
            f.write(text)
        print("wrote %s (%d bytes, sha256 %s)" % (a.write, len(text.encode()), hashlib.sha256(text.encode()).hexdigest()))
    if a.verify:
        on_disk = open(a.verify, encoding="utf8", newline="").read()
        print("verify: file == regenerated text: %s" % (on_disk == text))
        data = [l for l in on_disk.splitlines() if l and not l.startswith("#") and not l.startswith("allele\t")]
        back = "\n".join(data) + "\n"
        print("verify: SHA-256 of the data lines of the file == canonical dump hash: %s"
              % (hashlib.sha256(back.encode()).hexdigest() == hashlib.sha256(dump.encode()).hexdigest()))

    # --- anchors (Parker 1994, A*02:01 9-mer) ------------------------------------------------------------------
    a2 = tables["A_0201_9"]
    print("\nA*02:01 9-mer anchors (coefficient = exp(ln), 3 sig digits):")
    for pos, aas in [(2, "LMIVQA"), (9, "VLIT")]:
        print("  position %d: " % pos + "  ".join("%s=%.3g" % (x, math.exp(a2[pos - 1][x])) for x in aas))
    print("  constant = %.6g" % math.exp(a2[-1]["con"]))

    # --- whole-peptide scores ---------------------------------------------------------------------------------
    print("\nwhole-peptide BIMAS scores, epytope formula exp(sum ln c + ln con) and 2-sig-digit product (what the C# code computes):")
    cases = [
        ("A_0201_9", "NLVPMVATV"), ("A_0201_9", "GILGFVFTL"), ("A_0201_9", "SLYNTVATL"), ("A_0201_9", "SYFPEITHI"),
        ("A_0201_9", "VLLLTTLLV"), ("A_0201_9", "TLLVPAHLV"), ("A_0201_9", "LLTTLLVPA"), ("A_0201_9", "SVLLLTTLL"),
        ("A_0201_9", "IVGAETFYV"),
        ("A_0101_9", "VTEHDTLLY"), ("B_0702_9", "TPRVTGGGA"), ("B_2705_9", "RRKWRRWHL"),
        ("B_0801_8", "FLRGRAYG"), ("B_3501_8", "TPGPGVRY"),
    ]
    by_name = {}
    for r in rows:
        by_name.setdefault((r[0], r[1]), {})[(r[2], r[3])] = float(r[4])
    for stem, pep in cases:
        allele, length = allele_of(stem)
        t = by_name[(allele, length)]
        prod = t[(0, "CONST")]
        for i, c in enumerate(pep):
            prod *= t[(i + 1, c)]
        print("  %-9s %-12s %-10s epytope exp(sum ln) %r   2-sig product %r" % (stem, allele, pep, score(tables, stem, pep), prod))
        print("      coefficients per position: %s  CONST %s" % (" ".join("%s=%s" % (c, t[(i + 1, c)]) for i, c in enumerate(pep)), t[(0, "CONST")]))

    # --- published whole-peptide BIMAS scores (A*02:01, 9-mer) --------------------------------------------------
    print("\nindependent published BIMAS scores, A*02:01 9-mers - Shao G, Liu Q, Yang L. J Inflamm 17:10 (2020), "
          "doi:10.1186/s12950-020-00240-w, Table 1 (CC0):")
    for pep, pub in [("VLLLTTLLV", 437.482), ("TLLVPAHLV", 257.342), ("LLTTLLVPA", 19.425), ("SVLLLTTLL", 6.916)]:
        print("  %s published %.3f   computed %.6f   |diff| %.2e" % (pep, pub, score(tables, "A_0201_9", pep),
                                                                    abs(score(tables, "A_0201_9", pep) - pub)))


if __name__ == "__main__":
    sys.exit(main())
