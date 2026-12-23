"""ONCO-MHC-001 oracle: IEDB SMM matrix scoring (IC50 = 10^(offset + sum)) and the IC50 / %Rank classifiers.

Independent of the C# code. The SMM part re-implements, line for line, the IEDB `mhc_i` reference
(IEDB_MHC_I-3.1.7, `src/seqpredictor.py`, class `SMMMatrix`):

    load_text_file : lines[0].split()[1] = NumCols; lines[1:21] = "AA v1 .. vL"; float(lines[21]) = offset
    predict        : score = offset + sum(mat[aa][pos]);  ic50 = math.pow(10, score)      # unit "IC50 (nM)"

usage:
  python3 mhc_smm_oracle.py                      # synthetic-matrix oracle values used by the C# tests
  python3 mhc_smm_oracle.py --iedb-cpickle PATH  # real IEDB matrix (e.g. HLA-A-0201-9.cpickle from the IEDB
                                                 # mhc_i package); loaded with a restricted unpickler
Real-matrix cross-check (this review, 2026-12-23): HLA-A-0201-9, offset 5.08211 ->
  SLYNTVATL 50.9460, SYFPEITHI 2931.6357, GILGFVFTL 48.6530 nM
  == IEDB web API (tools-cluster-interface.iedb.org/tools_api/mhci, method=smm): 50.95 / 2931.64 / 48.65.
The competing "log50k" form 50000^(1-score) gives 4.8e-4 / 2.6e-12 / 5.9e-4 nM for the same score: wrong for SMM.
"""
import math
import pickle
import sys

AA = "ACDEFGHIKLMNPQRSTVWY"


def synthetic_matrix(length=9, offset=2.5):
    """Deterministic closed-form matrix, identical to the C# test helper (values on a 0.05 grid)."""
    mat = {}
    for i, aa in enumerate(AA):
        mat[aa] = tuple(((7 * i + 3 * j) % 11 - 5) / 20.0 for j in range(length))
    return length, mat, offset


def to_iedb_text(length, mat, offset):
    lines = ["NumCols:\t%d" % length]
    for aa in AA:
        lines.append(aa + "\t" + "\t".join("%.2f" % v for v in mat[aa]))
    lines.append("%.2f" % offset)
    return lines


def load_text_file(lines):
    """IEDB SMMMatrix.load_text_file (verbatim logic)."""
    length = int(lines[0].split()[1])
    mat = {}
    for line in lines[1:21]:
        entries = line.split()
        numbers = [float(e) for e in entries[1:]]
        assert len(numbers) == length
        mat[line[0]] = tuple(numbers)
    return length, mat, float(lines[21])


def predict(length, mat, offset, peptide):
    """IEDB SMMMatrix.predict_peptide_list (verbatim logic)."""
    score = offset
    for pos in range(length):
        score += mat[peptide[pos]][pos]
    return score, math.pow(10, score)


def classify_ic50(v):
    return "Strong" if v < 50 else ("Weak" if v < 500 else "NonBinder")


def classify_rank(v, cls):
    s, w = (0.5, 2.0) if cls == "I" else (2.0, 10.0)
    return "Strong" if v < s else ("Weak" if v < w else "NonBinder")


class _Safe(pickle.Unpickler):
    def find_class(self, module, name):
        raise pickle.UnpicklingError("forbidden %s.%s" % (module, name))


def load_cpickle(path):
    with open(path, "rb") as f:
        u = _Safe(f, encoding="latin1")
        return u.load(), u.load(), u.load()


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--iedb-cpickle":
        length, mat, offset = load_cpickle(sys.argv[2])
        print("real IEDB matrix: length", length, "offset", offset)
        for p in ("SLYNTVATL", "SYFPEITHI", "GILGFVFTL"):
            s, v = predict(length, mat, offset, p)
            print("%-10s score %.6f  IC50=10^s %.4f  50000^(1-s) %.6g" % (p, s, v, 50000 ** (1 - s)))
        return

    length, mat, offset = synthetic_matrix()
    text = to_iedb_text(length, mat, offset)
    # round-trip through the verbatim IEDB loader: the values on the 0.05 grid survive "%.2f"
    length2, mat2, offset2 = load_text_file(text)
    assert (length2, offset2) == (length, offset)
    print("synthetic IEDB-format matrix: NumCols", length, "offset", offset)
    for p in ("GILGFVFTL", "SLYNTVATL", "SYFPEITHI", "AAAAAAAAA", "WWWWWWWWW"):
        s, v = predict(length2, mat2, offset2, p)
        print("%-10s score %.17g  IC50 %.17g  %s" % (p, s, v, classify_ic50(v)))
    s1, v1 = predict(length2, mat2, 1.2, "GILGFVFTL")
    print("GILGFVFTL with offset 1.2: score %.17g IC50 %.17g %s" % (s1, v1, classify_ic50(v1)))
    print("classify_ic50:", [(x, classify_ic50(x)) for x in (10, 49.999, 50, 499.999, 500, 5000)])
    print("classify_rank I :", [(x, classify_rank(x, "I")) for x in (0.4, 0.5, 1.0, 2.0, 5.0)])
    print("classify_rank II:", [(x, classify_rank(x, "II")) for x in (1.5, 2.0, 5.0, 10.0, 50.0)])


if __name__ == "__main__":
    main()
