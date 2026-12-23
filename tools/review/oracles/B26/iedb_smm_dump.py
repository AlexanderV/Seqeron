"""MHC-MATRIX-001 tool + oracle: dump IEDB MHC-I SMM / SMMPMBEC matrices to the text layout that
OncologyAnalyzer.LoadIedbSmmMatrix reads, and print/write the reference IC50s of the IEDB reference implementation.

Why this is a tool and not an embedded resource: the IEDB MHC-I standalone package (IEDB_MHC_I-3.1.7) ships its matrices
under the Non-Profit Open Software License 3.0 (mhc_i/LIAI_license.txt). That licence is a copyleft one (section 1(c):
copies of the Original Work and of Derivative Works that You distribute "shall be licensed under this Non-Profit Open
Software License"), so putting them into the MIT-licensed Seqeron assembly is an owner decision (see
docs/Evidence/ONCO-MHC-001-Evidence.md). Every user can run this script on their own copy of the package.

Input : --package <extracted package dir (the folder 'mhc_i')  or  IEDB_MHC_I-3.1.7.tar.gz>
        https://downloads.iedb.org/tools/mhci/3.1.7/IEDB_MHC_I-3.1.7.tar.gz  (341 MB)
Output: --out <dir>, per selected matrix two files
          <method>__<stem>.matrix.txt    IEDB text layout ("NumCols:\\tL", 20 lines "AA\\tv1..vL", offset line)
          <method>__<stem>.expected.tsv  peptide <TAB> IC50 nM, three peptides per matrix (strongest, weakest and a
                                         pseudo-random one), computed exactly like seqpredictor.py
                                         SMMMatrix.predict_peptide_list:  score = offset + sum(mat[aa][pos]);
                                         ic50 = math.pow(10, score)
        (for HLA-A-0201-9 also the three IEDB-API anchors SLYNTVATL, SYFPEITHI, GILGFVFTL).
Then run the xUnit [Explicit] tests with  SEQERON_IEDB_SMM_DIR=<out>  (OncologyAnalyzer_IedbSmmDump_Tests).

The .cpickle files are read with a restricted unpickler that forbids EVERY global (a matrix file holds only int, dict,
tuple/list, float), so a hostile file cannot execute code. Only the standard library is used.

usage examples
  python3 -I iedb_smm_dump.py --package IEDB_MHC_I-3.1.7.tar.gz --method smm --allele HLA-A*02:01 --length 9 --out dump
  python3 -I iedb_smm_dump.py --package mhc_i --method smmpmbec --allele HLA-A*02:01 --length 9 --out dump
  python3 -I iedb_smm_dump.py --package mhc_i --method smm --out dump          # every matrix of the package
"""
import argparse
import io
import math
import os
import pickle
import random
import re
import sys
import tarfile
import zlib

AA = "ACDEFGHIKLMNPQRSTVWY"
DATA = "mhc_i/data/MHCI_mhcibinding20130222"
# IEDB web API (https://tools-cluster-interface.iedb.org/tools_api/mhci/, queried 2026-12-23, HLA-A*02:01, length 9)
IEDB_API_ANCHORS = {
    "smm": {"SLYNTVATL": 50.95, "SYFPEITHI": 2931.64, "GILGFVFTL": 48.65},
    "smmpmbec": {"SLYNTVATL": 51.46, "SYFPEITHI": 2880.25, "GILGFVFTL": 45.75},
}


class _NoGlobals(pickle.Unpickler):
    def find_class(self, module, name):  # forbid every global: only builtin containers and numbers can be built
        raise pickle.UnpicklingError("forbidden global %s.%s" % (module, name))


def load_matrix(data):
    """-> (length, {aa: tuple of floats}, offset) from the three consecutive pickles of an IEDB SMM .cpickle file."""
    u = _NoGlobals(io.BytesIO(data), encoding="latin1")
    length = u.load()
    mat = u.load()
    offset = u.load()
    if not isinstance(length, int) or not isinstance(mat, dict) or not isinstance(offset, float):
        raise ValueError("unexpected content of an SMM matrix file")
    if sorted(mat) != sorted(AA) or any(len(v) != length for v in mat.values()):
        raise ValueError("SMM matrix does not hold 20 residues x %d positions" % length)
    return length, {k: tuple(float(x) for x in v) for k, v in mat.items()}, offset


def iedb_text(length, mat, offset):
    """Text layout of seqpredictor.py SMMMatrix.load_text_file / of OncologyAnalyzer.LoadIedbSmmMatrix."""
    lines = ["NumCols:\t%d" % length]
    for aa in AA:
        lines.append(aa + "\t" + "\t".join(repr(v) for v in mat[aa]))
    lines.append(repr(offset))
    return "\n".join(lines) + "\n"


def predict_peptide_list(length, mat, offset, peptides):
    """Verbatim logic of IEDB seqpredictor.py SMMMatrix.predict_peptide_list."""
    scores = []
    for peptide in peptides:
        score = offset
        for pos in range(length):
            score += mat[peptide[pos]][pos]
        scores.append(math.pow(10, score))
    return scores


def reference_peptides(stem, method, length, mat):
    strongest = "".join(min(AA, key=lambda a: (mat[a][p], AA.index(a))) for p in range(length))
    weakest = "".join(max(AA, key=lambda a: (mat[a][p], -AA.index(a))) for p in range(length))
    rng = random.Random(zlib.crc32(("%s/%s" % (method, stem)).encode()))
    mixed = "".join(rng.choice(AA) for _ in range(length))
    return [strongest, weakest, mixed]


def stem_prefix(allele):
    """HLA-A*02:01 -> 'HLA-A-0201' (IEDB file stem without the length); any other name (H-2-Dd, Patr-B-1301) is used verbatim."""
    m = re.fullmatch(r"HLA-([A-Z]+)\*(\d{2,3}):(\d{2,3})", allele)
    return "HLA-%s-%s%s" % m.groups() if m else allele


def iter_package(package, method):
    """Yield (stem, bytes) for every <method>/*.cpickle of the package (a directory or a .tar.gz stream)."""
    if os.path.isdir(package):
        base = os.path.join(package, "data", "MHCI_mhcibinding20130222", method)
        if not os.path.isdir(base):
            base = os.path.join(package, "mhc_i", "data", "MHCI_mhcibinding20130222", method)
        for fn in sorted(os.listdir(base)):
            if fn.endswith(".cpickle"):
                with open(os.path.join(base, fn), "rb") as f:
                    yield fn[: -len(".cpickle")], f.read()
        return
    prefix = "%s/%s/" % (DATA, method)
    with tarfile.open(package, "r|gz") as tf:
        for m in tf:
            if m.isfile() and m.name.startswith(prefix) and m.name.endswith(".cpickle"):
                yield os.path.basename(m.name)[: -len(".cpickle")], tf.extractfile(m).read()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--package", required=True)
    ap.add_argument("--method", choices=["smm", "smmpmbec"], required=True)
    ap.add_argument("--allele", help="e.g. HLA-A*02:01 or an IEDB stem prefix such as H-2-Dd; default: all")
    ap.add_argument("--length", type=int, help="peptide length; default: all")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    wanted_prefix = stem_prefix(a.allele) if a.allele else None
    os.makedirs(a.out, exist_ok=True)
    n = 0
    for stem, data in iter_package(a.package, a.method):
        m = re.fullmatch(r"(.+)-(\d+)", stem)
        if not m:
            continue
        if wanted_prefix is not None and m.group(1) != wanted_prefix:
            continue
        if a.length is not None and int(m.group(2)) != a.length:
            continue
        length, mat, offset = load_matrix(data)
        if length != int(m.group(2)):
            raise ValueError("%s: file length %d != name length" % (stem, length))
        base = os.path.join(a.out, "%s__%s" % (a.method, stem))
        with open(base + ".matrix.txt", "w", encoding="ascii", newline="\n") as f:
            f.write(iedb_text(length, mat, offset))
        peptides = reference_peptides(stem, a.method, length, mat)
        if stem == "HLA-A-0201-9":
            peptides += list(IEDB_API_ANCHORS[a.method])
        ic50 = predict_peptide_list(length, mat, offset, peptides)
        with open(base + ".expected.tsv", "w", encoding="ascii", newline="\n") as f:
            f.write("# %s %s: peptide, IC50 nM = 10^(offset + sum), IEDB seqpredictor.py SMMMatrix.predict_peptide_list\n"
                    % (a.method, stem))
            for p, v in zip(peptides, ic50):
                f.write("%s\t%r\n" % (p, v))
        print("%-9s %-18s L=%d offset=%r  %s" % (a.method, stem, length, offset,
                                                 "  ".join("%s=%.6g" % (p, v) for p, v in zip(peptides, ic50))))
        n += 1
    print("%d matrices written to %s" % (n, a.out))
    return 0 if n else 1


if __name__ == "__main__":
    sys.exit(main())
