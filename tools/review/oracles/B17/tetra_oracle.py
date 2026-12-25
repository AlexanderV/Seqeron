"""Oracle for META-TETRA-001 (CalculateTetranucleotideZScores / TetranucleotideZScoreCorrelation).

Reference: pyani tetra.py (github.com/widdowquinn/pyani, pyani/tetra.py at v0.2.12 and master), downloaded by the
caller and passed as arguments:

    python3 -I tetra_oracle.py PYANI_0_2_12_tetra.py PYANI_MASTER_tetra.py WORKDIR

WORKDIR must be an empty directory outside the repository. Needs biopython, pandas and the .NET 10 SDK.

Steps:
 1. `zscores(..., pyani=True)` below reproduces pyani's calculate_tetra_zscore exactly (validates the port);
 2. `zscores(..., pyani=False)` is the same per-strand counting with Teeling's formula applied to all 256 words,
    every window counted and z = 0 for zero variance; the library must equal it;
 3. correlations use pyani's calculate_correlations.
"""
import importlib.util
import json
import math
import random
import shutil
import subprocess
import sys
from itertools import product
from pathlib import Path

from Bio.Seq import Seq

WORDS = ["".join(p) for p in product("ACGT", repeat=4)]


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def zscores(records, pyani=False):
    n2, n3, n4 = {}, {}, {}
    for record in records:
        for strand in (record.upper(), str(Seq(record).reverse_complement()).upper()):
            for k, table in ((2, n2), (3, n3), (4, n4)):
                end = len(strand) - k + 1
                if pyani and k == 4:
                    end -= 1  # pyani: range(len(seq[:-4])), and no clean-up line for tetranucleotides
                for i in range(end):
                    word = strand[i:i + k]
                    table[word] = table.get(word, 0) + 1
    z = dict.fromkeys(WORDS, 0.0)
    for w in WORDS:
        if pyani and w not in n4:
            continue
        den = n2.get(w[1:3], 0)
        if den == 0:
            continue
        a, b = n3.get(w[:3], 0), n3.get(w[1:], 0)
        expected = 1.0 * a * b / den
        variance = expected * (den - a) * (den - b) / (den * den)
        if variance > 0:
            z[w] = (n4.get(w, 0) - expected) / math.sqrt(variance)
        elif pyani:
            z[w] = 1 / (den * den)
    return z


def random_sequence(rng, length, noisy):
    weights = [rng.uniform(0.5, 2.0) for _ in range(4)]
    s = rng.choices("ACGT", weights, k=length)
    if noisy:
        for _ in range(max(1, length // 40)):
            s[rng.randrange(length)] = rng.choice("NNNRYSWKMBDHVacgtn-")
    return "".join(s)


def main():
    old_path, new_path, work = map(Path, sys.argv[1:4])
    old, new = load(old_path, "pyani_old"), load(new_path, "pyani_new")
    rng = random.Random(20261223)
    cases = []
    for i in range(300):
        pair = []
        for _ in range(2):
            records = [random_sequence(rng, rng.choice([8, 16, 40, 200, 1000, 5000]), i % 2 == 1)
                       for _ in range(1 if i % 3 else 3)]
            pair.append(records)
        cases.append(pair)

    # 1. the parametrised port equals pyani itself
    port_diff = 0.0
    for case_index, pair in enumerate(cases):
        for records in pair:
            if any("-" in r for r in records):
                continue  # Biopython's FASTA round trip keeps '-', but pyani is defined for nucleotide records
            fasta = work / "x.fasta"
            fasta.write_text("".join(f">r{j}\n{r}\n" for j, r in enumerate(records)))
            expected = old.calculate_tetra_zscore(str(fasta))
            master = new.calculate_tetra_zscore(fasta)
            got = zscores(records, pyani=True)
            port_diff = max(port_diff, max(abs(expected[w] - got[w]) for w in WORDS))
            port_diff = max(port_diff, max(abs(master.get(w, 0.0) - got[w]) for w in WORDS))
    print("pyani port vs pyani 0.2.12 / master, max |dz|:", port_diff)

    # 2./3. library against the unmodified formula
    (work / "cases.json").write_text(json.dumps([["N".join(a), "N".join(b)] for a, b in cases]))
    driver = work / "tetra_driver.cs"
    source = Path(__file__).resolve().parent / "tetra_driver.cs"
    root = Path(__file__).resolve().parents[4]
    driver.write_text(source.read_text().replace("../../../../", f"{root}/"))
    subprocess.run(["dotnet", "run", "-c", "Release", "tetra_driver.cs", "--", "cases.json", "results.json"],
                   cwd=work, check=True)
    results = json.loads((work / "results.json").read_text())

    dz = dr = pyani_dr = pyani_dz = 0.0
    long_pyani_dr = 0.0
    for (a, b), got in zip(cases, results):
        za, zb = zscores(a), zscores(b)
        dz = max(dz, max(abs(za[w] - got["a"][w]) for w in WORDS), max(abs(zb[w] - got["b"][w]) for w in WORDS))
        pa, pb = zscores(a, True), zscores(b, True)
        pyani_dz = max(pyani_dz, max(abs(pa[w] - got["a"][w]) for w in WORDS))
        if len(set(za.values())) > 1 and len(set(zb.values())) > 1:
            r = new.calculate_correlations({"a": za, "b": zb}).loc["a", "b"]
            dr = max(dr, abs(r - got["r"]))
            rp = new.calculate_correlations({"a": pa, "b": pb}).loc["a", "b"]
            pyani_dr = max(pyani_dr, abs(rp - got["r"]))
            if min(sum(map(len, a)), sum(map(len, b))) >= 5000:
                long_pyani_dr = max(long_pyani_dr, abs(rp - got["r"]))
        else:
            assert got["r"] == 0.0
    print("library vs formula, max |dz|:", dz, " max |dr|:", dr)
    print("library vs pyani as is (its three deviations), max |dz|:", pyani_dz, " max |dr|:", pyani_dr,
          " max |dr| for >= 5 kb:", long_pyani_dr)

    # values locked by the unit tests
    for s in ("ACGTACGTGGCC", "ACGTACGTTCGA", "ATGGCGTACGCTTGAGGCTAAGCTTGCATGCCGGATCCGTAAACGT"):
        z = zscores([s])
        print(s, {w: z[w] for w in ("ACGT", "AAAA", "AAGC", "GCTT", "CGTA", "ATGG")},
              "pyani", {w: zscores([s], True)[w] for w in ("ACGT", "AAGC", "CGTA", "ATGG")})
    x, y = "ATGGCGTACGCTTGAGGCTAAGCTTGCATGCCGGATCCGTAAACGT", "TTGACCGGTAAGCCTTAGGCATCGATCGGATCCAAGCTTGCA"
    print("r", new.calculate_correlations({"a": zscores([x]), "b": zscores([y])}).loc["a", "b"])
    shutil.rmtree(work / "bin", ignore_errors=True)


if __name__ == "__main__":
    main()
