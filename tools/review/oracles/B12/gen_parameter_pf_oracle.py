#!/usr/bin/env python3
"""ViennaRNA oracle for the partition function / accessibility of Seqeron's parameter-file energy models.

Oracle: ViennaRNA 2.8.0 (python package RNA), model defaults (dangles = 2, pf_smooth = 1).
Parameter sets:
  turner1999 ViennaRNA's own params_load_RNA_Turner1999() (the library bundles rna_turner1999.par);
  synthetic  the committed TestData/RnaStructure/turner1999_synthetic.par.gz (gen_turner1999_oracle.py).

Rows: "pf"  = fold_compound(seq).pf() / bpp() at T: ensemble free energy, per-base unpaired probability, pairs >= 0.05;
      "pfl" = pfl_fold_up(seq, u, W, L) (and pfl_fold pairs >= 0.05) at 37 C; W = L = n is the whole-sequence ensemble.

Usage:  python3 gen_parameter_pf_oracle.py <repository root>
Writes  TestData/RnaStructure/parameter_pf_oracle.jsonl.gz.
"""
import gzip
import json
import os
import random
import subprocess
import sys
import tempfile

import RNA


def random_sequence(rng, k, lo, hi):
    alphabet = "ACGU" if k % 3 else "GCGCAU"
    return "".join(rng.choice(alphabet) for _ in range(rng.randint(lo, hi)))


def sequences(seed, count, lo, hi):
    rng = random.Random(seed)
    out = [random_sequence(rng, k, lo, hi) for k in range(count)]
    # Hairpin loops longer than 30 nt (logarithmic extrapolation) and N bases.
    out += ["GGGCGC" + "A" * m + "GCGCCC" for m in (31, 37, 55, 90)]
    out += ["".join(rng.choice("GCGCAUACGUN") for _ in range(rng.randint(20, 80))) for _ in range(10)]
    return out


def pf_row(model, seq, temperature):
    md = RNA.md()
    md.temperature = temperature
    fc = RNA.fold_compound(seq, md)
    _, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    _, g = fc.pf()
    n = len(seq)
    bpp = fc.bpp()
    paired = [0.0] * n
    pairs = []
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            p = bpp[i][j]
            paired[i - 1] += p
            paired[j - 1] += p
            if p >= 0.05:
                pairs.append([i - 1, j - 1, round(p, 9)])
    return {"model": model, "kind": "pf", "seq": seq, "t": temperature, "g": g, "mfe": round(mfe, 2),
            "unpaired": [round(1.0 - p, 9) for p in paired], "pairs": pairs}


def pfl_row(model, seq, w, span, u):
    table = RNA.pfl_fold_up(seq, u, w, span)
    rows = [[None if x > y else round(table[y][x], 9) for x in range(1, u + 1)] for y in range(1, len(seq) + 1)]
    pairs = [[e.i - 1, e.j - 1, round(e.p, 9)] for e in RNA.pfl_fold(seq, w, span, 0.05) if e.i > 0]
    return {"model": model, "kind": "pfl", "seq": seq, "w": w, "l": span, "u": u, "unpaired": rows, "pairs": pairs}


def child(model, par_path):
    """One ViennaRNA process per parameter set (params_load edits the global defaults in place)."""
    assert RNA.params_load_RNA_Turner1999() if model == "turner1999" else RNA.params_load(par_path)
    seed = 1100 if model == "turner1999" else 2200
    rows = [pf_row(model, s, 37.0) for s in sequences(seed, 36, 8, 120)]
    rows += [pf_row(model, s, t) for t in (10.0, 60.0) for s in sequences(seed + 1, 12, 20, 90)]
    rng = random.Random(seed + 2)
    for k, seq in enumerate(sequences(seed + 3, 8, 30, 110)):
        n = len(seq)
        w, span = (n, n) if k % 4 == 0 else (rng.randint(20, 80), rng.randint(12, 60))
        w = min(w, n)
        rows.append(pfl_row(model, seq, w, min(span, w), min(14, w)))
    for row in rows:
        print(json.dumps(row, separators=(",", ":")))


def main(root):
    assert RNA.__version__ == "2.8.0", RNA.__version__
    out_dir = os.path.join(root, "tests/Seqeron/Seqeron.Genomics.Tests/TestData/RnaStructure")
    with gzip.open(os.path.join(out_dir, "turner1999_synthetic.par.gz"), "rb") as handle:
        synthetic = handle.read()
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "synthetic.par")
        with open(path, "wb") as handle:
            handle.write(synthetic)
        rows = b""
        for model in ("turner1999", "synthetic"):
            rows += subprocess.run([sys.executable, os.path.abspath(__file__), "--child", model, path],
                                   check=True, capture_output=True).stdout
    with gzip.GzipFile(os.path.join(out_dir, "parameter_pf_oracle.jsonl.gz"), "wb", mtime=0) as handle:
        handle.write(rows)


if __name__ == "__main__":
    if sys.argv[1] == "--child":
        child(sys.argv[2], sys.argv[3])
    else:
        main(sys.argv[1])
