#!/usr/bin/env python3
"""ViennaRNA oracle for the Turner 1999 / parameter-file energy models of Seqeron's RnaSecondaryStructure.

Oracle: ViennaRNA 2.8.0 (python package RNA), dangles = 2, noLP off, 37 C.
Parameter sets (the synthetic file derives from the bundled ViennaRNA file, ViennaRNA licence):
  turner1999 ViennaRNA's own params_load_RNA_Turner1999() (the library bundles rna_turner1999.par);
  synthetic  that file with every free-energy value perturbed by a seeded random offset (plus special loops of
             all three sizes), written next to the corpus; it exercises every table cell of the file reader.

Usage:  python3 gen_turner1999_oracle.py <repository root>
Writes  TestData/RnaStructure/turner1999_synthetic.par.gz and turner1999_oracle.jsonl.gz.
"""
import gzip
import json
import os
import random
import subprocess
import sys
import tempfile

import RNA

DG_SECTIONS = {
    "stack", "mismatch_hairpin", "mismatch_interior", "mismatch_interior_1n", "mismatch_interior_23",
    "mismatch_multi", "mismatch_exterior", "dangle5", "dangle3", "int11", "int21", "int22",
    "hairpin", "bulge", "interior",
}
# Triloops / hexaloops of the synthetic set: the Turner 2004 special-loop sequences with random total energies.
EXTRA_SPECIAL = {"Triloops": ["CAACG", "GUUAC"], "Hexaloops": ["ACAGUACU", "ACAGUGAU", "ACAGUGCU", "ACAGUGUU"]}


def perturb(text, seed):
    rng = random.Random(seed)
    out, section = [], None
    for line in text.split("\n"):
        if line.startswith("# "):
            section = line[2:].strip()
            out.append(line)
            for loop in EXTRA_SPECIAL.get(section, []):
                out.append(f"{loop} {rng.randrange(-300, 700, 10)} 0")
            continue
        if line.startswith("#") or not line.strip() or section is None:
            out.append(line)
            continue
        code = line.split("/*")[0].split()
        if section in DG_SECTIONS:
            code = [t if t == "INF" else str(int(t) + rng.randrange(-60, 70, 10)) for t in code]
        elif section in ("NINIO", "ML_params"):
            # NINIO: m, m_dH, max (max kept); ML_params: cu, cu_dH, cc, cc_dH, ci, ci_dH.
            dg = [0] if section == "NINIO" else [0, 2, 4]
            code = [str(int(t) + rng.randrange(10, 60, 10)) if i in dg else t for i, t in enumerate(code)]
        elif section == "Misc" and len(code) >= 4:
            code[2] = str(int(code[2]) + 20)  # terminal AU free energy
        elif section == "Tetraloops" and code:
            code[1] = str(int(code[1]) + rng.randrange(-200, 210, 10))
        out.append(" ".join(code))
    return "\n".join(out)


def sequences(seed, count, lo, hi):
    rng = random.Random(seed)
    for k in range(count):
        alphabet = "ACGU" if k % 3 else "GCGCAU"
        yield "".join(rng.choice(alphabet) for _ in range(rng.randint(lo, hi)))


def special_loop_cases(par_text, seed):
    """Every listed special hairpin inside a GC-closed stem, evaluated as written."""
    rng = random.Random(seed)
    section = None
    for line in par_text.split("\n"):
        if line.startswith("# "):
            section = line[2:].strip()
        elif section in ("Triloops", "Tetraloops", "Hexaloops") and line.strip() and not line.startswith("#"):
            loop = line.split()[0]
            flank = "".join(rng.choice("GC") for _ in range(3))
            pair = {"G": "C", "C": "G"}
            yield (flank + loop + "".join(pair[c] for c in reversed(flank)),
                   "(((" + "(" + "." * (len(loop) - 2) + ")" + ")))")


def child(model, par_path):
    """One ViennaRNA process per parameter set (params_load edits the global defaults in place)."""
    assert RNA.params_load_RNA_Turner1999() if model == "turner1999" else RNA.params_load(par_path)
    with open(par_path) as handle:
        par_text = handle.read()
    md = RNA.md()
    md.dangles = 2
    md.noLP = 0
    md_bt = RNA.md()
    md_bt.dangles = 2
    md_bt.uniq_ML = 1
    mfe_count = 2400 if model == "turner1999" else 800
    for seq in sequences(101 if model == "turner1999" else 202, mfe_count, 10, 300 if model == "turner1999" else 200):
        structure, energy = RNA.fold_compound(seq, md).mfe()
        print(json.dumps({"model": model, "kind": "mfe", "seq": seq, "db": structure, "e": round(energy, 2)}))
    # Unknown / IUPAC bases and lower case (ViennaRNA: non-ACGU never pairs; DNA T is left out, ViennaRNA's
    # special-hairpin lookup does not read it as U).
    rng = random.Random(505 if model == "turner1999" else 606)
    for _ in range(300):
        seq = "".join(rng.choice("GCGCAUACGUNRYacgu") for _ in range(rng.randint(10, 120)))
        structure, energy = RNA.fold_compound(seq, md).mfe()
        print(json.dumps({"model": model, "kind": "mfe_other", "seq": seq, "db": structure, "e": round(energy, 2)}))
    cases = list(special_loop_cases(par_text, 7))
    RNA.init_rand(12345)
    for seq in sequences(303 if model == "turner1999" else 404, 600, 10, 150):
        fc = RNA.fold_compound(seq, md_bt)
        fc.pf()
        cases.append((seq, fc.pbacktrack()))
    for seq, structure in cases:
        energy = RNA.fold_compound(seq, md).eval_structure(structure)
        print(json.dumps({"model": model, "kind": "eval", "seq": seq, "db": structure, "e": round(energy, 2)}))


def main(root):
    assert RNA.__version__ == "2.8.0", RNA.__version__
    built_in = os.path.join(root, "src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/Resources/ViennaRNA/rna_turner1999.par")
    out_dir = os.path.join(root, "tests/Seqeron/Seqeron.Genomics.Tests/TestData/RnaStructure")
    with open(built_in) as handle:
        synthetic = perturb(handle.read(), 1999)
    with gzip.GzipFile(os.path.join(out_dir, "turner1999_synthetic.par.gz"), "wb", mtime=0) as handle:
        handle.write(synthetic.encode())
    with tempfile.TemporaryDirectory() as tmp:
        synthetic_path = os.path.join(tmp, "synthetic.par")
        with open(synthetic_path, "w") as handle:
            handle.write(synthetic)
        rows = b""
        for model, path in (("turner1999", built_in), ("synthetic", synthetic_path)):
            rows += subprocess.run([sys.executable, os.path.abspath(__file__), "--child", model, path],
                                   check=True, capture_output=True).stdout
    with gzip.GzipFile(os.path.join(out_dir, "turner1999_oracle.jsonl.gz"), "wb", mtime=0) as handle:
        handle.write(rows)


if __name__ == "__main__":
    if sys.argv[1] == "--child":
        child(sys.argv[2], sys.argv[3])
    else:
        main(sys.argv[1])
