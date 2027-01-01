#!/usr/bin/env python3
"""What the apt spades.py 3.15.5 does with degenerate / invalid read inputs (B10 P38).

Runs each case single-threaded on generated FASTA files and prints exit status and the first error line.
The port's expectations are in SequenceAssembler_SpadesInputValidation_P38_Tests.cs.

    python3 tools/review/oracles/B10/spades_invalid_input_oracle.py
"""
import os
import random
import re
import shutil
import subprocess
import tempfile


def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def main():
    rng = random.Random(5)
    genome = "".join(rng.choice("ACGT") for _ in range(1500))
    one = ["".join(rng.choice("ACGT") for _ in range(100)) for _ in range(2)]
    files = {
        "ph1": ["ACGT... (mate 1)"], "ph2": ["... (mate 2)"], "blank": [""], "n1": ["N" * 100], "n2": ["N" * 100],
        "one1": [one[0]], "one2": [one[1]], "s34": ["ACGTACGGTCAACGTTGCAGGACTAGGATCCAGT"],
        "g1": [genome[i:i + 100] for i in range(0, 1250, 5)], "g2": [rc(genome[i + 150:i + 250]) for i in range(0, 1250, 5)],
    }
    cases = [
        "--rna -1 ph1 -2 ph2", "--rna -s blank", "--rna -s n1", "--rna -1 one1 -2 one2", "--rna -k 33 -s s34", "--rna -k 35 -s s34",
        "--rna -k 21,55 -s s34", "--rna -k 55 -s s34 --trusted-contigs one1", "--rnaviral -s n1", "--rnaviral -s ph1",
        "--only-assembler -k 21 -1 ph1 -2 ph2", "--only-assembler -k 21 -s n1", "--meta --only-assembler -1 n1 -2 n2",
        "--sc --only-assembler -k 21 -1 n1 -2 n2", "--plasmid --only-assembler -k 21 -s n1",
        "--only-assembler -k 21 -1 g1 -2 g2 --s1 n1", "--only-assembler -k 21 -1 g1 -2 g2 --trusted-contigs n1",
        "--rna -1 one1 -2 one1", "--rna -s one1 -s one1", "--careful --only-assembler -k 21 --mp1-1 g1 --mp1-2 g2",
    ]
    work = tempfile.mkdtemp(prefix="spades_invalid_")
    try:
        for name, records in files.items():
            with open(os.path.join(work, name + ".fa"), "w") as handle:
                handle.write("".join(f">{i}\n{r}\n" for i, r in enumerate(records)))
        for case in cases:
            args = [os.path.join(work, a + ".fa") if a in files else a for a in case.split()]
            out = os.path.join(work, "out")
            shutil.rmtree(out, ignore_errors=True)
            run = subprocess.run(["spades.py", *args, "-t", "1", "-o", out], capture_output=True, text=True)
            error = re.search(r"(?:ERROR\s+General\s+\([^)]*\)\s+|== Error ==\s+)(.*)", run.stdout + run.stderr)
            records = [f for f in ("transcripts.fasta", "contigs.fasta") if os.path.exists(os.path.join(out, f))]
            print(f"{case!r}: rc={run.returncode} {error.group(1).replace(work + '/', '') if error else 'finished, ' + (', '.join(records) or 'no transcripts/contigs file')}")
    finally:
        shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    main()
