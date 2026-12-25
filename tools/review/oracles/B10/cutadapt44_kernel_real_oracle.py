#!/usr/bin/python3.12 -I
"""ASSEMBLY-TRIM-001 (B10 F2840-F2842): REAL cutadapt 4.4 (apt) for the adapter kernel, error counts >= 1 and rightmost adapters.

  cutadapt44_kernel_real_oracle.py SEED N OUT.jsonl.gz
Every row: {"args": [cutadapt arguments], "reads": [...], "out": [sequences cutadapt writes], or null when cutadapt refuses}. Huge counts stay <= 2000: with
`-e 1e9` cutadapt 4.4 itself runs out of memory (one k-mer chunk per error).
"""
import contextlib
import gzip
import io
import json
import logging
import os
import random
import sys
import tempfile

from cutadapt.cli import main


def run(args, reads):
    with tempfile.TemporaryDirectory() as tmp:
        fin, fout = os.path.join(tmp, "in.fa"), os.path.join(tmp, "out.fa")
        with open(fin, "w") as f:
            f.write("".join(f">r{i}\n{r}\n" for i, r in enumerate(reads)))
        with contextlib.redirect_stdout(io.TextIOWrapper(io.BytesIO())), contextlib.redirect_stderr(io.TextIOWrapper(io.BytesIO())):
            logging.getLogger().handlers.clear()
            main(args + ["-o", fout, fin])
        with open(fout) as f:
            return f.read().split("\n")[1::2]


def generate(rng):
    def seq(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    kind = rng.choice(("a", "aX", "a$", "g", "Xg", "^g", "b", "rightmost"))
    adapter = seq(rng.randint(1, 30 if rng.random() < 0.25 else 9))
    spec = {"a": adapter, "aX": adapter + "X", "a$": adapter + "$", "g": adapter, "Xg": "X" + adapter,
            "^g": "^" + adapter, "b": adapter, "rightmost": adapter + ";rightmost"}[kind]
    option = {"a": "-a", "aX": "-a", "a$": "-a", "b": "-b"}.get(kind, "-g")
    args = [option, spec, "-e", str(rng.choice((0, 0.2, 1, 1, 2, 2, 3, 7, 2000))), "-O", str(rng.randint(1, 8)),
            "-n", str(rng.randint(1, 2))]
    if rng.random() < 0.25:
        args.append("--no-indels")
    reads = []
    for _ in range(6):
        pick = rng.randrange(5)
        reads.append(seq(rng.randint(0, 20)) + adapter + seq(rng.randint(0, 8)) if pick == 0
                     else adapter + seq(rng.randint(0, 12)) if pick == 1
                     else seq(rng.randint(0, 12)) + adapter if pick == 2
                     else adapter[rng.randrange(len(adapter)):] if pick == 3
                     else seq(rng.randint(1, 12)))
    return args, reads


def main_cli():
    rng = random.Random(int(sys.argv[1]))
    with open(sys.argv[3], "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as out:
        for _ in range(int(sys.argv[2])):
            args, reads = generate(rng)
            try:
                want = run(args, reads)
            except SystemExit:
                # the only refusal this generator can provoke: PrefixComparer's "max_error_rate must be between 0 and 1"
                if "--no-indels" not in args or args[1][0] != "^" and args[1][-1] != "$":
                    raise
                want = None
            out.write((json.dumps({"args": args, "reads": reads, "out": want}, separators=(",", ":")) + "\n").encode())


main_cli()
