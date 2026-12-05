#!/usr/bin/env python3
"""FASTA variants of the benchmark texts (work package S2.11, ADR-005 section 7.2). Python 3 standard library only.

  gen_fasta.py DIR [--names dna_1m,dna_10m,rep_10m,dna_100m] [--variants fa60,fa70,fa80,lower,crlf,blank,nrec]

Reads DIR/data/NAME.txt (made by gen_inputs.py) and writes DIR/data/NAME.VARIANT.fa. Every variant has three records of one third of the text
each (">chr1 synthetic record one", ...) and, but for `nrec`, a cleaned text (what the FASTA reader makes of it: the letters of the three records,
folded to upper case) that is the text of NAME.txt byte for byte, so that the container built from the FASTA must be the container built from
NAME.txt (with the record table as the one difference, ruling 8 of the package). The variants:

  fa60   60 letters a line, LF                      (the shape of the gate: PH0 <= 5 % of the build at 10^8)
  fa70   70 letters a line, LF
  fa80   80 letters a line, LF
  lower  60 letters a line, LF, soft-masked: runs of 100 to 900 lower-case letters, one run in about every 2,000 letters
  crlf   60 letters a line, CR LF
  blank  60 letters a line, LF, a blank line after every header, between the records and after every 1,000 lines, and an empty record
         (">empty record") between the first and the second record
  nrec   60 letters a line, LF, a record of 1,000 N between the first and the second record; the text changes: NAME.nrec.txt is the
         cleaned text (the letters of NAME.txt with 1,000 N inserted a third of the way in), written beside the FASTA

The output is a function of the input and of the variant (a seeded generator, no clock): the same files on every run.
"""
import argparse
import os
import random
import sys

DEFAULT_NAMES = ["dna_1m", "dna_10m", "rep_10m", "dna_100m"]
VARIANTS = ["fa60", "fa70", "fa80", "lower", "crlf", "blank", "nrec"]
HEADERS = [b">chr1 synthetic record one", b">chr2 synthetic record two", b">chr3 synthetic record three"]


def lines(text, width):
    return [text[i:i + width] for i in range(0, len(text), width)]


def soft_mask(text, seed):
    rng = random.Random(seed)
    masked = bytearray(text)
    at = 0
    while True:
        at += rng.randint(1000, 3000)
        run = rng.randint(100, 900)
        if at >= len(masked):
            break
        masked[at:at + run] = bytes(masked[at:at + run]).lower()
        at += run
    return bytes(masked)


def record(header, body, width, eol, blank=False):
    out = [header]
    if blank:
        out.append(b"")
    chunks = lines(body, width)
    if blank:
        for i in range(0, len(chunks), 1000):
            if i:
                out.append(b"")
            out.extend(chunks[i:i + 1000])
    else:
        out.extend(chunks)
    return eol.join(out) + eol


def make(text, variant, seed):
    n = len(text)
    thirds = [text[:n // 3], text[n // 3:2 * n // 3], text[2 * n // 3:]]
    width, eol, blank = 60, b"\n", False
    cleaned = text
    if variant == "fa70":
        width = 70
    elif variant == "fa80":
        width = 80
    elif variant == "lower":
        thirds = [soft_mask(t, seed + i) for i, t in enumerate(thirds)]
    elif variant == "crlf":
        eol = b"\r\n"
    elif variant == "blank":
        blank = True
    elif variant == "nrec":
        pass
    elif variant != "fa60":
        raise ValueError("unknown variant " + variant)
    parts = []
    for i in range(3):
        parts.append(record(HEADERS[i], thirds[i], width, eol, blank))
        if i == 0 and variant == "blank":
            parts.append(eol)
            parts.append(record(b">empty record", b"", width, eol, False))
        elif i == 0 and variant == "nrec":
            parts.append(record(b">a record of N", b"N" * 1000, width, eol, False))
        if blank and i < 2:
            parts.append(eol)
    if variant == "nrec":
        cleaned = thirds[0] + b"N" * 1000 + thirds[1] + thirds[2]
    return b"".join(parts), cleaned


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("dir")
    ap.add_argument("--names", default=",".join(DEFAULT_NAMES))
    ap.add_argument("--variants", default=",".join(VARIANTS))
    args = ap.parse_args(argv)
    data = os.path.join(args.dir, "data")
    for name in args.names.split(","):
        with open(os.path.join(data, name + ".txt"), "rb") as f:
            text = f.read()
        for variant in args.variants.split(","):
            fasta, cleaned = make(text, variant, seed=hash_name(name + variant))
            path = os.path.join(data, "%s.%s.fa" % (name, variant))
            with open(path, "wb") as f:
                f.write(fasta)
            if variant == "nrec":
                with open(os.path.join(data, "%s.nrec.txt" % name), "wb") as f:
                    f.write(cleaned)
            print("%s: %d bytes, %d letters" % (path, len(fasta), len(cleaned)))
    return 0


def hash_name(s):
    h = 1469598103934665603
    for b in s.encode("ascii"):
        h = ((h ^ b) * 1099511628211) & 0xFFFFFFFFFFFFFFFF
    return h


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
