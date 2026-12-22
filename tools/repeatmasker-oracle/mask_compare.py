#!/usr/bin/env python3
"""Base-level comparison of masks against a soft-masked reference (e.g. Ensembl). Usage:
   mask_compare.py <soft-masked.txt> name=<RepeatMasker .out | Seqeron .tsv> ...
Lower-case bases of the reference are the reference mask."""
import sys
from compare import parse_rm_out, parse_seqeron, union, base_cmp

s = open(sys.argv[1]).read().strip()
ref = []; st = None
for i, c in enumerate(s):
    if c.islower() and st is None: st = i
    if not c.islower() and st is not None: ref.append(dict(start=st, end=i)); st = None
if st is not None: ref.append(dict(start=st, end=len(s)))
for arg in sys.argv[2:]:
    name, path = arg.split("=", 1)
    hits = parse_rm_out(path) if path.endswith(".out") else parse_seqeron(path)
    print(name, base_cmp(ref, hits))
