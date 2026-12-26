#!/usr/bin/env python3
"""Merge several runs of one oracle generator into one oracle file: rows with the same arguments and input files are kept once, the ids are renumbered.
Usage: python3 scripts/alignment/merge_oracle_runs.py OUT.jsonl.gz IN1.jsonl.gz [IN2.jsonl.gz ...]
(B09 WP112j / WP112k: a set whose generator was run again with another seed to reach the number of rows of the set)."""
import sys, gzip, json
from collections import Counter

out = sys.argv[1]
rows = []
for f in sys.argv[2:]:
    rows += [json.loads(l) for l in gzip.open(f, 'rt', encoding='utf-8')]
seen, res = set(), []
for r in rows:
    key = json.dumps([r['args'], r['files']], sort_keys=True)
    if key in seen:
        continue
    seen.add(key)
    r['id'] = len(res)
    res.append(r)
with gzip.open(out, 'wt', encoding='utf-8', newline='\n', compresslevel=9) as fh:
    for r in res:
        fh.write(json.dumps(r, ensure_ascii=True) + '\n')
print(len(res), 'rows; rc', sorted(Counter(r['rc'] for r in res).items()))
