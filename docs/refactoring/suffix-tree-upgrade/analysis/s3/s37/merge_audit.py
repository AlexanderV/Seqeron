#!/usr/bin/env python3
"""S3.7, row R9: merges the tables of the mutation audit into one table with a verdict for every mutant: the first run (attempt 1: every mutant, in two halves), the later runs (attempts 2 and 3: the survivors, the mutants that did not build and the repaired ones, after the tests that were added for the survivors; attempt 4: the stage of the Exhaustive fixtures for the survivors that need it): the latest row of a mutant is its verdict.
A mutant of the list that has no row in any table is reported. The verdict: killed (a test fails or the run hangs), EQUIVALENT (survived, with the argument of equivalent_s37.tsv: the answers of the code cannot differ), SURVIVED (no argument: a failure of the row), BUILD-FAIL (never counted).
usage: python3 -I merge_audit.py <out dir with attempt1*.tsv ... attempt4*.tsv> > mutants_table.tsv"""
import glob
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mutants_s37 import MUTANTS  # noqa: E402


def rows(pattern):
    out = {}
    for path in sorted(glob.glob(os.path.join(sys.argv[1], pattern))):
        for i, line in enumerate(open(path, encoding='utf-8')):
            f = line.rstrip('\n').split('\t')
            if i == 0 or len(f) < 8:
                continue
            out[f[0]] = f
    return out


attempts = {n: rows(f'attempt{n}*.tsv') for n in range(1, 10)}
arguments = {}
path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'equivalent_s37.tsv')
for line in open(path, encoding='utf-8'):
    f = line.rstrip('\n').split('\t')
    if len(f) >= 2 and f[0] != 'id':
        arguments[f[0]] = f[1]
print('id\twhat\tfile\tverdict\tattempt\tstage\tkilled by an oracle comparison\tfailing tests (first three) or the argument')
counts = {}
missing = []
for mid, what, path, *_ in MUTANTS:
    row, attempt = None, 0
    for n in range(1, 10):
        if mid in attempts[n]:
            row, attempt = attempts[n][mid], n
    if row is None:
        missing.append(mid)
        continue
    result = row[3]
    if result == 'SURVIVED':
        result = 'EQUIVALENT' if mid in arguments else 'SURVIVED'
        detail = arguments.get(mid, '')
    else:
        detail = row[6]
    counts[result] = counts.get(result, 0) + 1
    print('\t'.join([mid, what, row[2], result, str(attempt), row[4], row[5], detail]))
sys.stderr.write(f'{len(MUTANTS)} mutants: {counts}; no row: {missing}\n')
