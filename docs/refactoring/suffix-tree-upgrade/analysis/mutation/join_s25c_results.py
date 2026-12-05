#!/usr/bin/env python3
"""Joins the result files of the audit of work package S2.5c into results_s25c_mutants.tsv: one row per mutant of s25b_ids_survivors.txt and s25b_ids_notrun.txt (the 114 that S2.5 left unjudged), with its description (make_s25_mutants.py), the verdict of the first pass
(the code of S2.5b with the tests of S2.5c, commit 995f1f4c, Release build), the verdict of the second pass where the first left a survivor that a test could kill (88651504; the three that need the checked build were run with -p:EsaBounds=true, ESA_EXPECT_BOUNDS=true), and the
final judgment: killed, killed in the checked build only (the mutant reads one 4-byte entry past the array, which the Release accessor does not see and the checked accessor refuses), or equivalent (the argument is in s25_equivalent.py).
usage: join_s25c_results.py <listed.json> <first-pass results...> -- <second-pass results...> > results_s25c_mutants.tsv"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s25_equivalent import EQUIVALENT
here = os.path.dirname(os.path.abspath(__file__))
args = sys.argv[1:]
listed = {m['id']: m for m in json.load(open(args[0]))}
split = args.index('--')
first, second = {}, {}
for f in args[1:split]:
    for l in open(f):
        p = l.rstrip('\n').split('\t')
        if len(p) >= 3:
            first[p[0]] = p[2]
for f in args[split + 1:]:
    for l in open(f):
        p = l.rstrip('\n').split('\t')
        if len(p) >= 3:
            second[p[0]] = p[2]
CHECKED_ONLY = {'s25_P40', 's25_P54', 's25_P55'}
ids = [l.strip() for n in ('s25b_ids_survivors.txt', 's25b_ids_notrun.txt') for l in open(os.path.join(here, n)) if l.strip() and not l.startswith('#')]
print('id\tdescription\tfirst pass (Release)\tsecond pass\tjudgment')
for i in ids:
    f = first.get(i, 'not run (argued equivalent)')
    s = second.get(i, '')
    if i in CHECKED_ONLY:
        j = 'killed in the checked build only; equivalent in the Release build (the same refusal; the read of one entry past the array is not seen by the Release accessor)'
    elif i in EQUIVALENT:
        j = 'equivalent (argued in s25_equivalent.py)'
    elif f.startswith('killed') or s.startswith('killed'):
        j = 'killed'
    else:
        j = 'UNJUDGED'
    print(f'{i}\t{listed[i]["desc"]}\t{f}\t{s}\t{j}')
