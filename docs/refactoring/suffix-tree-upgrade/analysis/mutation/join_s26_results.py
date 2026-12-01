#!/usr/bin/env python3
"""Joins the result files of the audit of work package S2.6 into results_s26_mutants.tsv: one row per mutant of make_s26_mutants.py with its description, the verdict of the last pass that judged it and the judgment (killed, or equivalent with the
argument in s26_equivalent.py). The audit ran in several passes (the first judged 20 mutants at 80b59de8, the later ones at 5b2f3d4f, 8307471e and 09899da7: tests were added between them for the mutants that survived a pass: the span overloads over a
tree beyond the 32-bit surface, the mid-size count over ranks above int.MaxValue; and the script marked the mutants that only a container above the limit can show, which go to the stage of the Large tests at once).
usage: join_s26_results.py <listed.json> <result files, oldest pass first...> > results_s26_mutants.tsv"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s26_equivalent import EQUIVALENT
args = sys.argv[1:]
listed = json.load(open(args[0]))
res = {}
for f in args[1:]:
    for l in open(f):
        p = l.rstrip('\n').split('\t')
        if len(p) >= 3:
            res[p[0]] = p[2]
print('id\tdescription\tverdict (last pass)\tjudgment')
for m in listed:
    v = res.get(m['id'], 'NOT RUN')
    if v.startswith('killed'):
        j = 'killed'
    elif m['id'] in EQUIVALENT:
        j = 'equivalent (argued in s26_equivalent.py)'
    else:
        j = 'UNJUDGED'
    print(f"{m['id']}\t{m['desc']}\t{v}\t{j}")
