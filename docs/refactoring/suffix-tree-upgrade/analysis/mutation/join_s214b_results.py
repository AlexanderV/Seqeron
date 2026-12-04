#!/usr/bin/env python3
"""Joins the result files of the audit of work package S2.14b into results_s214b_mutants.tsv: one row per mutant of make_s214b_mutants.py with its description, the verdict of the last pass that judged it and the judgment (killed, or equivalent with the
argument in s214b_equivalent.py, or survived in the final tests and closed by the test of s214b_closed.py).
usage: join_s214b_results.py <listed.json> <result files, oldest pass first...> > results_s214b_mutants.tsv"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s214b_equivalent import EQUIVALENT, SECOND_LINE
from s214b_closed import CLOSED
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
    if m['id'] in CLOSED and v.startswith('killed'):
        j = 'survived in the first pass, closed by ' + CLOSED[m['id']]
    elif v.startswith('killed'):
        j = 'killed'
    elif m['id'] in EQUIVALENT:
        j = 'equivalent (argued in s214b_equivalent.py)'
    elif m['id'] in SECOND_LINE:
        j = 'second-line defence (argued in s214b_equivalent.py)'
    else:
        j = 'UNJUDGED'
    print(f"{m['id']}\t{m['desc']}\t{v}\t{j}")
