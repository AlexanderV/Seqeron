#!/usr/bin/env python3
"""Joins the result files of the audit of work package S2.7 into results_s27_mutants.tsv: one row per mutant of make_s27_mutants.py with its description, the verdict of the last pass that judged it and the judgment (killed, or equivalent with the
argument in s27_equivalent.py). The audit ran in two passes: the first at 7c89829e judged all 93 (86 killed by the classes that own the code, 4 by the Large tests, 3 not judged: V02, whose first form did not compile, and H19 and V17, which survive every stage and are
argued equivalent); F09 survived the first pass and was killed by the test that the pass asked for (ThePsiPointer_ExistsForWidth4_AndIsNotSupportedForWidth5), and the stage-3 verdicts were read again with the two Structure tests of LargeRedTests (red on the
unmutated code until S2.8) left out of the filter.
usage: join_s27_results.py <listed.json> <result files, oldest pass first...> > results_s27_mutants.tsv"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s27_equivalent import EQUIVALENT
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
        j = 'equivalent (argued in s27_equivalent.py)'
    else:
        j = 'UNJUDGED'
    print(f"{m['id']}\t{m['desc']}\t{v}\t{j}")
