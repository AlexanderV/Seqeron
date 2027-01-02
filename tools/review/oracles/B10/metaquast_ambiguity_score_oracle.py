#!/usr/bin/env python3
"""B10 P41: metaQUAST -R cases with --ambiguity-score (passed by metaquast.py to every quast.py run, which then sets
--ambiguity-usage all), from the independent Python port in quast_misassembly_oracle.py.
Usage: python metaquast_ambiguity_score_oracle.py SEED N  -> JSON lines {score, ...case, expected}"""
import json, random, sys
import quast_misassembly_oracle as q

seed, n = int(sys.argv[1]), int(sys.argv[2])
plain, rnd, base_meta = q.meta, random.Random(seed), q.meta
count = 0
while count < n:
    score = rnd.choice([0.8, 0.9, 0.95, 0.99, 1.0])
    q.meta = lambda refs, contigs, aligns, unique_mapping=False, **kw: base_meta(
        refs, contigs, aligns, unique_mapping=unique_mapping, ambiguity_score=score, ambiguity_usage='all', **kw)
    for case in q.gen_meta(rnd.randrange(1 << 30), 20):
        print(json.dumps(dict(case, score=score), separators=(',', ':')))
        count += 1
