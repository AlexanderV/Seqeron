#!/usr/bin/env python3
"""Builds the frozen corpus tests/.../TestData/Assembly/spades_r26a_galigner_real.jsonl.gz from the rows of spades_longlib_real.py (untrusted flavour) and spades_longreads_real.py.

Usage:  python3 -I spades_r26a_corpus.py ROWDIR OUT.jsonl      (ROWDIR holds <name>.jsonl files; then gzip_corpora.py)
The rows were generated (R26a) with:
  u_holes   spades_longlib_real.py 2603 50 ... holes untrusted      u_conflict  ... 2605 40 ... conflict untrusted     u_nrun ... 2604 20 ... nrun untrusted
  p_clean   spades_longreads_real.py 2611 20 ... clean              p_subst     ... 2612 20 ... subst                  p_indel ... 2613 30 ... indel
  p_holes   spades_longreads_real.py 2614 50 ... holes              q_mixed     ... 2615 30 ... mixed
  SPADES_EXTRA=--sc       spades_longreads_real.py 9301 25 ... holes   (s_sc)
  SPADES_EXTRA=--isolate  spades_longreads_real.py 9303 10 ... holes   (s_isolate)
  KS=21,33,55             spades_longlib_real.py   9304 20 ... holes untrusted   (s_sc_u)
The selected rows include every row a defect of the port was found on (vertex id order, check_sink of the long-read scaffolder)."""
import json, os, sys

SELECT = {'u_holes': [1, 10, 17, 34, 44], 'u_conflict': [7, 9, 3], 'u_nrun': [0], 'p_holes': [17, 18, 33, 38, 42, 2], 'p_indel': [0, 1], 'p_clean': [0], 'p_subst': [0],
          'q_mixed': [0, 1, 2, 3], 's_sc': [0, 1], 's_isolate': [0], 's_sc_u': [0]}

with open(sys.argv[2], 'w') as out:
    n = 0
    for name, ids in SELECT.items():
        rows = open(os.path.join(sys.argv[1], name + '.jsonl')).read().splitlines()
        for i in ids:
            row = json.loads(rows[i])
            row.update(source=f'{name}:{i}', id=n)
            out.write(json.dumps(row, separators=(',', ':')) + '\n')
            n += 1
print('rows', n)
