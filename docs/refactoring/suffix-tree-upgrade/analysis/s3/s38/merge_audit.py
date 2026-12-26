#!/usr/bin/env python3
"""ST-S3 work package S3.8, row R9: merges the verdicts of the attempts of the mutation audit into one table (results/audit/audit_table.tsv) and prints the counts.
usage: merge_audit.py <results/audit dir>   (attempt1/*.json, attempt2/*.json, ...; a later attempt of a mutant replaces an earlier one; equivalent_s38.tsv: id TAB the argument)"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mutants_s38 import M
root = sys.argv[1]
equivalent = {}
path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'equivalent_s38.tsv')
if os.path.exists(path):
    for line in open(path):
        line = line.rstrip('\n')
        if line and not line.startswith('#'):
            k, _, why = line.partition('\t')
            equivalent[k] = why
attempts = sorted(d for d in glob.glob(os.path.join(root, 'attempt*')) if os.path.isdir(d))
last, history = {}, {}
for d in attempts:
    for f in sorted(glob.glob(os.path.join(d, '*.json'))):
        x = json.load(open(f))
        history.setdefault(x['id'], []).append(os.path.basename(d) + ':' + x['status'])
        last[x['id']] = x
rows, counts = [], {'killed': 0, 'equivalent': 0, 'survived': 0, 'unbuilt': 0, 'missing': 0}
for mid, rel, old, new in M:
    x = last.get(mid)
    if x is None:
        status, by = 'missing', ''
    elif x['status'] == 'survived' and mid in equivalent:
        status, by = 'equivalent', equivalent[mid]
    elif x['status'] == 'killed':
        status, by = 'killed', ', '.join(x.get('by', [])[:3]) + (' (extended tests)' if x.get('stage') == 'extended' else '')
    else:
        status, by = x['status'], ''
    counts[status] += 1
    rows.append((mid, rel.split('/')[-1], status, ' > '.join(history.get(mid, [])), by.replace('\t', ' ')))
with open(os.path.join(root, 'audit_table.tsv'), 'w') as out:
    out.write('id\tfile\tverdict\tattempts\tkilled by / argument\n')
    for r in rows: out.write('\t'.join(r) + '\n')
print(len(M), 'mutants', counts)
