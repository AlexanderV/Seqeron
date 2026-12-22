#!/usr/bin/env python3
"""ST-S3 S3.3 rows R4 and R16: the S33-COST lines of cost_p*.txt (one per measurement and process; the logger prints each line twice, the duplicates are dropped) -> the median over the processes of every
figure, with min and max. usage: aggregate_cost.py <results dir>"""
import glob
import os
import re
import statistics
import sys


def main(d):
    per = {}
    for path in sorted(glob.glob(os.path.join(d, 'cost_p*.txt'))):
        seen = set()
        for line in open(path, encoding='utf-8', errors='replace'):
            m = re.search(r'S33-COST (.*)', line)
            if not m or m.group(1) in seen:
                continue
            seen.add(m.group(1))
            fields = dict(kv.split('=') for kv in m.group(1).split() if '=' in kv)
            kind = 'wide_mem' if 'ratio_wide_over_int' in fields else 'strand_span'
            per.setdefault(kind, []).append((os.path.basename(path), fields))
    for kind, rows in per.items():
        print(f'{kind}: {len(rows)} fresh processes ({", ".join(r[0] for r in rows)})')
        keys = [k for k in rows[0][1] if re.fullmatch(r'-?[0-9.]+', rows[0][1][k])]
        for k in keys:
            vals = [float(r[1][k]) for r in rows if k in r[1]]
            print(f'  {k:32s} median {statistics.median(vals):.4f}  min {min(vals):.4f}  max {max(vals):.4f}   per process {" ".join(f"{v:.4f}" for v in vals)}')
        for k in rows[0][1]:
            if not re.fullmatch(r'-?[0-9.]+', rows[0][1][k]):
                print(f'  {k:32s} {[r[1][k] for r in rows]}')
        if kind == 'wide_mem':
            r = statistics.median(float(x[1]['ratio_wide_over_int']) for x in rows)
            print(f'  R4: median ratio {r:.3f} (<= 1.03: {"MET" if r <= 1.03 else "NOT MET"})')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1]))
