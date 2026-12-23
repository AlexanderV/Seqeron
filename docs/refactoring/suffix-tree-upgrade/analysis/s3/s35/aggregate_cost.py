#!/usr/bin/env python3
"""ST-S3 S3.5 row R5: the S35-COST lines of cost_p*.txt (one per test and process; the logger prints each line twice, the duplicates are dropped) -> the median over the processes of every figure, with
min and max, per thread count. usage: aggregate_cost.py <results dir>"""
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
            m = re.search(r'S35-COST (.*)', line)
            if not m or m.group(1) in seen:
                continue
            seen.add(m.group(1))
            fields = dict(kv.split('=') for kv in m.group(1).split() if '=' in kv)
            per.setdefault(int(fields['threads']), []).append((os.path.basename(path), fields))
    for threads in sorted(per):
        rows = per[threads]
        print(f'threads={threads}: {len(rows)} fresh processes ({", ".join(r[0] for r in rows)})')
        for k in rows[0][1]:
            if all(re.fullmatch(r'-?[0-9.]+', r[1].get(k, '')) for r in rows):
                vals = [float(r[1][k]) for r in rows]
                print(f'  {k:32s} median {statistics.median(vals):.3f}  min {min(vals):.3f}  max {max(vals):.3f}   per process {" ".join(f"{v:.3f}" for v in vals)}')
        number = 10000 if threads == 1 else 30000
        r = statistics.median(float(x[1]['reads_per_s']) for x in rows)
        print(f'  R5: median {r:.0f} reads/s on {threads} thread(s) (>= {number}: {"MET" if r >= number else "NOT MET"})')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1]))
