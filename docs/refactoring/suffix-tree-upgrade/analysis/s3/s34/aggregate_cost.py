#!/usr/bin/env python3
"""ST-S3 S3.4 rows R4 and R7 (a): the S34-COST lines of cost_p*.txt (one per measurement and process; the logger prints each line twice, the duplicates are dropped) -> the median over the processes of every
figure, with min and max, per kind (the rate at 1e7 and 1e8, the array loop against Fill at 1e7 and 1e8). usage: aggregate_cost.py <results dir>"""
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
            m = re.search(r'S34-COST (.*)', line)
            if not m or m.group(1) in seen:
                continue
            seen.add(m.group(1))
            fields = dict(kv.split('=') for kv in m.group(1).split() if '=' in kv)
            kind = ('rate' if 'rate_msps' in fields else 'array_loop') + '_' + fields['size']
            per.setdefault(kind, []).append((os.path.basename(path), fields))
    for kind in sorted(per):
        rows = per[kind]
        print(f'{kind}: {len(rows)} fresh processes ({", ".join(r[0] for r in rows)})')
        keys = [k for k in rows[0][1] if re.fullmatch(r'-?[0-9.]+', rows[0][1][k])]
        for k in keys:
            vals = [float(r[1][k]) for r in rows if k in r[1]]
            print(f'  {k:32s} median {statistics.median(vals):.4f}  min {min(vals):.4f}  max {max(vals):.4f}   per process {" ".join(f"{v:.4f}" for v in vals)}')
        for k in rows[0][1]:
            if not re.fullmatch(r'-?[0-9.]+', rows[0][1][k]):
                print(f'  {k:32s} {[r[1][k] for r in rows]}')
        if kind.startswith('rate'):
            number = 1.5 if kind.endswith('1e7') else 0.8
            r = statistics.median(float(x[1]['rate_msps']) for x in rows)
            print(f'  R4: median rate {r:.3f} M symbols/s (>= {number}: {"MET" if r >= number else "NOT MET"})')
        else:
            r = statistics.median(float(x[1]['fill_over_array_loop']) for x in rows)
            print(f'  R7 (a): median Fill / array loop {r:.3f} (a separate array loop only if >= 1.05 at both sizes: {"array loop at least 5 percent faster" if r >= 1.05 else "no: one loop"})')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1]))
