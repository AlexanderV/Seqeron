#!/usr/bin/env python3
"""ST-S3 S3.2 row R3: the S32-COST lines of cost_p*.txt (one per size and process; the logger prints each line twice, the duplicates are dropped) -> the median over the processes of every ratio, with min and max.
usage: aggregate_cost.py <results dir>"""
import glob
import os
import re
import statistics
import sys

KEYS = ['forward_count_us', 'forward_locate_page64_us', 'count_both_over_forward', 'count_null', 'locate_pages64_both_over_forward', 'locate_pages64_null', 'locate_two_slices_over_forward', 'locate_two_raw_calls_over_forward', 'locate_whole_both_over_forward',
        'locate_whole_both_over_forward_same_type', 'locate_whole_forward_product_over_interface', 'locate_whole_null']


def main(d):
    per = {}
    for path in sorted(glob.glob(os.path.join(d, 'cost_p*.txt'))):
        seen = set()
        for line in open(path, encoding='utf-8', errors='replace'):
            m = re.search(r'S32-COST size=(\S+) (.*)', line)
            key = re.sub(r' load=\S+', '', m.group(0)) if m else None
            if not m or key in seen:
                continue
            seen.add(key)
            fields = dict(kv.split('=') for kv in m.group(2).split())
            per.setdefault(m.group(1), []).append((os.path.basename(path), fields))
    for size in sorted(per, key=lambda s: int(re.sub(r'\D', '', s))):
        rows = per[size]
        print(f'size {size}: {len(rows)} fresh processes ({", ".join(r[0] for r in rows)})')
        for k in KEYS:
            vals = [float(r[1][k]) for r in rows if k in r[1]]
            if not vals:
                continue
            print(f'  {k:36s} median {statistics.median(vals):.3f}  min {min(vals):.3f}  max {max(vals):.3f}   per process {" ".join(f"{v:.3f}" for v in vals)}')
        print(f'  answersEqual {[r[1]["answersEqual"] for r in rows]}  load {[r[1]["load"] for r in rows]}')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1]))
