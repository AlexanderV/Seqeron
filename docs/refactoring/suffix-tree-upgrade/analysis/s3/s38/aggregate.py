#!/usr/bin/env python3
"""ST-S3 work package S3.8: reads the per-process result files of run_cost.sh and prints the medians of the rows R3, R4 and R6 (the median over the processes of each cell, min and max) with the calibration beside.
usage: aggregate.py <results dir>"""
import glob, os, re, statistics, sys
out = sys.argv[1]
def kv(line):
    return dict(re.findall(r'(\w+)=("[^"]*"|\S+)', line))
def med(xs): return statistics.median(xs) if xs else float('nan')
cells = {}
cal = []
for f in sorted(glob.glob(os.path.join(out, '*.txt'))):
    for line in open(f):
        if 'SUMMARY' in line:
            cal.append((os.path.basename(f), float(kv(line)['medianA'])))
        m = re.match(r'S38-(BUILD|LIST|DOCOF|COUNT|MEM) ', line)
        if not m: continue
        d = kv(line)
        tag = m.group(1)
        key = (tag, d.get('n'), d.get('r'), d.get('target', d.get('what', '')))
        cells.setdefault(key, []).append(d)
print('calibration (medianA seconds of the S3.6 build benchmark; 1.40 on the S3.6 host, 1.97 on the S3.7 verification host):', ', '.join(f'{n[:-4]}={v}' for n, v in cal))
def row(key, field, dl):
    xs = [float(d[field]) for d in dl if field in d]
    return f'median {med(xs):.1f} (min {min(xs):.1f}, max {max(xs):.1f}) over {len(xs)} processes' if xs else 'no data'
for key in sorted(cells, key=lambda k: (k[0], int(k[1]), int(k[2]), k[3])):
    tag, n, r, extra = key
    dl = cells[key]
    if tag == 'BUILD':
        print(f'R3 build n={n} r={r}: DOCARRAY ns/symbol {row(key,"docarray_ns_per_symbol",dl)}; DOCCOUNT {row(key,"doccount_ns_per_symbol",dl)}; DOCBITS {row(key,"docbits_ns_per_symbol",dl)}')
    elif tag == 'LIST':
        print(f'R4a list n={n} r={r} interval~{extra}: through DOCARRAY ns/occ {row(key,"median_ns_per_occurrence",dl)}; slice form {row(key,"slice_form_median_ns",dl)}; without the descent {row(key,"without_descent_median_ns",dl)}; wrong={[d.get("wrong") for d in dl]}')
    elif tag == 'DOCOF':
        print(f'R4b docof n={n} r={r}: through DOCBITS ns {row(key,"bits_median_ns",dl)}; binary search {row(key,"search_median_ns",dl)}; with offset {row(key,"bits_with_offset_median_ns",dl)}; null ratio {row(key,"null_ratio",dl)}')
    elif tag == 'COUNT':
        print(f'R4c count n={n} r={r}: cold ns {row(key,"cold_median_ns",dl)}; warm ns {row(key,"warm_median_ns",dl)}')
    elif tag == 'MEM':
        print(f'R6 memory n={n} r={r} {extra}: peak above the open index MB {row(key,"peak_above_mb",dl)}')
