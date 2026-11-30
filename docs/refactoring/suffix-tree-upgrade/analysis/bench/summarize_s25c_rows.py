#!/usr/bin/env python3
"""Aggregates the raw file of run_s25c_new_rows.sh: per arm and metric the number of processes, the median, the minimum and the maximum (the format of results_s25_new_rows.txt). Lines are "<arm>\tR\t<phase>\t<metric>\t<value>\t<unit>\t<note>".
usage: summarize_s25c_rows.py <raw file>"""
import collections, statistics, sys
rows = collections.defaultdict(list)
order = []
for line in open(sys.argv[1]):
    p = line.rstrip('\n').split('\t')
    if len(p) < 5 or p[1] != 'R':
        continue
    key = (p[0], p[3])
    try:
        rows[key].append(float(p[4]))
    except ValueError:
        continue
    if key not in order:
        order.append(key)
for arm, metric in sorted(order):
    v = rows[(arm, metric)]
    print(f'{arm:6s} {metric:28s} n={len(v)} median {statistics.median(v):.6g}  min {min(v):.6g}  max {max(v):.6g}')
