#!/usr/bin/env python3
"""The navigator rows of S2.5b (run_s25b_nav_ab.sh): one line per cell file. The figure of a process is the minimum of its warm calls (and, second, the median of its last five calls). Arms: base (the S1 head), base2 (a second copy of base: the null),
   s24 (the S2.4 head) and new (the code under test; the arms that a file does not have are left out). The pooled ratio is the median over the processes of an arm divided by the median over the processes of base (a TIME ratio: the speed is its
   inverse, the gate is a speed of at least 0.97, i.e. a time ratio of at most 1.031); the paired ratio is the median (with quartiles) of the arm / base of the processes of one round. The null (base2) is treated the same way: its pooled ratio and its
   paired range are the spread of the instrument for the cell. Checks: every row of every arm has the same count of results and checksum.
   usage: summarize_s25b_nav.py <rows file>... > summary.tsv"""
import re, sys, statistics as st


def q(xs, f):
    xs = sorted(xs)
    return xs[int(f * (len(xs) - 1))]


print('# arms other than base, base2, s24 and new are variants of the code under test: their pooled time ratio against base is appended as <name>/base columns after the table, one line per cell')
print('cell\tn_proc\tnew/base\tspeed\tnull/base\tpaired_new/base\tq25\tq75\tpaired_null\tnull_q25\tnull_q75\tnull_min\tnull_max\tsteady_new/base\tsteady_null/base\ts24/base\ts24_speed\tnew/s24\tresults_checksum_equal\tfinished')
for path in sys.argv[1:]:
    mins, steady, res = {}, {}, set()
    finished = False
    for line in open(path):
        if line.startswith('done'):
            finished = True
            continue
        p = line.rstrip('\n').split('\t')
        if len(p) < 3:
            continue
        t = '\t'.join(p[2:])
        m = re.search(r'warm_median_s\t[0-9.]+\ts\tmedian of \d+ warm calls \([^)]*\) \[([0-9.]+) \.\. ([0-9.]+)\]', t)
        m2 = re.search(r'steady_median_s\t([0-9.]+)\ts', t)
        r = re.search(r'_results\t(\d+)\tcount', t)
        c = re.search(r'_checksum\t(\d+)\tcount', t)
        if m:
            mins.setdefault(p[1], {})[int(p[0])] = float(m.group(1))
        if m2:
            steady.setdefault(p[1], {})[int(p[0])] = float(m2.group(1))
        if r and c:
            res.add((r.group(1), c.group(1)))
    b, b2, n = mins['base'], mins['base2'], mins['new']
    s24 = mins.get('s24')
    pooled = st.median(n.values()) / st.median(b.values())
    pooled0 = st.median(b2.values()) / st.median(b.values())
    rr = [n[i] / b[i] for i in b if i in n]
    r0 = [b2[i] / b[i] for i in b if i in b2]
    sp = st.median(steady['new'].values()) / st.median(steady['base'].values())
    sp0 = st.median(steady['base2'].values()) / st.median(steady['base'].values())
    ps24 = st.median(s24.values()) / st.median(b.values()) if s24 else float('nan')
    pns24 = st.median(n.values()) / st.median(s24.values()) if s24 else float('nan')
    cell = path.split('/')[-1].replace('rows_', '').replace('.tsv', '')
    print('%s\t%d\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%s\t%s' % (
        cell, len(rr), pooled, 1 / pooled, pooled0, st.median(rr), q(rr, .25), q(rr, .75), st.median(r0), q(r0, .25), q(r0, .75), min(r0), max(r0), sp, sp0, ps24, 1 / ps24 if s24 else float('nan'), pns24,
        'yes' if len(res) == 1 else 'NO %s' % sorted(res), finished))
    for arm in sorted(set(mins) - {'base', 'base2', 's24', 'new'}):
        pa = st.median(mins[arm].values()) / st.median(b.values())
        ra = [mins[arm][i] / b[i] for i in b if i in mins[arm]]
        print('#variant\t%s\t%s\tn %d\t%s/base %.3f\tspeed %.3f\tpaired %.3f (q25 %.3f q75 %.3f)\tnull %.3f' % (cell, arm, len(ra), arm, pa, 1 / pa, st.median(ra), q(ra, .25), q(ra, .75), pooled0))
