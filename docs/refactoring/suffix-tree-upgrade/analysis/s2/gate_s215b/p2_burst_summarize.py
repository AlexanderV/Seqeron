#!/usr/bin/env python3
"""S2.15b P2x: the table of the rows of p2_burst.sh: per label, the speed ratio B / A of the cost per call in bursts at the minimum, p05, p25 and p50 of the bursts: the median over the processes, min - max, n; the null beside it.
usage: p2_burst_summarize.py <rows dir>...   (rows dirs hold <label>/{ab,null}.txt)"""
import glob, os, re, statistics, sys
R = re.compile(r'^BURST (\S+) speed B/A\s+min ([\d.]+)\s+p05 ([\d.]+)\s+p25 ([\d.]+)\s+p50 ([\d.]+)')
C = re.compile(r'^BURST (\S+) K \d+ bursts \d+ per spec\s+ns/call\s+A: min ([\d.]+) p05 ([\d.]+) p25 ([\d.]+) p50 ([\d.]+)\s+B: min ([\d.]+) p05 ([\d.]+) p25 ([\d.]+) p50 ([\d.]+)')
data = {}
for d in sys.argv[1:]:
    for path in sorted(glob.glob(os.path.join(d, '*', '*.txt'))):
        label = os.path.basename(os.path.dirname(path)); mode = os.path.basename(path)[:-4]
        e = data.setdefault(label, {}).setdefault(mode, {'r': [], 'c': []})
        for line in open(path):
            m = R.match(line)
            if m: e['r'].append([float(m.group(i)) for i in (2, 3, 4, 5)])
            m = C.match(line)
            if m: e['c'].append([float(m.group(i)) for i in range(2, 10)])
for label in sorted(data):
    for mode in ('ab', 'null'):
        e = data[label].get(mode)
        if not e or not e['r']: continue
        cols = list(zip(*e['r'])); cc = list(zip(*e['c']))
        s = '  '.join('%s %.4f [%.4f - %.4f]' % (q, statistics.median(c), min(c), max(c)) for q, c in zip(('min', 'p05', 'p25', 'p50'), cols))
        ns = ' '.join('%s %.1f' % (q, statistics.median(c)) for q, c in zip(('Amin', 'Ap05', 'Ap25', 'Ap50', 'Bmin', 'Bp05', 'Bp25', 'Bp50'), cc))
        print('%-8s %-4s speed B/A (median over %d processes, [min - max])  %s   | ns/call medians: %s' % (label, mode, len(e['r']), s, ns))
