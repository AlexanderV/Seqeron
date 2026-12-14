#!/usr/bin/env python3
"""S2.15b: the table of rows P1 / P1c / A1 from the rows of p1_session.sh. For every <label> (head) and cell: the three operations; figure = the median over the processes of the per-process median of the block ratios
B / A (A = the S1 head), q25 - q75 and min - max over the processes, n = the processes; the null (A = B = the S1 head) of the same label beside it; verdict flags: LOW (< 0.97), null OFF (outside 0.97 - 1.03).
Several rows directories are pooled by label and cell (a second session of the same head): the pooled figure is the median over all the processes.
usage: p1_summarize.py [--out <prefix>] <rows dir>...      (rows dirs hold <label>/{ab,null}_<input>_<kind>_t<threads>.txt)"""
import glob, os, re, statistics, sys

PAT = re.compile(r'^AB (\S+)\s+A\s+(\d+)\s+B\s+(\d+)\s+B/A median-of-paired ([\d.]+)')
OPS = ('count_present', 'locate', 'count_absent')
args = sys.argv[1:]; out = None
if '--out' in args:
    i = args.index('--out'); out = args[i + 1]; del args[i:i + 2]
data = {}
for d in args:
    for path in sorted(glob.glob(os.path.join(d, '*', '*.txt'))):
        label = os.path.basename(os.path.dirname(path)); name = os.path.basename(path)[:-4]
        mode, rest = name.split('_', 1); cell, th = rest.rsplit('_t', 1); cell = ':'.join(cell.rsplit('_', 1))
        for line in open(path):
            m = PAT.match(line)
            if m: data.setdefault((label, cell, th), {}).setdefault(mode, {}).setdefault(m.group(1), []).append(float(m.group(4)))
def q(s, f): return s[min(len(s) - 1, int(f * len(s)))]
lines = []; rows = ['label\tcell\tthreads\toperation\tprocesses\tmedian\tp25\tp75\tmin\tmax\tnull_n\tnull_median\tnull_min\tnull_max\tflags']
for (label, cell, th) in sorted(data):
    for op in OPS:
        v = data[(label, cell, th)].get('ab', {}).get(op); nv = data[(label, cell, th)].get('null', {}).get(op)
        if not v: continue
        s = sorted(v); med = statistics.median(v); flags = []
        if med < 0.97: flags.append('LOW')
        nmed = nmin = nmax = ''; nn = 0
        if nv:
            ns = sorted(nv); nmed = '%.4f' % statistics.median(nv); nmin = '%.4f' % ns[0]; nmax = '%.4f' % ns[-1]; nn = len(nv)
            if not 0.97 <= statistics.median(nv) <= 1.03: flags.append('null OFF')
        else: flags.append('no null')
        rows.append('%s\t%s\t%s\t%s\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%d\t%s\t%s\t%s\t%s' % (label, cell, th, op, len(v), med, q(s, .25), q(s, .75), s[0], s[-1], nn, nmed, nmin, nmax, ','.join(flags)))
        lines.append('%-7s %s:%s %-13s B/A %.4f [q25-q75 %.4f - %.4f, min-max %.4f - %.4f] n=%d   null %s [%s - %s] n=%d  %s' % (label, cell, th, op, med, q(s, .25), q(s, .75), s[0], s[-1], len(v), nmed, nmin, nmax, nn, ' '.join(flags)))
txt = '\n'.join(lines); print(txt)
if out: open(out + '.tsv', 'w').write('\n'.join(rows) + '\n'); open(out + '.txt', 'w').write(txt + '\n')
