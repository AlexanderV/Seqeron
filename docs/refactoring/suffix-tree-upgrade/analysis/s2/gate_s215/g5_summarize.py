#!/usr/bin/env python3
"""S2.15 gate row G5.1: the summary of the rows of g5_abapp.sh. Per cell (input, kind, threads) and operation: the median over the processes of the per-process median of the block ratios B / A (B = the head under test,
A = the S1 head), p25 / p75, min, max, the number of processes; the null cell (A = B = the S1 head) beside it. Verdict of a figure: MET if the median is >= 0.97, NOT MET if below; flags (never a rescue): "null low" (the null's
median is below 0.97 too), "below the null's range" (the figure is below the null's minimum). The rows directories are pooled by cell, so that the repeat of a figure below 0.97 (a second session, 10 processes) is a second directory.
usage: g5_summarize.py <rows dir> [<rows dir> ...] [--out <prefix>]       writes <prefix>.tsv and <prefix>.txt (default: the first directory's name with results_s215_g5_summary)"""
import glob, os, re, statistics, sys

PAT = re.compile(r'^AB (\S+)\s+A\s+(\d+)\s+B\s+(\d+)\s+B/A median-of-paired ([\d.]+)')
OPS = ('count_present', 'locate', 'count_absent')
args = sys.argv[1:]
out = None
if '--out' in args:
    i = args.index('--out'); out = args[i + 1]; del args[i:i + 2]
dirs = args
cells = {}
for d in dirs:
    for path in sorted(glob.glob(os.path.join(d, '*.txt'))):
        name = os.path.basename(path)[:-4]
        mode, rest = name.split('_', 1)
        rest, th = rest.rsplit('_t', 1)
        inp, kind = rest.rsplit('_', 1)
        for line in open(path):
            m = PAT.match(line)
            if m:
                cells.setdefault((mode, inp, kind, int(th)), {}).setdefault(m.group(1), []).append(float(m.group(4)))
out = out or os.path.join(os.path.dirname(os.path.abspath(dirs[0])), 'results_s215_g5_summary')
rows = ['mode\tinput\tkind\tthreads\toperation\tprocesses\tmedian\tp25\tp75\tmin\tmax\tverdict']
lines = []
met = notmet = 0
for (mode, inp, kind, th) in sorted(cells, key=lambda k: (k[0], k[1], k[2], k[3])):
    for op in OPS:
        v = cells[(mode, inp, kind, th)].get(op)
        if not v: continue
        s = sorted(v); med = statistics.median(v)
        verdict = ''
        if mode == 'ab':
            ok = med >= 0.97
            nv = cells.get(('null', inp, kind, th), {}).get(op)
            flags = []
            if not ok and nv and statistics.median(nv) < 0.97: flags.append('null low')
            if nv and med < min(nv): flags.append("below the null's range")
            verdict = ('MET' if ok else 'NOT MET') + (' (' + ', '.join(flags) + ')' if flags else '') + (' null median %.4f [%.4f - %.4f] n=%d' % (statistics.median(nv), min(nv), max(nv), len(nv)) if nv else ' no null')
            met += ok; notmet += (not ok)
        rows.append('%s\t%s\t%s\t%d\t%s\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%s' % (mode, inp, kind, th, op, len(v), med, s[min(len(s) - 1, int(0.25 * len(s)))], s[min(len(s) - 1, int(0.75 * len(s)))], s[0], s[-1], verdict))
        if mode == 'ab': lines.append('%s:%s:%d %-13s B/A %.4f [%.4f - %.4f] n=%d  %s' % (inp, kind, th, op, med, s[0], s[-1], len(v), verdict))
lines.append('G5.1: %d figures MET, %d NOT MET (of %d)' % (met, notmet, met + notmet))
open(out + '.tsv', 'w').write('\n'.join(rows) + '\n'); open(out + '.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
sys.exit(0 if notmet == 0 else 1)
