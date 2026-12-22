#!/usr/bin/env python3
"""S2.15b, the rows added after the run: the table of the rows of px_session.sh. Per label: the figure (the median over the processes of the per-process median of the block ratios B / A, A = the S1 head), q25 - q75, min - max, n;
the null (A = B = the S1 head) beside it; the bytes per call and the gen0 collections per second of the two sides (medians over the processes). Several rows directories are pooled by label (a second session).
usage: px_summarize.py [--out <prefix>] <rows dir>...      (rows dirs hold <label>/{ab,null}_<op>_t<threads>.txt)"""
import glob, os, re, statistics, sys
R = re.compile(r'^PROBE (\S+) threads (\d+) B/A median-of-paired ([\d.]+)')
S = re.compile(r'^PROBE (\S+) threads (\d+) ([AB]): calls/s (\d+)\s+bytes/call ([\d.]+)\s+gen0/s ([\d.]+)')
args = sys.argv[1:]; out = None
if '--out' in args:
    i = args.index('--out'); out = args[i + 1]; del args[i:i + 2]
data = {}
for d in args:
    for path in sorted(glob.glob(os.path.join(d, '*', '*.txt'))):
        label = os.path.basename(os.path.dirname(path)); mode, rest = os.path.basename(path)[:-4].split('_', 1); op, th = rest.rsplit('_t', 1)
        e = data.setdefault((label, op, th), {}).setdefault(mode, {'r': [], 'bA': [], 'bB': [], 'gA': [], 'gB': [], 'tA': [], 'tB': []})
        for line in open(path):
            m = R.match(line)
            if m: e['r'].append(float(m.group(3)))
            m = S.match(line)
            if m: e['b' + m.group(3)].append(float(m.group(5))); e['g' + m.group(3)].append(float(m.group(6))); e['t' + m.group(3)].append(float(m.group(4)))
def q(s, f): return s[min(len(s) - 1, int(f * len(s)))]
lines = []; rows = ['label\top\tthreads\tprocesses\tmedian\tp25\tp75\tmin\tmax\tnull_n\tnull_median\tnull_p25\tnull_p75\tnull_min\tnull_max\tbytes_call_A\tbytes_call_B\tgen0_per_s_A\tgen0_per_s_B\tflags']
for (label, op, th) in sorted(data):
    ab = data[(label, op, th)].get('ab'); nu = data[(label, op, th)].get('null')
    if (not ab or not ab['r']) and nu and nu['r']:                      # a block of the null alone (the survey: labels null_start, null_end)
        ns = sorted(nu['r']); lines.append('%-10s %s t%s null block (A = B = the S1 head) median %.4f [q25-q75 %.4f - %.4f, min-max %.4f - %.4f] n=%d' % (label, op, th, statistics.median(ns), q(ns, .25), q(ns, .75), ns[0], ns[-1], len(ns)))
        rows.append('%s\t%s\t%s\t0\t\t\t\t\t\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t\t\t\t\tnull block' % (label, op, th, len(ns), statistics.median(ns), q(ns, .25), q(ns, .75), ns[0], ns[-1]))
        continue
    if not ab or not ab['r']: continue
    s = sorted(ab['r']); med = statistics.median(s); fl = []
    if med < 0.97: fl.append('LOW')
    ns = sorted(nu['r']) if nu and nu['r'] else []
    if not ns: fl.append('no null')
    elif not 0.97 <= statistics.median(ns) <= 1.03: fl.append('null OFF')
    f = lambda x: statistics.median(x) if x else float('nan')
    rows.append('%s\t%s\t%s\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%d\t%s\t%s\t%s\t%s\t%s\t%.2f\t%.2f\t%.2f\t%.2f\t%s' % (label, op, th, len(s), med, q(s, .25), q(s, .75), s[0], s[-1], len(ns),
        '%.4f' % statistics.median(ns) if ns else '', '%.4f' % q(ns, .25) if ns else '', '%.4f' % q(ns, .75) if ns else '', '%.4f' % ns[0] if ns else '', '%.4f' % ns[-1] if ns else '', f(ab['bA']), f(ab['bB']), f(ab['gA']), f(ab['gB']), ','.join(fl)))
    lines.append('%-8s %s t%s B/A %.4f [q25-q75 %.4f - %.4f, min-max %.4f - %.4f] n=%d   null %s [q25-q75 %s - %s] n=%d   bytes/call A %.2f B %.2f  gen0/s A %.2f B %.2f  %s' % (label, op, th, med, q(s, .25), q(s, .75), s[0], s[-1], len(s),
        '%.4f' % statistics.median(ns) if ns else '-', '%.4f' % q(ns, .25) if ns else '-', '%.4f' % q(ns, .75) if ns else '-', len(ns), f(ab['bA']), f(ab['bB']), f(ab['gA']), f(ab['gB']), ' '.join(fl)))
pool = {}
for (label, op, th), v in data.items():
    if label.startswith('null_') and v.get('null'): pool.setdefault((op, th), []).extend(v['null']['r'])
for (op, th), v in sorted(pool.items()):
    sv = sorted(v); lines.append('pooled null blocks %s t%s median %.4f [q25-q75 %.4f - %.4f, min-max %.4f - %.4f] n=%d' % (op, th, statistics.median(sv), q(sv, .25), q(sv, .75), sv[0], sv[-1], len(sv)))
txt = '\n'.join(lines); print(txt)
if out: open(out + '.tsv', 'w').write('\n'.join(rows) + '\n'); open(out + '.txt', 'w').write(txt + '\n')
