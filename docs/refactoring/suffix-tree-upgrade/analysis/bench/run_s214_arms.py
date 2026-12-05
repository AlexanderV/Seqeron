#!/usr/bin/env python3
"""The alternating-arms session of work package S2.14 (the method of run_s29_arms.py: one fresh process per figure, the arms in every round in an order that is rotated by one place per round, the null arm inside every round), for the two figures that the package may
move: the time of the production build (`SuffixTree.Esa.Bench sesa build`, the whole `SesaBuilder.Build`) and the time of the Structure level (`sesa handoff open --level structure`), and the RssAnon of both that the Bench prints. Rows go to <out.tsv> as they come; the summary is
printed at the end (the median of every arm, the ratio of every arm to the first, per round, with its range).

usage: run_s214_arms.py build <input text> <rounds> <out.tsv> <arm>[,<arm>...] [--psi false] [--work-dir <dir>]
       run_s214_arms.py structure <container> <rounds> <out.tsv> <arm>[,<arm>...] [--work-dir <dir>]
       run_s214_arms.py --summarize <rows.tsv>
       arms: name=<directory of the Bench build>, e.g.  H=/tmp/stbench/s214/bin_head  Hn=/tmp/stbench/s214/bin_head  N=/tmp/stbench/s214/bin_a2 ; the first arm is the reference (the head before the change), the second the null (the same build again)
environment: SEQERON_BENCH_DIR (unused here: the paths are arguments)"""
import os, statistics, subprocess, sys


def med(v):
    return statistics.median(v)


def summarize(path):
    lines = [l.rstrip('\n').split('\t') for l in open(path) if l.strip()]
    cols = lines[0]
    rows = [dict(zip(cols, f)) for f in lines[1:]]
    labels = []
    for r in rows:
        if r['arm'] not in labels:
            labels.append(r['arm'])
    ref = labels[0]
    rounds = sorted({int(r['round']) for r in rows})
    print(f'== {path}: {len(rounds)} rounds, arms {labels}')
    for key in ('seconds', 'rssanon_peak_mb'):
        print(f'-- {key}')
        by = {l: {int(r['round']): float(r[key]) for r in rows if r['arm'] == l and r.get(key) not in (None, '')} for l in labels}
        for l in labels:
            v = list(by[l].values())
            if v:
                print(f'   {l:6s} median {med(v):10.3f}  [{min(v):.3f} - {max(v):.3f}]  n={len(v)}')
        for l in labels[1:]:
            q = sorted(by[l][k] / by[ref][k] for k in by[l] if k in by[ref])
            if q:
                print(f'   {l:6s} / {ref}: ratio of the medians {med(list(by[l].values())) / med(list(by[ref].values())):.4f}   median of the per-round ratios {med(q):.4f}  [{q[0]:.4f} - {q[-1]:.4f}]')


if sys.argv[1] == '--summarize':
    summarize(sys.argv[2])
    sys.exit(0)

mode, target, rounds, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
arms = []
for spec in sys.argv[5].split(','):
    label, directory = spec.split('=', 1)
    arms.append((label, directory))
extra = sys.argv[6:]
psi = 'true'
workdir = '/tmp/stbench/s214/work_arms'
i = 0
while i < len(extra):
    if extra[i] == '--psi':
        psi = extra[i + 1]
    elif extra[i] == '--work-dir':
        workdir = extra[i + 1]
    i += 2
os.makedirs(workdir, exist_ok=True)
env = dict(os.environ, PATH=os.environ['PATH'] + ':/root/.dotnet', DOTNET_ROOT='/root/.dotnet', DOTNET_CLI_TELEMETRY_OPTOUT='1', DOTNET_NOLOGO='1')
for k in ('DOTNET_GCgen0size', 'DOTNET_GCHeapHardLimit', 'DOTNET_gcConcurrent'):
    env.pop(k, None)


def rows_of(text):
    d = {}
    for line in text.splitlines():
        f = line.split('\t')
        if len(f) >= 4 and f[0] == 'R':
            d[f[2]] = f[3]
    return d


def run(label, directory):
    dll = os.path.join(directory, 'SuffixTree.Esa.Bench.dll')
    if mode == 'build':
        work = os.path.join(workdir, 'b-' + label)
        os.makedirs(work, exist_ok=True)
        args = ['dotnet', dll, 'sesa', 'build', '--input', target, '--work', work, '--threads', '4', '--keep', 'false', '--psi', psi, '--label', label]
        key, peak = 'total_s', 'rssanon_peak_mb'
    else:
        work = os.path.join(workdir, 's-' + label)
        os.makedirs(work, exist_ok=True)
        args = ['dotnet', dll, 'sesa', 'handoff', 'open', '--container', target, '--level', 'structure', '--work', work, '--label', label]
        key, peak = 'open_structure_s', 'open_rssanon_peak_mb'
    txt = subprocess.run(args, env=env, capture_output=True, text=True).stdout
    d = rows_of(txt)
    return d.get(key, ''), d.get(peak, ''), d.get('open_result', 'ok' if mode == 'build' else '?'), d


with open(out, 'w') as fh:
    fh.write('round\tarm\tseconds\trssanon_peak_mb\tresult\n')
    for r in range(rounds):
        order = arms[r % len(arms):] + arms[:r % len(arms)]
        for label, directory in order:
            seconds, peak, result, d = run(label, directory)
            fh.write(f'{r}\t{label}\t{seconds}\t{peak}\t{result}\n')
            fh.flush()
            print(f'round {r} {label}: {seconds} s, RssAnon {peak} MB, {result}', flush=True)
summarize(out)
