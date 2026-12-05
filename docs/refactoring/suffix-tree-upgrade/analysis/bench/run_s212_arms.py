#!/usr/bin/env python3
"""The alternating-arms session of work package S2.12 (the method of run_s214_arms.py: one fresh process per figure, the arms in every round in an order that is rotated by one place per round, the null arm inside every round) for the time of the production build
through the public builder against the internal path: `SuffixTree.Esa.Bench sesa build` prints `total_s` (inside the build) and `wall_s` (around the call: the validation and the facade included) and `rssanon_peak_mb`.

usage: run_s212_arms.py <input text> <rounds> <out.tsv> <arm>[,<arm>...] [--work-dir <dir>] [--psi false]
       run_s212_arms.py --summarize <rows.tsv>
       arm: label=<directory of a Bench build>[@<extra argument>[@<extra argument>...]], e.g.
            H=/tmp/stbench/s212/bin_head          (the Bench of the start head: the internal path)
            Hn=/tmp/stbench/s212/bin_head         (the null: the same again)
            N=/tmp/stbench/s212/bin_new           (the new Bench: the public builder with a callback and a token)
            NI=/tmp/stbench/s212/bin_new@--internal@true   (the new Bench on the internal path)
       the first arm is the reference, the second the null."""
import os, statistics, subprocess, sys


def med(v):
    return statistics.median(v)


KEYS = ('total_s', 'wall_s', 'rssanon_peak_mb')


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
    for key in KEYS:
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

target, rounds, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
arms = []
for spec in sys.argv[4].split(','):
    label, rest = spec.split('=', 1)
    parts = rest.split('@')
    arms.append((label, parts[0], parts[1:]))
extra = sys.argv[5:]
psi = 'true'
workdir = '/tmp/stbench/s212/work_arms'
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


def run(label, directory, more):
    dll = os.path.join(directory, 'SuffixTree.Esa.Bench.dll')
    work = os.path.join(workdir, 'b-' + label)
    os.makedirs(work, exist_ok=True)
    args = ['dotnet', dll, 'sesa', 'build', '--input', target, '--work', work, '--threads', '4', '--keep', 'false', '--psi', psi, '--label', label] + more
    txt = subprocess.run(args, env=env, capture_output=True, text=True).stdout
    return rows_of(txt)


with open(out, 'w') as fh:
    fh.write('round\tarm\ttotal_s\twall_s\trssanon_peak_mb\tpath\n')
    for r in range(rounds):
        order = arms[r % len(arms):] + arms[:r % len(arms)]
        for label, directory, more in order:
            d = run(label, directory, more)
            fh.write(f"{r}\t{label}\t{d.get('total_s', '')}\t{d.get('wall_s', '')}\t{d.get('rssanon_peak_mb', '')}\t{d.get('path', 'internal')}\n")
            fh.flush()
            print(f"round {r} {label}: total {d.get('total_s')} s, wall {d.get('wall_s')} s, RssAnon {d.get('rssanon_peak_mb')} MB, path {d.get('path', 'internal')}", flush=True)
summarize(out)
