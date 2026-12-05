#!/usr/bin/env python3
"""Work package S2.12, gate 4: the latency of a cancel request inside every phase of a build through the public builder. One build with `--progress-rows true` gives the begin and the end of every phase (seconds since the call); then, for every phase and every point
(a fraction of the phase, default 0.1 / 0.5 / 0.9), one build with `--cancel-phase <phase> --cancel-after-ms <fraction of the phase's seconds>` that cancels its token that long after the phase began and reports the seconds from the request to the OperationCanceledException
(`cancel_latency_s`), the phase that was running when the request was made (`cancel_phase`) and what was left in the work directory (`cancel_left`).

usage: run_s212_cancel.py <Bench build dir> <input text> <out.tsv> [--work-dir <dir>] [--points 0.1,0.5,0.9] [--phases LcpChild,Bwt] [--threads 4]"""
import os, subprocess, sys

bench, target, out = sys.argv[1], sys.argv[2], sys.argv[3]
workdir = '/tmp/stbench/s212/work_cancel'
points = [0.1, 0.5, 0.9]
only = None
threads = '4'
i = 4
while i < len(sys.argv):
    if sys.argv[i] == '--work-dir':
        workdir = sys.argv[i + 1]
    elif sys.argv[i] == '--points':
        points = [float(x) for x in sys.argv[i + 1].split(',')]
    elif sys.argv[i] == '--phases':
        only = sys.argv[i + 1].split(',')
    elif sys.argv[i] == '--threads':
        threads = sys.argv[i + 1]
    i += 2
os.makedirs(workdir, exist_ok=True)
env = dict(os.environ, PATH=os.environ['PATH'] + ':/root/.dotnet', DOTNET_ROOT='/root/.dotnet', DOTNET_CLI_TELEMETRY_OPTOUT='1', DOTNET_NOLOGO='1')
dll = os.path.join(bench, 'SuffixTree.Esa.Bench.dll')


def run(extra):
    args = ['dotnet', dll, 'sesa', 'build', '--input', target, '--work', workdir, '--threads', threads, '--keep', 'false', '--label', 'cancel'] + extra
    return subprocess.run(args, env=env, capture_output=True, text=True).stdout


def rows(text):
    result = []
    for line in text.splitlines():
        f = line.split('\t')
        if len(f) >= 4 and f[0] == 'R':
            result.append(f)
    return result


# the timeline of an uninterrupted build
timeline = {}
for f in rows(run(['--progress-rows', 'true'])):
    if f[1] != 'sesa-progress':
        continue
    at = float(f[5].split(' at ')[1].split(' s')[0])
    phase, fraction = f[2], float(f[3])
    if fraction == 0:
        timeline.setdefault(phase, [at, at])[0] = at
    if fraction == 1:
        timeline.setdefault(phase, [at, at])[1] = at
print('timeline (seconds since the call):')
for phase, (b, e) in timeline.items():
    print(f'  {phase:12s} {b:8.3f} .. {e:8.3f}  ({e - b:7.3f} s)')

with open(out, 'w') as fh:
    fh.write('phase\tpoint\tafter_ms\tphase_running\tlatency_s\tcancelled\tleft\n')
    for phase, (b, e) in timeline.items():
        if e - b < 0.05 or (only is not None and phase not in only):
            continue
        for point in points:
            after = int((e - b) * point * 1000)
            got = rows(run(['--cancel-phase', phase, '--cancel-after-ms', str(after)]))
            d = {f[2]: f[3] for f in got}
            notes = {f[2]: (f[5] if len(f) > 5 else '') for f in got}
            cancelled = 'yes' if '(cancelled)' in notes.get('cancel_latency_s', '') else 'no'
            line = f"{phase}\t{point}\t{after}\t{d.get('cancel_phase', '')}\t{d.get('cancel_latency_s', '')}\t{cancelled}\t{d.get('cancel_left', '')}"
            fh.write(line + '\n')
            fh.flush()
            print(line, flush=True)
