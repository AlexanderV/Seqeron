#!/usr/bin/env python3
"""S2.15 gate rows G1.1, G1.2, G1.3 (PROGRESS-S2.md, "S2.15 pre-registered gate rows"): 100 Mbp (dna_100m) through the public builder, Core and Full.
What it measures: FIVE fresh-process builds of each profile, alternating Core, Full, Core, Full, ..., with `SuffixTree.Esa.Bench sesa build` (it calls EsaIndexBuilder.Build and prints `path facade`), 4 threads,
`--keep false`. Per run: wall_s (the Bench's clock around the call: validation and facade included; the gate statistic of G1.1), total_s (inside the build), the process wall time (external clock), file_size
(B/char = file_size / n, G1.2), rssanon_peak_mb (G0.3), scratch_peak. Summary: median, min, max per profile and the verdict of G1.1 (median wall_s <= 60 s, Core) and G1.2 (B/char <= 12.000, Core); Full is REPORTED (G1.3).
The machine is quieted once before the session (build server down, load < 0.3; a 5 s pause and a sync between the processes) and the libsais drift control brackets the session (common.sh).
usage: g1_build100m.py [<out prefix>] [<runs per profile, default 5>]       default prefix: <RESULTS_DIR>/results_s215_g1_build100m  ->  <prefix>.tsv (raw rows) and <prefix>.txt (summary)
environment: S215_DIR, SEQERON_BENCH_DIR, RESULTS_DIR as in common.sh"""
import os, shutil, statistics, subprocess, sys, time

os.environ['PATH'] = os.environ.get('PATH', '') + ':/root/.dotnet'          # the settings of common.sh for the processes that this script starts directly
os.environ.update(DOTNET_ROOT='/root/.dotnet', DOTNET_CLI_TELEMETRY_OPTOUT='1', DOTNET_NOLOGO='1', DOTNET_gcServer='0')
os.environ.pop('DOTNET_GCHeapHardLimit', None)

HERE = os.path.dirname(os.path.abspath(__file__))
S = os.environ.get('S215_DIR', '/tmp/stbench/s215')
D = os.environ.get('SEQERON_BENCH_DIR', '/tmp/stbench')
RESULTS = os.environ.get('RESULTS_DIR', os.path.normpath(os.path.join(HERE, '..', '..', 'bench')))
prefix = sys.argv[1] if len(sys.argv) > 1 else os.path.join(RESULTS, 'results_s215_g1_build100m')
runs = int(sys.argv[2]) if len(sys.argv) > 2 else 5
text = os.path.join(D, 'data', 'dna_100m.txt')
bench = os.path.join(S, 'bin_new_bench', 'SuffixTree.Esa.Bench.dll')
work = os.path.join(S, 'g1_work')
n = os.path.getsize(text)


def sh(cmd):
    return subprocess.run(['bash', '-c', '. "%s/common.sh"; %s' % (HERE, cmd)], capture_output=True, text=True)


def build(profile):
    shutil.rmtree(work, ignore_errors=True); os.makedirs(work)
    subprocess.run(['sync']); time.sleep(5)   # the deleted files of the run before are written back before the next process starts
    q = 'load ' + ' '.join(open('/proc/loadavg').read().split()[:3])
    cmd = ['dotnet', bench, 'sesa', 'build', '--input', text, '--work', work, '--label', 'dna_100m_' + profile, '--threads', '4', '--keep', 'false']
    if profile == 'core': cmd += ['--psi', 'false']
    t0 = time.perf_counter()
    p = subprocess.run(cmd, capture_output=True, text=True)
    wall = time.perf_counter() - t0
    rows = {}
    for line in p.stdout.splitlines():
        f = line.split('\t')
        if len(f) >= 5 and f[0] == 'R' and f[1] == 'sesa': rows.setdefault(f[2], f[3])
    shutil.rmtree(work, ignore_errors=True)
    return dict(profile=profile, rc=p.returncode, path=rows.get('path', ''), wall_s=float(rows.get('wall_s', 'nan')), total_s=float(rows.get('total_s', 'nan')), process_wall_s=wall,
                file_size=int(rows.get('file_size', 0)), rssanon_peak_mb=float(rows.get('rssanon_peak_mb', 'nan')), scratch_peak=int(rows.get('scratch_peak', 0)), load=q)


head = sh('head_label').stdout.strip()
print(sh('quiet').stdout.strip())   # the condition of the row: the build server down, the load below 0.3 (once, before the session; the load of the builds themselves is not waited for)
print(sh('drift g1_start').stdout.strip())
out = []
for r in range(1, runs + 1):
    for profile in ('core', 'full'):
        x = build(profile); x['round'] = r; out.append(x)
        print('round %d %s rc=%d wall %.2f s total %.2f s process %.2f s size %d (%.3f B/char) rssanon %.1f MB %s' % (r, profile, x['rc'], x['wall_s'], x['total_s'], x['process_wall_s'], x['file_size'], x['file_size'] / n, x['rssanon_peak_mb'], x['path']), flush=True)
print(sh('drift g1_end').stdout.strip())
cols = ['round', 'profile', 'rc', 'path', 'wall_s', 'total_s', 'process_wall_s', 'file_size', 'bytes_per_char', 'rssanon_peak_mb', 'scratch_peak', 'load']
with open(prefix + '.tsv', 'w') as f:
    f.write('\t'.join(cols) + '\n')
    for x in out:
        x['bytes_per_char'] = '%.6f' % (x['file_size'] / n)
        f.write('\t'.join(str(x[c]) for c in cols) + '\n')
lines = ['S2.15 G1 (head %s, input dna_100m, n = %d symbols, 4 threads, public builder, %d fresh processes per profile, alternating)' % (head, n, runs)]
ok = True
for profile in ('core', 'full'):
    v = [x for x in out if x['profile'] == profile]
    w = [x['wall_s'] for x in v]; tw = [x['process_wall_s'] for x in v]; tt = [x['total_s'] for x in v]
    sizes = sorted({x['file_size'] for x in v}); rss = [x['rssanon_peak_mb'] for x in v]
    lines.append('%s: wall_s median %.3f [%.3f - %.3f]; total_s median %.3f; process wall median %.3f [%.3f - %.3f]; file_size %s = %s B/char; rssanon_peak_mb median %.1f max %.1f; rc %s; path %s' % (
        profile, statistics.median(w), min(w), max(w), statistics.median(tt), statistics.median(tw), min(tw), max(tw), sizes, ['%.3f' % (s / n) for s in sizes], statistics.median(rss), max(rss), sorted({x['rc'] for x in v}), sorted({x['path'] for x in v})))
    if profile == 'core':
        g11 = statistics.median(w) <= 60 and all(x['rc'] == 0 for x in v)
        g12 = all(s / n <= 12.0 for s in sizes)
        lines.append('G1.1 Core median wall_s %.3f <= 60 s: %s' % (statistics.median(w), 'MET' if g11 else 'NOT MET'))
        lines.append('G1.2 Core %.3f B/char <= 12.000: %s' % (max(sizes) / n, 'MET' if g12 else 'NOT MET'))
        ok = ok and g11 and g12
    else:
        lines.append('G1.3 Full (reported): median wall_s %.3f, %.3f B/char (S2.14b reference: 22.68 s, 13.250)' % (statistics.median(w), max(sizes) / n))
lines.append('G0.3 (this session) max rssanon_peak_mb of the 10 builds: %.1f MB (<= 320: %s)' % (max(x['rssanon_peak_mb'] for x in out), 'MET' if max(x['rssanon_peak_mb'] for x in out) <= 320 else 'NOT MET'))
open(prefix + '.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
sys.exit(0 if ok else 1)
