#!/usr/bin/env python3
"""S2.16b measurement script (rows B6 and B6b), outside src/ and apps/: the method of analysis/bench/run_s214_arms.py (fresh processes, the arms rotated by one place a round, the null arm in every round) for the builder alone:
H = the head (the published build A), Hn = the head again (a second copy of A: the null), N = the change (the published build B). Every arm is one `sesa resume build` of the same text (four threads, fsync on, PSI off unless --psi true,
Resume off), run under GcProbe (light sampling: --interval-ms 250, the same for every arm) so that the number of collections that GarbageBound forced, the collector's total pause and the managed bytes allocated are read beside the
Bench's own timer (`total_s`, inside the build). The figure of a cell = the ratio of the medians of total_s (N / H and the null Hn / H); the per-round ratios with their median and range are printed beside it.
usage: arms_time.py --cell NAME --input TEXT --work DIR --probe GcProbe.dll --out FILE.tsv --rounds 5 [--psi false] [--arm LABEL=BENCH_DLL ...]   (arms in the order H, Hn, N; the rows of earlier rounds in FILE are kept and used)
       arms_time.py --summarize FILE.tsv [--cell NAME]
A process that fails is reported with its exit code and the round is not counted. Nothing here is shipped."""
import os
import shutil
import statistics
import subprocess
import sys
import time


def run_arm(label, bench, probe, text, work, psi, cell, scratch_series):
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    t0 = time.time()
    cmd = ['dotnet', probe, '--bench', bench, '--out', scratch_series, '--interval-ms', '250', '--', 'sesa', 'resume', 'build', '--input', text, '--work', work, '--threads', '4', '--psi', psi, '--fsync', 'true',
           '--resume', 'false', '--keep', 'false', '--hash', 'false', '--markers', 'false', '--label', cell]
    p = subprocess.run(cmd, capture_output=True, text=True)
    wall = time.time() - t0
    shutil.rmtree(work, ignore_errors=True)
    rows = {}
    for line in p.stdout.splitlines():
        f = line.split('\t')
        if len(f) >= 5 and f[0] == 'R':
            rows[f[2]] = f[3]
    probe_line = [x for x in p.stderr.splitlines() if x.startswith('GCPROBE ')]
    kv = dict(tok.split('=', 1) for tok in probe_line[-1].split()[1:]) if probe_line else {}
    return p.returncode, wall, rows, kv


def summarize(path, cell=None):
    rows = [r.rstrip('\n').split('\t') for r in open(path)]
    head, data = rows[0], rows[1:]
    ix = {k: i for i, k in enumerate(head)}
    cells = sorted({r[ix['cell']] for r in data if cell is None or r[ix['cell']] == cell})
    for c in cells:
        mine = [r for r in data if r[ix['cell']] == c and r[ix['rc']] == '0']
        arms = sorted({r[ix['arm']] for r in mine})
        by = {a: {int(r[ix['round']]): r for r in mine if r[ix['arm']] == a} for a in arms}
        full = sorted(set.intersection(*[set(by[a]) for a in arms])) if arms else []
        print(f'== {c}: {len(full)} complete rounds')
        def med(a, key):
            vals = [float(by[a][k][ix[key]]) for k in full]
            return statistics.median(vals) if vals else float('nan')
        for a in arms:
            print(f"   {a:>3}: total_s median {med(a, 'total_s'):8.2f}  (min {min(float(by[a][k][ix['total_s']]) for k in full):.2f} max {max(float(by[a][k][ix['total_s']]) for k in full):.2f})  forced {med(a, 'forced')}  gc2 {med(a, 'gc2')}  pause_ms {med(a, 'pause_ms')}  allocated_mb {med(a, 'allocated_mb'):.1f}  rss {med(a, 'rssanon_peak_mb'):.1f}")
        if 'H' in by and full:
            for a in arms:
                if a == 'H':
                    continue
                ratio = med(a, 'total_s') / med('H', 'total_s')
                per = [float(by[a][k][ix['total_s']]) / float(by['H'][k][ix['total_s']]) for k in full]
                print(f"   {a} / H = {ratio:.3f}   per round median {statistics.median(per):.3f} range {min(per):.3f} - {max(per):.3f}")


def main(argv):
    if '--summarize' in argv:
        k = argv.index('--summarize')
        cell = argv[argv.index('--cell') + 1] if '--cell' in argv else None
        summarize(argv[k + 1], cell)
        return 0
    opt, arms = {}, []
    i = 0
    while i < len(argv):
        if argv[i] == '--arm':
            lab, _, dll = argv[i + 1].partition('=')
            arms.append((lab, dll))
            i += 2
        else:
            opt[argv[i]] = argv[i + 1]
            i += 2
    for key in ('--cell', '--input', '--work', '--probe', '--out', '--rounds'):
        if key not in opt:
            print(__doc__)
            return 2
    psi = opt.get('--psi', 'false')
    out = opt['--out']
    new = not os.path.exists(out)
    done = set()
    if not new:
        for r in open(out).read().splitlines()[1:]:
            f = r.split('\t')
            done.add((f[0], int(f[1]), f[2]))
    with open(out, 'a') as fh:
        if new:
            fh.write('cell\tround\tarm\trc\ttotal_s\twall_s\trssanon_peak_mb\tforced\tgc0\tgc1\tgc2\tpause_ms\tallocated_mb\n')
        series = opt['--work'] + '.series.tmp'
        for rnd in range(int(opt['--rounds'])):
            order = arms[rnd % len(arms):] + arms[:rnd % len(arms)]
            for lab, dll in order:
                if (opt['--cell'], rnd, lab) in done:
                    continue
                rc, wall, rows, kv = run_arm(lab, dll, opt['--probe'], opt['--input'], opt['--work'], psi, opt['--cell'], series)
                line = [opt['--cell'], str(rnd), lab, str(rc), rows.get('total_s', ''), f'{wall:.1f}', rows.get('rssanon_peak_mb', ''), kv.get('forced_by_bound', ''), kv.get('gc0', ''), kv.get('gc1', ''), kv.get('gc2', ''),
                        kv.get('pause_ms', ''), f"{int(kv.get('allocated', 0)) / 1e6:.1f}" if kv.get('allocated') else '']
                fh.write('\t'.join(line) + '\n')
                fh.flush()
                print('\t'.join(line), flush=True)
    summarize(out, opt['--cell'])
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
