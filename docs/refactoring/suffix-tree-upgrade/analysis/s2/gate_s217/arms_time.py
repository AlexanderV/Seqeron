#!/usr/bin/env python3
"""S2.17 measurement script (rows F7 and F8), outside src/ and apps/: the method of analysis/bench/run_s214_arms.py and of arms_time.py of S2.16b (fresh processes, the arms rotated by one place a round, the null arm in every round).
H = the arm that is the reference, Hn = the same arm again (the null), N = the arm under test. Every arm is one `sesa resume build` (four threads, fsync on, PSI off unless --psi true) of one input, with the build of the head or of the change
(the DLL), as a text or as a FASTA file, with Resume on or off; the figure is `total_s` (inside the build) and the arm's RssAnon (its own sampler); the Resume rows (state_bytes, state_writes, ckpt_total_s, verify_s) are kept.
A cell's figure = the ratio of the medians of total_s (N / H and the null Hn / H) with the per-round ratios, their median and range; the null must lie in 0.97 - 1.03 or the reading is OFF (and is repeated with more rounds, pooled).
usage: arms_time.py --cell NAME --work DIR --out FILE.tsv --rounds 5 [--psi false] --arm H=DLL,INPUT,text|fasta,on|off --arm Hn=... --arm N=...      (the rows of earlier rounds in FILE are kept and used: a restart does not lose them)
       arms_time.py --summarize FILE.tsv [--cell NAME]
A process that fails is reported with its exit code and the round is not counted. Nothing here is shipped."""
import os
import shutil
import statistics
import subprocess
import sys
import time

FIELDS = ['cell', 'round', 'arm', 'rc', 'total_s', 'wall_s', 'scan_s', 'rssanon_peak_mb', 'state_bytes', 'state_writes', 'ckpt_total_s', 'verify_s']


def run_arm(spec, work, psi, cell):
    dll, text, fmt, resume = spec.split(',')
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    cmd = ['dotnet', dll, 'sesa', 'resume', 'build', '--input', text, '--work', work, '--threads', '4', '--psi', psi, '--fsync', 'true', '--resume', 'true' if resume == 'on' else 'false', '--keep', 'false', '--hash', 'false', '--markers', 'false', '--label', cell]
    if fmt == 'fasta':
        cmd += ['--format', 'fasta']
    t0 = time.time()
    p = subprocess.run(cmd, capture_output=True, text=True)
    wall = time.time() - t0
    shutil.rmtree(work, ignore_errors=True)
    rows = {}
    for line in p.stdout.splitlines():
        f = line.split('\t')
        if len(f) >= 5 and f[0] == 'R':
            rows[f[2]] = f[3]
    return p.returncode, wall, rows


def summarize(path, cell=None):
    rows = [r.rstrip('\n').split('\t') for r in open(path)]
    head, data = rows[0], rows[1:]
    ix = {k: i for i, k in enumerate(head)}
    for c in sorted({r[ix['cell']] for r in data if cell is None or r[ix['cell']] == cell}):
        mine = [r for r in data if r[ix['cell']] == c and r[ix['rc']] == '0']
        arms = sorted({r[ix['arm']] for r in mine})
        by = {a: {int(r[ix['round']]): r for r in mine if r[ix['arm']] == a} for a in arms}
        full = sorted(set.intersection(*[set(by[a]) for a in arms])) if arms else []
        print(f'== {c}: {len(full)} complete rounds')

        def med(a, key):
            vals = [float(by[a][k][ix[key]]) for k in full if by[a][k][ix[key]] != '']
            return statistics.median(vals) if vals else float('nan')
        for a in arms:
            tot = [float(by[a][k][ix['total_s']]) for k in full]
            print(f"   {a:>3}: total_s median {med(a, 'total_s'):8.3f} (min {min(tot):.3f} max {max(tot):.3f})  rss {med(a, 'rssanon_peak_mb'):.1f}  scan_s {med(a, 'scan_s'):.3f}  state_bytes {med(a, 'state_bytes'):.0f}  state_writes {med(a, 'state_writes'):.0f}  ckpt_total_s {med(a, 'ckpt_total_s'):.3f}  verify_s {med(a, 'verify_s'):.3f}")
        if 'H' in by and full:
            for a in arms:
                if a == 'H':
                    continue
                ratio = med(a, 'total_s') / med('H', 'total_s')
                per = [float(by[a][k][ix['total_s']]) / float(by['H'][k][ix['total_s']]) for k in full]
                print(f"   {a} / H = {ratio:.4f}   per round median {statistics.median(per):.4f} range {min(per):.4f} - {max(per):.4f}")
            if 'Hn' in by and 'N' in by:
                null = med('Hn', 'total_s') / med('H', 'total_s')
                n = med('N', 'total_s') / med('H', 'total_s')
                print(f"   N / H = {n:.4f}, null Hn / H = {null:.4f}: the null is {'inside' if 0.97 <= null <= 1.03 else 'OUTSIDE'} 0.97 - 1.03 ({'the reading is OFF: repeat with more rounds' if not 0.97 <= null <= 1.03 else 'the reading stands'}); N / H {'<=' if n <= 1.03 else '>'} 1.03")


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
            lab, _, spec = argv[i + 1].partition('=')
            arms.append((lab, spec))
            i += 2
        else:
            opt[argv[i]] = argv[i + 1]
            i += 2
    for key in ('--cell', '--work', '--out', '--rounds'):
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
            fh.write('\t'.join(FIELDS) + '\n')
        for rnd in range(int(opt['--rounds'])):
            order = arms[rnd % len(arms):] + arms[:rnd % len(arms)]
            for lab, spec in order:
                if (opt['--cell'], rnd, lab) in done:
                    continue
                rc, wall, rows = run_arm(spec, opt['--work'], psi, opt['--cell'])
                line = [opt['--cell'], str(rnd), lab, str(rc), rows.get('total_s', ''), f'{wall:.1f}', rows.get('scan_s', ''), rows.get('rssanon_peak_mb', ''), rows.get('state_bytes', ''), rows.get('state_writes', ''), rows.get('ckpt_total_s', ''), rows.get('verify_s', '')]
                fh.write('\t'.join(line) + '\n')
                fh.flush()
                print('\t'.join(line), flush=True)
    summarize(out, opt['--cell'])
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
