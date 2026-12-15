#!/usr/bin/env python3
"""The identity gate of work package S2.12b: the five reference containers through the public builder (the Bench, `sesa build`, PSI on) with and without a scratch directory and with one and four threads: the SHA-256 of every container is the reference hash.

  run_s212b_identity.py <bench build directory> <data directory> <work directory> <scratch directory (another directory, on another file system if there is one)> <out file> [case ...]

A case is NAME (dna_10m, rep_10m, prot_1m, dna_100m, dna_500m: data/NAME.txt, or the path /tmp/stbench/o39/dna_500m.txt for the last) or NAME:CONFIG[,CONFIG...] with CONFIG one of t4 (four threads, the Bench default: the scratch directory is the work directory), t1 (one thread), t4none (no scratch
directory is named: the scratch is beside the target), t4other (four threads, all the scratch in the scratch directory argument), t1other. Default: every case with t4, t1, t4none, t4other, t1other, and dna_500m with t4 only. Each line of the out file is one check; the last line is the verdict.
Nothing may be left in the scratch directory or beside the container after a build."""
import hashlib, os, shutil, subprocess, sys, time

REFERENCE = {
    'dna_10m': '21718e29fe670d499912bb8d0ab2f823c2357174c9307d8143a44a5d9de60026',
    'rep_10m': '924545d61c412898f0bae579ff20e76798c459afe7317c1aae3a7b20523c9021',
    'prot_1m': 'e48fc4ce430b7e0975d94e2e870cd8cfebc4b06b26c4345dac2c266e4b4491d5',
    'dna_100m': 'd6717e642c1b1a1e51118b1d3c91154f0f1a61fcac89eb150b728c52b719b916',
    'dna_500m': 'ab8da4b17cbf71226784d6214cd1707a03073fdbc33531c4f33e5c8358c6cfed',
}
CONFIGS = {'t4': (4, None), 't1': (1, None), 't4none': (4, 'none'), 't4other': (4, 'other'), 't1other': (1, 'other')}
ALL = ['t4', 't1', 't4none', 't4other', 't1other']
bench, data, work, scratch, out = sys.argv[1:6]
cases = sys.argv[6:] or ['prot_1m', 'dna_10m', 'rep_10m', 'dna_100m', 'dna_500m:t4']
env = dict(os.environ, DOTNET_CLI_TELEMETRY_OPTOUT='1', DOTNET_NOLOGO='1')
dll = os.path.join(bench, 'SuffixTree.Esa.Bench.dll')
log = open(out, 'w')
failures = []


def say(line):
    print(line, flush=True)
    log.write(line + '\n')
    log.flush()


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        while True:
            b = f.read(1 << 24)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def rows(txt):
    d = {}
    for line in txt.splitlines():
        f = line.split('\t')
        if len(f) >= 4 and f[0] == 'R':
            d[f[2]] = f[3]
    return d


for case in cases:
    name, _, cfgs = case.partition(':')
    path = '/tmp/stbench/o39/dna_500m.txt' if name == 'dna_500m' and os.path.exists('/tmp/stbench/o39/dna_500m.txt') else os.path.join(data, name + '.txt')
    for cfg in (cfgs.split(',') if cfgs else ALL):
        threads, where = CONFIGS[cfg]
        shutil.rmtree(work, ignore_errors=True)
        shutil.rmtree(scratch, ignore_errors=True)
        os.makedirs(work)
        os.makedirs(scratch)
        args = ['dotnet', dll, 'sesa', 'build', '--input', path, '--work', work, '--threads', str(threads), '--keep', 'true', '--label', f'{name}.{cfg}']
        if where == 'none':
            args += ['--scratch', 'none']
        elif where == 'other':
            args += ['--scratch', scratch]
        t = time.time()
        p = subprocess.run(args, env=env, capture_output=True, text=True)
        d = rows(p.stdout)
        target = os.path.join(work, 'out.sesa')
        label = f'{name} {cfg}'
        if not os.path.exists(target):
            say(f'FAIL  {label}: no container ({(p.stdout + p.stderr)[-300:]})'.replace('\n', ' '))
            failures.append(label)
            continue
        h = sha(target)
        left = sorted(os.listdir(work)) + [os.path.join('scratch', x) for x in sorted(os.listdir(scratch))]
        left = [x for x in left if x != 'out.sesa']
        ok = h == REFERENCE[name] and not left
        say(f'{"ok   " if ok else "FAIL "} {label}: sha256 {h[:16]}... {"EQUAL" if h == REFERENCE[name] else "DIFFERENT from " + REFERENCE[name][:16]}; total {d.get("total_s", "?")} s, RssAnon {d.get("rssanon_peak_mb", "?")} MB, threads_used {d.get("threads_used", "?")}, {time.time() - t:.0f} s wall; left behind: {left or "nothing"}')
        if not ok:
            failures.append(label)
        shutil.rmtree(work, ignore_errors=True)
say('RESULT: ' + ('PASS' if not failures else 'FAIL ' + '; '.join(failures)))
