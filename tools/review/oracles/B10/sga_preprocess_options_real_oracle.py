#!/usr/bin/env python3
"""Real-binary oracle of the remaining `sga preprocess` options (B10, WP r33b): -p 0/1/2, --pe-orphans, --phred64, --suffix,
--discard-quality, -r/-c, --min-gc/--max-gc, --permute-ambiguous, -s, --seed, mixed with -q/-f/-h/-m/--dust.

usage: python3 -I sga_preprocess_options_real_oracle.py OUT.jsonl [SEED=7] [CASES=600]   (needs `sga` 0.10.15 on PATH)
Each row: options, files (1 or 2 lists of [id, seq, qual]), real output "kept" and "orphans" as [[id, seq, qual]] (qual "" = FASTA).
"""
import json, os, random, subprocess, sys, tempfile

A1, A2 = 'GTGACTGGAGTTC', 'ACACTCTTTCCCTACACG'


def read(rng, phred64):
    n = rng.choice([1, 8, 14, 39, 40, 45, 60, 90])
    bias = rng.choice(['ACGT', 'ACGT', 'GGCCAT', 'AATTGC'])
    s = ''.join(rng.choice(bias) for _ in range(n))
    if rng.random() < 0.2:
        i = rng.randrange(len(s) + 1); s = s[:i] + rng.choice([A1, A2, A1 + A2]) + s[i:]
    if rng.random() < 0.1:
        i = rng.randrange(len(s) + 1); s = s[:i] + rng.choice([A1, A2]) + s[i:]
    if rng.random() < 0.25:
        s = list(s)
        for _ in range(rng.choice([1, 1, 2, 5])):
            s[rng.randrange(len(s))] = rng.choice('NNNMRWSYKVHDB.nry' + 'XU' * (rng.random() < 0.1))
        s = ''.join(s)
    if rng.random() < 0.05:
        s = s.lower()
    cut = rng.randrange(0, len(s) + 1)
    base = 64 if phred64 else 33
    q = ''.join(chr(base + (rng.randrange(25, 41) if i < cut else rng.choice([0, 2, 3, 4, 10, 20, 30, 40]))) for i in range(len(s)))
    return s, q


def parse(path):
    if not os.path.exists(path):
        return []
    lines = open(path).read().split('\n')
    out, i = [], 0
    while i < len(lines) and lines[i]:
        if lines[i][0] == '@':
            out.append([lines[i][1:], lines[i + 1], lines[i + 3]]); i += 4
        else:
            out.append([lines[i][1:], lines[i + 1], '']); i += 2
    return out


def main():
    out = open(sys.argv[1], 'w')
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 7
    cases = int(sys.argv[3]) if len(sys.argv) > 3 else 600
    rng = random.Random(seed)
    written = 0
    for ci in range(cases):
        o = dict(peMode=rng.choice([0, 0, 1, 2]), minLength=rng.choice([0, 10, 40]), primerCheck=rng.random() < 0.8,
                 phred64=rng.random() < 0.3, discardQuality=rng.random() < 0.2,
                 permute=rng.random() < 0.4, sample=rng.choice([1.0, 1.0, 0.5, 0.1, 0.9, 0.0]),
                 seed=rng.choice([1, 2, 42, 12345, 2147483647, 3000000000, 4294967295]),
                 suffix=rng.choice(['', '', '_x', '.lib1']), adapters=rng.random() < 0.3,
                 minGc=rng.choice([None, None, 0.0, 0.3, 0.5]), maxGc=rng.choice([None, None, 0.5, 0.7]),
                 dustFilter=rng.random() < 0.2, qualityTrim=rng.choice([0, 0, 3, 20]),
                 qualityFilter=rng.choice([-1, -1, 0, 2]), hardClip=rng.choice([0, 0, 45]))
        with_qual = rng.random() < 0.85
        style = rng.choice(['slash', 'slash', 'same', 'ab', 'fr', 'bad'])
        count = rng.randrange(1, 14)
        ends = {'slash': ('/1', '/2'), 'ab': ('A', 'B'), 'fr': ('f', 'r'), 'same': ('', ''), 'bad': ('x', 'y')}[style]

        def rec(i, end):
            s, q = read(rng, o['phred64'])
            return [f'r{i}{end}', s, q if with_qual else '']

        if o['peMode'] == 0:
            files = [[rec(i, '') for i in range(count)]]
        elif o['peMode'] == 1:
            extra = rng.choice([0, 0, 0, 1, -1])
            files = [[rec(i, ends[0]) for i in range(count)], [rec(i, ends[1]) for i in range(max(1, count + extra))]]
        else:
            files = [[rec(i, ends[e]) for i in range(count) for e in (0, 1)]]
            if rng.random() < 0.2:
                files[0].append(rec(count, ends[0]))
        args = ['sga', 'preprocess', '-p', str(o['peMode']), '-m', str(o['minLength']), '-o', 'out.fq', f"--seed={o['seed']}"]
        if o['peMode']:
            args.append('--pe-orphans=orphans.fq')
        for key, flag in (('phred64', '--phred64'), ('discardQuality', '--discard-quality'), ('permute', '--permute-ambiguous')):
            if o[key]:
                args.append(flag)
        if not o['primerCheck']:
            args.append('--no-primer-check')
        if o['sample'] != 1.0:
            args += ['-s', str(o['sample'])]
        if o['suffix']:
            args.append(f"--suffix={o['suffix']}")
        if o['adapters']:
            args += ['-r', A1, '-c', A2]
        if o['minGc'] is not None:
            args.append(f"--min-gc={o['minGc']}")
        if o['maxGc'] is not None:
            args.append(f"--max-gc={o['maxGc']}")
        if o['dustFilter']:
            args.append('--dust')
        if o['qualityTrim']:
            args += ['-q', str(o['qualityTrim'])]
        if o['qualityFilter'] >= 0:
            args += ['-f', str(o['qualityFilter'])]
        if o['hardClip']:
            args += ['-h', str(o['hardClip'])]
        with tempfile.TemporaryDirectory() as w:
            names = []
            for k, f in enumerate(files):
                names.append(f'in{k}')
                open(f'{w}/in{k}', 'w').write(''.join(
                    f'@{i}\n{s}\n+\n{q}\n' if with_qual else f'>{i}\n{s}\n' for i, s, q in f))
            r = subprocess.run(args + names, cwd=w, capture_output=True, text=True)
            if r.returncode != 0:
                sys.stderr.write(f'case {ci}: {r.returncode} {r.stderr[-200:]}\n')
                continue
            row = dict(name=f's{seed}_{ci}', options=o, files=files, kept=parse(f'{w}/out.fq'), orphans=parse(f'{w}/orphans.fq'))
        out.write(json.dumps(row, separators=(',', ':')) + '\n')
        written += 1
    sys.stderr.write(f'{written} rows\n')


main()
