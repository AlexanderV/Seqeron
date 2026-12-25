#!/usr/bin/env python3
"""Real-binary oracle of `sga preprocess -p 0` (B10, WP r32d): primer check, --dust, -q, -f, -h, -m.

usage: python3 -I sga_preprocess_real_oracle.py OUT.jsonl [SEED=5] [CASES=300]   (needs `sga` 0.10.15 on PATH)
Each row: options, reads [[id, seq, qual]], real output [[id, seq, qual]].  C# side: SequenceAssembler.SgaPreprocess must be equal.
"""
import json, random, subprocess, sys, tempfile

PRIMERS = ['AATGATACGGCGACCACCGAGATCTACA', 'GATCGGAAGAGCGGTTCAGCAGGAATGC']


def read(rng):
    n = rng.choice([1, 3, 4, 10, 14, 20, 39, 40, 41, 60, 100])
    k = rng.random()
    if k < 0.35:
        p = rng.choice(PRIMERS)
        a = rng.choice([0, 0, rng.randrange(0, 15)])
        s = p[a:a + rng.choice([10, 13, 14, 15, 28])]
        s = (s + ''.join(rng.choice('ACGT') for _ in range(n)))[:max(n, 1)]
        if rng.random() < 0.3:
            i = rng.randrange(min(len(s), 16)); s = s[:i] + rng.choice('ACGT') + s[i + 1:]
    elif k < 0.7:
        unit = ''.join(rng.choice('ACGT') for _ in range(rng.choice([1, 2, 3, 5, 8, 13])))
        s = (unit * 200)[:n]
        s = ''.join(rng.choice('ACGT') if rng.random() < rng.choice([0, 0.05, 0.2]) else c for c in s)
    else:
        s = ''.join(rng.choice('ACGT') for _ in range(n))
    if rng.random() < 0.05:
        s = s.lower()
    if rng.random() < 0.05:
        s = 'N' + s[1:]
    mode = rng.random()
    if mode < 0.5:
        q = ''.join(chr(33 + rng.choice([0, 2, 3, 4, 10, 20, 30, 40, 60])) for _ in s)
    else:
        cut = rng.randrange(0, len(s) + 1)
        q = ''.join(chr(33 + (rng.randrange(28, 41) if i < cut else rng.randrange(0, 25))) for i in range(len(s)))
    return s, q


def main():
    out = open(sys.argv[1], 'w')
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    cases = int(sys.argv[3]) if len(sys.argv) > 3 else 300
    rng = random.Random(seed)
    for ci in range(cases):
        o = dict(minLength=rng.choice([0, 1, 10, 40, 40]), primerCheck=rng.random() < 0.8, dustFilter=rng.random() < 0.5,
                 dustThreshold=rng.choice([4.0, 4.0, 0.5, 1.0, 2.5]), qualityTrim=rng.choice([0, 0, 3, 15, 20, 30]),
                 qualityFilter=rng.choice([-1, -1, 0, 2, 10]), hardClip=rng.choice([0, 0, 12, 45]))
        reads = [[f'r{i}', *read(rng)] for i in range(rng.randrange(1, 25))]
        args = ['sga', 'preprocess', '-p', '0', '-m', str(o['minLength']), '-o', 'out.fq']
        if not o['primerCheck']:
            args.append('--no-primer-check')
        if o['dustFilter']:
            args.append(f"--dust-threshold={o['dustThreshold']}")
        if o['qualityTrim']:
            args += ['-q', str(o['qualityTrim'])]
        if o['qualityFilter'] >= 0:
            args += ['-f', str(o['qualityFilter'])]
        if o['hardClip']:
            args += ['-h', str(o['hardClip'])]
        with tempfile.TemporaryDirectory() as w:
            open(f'{w}/in.fq', 'w').write(''.join(f'@{i}\n{s}\n+\n{q}\n' for i, s, q in reads))
            r = subprocess.run(args + ['in.fq'], cwd=w, capture_output=True, text=True)
            if r.returncode != 0:
                sys.stderr.write(f'case {ci}: {r.stderr[-300:]}\n')
                continue
            lines = open(f'{w}/out.fq').read().split('\n')
        kept = [[lines[i][1:], lines[i + 1], lines[i + 3]] for i in range(0, len(lines) - 3, 4)]
        out.write(json.dumps(dict(name=f's{seed}_{ci}', options=o, reads=reads, kept=kept), separators=(',', ':')) + '\n')


main()
