#!/usr/bin/env python3
"""Real-binary oracle for the assembly sequence utilities (R17-WP5, A23-9): seqtk 1.4-r122 (apt: seqtk 1.4-2).
`seqtk gap -l L` (maximal runs of non-ACGT characters of length >= L as 0-based half-open BED) and `seqtk comp` (per-record A/C/G/T counts)
for multi-record FASTA inputs with N / IUPAC / lower case / U / '-' / '*' runs, empty-gap and all-gap records.
Usage (python3 -I): seqtk_real_oracle.py SEED N OUT.jsonl"""
import json, random, subprocess, sys, tempfile


def main():
    seed, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'seqtk'], capture_output=True, text=True).stdout
    rows = []
    for _ in range(n):
        recs = []
        for i in range(rng.randrange(1, 6)):
            parts = []
            for _ in range(rng.randrange(1, 9)):
                if rng.random() < 0.55:
                    parts.append(''.join(rng.choice('ACGT') for _ in range(rng.randrange(1, 40))))
                else:
                    sym = rng.choice(['N', 'N', 'n', 'NnN', 'RYKM', 'U', '-', '*', 'X', 'BDHV'])
                    parts.append(''.join(rng.choice(sym) for _ in range(rng.choice([1, 1, 2, 3, 5, 8, 15]))))
            s = ''.join(parts)
            if rng.random() < 0.3: s = s.lower() if rng.random() < 0.5 else ''.join(c.lower() if rng.random() < 0.4 else c for c in s)
            if rng.random() < 0.08: s = ''
            recs.append((f'c{i}', s))
        with tempfile.TemporaryDirectory() as w:
            with open(f'{w}/in.fa', 'w') as f:
                for nm, s in recs: f.write(f'>{nm}\n{s}\n')
            gaps = {}
            for L in (1, 2, 3, 5, 10):
                p = subprocess.run(['seqtk', 'gap', '-l', str(L), f'{w}/in.fa'], capture_output=True, text=True, check=True)
                gaps[str(L)] = [[l.split('\t')[0], int(l.split('\t')[1]), int(l.split('\t')[2])] for l in p.stdout.splitlines()]
            comp = {}
            p = subprocess.run(['seqtk', 'comp', f'{w}/in.fa'], capture_output=True, text=True, check=True)
            for l in p.stdout.splitlines():
                f = l.split('\t'); comp[f[0]] = [int(x) for x in f[1:6]]   # length, A, C, G, T
        rows.append({'records': [{'id': nm, 'seq': s} for nm, s in recs], 'gaps': gaps, 'comp': comp, 'binary': 'seqtk ' + ver})
    with open(out, 'w') as fo:
        for r in rows: fo.write(json.dumps(r) + '\n')
    print(len(rows), 'cases', ver, sum(len(g) for r in rows for g in r['gaps'].values()), 'gap rows')


main()
