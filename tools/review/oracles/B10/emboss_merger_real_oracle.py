#!/usr/bin/env python3
"""Real-binary oracle of EMBOSS `merger` 6.6.0 (B10, WP r33b): default matrix selection (protein / nucleotide) and -datafile.

usage: python3 -I emboss_merger_real_oracle.py OUT.jsonl [SEED=11] [CASES=700]   (needs `merger` on PATH: apt-get install emboss)
Each row: seq1, seq2, matrix (null = merger's default), gapOpen, gapExtend, matrixUsed, merged (null = merger refused the input).
"""
import json, random, re, subprocess, sys, tempfile

AA = 'ACDEFGHIKLMNPQRSTVWY'
MATRICES = ['EBLOSUM30', 'EBLOSUM45', 'EBLOSUM50', 'EBLOSUM62', 'EBLOSUM62-12', 'EBLOSUM80', 'EBLOSUM90', 'EBLOSUMN',
            'EPAM10', 'EPAM30', 'EPAM120', 'EPAM250', 'EPAM500']


def mutate(rng, s, alphabet):
    s = list(s)
    for _ in range(rng.choice([0, 1, 2, 4, 8])):
        i = rng.randrange(len(s))
        k = rng.random()
        if k < 0.6:
            s[i] = rng.choice(alphabet)
        elif k < 0.8 and len(s) > 2:
            del s[i]
        else:
            s.insert(i, rng.choice(alphabet))
    return ''.join(s)


def main():
    out = open(sys.argv[1], 'w')
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 11
    cases = int(sys.argv[3]) if len(sys.argv) > 3 else 700
    rng = random.Random(seed)
    for ci in range(cases):
        protein = rng.random() < 0.7
        alphabet = AA if protein else 'ACGT'
        rare = (AA + 'BZXJOU*') if protein else 'ACGTNRYSWKMBDHVXU'
        n = rng.randrange(8, 90)
        genome = ''.join(rng.choice(alphabet) if rng.random() > 0.04 else rng.choice(rare) for _ in range(n))
        a = rng.randrange(0, n // 2 + 1)
        b = rng.randrange(a + 1, n + 1)
        s1 = mutate(rng, genome[:b], alphabet)
        s2 = mutate(rng, genome[a:], rare if rng.random() < 0.2 else alphabet)
        if rng.random() < 0.1:
            s2 = ''.join(rng.choice(alphabet) for _ in range(rng.randrange(5, 40)))
        if rng.random() < 0.1:
            i = rng.randrange(len(s1)); s1 = s1[:i] + rng.choice(['-', '.', '-']) + s1[i:]
        if rng.random() < 0.3:
            s1, s2 = s2, s1
        if rng.random() < 0.3:
            s1 = s1.lower()
        matrix = rng.choice([None, None, None] + MATRICES) if protein else None
        gap_open, gap_extend = rng.choice([(50, 5), (50, 5), (10, 0.5), (3, 1), (0, 0)])
        args = ['merger', 'asis:' + s1, 'asis:' + s2, '-outfile', 'o.merger', '-outseq', 'o.fa', '-auto',
                '-gapopen', str(gap_open), '-gapextend', str(gap_extend)]
        if matrix:
            args += ['-datafile', matrix]
        with tempfile.TemporaryDirectory() as w:
            r = subprocess.run(args, cwd=w, capture_output=True, text=True)
            merged = used = None
            if r.returncode == 0:
                merged = ''.join(open(f'{w}/o.fa').read().split('\n')[1:])
                used = re.search(r'# Matrix: (\S+)', open(f'{w}/o.merger').read()).group(1)
            elif 'not nucleic' not in r.stderr:
                sys.stderr.write(f'case {ci}: {r.stderr[-200:]}\n')
                continue
        out.write(json.dumps(dict(name=f's{seed}_{ci}', seq1=s1, seq2=s2, matrix=matrix, gapOpen=gap_open, gapExtend=gap_extend,
                                  matrixUsed=used, merged=merged), separators=(',', ':')) + '\n')


main()
