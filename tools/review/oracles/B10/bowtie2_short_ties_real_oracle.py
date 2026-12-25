#!/usr/bin/env python3
"""Real-binary oracle for tied placements of very short (2-6 base) reads against references with N / IUPAC codes (B10, WP r32d, audit item D9).

usage: python3 -I bowtie2_short_ties_real_oracle.py OUT.jsonl [SEED=5511] [CASES=40] [READS=120]   (needs apt bowtie2 / bowtie2-build on PATH)
One row per reference: ref, mode (end-to-end | local), reads [[name, seq, qual, pos1, rev, cigar, AS, XS|null, MAPQ]] (pos1 = 0: unaligned).
"""
import json, random, subprocess, sys, tempfile


def main():
    out = open(sys.argv[1], 'w')
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 5511
    cases = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    nreads = int(sys.argv[4]) if len(sys.argv) > 4 else 120
    rng = random.Random(seed)
    for ci in range(cases):
        n = rng.choice([60, 300, 1000, 2000, 2500])
        ref = [rng.choice('ACGT') for _ in range(n)]
        for _ in range(rng.choice([0, 1, 3, 10])):
            a = rng.randrange(n); w = rng.choice([1, 1, 2, 5, 30])
            c = rng.choice('NNNNRYSWKM')
            ref[a:a + w] = [c] * len(ref[a:a + w])
        if rng.random() < 0.3:
            ref[-rng.randrange(1, 8):] = []
        if rng.random() < 0.2:
            unit = [rng.choice('ACGT') for _ in range(rng.choice([1, 2, 3]))]
            a = rng.randrange(len(ref)); w = rng.randrange(10, 200)
            ref[a:a + w] = (unit * 200)[:len(ref[a:a + w])]
        ref = ''.join(ref)
        mode = rng.choice(['end-to-end', 'end-to-end', 'local'])
        reads = []
        for i in range(nreads):
            L = rng.choice([2, 2, 3, 4, 4, 5, 6])
            a = rng.randrange(max(1, len(ref) - L + 1))
            s = ''.join(c if c in 'ACGT' else 'N' for c in ref[a:a + L])
            if rng.random() < 0.3 or len(s) < 2:
                s = ''.join(rng.choice('ACGT') for _ in range(L))
            q = ''.join(chr(33 + rng.choice([2, 10, 20, 30, 40])) for _ in s) if rng.random() < 0.5 else 'I' * len(s)
            reads.append([f'r{ci}_{i}', s, q])
        with tempfile.TemporaryDirectory() as w:
            open(f'{w}/ref.fa', 'w').write(f'>ref\n{ref}\n')
            open(f'{w}/r.fq', 'w').write(''.join(f'@{a}\n{b}\n+\n{c}\n' for a, b, c in reads))
            subprocess.run(['bowtie2-build', 'ref.fa', 'ix'], cwd=w, check=True, capture_output=True)
            sam = subprocess.run(['bowtie2', '--' + mode, '-p', '1', '-x', 'ix', '-U', 'r.fq'], cwd=w, check=True, capture_output=True, text=True).stdout
        got = {}
        for line in sam.splitlines():
            if line.startswith('@'):
                continue
            f = line.split('\t')
            flag = int(f[1])
            if flag & 4:
                got[f[0]] = [0, False, '*', 0, None, 0]
                continue
            tags = {t[:2]: t[5:] for t in f[11:]}
            got[f[0]] = [int(f[3]), bool(flag & 16), f[5], int(tags['AS']), int(tags['XS']) if 'XS' in tags else None, int(f[4])]
        out.write(json.dumps(dict(name=f't{seed}_{ci}', mode=mode, ref=ref, reads=[r + got[r[0]] for r in reads]), separators=(',', ':')) + '\n')


main()
