#!/usr/bin/env python3
"""Real-binary oracle for `TrimFastqPhred` / `PhredTrimIndex` against `seqtk trimfq` (R19d, F1700-F1709): the apt package seqtk 1.4 (/usr/bin/seqtk).

Generates reads of several quality profiles (uniform, degrading 3' tail, low 5' head, noisy, all Q0..Q2, all high, mixed with Q41..Q60, short reads, empty reads) and
runs every option set -q / -l / -b / -e / -L (single and combined) over them; FASTA input (no qualities) is included.  Frozen: one row per option set with the input
reads and the tool's output records.  Usage (python3 -I): seqtk_trimfq_oracle.py SEED N OUT.jsonl"""
import json, random, subprocess, sys, tempfile


def profile(rng, n):
    k = rng.randrange(9)
    if k == 0: return [rng.choice([5, 10, 20, 30, 40]) for _ in range(n)]
    if k == 1: return [max(0, 40 - int(i * rng.uniform(0.2, 1.2)) + rng.randint(-3, 3)) for i in range(n)]
    if k == 2: return [min(41, int(30 * (1 - 1 / (1 + i)) + rng.randint(-4, 4)) + 5) for i in range(n)]
    if k == 3: return [rng.randint(0, 41) for _ in range(n)]
    if k == 4: return [rng.randint(0, 3) for _ in range(n)]
    if k == 5: return [rng.choice([38, 40, 41, 50, 60]) for _ in range(n)]
    if k == 6: return [rng.choice([0, 1, 2, 3, 4, 6, 9, 12, 15]) for _ in range(n)]
    if k == 7: return [40 if rng.random() < 0.8 else rng.randint(0, 10) for _ in range(n)]
    return [rng.choice([2, 20, 40]) for _ in range(n)]


def make_reads(rng, count, fasta=False):
    reads = []
    for i in range(count):
        n = rng.choice([0, 1, 2, 5, 12, 25, 29, 30, 31, 45, 80, 150]) if rng.random() < 0.6 else rng.randint(1, 120)
        s = ''.join(rng.choice('ACGTN') if rng.random() < 0.05 else rng.choice('ACGT') for _ in range(n))
        q = ''.join(chr(33 + max(0, min(93, v))) for v in profile(rng, n))
        reads.append((f'r{i}', s, '' if fasta else q))
    return reads


def run(args, reads, fasta):
    with tempfile.NamedTemporaryFile('w', suffix='.fa' if fasta else '.fq', delete=False) as f:
        for nm, s, q in reads:
            f.write(f'>{nm}\n{s}\n' if fasta else f'@{nm}\n{s}\n+\n{q}\n')
        path = f.name
    p = subprocess.run(['/usr/bin/seqtk', 'trimfq', *args, path], capture_output=True, text=True, check=True)
    lines = p.stdout.split('\n')
    out = []
    if fasta:
        for i in range(0, len(lines) - 1, 2): out.append((lines[i + 1], ''))
    else:
        for i in range(0, len(lines) - 3, 4): out.append((lines[i + 1], lines[i + 3]))
    return out


SETS = [[]] + [['-q', q] for q in ('0.01', '0.05', '0.1', '0.2', '0.3', '0.5', '0.9', '0.0001', '0')] \
    + [['-l', l] for l in ('0', '1', '5', '10', '20', '30', '60', '200')] \
    + [['-q', q, '-l', l] for q in ('0.02', '0.2', '0.4') for l in ('1', '8', '25')] \
    + [['-b', '3'], ['-e', '4'], ['-L', '10'], ['-b', '2', '-e', '3'], ['-L', '7', '-b', '3'], ['-L', '7', '-e', '2'], ['-b', '1', '-e', '1', '-L', '5'], ['-b', '200'], ['-e', '200'],
       ['-L', '1'], ['-b', '5', '-q', '0.3', '-l', '40'], ['-L', '0', '-b', '1']]


def main():
    seed, count, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'seqtk'], capture_output=True, text=True).stdout
    rng = random.Random(seed)
    rows = []
    for si, args in enumerate(SETS):
        reads = make_reads(rng, count)
        rows.append({'kind': 'fastq', 'args': args, 'reads': reads, 'out': run(args, reads, False), 'binary': 'seqtk ' + ver})
    for args in ([], ['-b', '2'], ['-e', '3'], ['-L', '5'], ['-b', '1', '-e', '1'], ['-q', '0.1', '-l', '3']):
        reads = make_reads(rng, count, True)
        rows.append({'kind': 'fasta', 'args': args, 'reads': reads, 'out': run(args, reads, True), 'binary': 'seqtk ' + ver})
    with open(out, 'w') as fo:
        for r in rows: fo.write(json.dumps(r) + '\n')


if __name__ == '__main__':
    main()
