#!/usr/bin/env python3
"""Real windowmasker (BLAST+ 2.12.0, distro package) rows for F5702: -t_extend 0, and unit-count tables of a genome without a countable unit.

Each row: -mk_counts -in GENOME -unit U -sformat FMT, then -ustat COUNTS -in TARGET [options]; `sha256` = the counts file, `mask` = the intervals
[id, start, end] or null when the tool exits with an error.
Usage: windowmasker_zero_real_oracle.py > rows.jsonl  (gzip into tests/Seqeron/Seqeron.Genomics.Tests/TestData/Assembly/windowmasker_zero_f5702_real.jsonl.gz)
"""
import hashlib, json, random, subprocess, tempfile


def sq(R, n):
    return ''.join(R.choice('ACGT') for _ in range(n))


def repeats(R):
    unit = sq(R, R.randint(20, 60))
    return [(f't{i}', ''.join(sq(R, R.randint(40, 200)) + unit * R.randint(1, 5) for _ in range(R.randint(2, 4)))) for i in range(R.randint(1, 3))]


def run(genome, target, fmt, unit, opts):
    with tempfile.TemporaryDirectory() as d:
        for name, seqs in (('g.fa', genome), ('t.fa', target)):
            with open(f'{d}/{name}', 'w') as f:
                f.write(''.join(f'>{i}\n{s}\n' for i, s in seqs))
        subprocess.run(['windowmasker', '-mk_counts', '-in', d + '/g.fa', '-out', d + '/c', '-sformat', fmt, '-unit', str(unit)], check=True, capture_output=True)
        digest = hashlib.sha256(open(d + '/c', 'rb').read()).hexdigest()
        args = ['windowmasker', '-ustat', d + '/c', '-in', d + '/t.fa', '-out', d + '/m']
        for key, value in opts.items():
            args += ['-' + key, str(value)]
        if subprocess.run(args, capture_output=True).returncode:
            return digest, None
        mask, cur = [], None
        for line in open(d + '/m'):
            if line[0] == '>':
                cur = line[1:].split()[0]
            else:
                a, b = line.split(' - ')
                mask.append([cur, int(a), int(b)])
        return digest, mask


def emit(name, genome, target, fmt, unit, opts):
    digest, mask = run(genome, target, fmt, unit, opts)
    print(json.dumps(dict(name=name, genome=genome, target=target, fmt=fmt, unit=unit, options=opts, sha256=digest, mask=mask), separators=(',', ':')))


# -t_extend 0 (with and without a -t_thres), next to the same run without it and with -t_extend 1
for seed in range(6):
    R = random.Random(seed)
    g = repeats(R)
    unit = R.choice([6, 8, 10])
    base = {} if seed % 2 == 0 else {'t_thres': R.randint(3, 12)}
    for extend in (None, 0, 1):
        opts = dict(base) if extend is None else dict(base, t_extend=extend)
        emit(f'x{seed}e{extend}', g, g, ['ascii', 'obinary', 'binary'][seed % 3], unit, opts)

# tables without a countable unit: records shorter than the unit or without an ACGT unit
SHORT = [('a', 'ACGTA'), ('b', 'N' * 24), ('c', 'AC')]
R = random.Random(99)
TARGET = repeats(R) + [('short', 'ACGTACGTAC'), ('n', 'ACGTACGTACGT' * 3 + 'NNNNNNNNNN' + 'ACGTTGCA' * 4)]
for fmt in ('ascii', 'oascii', 'binary', 'obinary'):
    for k, opts in enumerate(({}, {'t_thres': 5}, {'t_thres': 1, 't_extend': 1, 't_high': 10, 't_low': 2},
                              {'t_thres': 3, 't_extend': 0, 't_high': 10, 't_low': 2}, {'t_thres': 2, 't_extend': 2, 't_high': 10, 't_low': 3})):
        emit(f'z{fmt}{k}', SHORT, TARGET, fmt, 8, opts)
