#!/usr/bin/env python3
"""Real `windowmasker -dust true` rows (apt ncbi-blast+ 2.12.0) for B10 R39: the counts table of `-mk_counts` (ascii), the sequences, the dust settings and the masked intervals
of `-ustat counts -dust true [-dust_level L] -outfmt interval`, plus the same run without dust. Sequences hold repeats, low-complexity runs, N runs and short records.

usage:  python3 -I windowmasker_dust_real.py OUT.jsonl.gz
"""
import gzip, json, os, random, subprocess, sys, tempfile


def rand(r, n, alphabet='ACGT'):
    return ''.join(r.choice(alphabet) for _ in range(n))


def low(r):
    k = r.choice(['homo', 'di', 'tri', 'biased', 'tandem'])
    n = r.choice([r.randint(5, 30), r.randint(30, 90), r.randint(90, 300)])
    if k == 'homo': return r.choice('ACGT') * n
    if k == 'di': return (rand(r, 2) * n)[:n]
    if k == 'tri': return (rand(r, 3) * n)[:n]
    if k == 'tandem': return (rand(r, r.randint(4, 12)) * n)[:n]
    return ''.join(r.choice('AAAAAATTTG') for _ in range(n))


def record(r, repeats):
    if r.random() < 0.15:
        return r.choice([low(r)[:r.randint(1, 25)], rand(r, r.randint(1, 20))])
    s = ''
    if r.random() < 0.2: s += low(r)
    for _ in range(r.randint(1, 8)):
        u = r.random()
        if u < 0.3: s += low(r)
        elif u < 0.55: s += r.choice(repeats)
        elif u < 0.63: s += 'N' * r.choice([r.randint(1, 8), r.randint(10, 100)])
        elif u < 0.68: s += rand(r, r.randint(3, 40), r.choice(['AT', 'ATN', 'ACGTRYN']))
        else: s += rand(r, r.randint(1, 250))
    if r.random() < 0.2: s += low(r)
    return s


def intervals(path):
    out = []
    for line in open(path):
        if line.startswith('>'): out.append([])
        else: out[-1].append([int(x) for x in line.split(' - ')])
    return out


def row(seed, work):
    r = random.Random(seed)
    repeats = [rand(r, r.randint(40, 250)) for _ in range(3)]
    seqs = [record(r, repeats) for _ in range(r.randint(1, 6))]
    open(work + '/g.fa', 'w').write(''.join('>s%d\n%s\n' % (i, s) for i, s in enumerate(seqs)))
    unit = r.choice([7, 8, 9, 10])
    subprocess.run(['windowmasker', '-mk_counts', '-in', 'g.fa', '-infmt', 'fasta', '-unit', str(unit), '-out', 'counts'], cwd=work, check=True, capture_output=True)
    level = r.choice([None, None, None, 2, 10, 15, 30, 40, 64])
    window = r.choice([None, None, None, unit + 4, unit + 20, 90])

    def run(dust):
        cmd = ['windowmasker', '-ustat', 'counts', '-in', 'g.fa', '-infmt', 'fasta', '-out', 'out', '-outfmt', 'interval']
        if window: cmd += ['-window', str(window)]
        if dust:
            cmd += ['-dust', 'true']
            if level is not None: cmd += ['-dust_level', str(level)]
        p = subprocess.run(cmd, cwd=work, capture_output=True, text=True)
        return intervals(work + '/out') if p.returncode == 0 else None

    plain, dusted = run(False), run(True)
    if plain is None or dusted is None: return None
    return dict(seed=seed, sequences=seqs, counts=open(work + '/counts').read(), level=level, window=window, plain=plain, dust=dusted)


if __name__ == '__main__':
    rows = []
    with tempfile.TemporaryDirectory(prefix='wm_dust_') as work:
        for seed in range(400):
            try:
                x = row(seed, work)
            except subprocess.CalledProcessError:
                continue
            if x: rows.append(x)
    with gzip.GzipFile(sys.argv[1], 'wb', mtime=0) as f:
        for x in rows:
            f.write((json.dumps(x, separators=(',', ':')) + '\n').encode())
    print(len(rows), 'rows;', sum(1 for x in rows if x['plain'] != x['dust']), 'where dust changes the mask;', sum(len(x['sequences']) for x in rows), 'sequences')
