#!/usr/bin/env python3
# P33 oracle: spades.py 3.15.5 (apt), tslr libraries whose reads hold N: Subseq(SingleRead) (gap_info.cpp) returns an empty sequence for a filling with a non-nucleotide,
# so no gap is recorded; PacBio reads (FixingWrapper replaces N) are the control.
# Usage: python3 spades_p33_tslr_n.py <work dir> <out.jsonl.gz>
import gzip, json, os, random, shutil, subprocess, sys

work, out = sys.argv[1], sys.argv[2]
COMP = str.maketrans('ACGTN', 'TGCAN')


def rc(s):
    return s[::-1].translate(COMP)


def rnd(r, n):
    return ''.join(r.choice('ACGT') for _ in range(n))


def genome(seed, unit=600, spacers=(2000, 1800, 2000)):
    # spacers separated by copies of one repeat of `unit` bases
    r = random.Random(seed)
    rep = rnd(r, unit)
    return rep.join(rnd(r, n) for n in spacers)


def pairs(g, seed, cov=30, ins=300, length=100, holes=(), orientation='fr'):
    r = random.Random(seed)
    left, right = [], []
    while len(left) < len(g) * cov // (2 * length):
        p = r.randrange(0, len(g) - ins)
        f = g[p:p + ins]
        a, b = (p, p + length), (p + ins - length, p + ins)
        if any(x < h1 and y > h0 for x, y in (a, b) for h0, h1 in holes):
            continue
        if r.random() < .5:
            f = rc(f)
        m1, m2 = f[:length], rc(f[-length:])
        if orientation == 'rf':
            m1, m2 = rc(m1), rc(m2)
        left.append(m1)
        right.append(m2)
    return left, right


def long_reads(g, length, step, start=0, errors=0.0, ns=0, seed=1):
    r = random.Random(seed)
    result = []
    for p in range(start, len(g) - length + 1, step):
        s = list(g[p:p + length])
        for i in range(len(s)):
            if r.random() < errors:
                s[i] = r.choice('ACGT'.replace(s[i], ''))
        for _ in range(ns):
            s[r.randrange(100, len(s) - 100)] = 'N'
        result.append(''.join(s))
    return result


def merged(g, seed, count, length=170):
    r = random.Random(seed)
    result = []
    for _ in range(count):
        p = r.randrange(0, len(g) - length)
        s = g[p:p + length]
        result.append(rc(s) if r.random() < .5 else s)
    return result


def singles(g, seed, count, length=100):
    return merged(g, seed, count, length)


def write(path, reads, fastq):
    with open(path, 'w') as f:
        for i, s in enumerate(reads):
            f.write(f'@r{i}\n{s}\n+\n{"I" * len(s)}\n' if fastq else f'>r{i}\n{s}\n')


def fasta(path):
    result, cur = [], []
    if not os.path.exists(path):
        return result
    for line in open(path):
        if line.startswith('>'):
            if cur:
                result.append(''.join(cur))
            cur = []
        else:
            cur.append(line.strip())
    if cur:
        result.append(''.join(cur))
    return result


def run(name, libs, flags=(), k='21,33,55', hammer=False):
    d = os.path.join(work, name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    yaml = []
    for i, lib in enumerate(libs):
        entry = {'type': lib['type']}
        if 'orientation' in lib:
            entry['orientation'] = lib['orientation']
        for key, field in (('left reads', 'left'), ('right reads', 'right'), ('merged reads', 'merged'), ('single reads', 'single')):
            # a --mp library may point at empty mate files; spades.py refuses an empty file of a construction library
            if field in lib and (lib[field] or lib['type'] == 'mate-pairs'):
                fastq = hammer or lib['type'] in ('paired-end', 'mate-pairs', 'hq-mate-pairs', 'single')
                p = os.path.join(d, f'{i}_{field}.{"fastq" if fastq else "fasta"}')
                write(p, lib[field], fastq)
                entry[key] = [p]
        yaml.append(entry)
    with open(os.path.join(d, 'data.yaml'), 'w') as f:
        json.dump(yaml, f)
    command = ['spades.py', '-t', '1', '-m', '4', '--dataset', os.path.join(d, 'data.yaml'), '-o', os.path.join(d, 'o')] + list(flags)
    command += ['--phred-offset', '33'] if hammer else ['--only-assembler']
    if k:
        command += ['-k', k]
    p = subprocess.run(command, capture_output=True, text=True)
    read_length = [int(l.split(':')[1]) for l in p.stdout.splitlines() if l.strip().startswith('Reads length:')]
    row = {'name': name, 'libs': libs, 'flags': list(flags), 'hammer': hammer, 'k': [int(x) for x in k.split(',')] if k else None}
    if p.returncode != 0:
        errors = [l for l in p.stdout.splitlines() if '== Error ==' in l or ' ERROR ' in l]
        row['error'] = errors[0][-300:] if errors else str(p.returncode)
    else:
        row['contigs'] = fasta(os.path.join(d, 'o', 'contigs.fasta'))
        row['scaffolds'] = fasta(os.path.join(d, 'o', 'scaffolds.fasta'))
        row['ks'] = sorted(int(n[1:]) for n in os.listdir(os.path.join(d, 'o')) if n[0] == 'K' and n[1:].isdigit())
        row['read_length'] = read_length[0] if read_length else None
    summary = row.get('error') or [len(s) for s in row['contigs']]
    print(name, str(summary)[:200], flush=True)
    return row


def pe(g, seed, **kw):
    left, right = pairs(g, seed, **kw)
    return {'type': 'paired-end', 'orientation': 'fr', 'left': left, 'right': right}


def lib(kind, **fields):
    return dict(type=kind, **fields)



def with_n(g, at, length=900, step=260, marker='N', only=None):
    # the reads of long_reads(g, length, step) with marker at genome position 'at' (only: how many of the covering reads get it)
    result, done = [], 0
    for p in range(0, len(g) - length + 1, step):
        s = g[p:p + length]
        if p <= at < p + length and (only is None or done < only):
            s = s[:at - p] + marker + s[at - p + 1:]
            done += 1
        result.append(s)
    return result


rows = []
for seed in (101, 404, 606):
    h = genome(seed + 7, spacers=(1500, 1400, 1500))
    holed = pe(h, seed + 8, holes=[(700, 800)])
    rows.append(run(f'clean_{seed}', [holed, lib('tslr', single=long_reads(h, 900, 260, seed=seed + 9))]))
    rows.append(run(f'random_n_{seed}', [holed, lib('tslr', single=long_reads(h, 900, 130, ns=1, seed=seed + 9)[::2])]))
    for name, at, only in (('n_in_gap', 750, None), ('n_outside_gap', 300, None), ('one_read_without_n', 750, 2), ('lower_n_in_gap', 750, None)):
        reads = with_n(h, at, only=only, marker='n' if name.startswith('lower') else 'N')
        rows.append(run(f'{name}_{seed}', [holed, lib('tslr', single=reads)]))
    rows.append(run(f'pacbio_n_in_gap_{seed}', [holed, lib('pacbio', single=with_n(h, 750))]))
with gzip.GzipFile(out, 'wb', mtime=0) as f:
    for row in rows:
        f.write((json.dumps(row, separators=(',', ':')) + '\n').encode())
