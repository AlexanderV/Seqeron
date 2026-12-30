#!/usr/bin/env python3
"""Real-output corpus of `spades.py --metaplasmid` / `--metaviral` (apt spades 3.15.5, -t 1) for the metaextrachromosomal port (F4440-).

Simulates a background of linear "chromosomes" and higher / lower covered circular replicons (reads wrap around) plus linear genomes with and without
terminal repeats, strain variants and shared repeats; records before_rr.fasta and every contigs.fasta record (name, sequence).

    python3 -I spades_metaplasmid_real.py <work dir> <out.jsonl.gz>
    python3 -I spades_metaplasmid_real.py --sweep <work dir> <out.jsonl.gz> A B
"""
import gzip, json, os, random, re, shutil, subprocess, sys

def rc(s): return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
def rand(r, n): return ''.join(r.choice('ACGT') for _ in range(n))
def mutate(r, s, rate): return ''.join(r.choice([c for c in 'ACGT' if c != x]) if r.random() < rate else x for x in s)

def sample(seed, scale):
    """[(sequence, coverage, shape)] with shape 'linear' or 'circular'."""
    r = random.Random(seed * 2003 + 5)
    reps = [rand(r, r.randint(80, 500)) for _ in range(2)]
    out = []
    for _ in range(r.randint(1, 2)):                          # chromosomes / contaminants
        parts = []
        for _ in range(r.randint(1, 3)):
            parts.append(rand(r, int(r.randint(2000, 12000) * scale)))
            if r.random() < 0.4: parts.append(r.choice(reps))
        out.append((''.join(parts), r.choice([4, 8, 12, 25]), 'linear'))
    for _ in range(r.randint(1, 4)):                          # replicons and viruses
        body = rand(r, int(r.choice([r.randint(1100, 3000), r.randint(2500, 7000), r.randint(6000, 14000)]) * max(scale, 0.6)))
        if r.random() < 0.4:
            p = r.randrange(0, len(body) - 100); body = body[:p] + r.choice(reps) + body[p:]
        cov = r.choice([15, 40, 90, 200, 400])
        shape = r.choice(['circular', 'circular', 'circular', 'linear', 'tr'])
        if shape == 'tr':                                     # linear genome with a terminal repeat
            t = rand(r, r.randint(120, 600)); body = t + body + t; shape = 'linear'
        out.append((body, cov, shape))
        if r.random() < 0.2: out.append((mutate(r, body, r.choice([0.003, 0.02])), max(3, cov // 6), shape))
    return out

def long_sample(seed):
    """Genomes long enough to survive the small-component filter (2 x 10000): linear, terminal-repeat, tip-into-loop ("nine") and circular ones."""
    r = random.Random(seed * 3001 + 1)
    out = []
    for _ in range(r.randint(1, 3)):
        shape = r.choice(['linear', 'tr', 'nine', 'nine', 'circular'])
        cov = r.choice([15, 30, 60, 120])
        if shape == 'linear':
            out.append((rand(r, r.randint(10500, 16000)), cov, 'linear'))
        elif shape == 'tr':
            t = rand(r, r.randint(150, 500)); out.append((t + rand(r, r.randint(10500, 14000)) + t, cov, 'linear'))
        elif shape == 'nine':                                 # a short unique start followed by a tandemly repeated unit
            unit = rand(r, r.randint(9000, 13000))
            out.append((rand(r, r.randint(500, 3000)) + unit + unit[:600], cov, 'linear'))
        else:
            out.append((rand(r, r.randint(10500, 14000)), cov, 'circular'))
    out.append((rand(r, r.randint(3000, 8000)), r.choice([3, 6]), 'linear'))
    return out

def reads(seed, genomes, L, ins, sd, err):
    r = random.Random(seed * 41 + 9)
    p1, p2 = [], []
    for g, cov, shape in genomes:
        for _ in range(int(len(g) * cov / (2 * L))):
            l = min(len(g), max(L, int(r.gauss(ins, sd))))
            if shape == 'circular':
                s = r.randrange(len(g)); f = (g + g)[s:s + l]
            else:
                s = r.randint(0, len(g) - l); f = g[s:s + l]
            if r.random() < 0.5: f = rc(f)
            p1.append(mutate(r, f[:L], err)); p2.append(mutate(r, rc(f)[:L], err))
    idx = list(range(len(p1))); r.shuffle(idx)
    return [p1[i] for i in idx], [p2[i] for i in idx]

def fasta(path):
    out, name, cur = [], None, []
    if not os.path.exists(path): return out
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            if name is not None: out.append([name, ''.join(cur)])
            name, cur = line[1:], []
        elif line: cur.append(line)
    if name is not None: out.append([name, ''.join(cur)])
    return out

def write_fastq(path, seqs):
    with open(path, 'w') as f:
        for i, s in enumerate(seqs): f.write('@r%d\n%s\n+\n%s\n' % (i, s, 'I' * len(s)))

def case(work, seed, mode='metaplasmid', L=100, ins=None, sd=20, err=0.003, scale=0.6, ks=None, long=False):
    r1, r2 = reads(seed, long_sample(seed) if long else sample(seed, scale), L, ins or max(250, int(2.2 * L)), sd, err)
    row = dict(name='%s%s%d' % (mode, '_long' if long else '', seed), mode=mode, r1=r1, r2=r2)
    d = '%s/c%s' % (work, row['name'])
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    write_fastq(d + '/1.fastq', r1); write_fastq(d + '/2.fastq', r2)
    cmd = ['spades.py', '--' + mode, '-t', '1', '--only-assembler', '--disable-gzip-output', '-1', d + '/1.fastq', '-2', d + '/2.fastq', '-o', d + '/a']
    if ks: row['k'] = ks; cmd += ['-k', ','.join(map(str, ks))]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    ks_run = sorted(int(x[1:]) for x in os.listdir(d + '/a') if re.fullmatch(r'K\d+', x))
    row.update(ks=ks_run, before_rr=[s for _, s in fasta('%s/a/K%d/before_rr.fasta' % (d, ks_run[-1]))], records=fasta(d + '/a/contigs.fasta'),
               scaffolds_equal=fasta(d + '/a/scaffolds.fasta') == fasta(d + '/a/contigs.fasta'))
    shutil.rmtree(d)
    return row

def sweep_case(work, seed):
    q = random.Random(seed * 29)
    return case(work, seed, mode=q.choice(['metaplasmid', 'metaviral']), L=q.choice([100, 100, 150, 150, 250, 76]), sd=q.choice([10, 30]),
                err=q.choice([0, 0.002, 0.008]), scale=q.choice([0.4, 0.7, 1.2]))

CASES = [dict(sweep=s) for s in (101, 104, 105, 108, 109, 110)] + [dict(seed=3, mode='metaviral', ks=[21, 33, 55])] + [dict(long=s) for s in (2, 5, 11, 13, 14, 16, 19, 22)]

def long_case(work, seed):
    q = random.Random(seed * 31)
    return case(work, seed, mode=q.choice(['metaviral', 'metaviral', 'metaviral', 'metaplasmid']), L=q.choice([100, 150]), err=q.choice([0, 0.001, 0.003]), long=True)

def main(work, out, sweep=None):
    rows = [sweep_case(work, s) for s in range(*sweep)] if sweep else [sweep_case(work, c['sweep']) if 'sweep' in c else long_case(work, c['long']) if 'long' in c and c['long'] is not True else case(work, **c) for c in CASES]
    with gzip.GzipFile(out, 'wb', mtime=0) as f:
        for row in rows: f.write((json.dumps(row, separators=(',', ':')) + '\n').encode())
    types = [n.rsplit('_', 1)[1] for row in rows for n, _ in row['records']]
    print(len(rows), 'rows,', len(types), 'records:', {t: types.count(t) for t in set(types)})

if __name__ == '__main__':
    if sys.argv[1] == '--sweep': main(sys.argv[2], sys.argv[3], (int(sys.argv[4]), int(sys.argv[5])))
    else: main(sys.argv[1], sys.argv[2])
