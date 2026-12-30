#!/usr/bin/env python3
"""Real-output corpus of `spades.py --rnaviral` (apt spades 3.15.5, -t 1; deterministic with one thread) for the rnaviralSPAdes port (F4400-).

Simulates viral samples (1-3 genomes with repeats, minor strains with SNPs / deletions / insertions, poly-A tails, uneven and very high coverage,
sequencing errors) and records the k list, before_rr.fasta, contigs.fasta and scaffolds.fasta of the real binary.

    python3 -I spades_rnaviral_real.py <work dir> <out.jsonl.gz>        # the committed corpus
    python3 -I spades_rnaviral_real.py --sweep <work dir> <out.jsonl.gz> A B     # held-out seeds A..B-1
"""
import gzip, json, os, random, re, shutil, subprocess, sys

def rc(s): return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
def rand(r, n): return ''.join(r.choice('ACGT') for _ in range(n))
def mutate(r, s, rate): return ''.join(r.choice([c for c in 'ACGT' if c != x]) if r.random() < rate else x for x in s)

def sample(seed, scale=1.0):
    r = random.Random(seed * 1009 + 7)
    genomes = []
    for _ in range(r.randint(1, 3)):
        g = rand(r, int(r.randint(1500, 7000) * scale))
        if r.random() < 0.5:                                  # an internal / terminal repeat
            L = r.randint(60, 300); p = r.randrange(0, max(1, len(g) - L))
            q = r.randrange(0, len(g)); g = g[:q] + g[p:p + L] + g[q:]
        if r.random() < 0.3: g += 'A' * r.randint(30, 80)
        cov = r.choice([8, 20, 50, 120, 300])
        genomes.append((g, cov))
        for _ in range(r.choice([0, 0, 1, 1, 2])):            # minor strains of the quasi-species
            st = mutate(r, g, r.choice([0.002, 0.008, 0.02, 0.05]))
            t = r.random()
            if t < 0.3 and len(st) > 600:
                p = r.randint(200, len(st) - 300); st = st[:p] + st[p + r.randint(3, 90):]
            elif t < 0.5 and len(st) > 600:
                p = r.randint(200, len(st) - 200); st = st[:p] + rand(r, r.randint(5, 200)) + st[p:]
            genomes.append((st, max(2, cov // r.choice([2, 4, 8, 20]))))
    return genomes

def reads(seed, genomes, paired, L, ins, sd, err):
    r = random.Random(seed * 31 + 3)
    p1, p2 = [], []
    for g, cov in genomes:
        for _ in range(int(len(g) * cov / (L * (2 if paired else 1)))):
            if paired:
                l = min(len(g), max(L, int(r.gauss(ins, sd))))
                s = r.randint(0, len(g) - l); f = g[s:s + l]
                if r.random() < 0.5: f = rc(f)
                p1.append(mutate(r, f[:L], err)); p2.append(mutate(r, rc(f)[:L], err))
            else:
                s = r.randint(0, len(g) - L); f = g[s:s + L]
                if r.random() < 0.5: f = rc(f)
                p1.append(mutate(r, f, err))
    idx = list(range(len(p1))); r.shuffle(idx)
    return [p1[i] for i in idx], [p2[i] for i in idx] if paired else []

def longs(seed, genomes):
    r = random.Random(seed * 71)
    out = []
    for g, c in genomes:
        for _ in range(max(2, len(g) * c // 8000)):
            L = min(len(g), r.randint(500, 2500)); p = r.randint(0, len(g) - L); q = mutate(r, g[p:p + L], 0.02)
            out.append(rc(q) if r.random() < 0.5 else q)
    return out

def fasta(path):
    out, cur = [], None
    if not os.path.exists(path): return out
    for line in open(path):
        if line.startswith('>'):
            if cur is not None: out.append(''.join(cur))
            cur = []
        else: cur.append(line.strip())
    if cur is not None: out.append(''.join(cur))
    return out

def write_fastq(path, seqs):
    with open(path, 'w') as f:
        for i, s in enumerate(seqs): f.write('@r%d\n%s\n+\n%s\n' % (i, s, 'I' * len(s)))

def run(d, r1, r2, singles=(), extra=(), long=()):
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    cmd = ['spades.py', '--rnaviral', '-t', '1', '--disable-gzip-output', '-o', d + '/a']
    if r2:
        write_fastq(d + '/1.fastq', r1); write_fastq(d + '/2.fastq', r2); cmd += ['-1', d + '/1.fastq', '-2', d + '/2.fastq']
    else:
        write_fastq(d + '/1.fastq', r1); cmd += ['-s', d + '/1.fastq']
    if singles:
        write_fastq(d + '/s.fastq', singles); cmd += ['-s', d + '/s.fastq']
    if long:
        with open(d + '/long.fasta', 'w') as f:
            for i, s in enumerate(long): f.write('>l%d\n%s\n' % (i, s))
        cmd += ['--pacbio', d + '/long.fasta']
    subprocess.run(cmd + list(extra), check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    ks = sorted(int(x[1:]) for x in os.listdir(d + '/a') if re.fullmatch(r'K\d+', x))
    out = {'ks': ks, 'before_rr': fasta('%s/a/K%d/before_rr.fasta' % (d, ks[-1])), 'contigs': fasta(d + '/a/contigs.fasta'),
           'scaffolds': fasta(d + '/a/scaffolds.fasta')}
    shutil.rmtree(d)
    return out

def case(work, seed, paired=True, L=100, ins=None, sd=20, err=0.005, mode='assembler', ks=None, scale=1.0):
    g = sample(seed, scale)
    ins = ins or max(250, int(L * 2))
    r1, r2 = reads(seed, g, paired, L, ins, sd, err)
    row = dict(name='%s%d' % (mode, seed), mode=mode, r1=r1, r2=r2)
    kw = {}
    if mode == 'singles':
        q = random.Random(seed * 5)
        row['singles'] = [g0[p:p + L] for g0, c in g for p in (q.randint(0, len(g0) - L) for _ in range(max(2, len(g0) * c // (6 * L))))]
        kw['singles'] = row['singles']
    if mode == 'pacbio': row['long'] = kw['long'] = longs(seed, g)
    extra = []
    if mode == 'disable-rr': extra.append('--disable-rr')
    if ks: row['k'] = ks; extra += ['-k', ','.join(map(str, ks))]
    row.update(run('%s/c%s%d' % (work, mode, seed), r1, r2, extra=extra, **kw))
    return row

def sweep_case(work, seed):
    q = random.Random(seed * 13)
    L = q.choice([50, 76, 100, 100, 100, 150, 250])
    mode = q.choice(['assembler'] * 6 + ['disable-rr', 'singles', 'pacbio'])
    paired = True if mode == 'singles' else q.random() < 0.75
    return case(work, seed, paired=paired, L=L, sd=q.choice([10, 20, 40]), err=q.choice([0, 0.002, 0.005, 0.015]), mode=mode, scale=q.choice([0.3, 0.6, 1.0]))

CASES = [
    dict(seed=1, scale=0.5), dict(seed=2, scale=0.5), dict(seed=3, scale=0.5), dict(seed=4, scale=0.4, L=150),
    dict(seed=5, scale=0.4, L=76), dict(seed=6, scale=0.4, L=50, err=0.002), dict(seed=7, scale=0.3, L=250), dict(seed=8, scale=0.4, err=0.015),
    dict(seed=9, scale=0.4, paired=False), dict(seed=10, scale=0.4, paired=False, L=150), dict(seed=11, scale=0.4, mode='disable-rr'),
    dict(seed=12, scale=0.4, mode='singles'), dict(seed=13, scale=0.4, mode='pacbio'), dict(seed=14, scale=0.4, ks=[21, 33, 55]),
    dict(seed=15, scale=0.4, ks=[31]), dict(seed=16, scale=0.3, L=36, err=0),
    # held-out sweep seeds that exposed red.edge_sum 0 of rnaviral_mode.info
    dict(sweep=1053), dict(sweep=1090), dict(sweep=1120), dict(sweep=1123), dict(sweep=1134), dict(sweep=1015),
]

def main(work, out, sweep=None):
    rows = [sweep_case(work, s) for s in range(*sweep)] if sweep else [sweep_case(work, c['sweep']) if 'sweep' in c else case(work, **c) for c in CASES]
    with gzip.GzipFile(out, 'wb', mtime=0) as f:
        for row in rows: f.write((json.dumps(row, separators=(',', ':')) + '\n').encode())
    print(len(rows), 'rows')

if __name__ == '__main__':
    if sys.argv[1] == '--sweep': main(sys.argv[2], sys.argv[3], (int(sys.argv[4]), int(sys.argv[5])))
    else: main(sys.argv[1], sys.argv[2])
