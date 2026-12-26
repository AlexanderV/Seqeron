#!/usr/bin/env python3
"""Real-output corpus of `spades.py --meta` (apt spades 3.15.5, -t 1) for the metaSPAdes port (R34b, F3300-).

Simulates small metagenomes (2-5 species sharing a repeat, minor strains with SNPs / insertions, uneven coverage) and records before_rr.fasta,
first_pe_contigs.fasta, contigs.fasta and scaffolds.fasta of the real binary. Variants: the assembler alone, --disable-rr, unpaired reads (-s),
--pacbio, and the full pipeline with BayesHammer.

    python3 -I spades_meta_real.py <work dir> <out.jsonl.gz>        # the committed corpus
    python3 -I spades_meta_real.py --sweep <work dir> A B           # held-out communities seeds A..B-1 (reads + real outputs only)
"""
import gzip, json, os, random, subprocess, sys

def rc(s): return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
def rand(r, n): return ''.join(r.choice('ACGT') for _ in range(n))
def mutate(r, s, rate): return ''.join(r.choice([c for c in 'ACGT' if c != x]) if r.random() < rate else x for x in s)

def community(seed, scale=1.0):
    r = random.Random(seed)
    rep = rand(r, r.randint(200, 900))
    gs = []
    for _ in range(r.randint(2, 5)):
        parts = []
        for _ in range(r.randint(1, 3)):
            parts.append(rand(r, int(r.randint(600, 4000) * scale)))
            if r.random() < 0.5: parts.append(rep)
        parts.append(rand(r, int(r.randint(400, 2000) * scale)))
        g = ''.join(parts); cov = r.choice([4, 8, 15, 30, 60, 150])
        gs.append((g, cov))
        if r.random() < 0.5:
            st = mutate(r, g, r.choice([0.002, 0.01, 0.03]))
            if r.random() < 0.5:
                p = r.randint(200, len(st) - 200); st = st[:p] + rand(r, r.randint(50, 400)) + st[p:]
            gs.append((st, max(2, cov // r.choice([3, 6, 10]))))
    return r, gs

def reads(r, gs, L=100, ins=300, sd=25, err=0.005):
    p1, p2 = [], []
    for g, cov in gs:
        for _ in range(int(len(g) * cov / (2 * L))):
            l = max(L, int(r.gauss(ins, sd)))
            if l >= len(g): l = len(g)
            s = r.randint(0, len(g) - l); f = g[s:s + l]
            if r.random() < 0.5: f = rc(f)
            p1.append(mutate(r, f[:L], err)); p2.append(mutate(r, rc(f)[:L], err))
    idx = list(range(len(p1))); r.shuffle(idx)
    return [p1[i] for i in idx], [p2[i] for i in idx]

def small(seed):
    r, gs = community(seed, scale=0.4)
    gs = [(g, min(c, 30)) for g, c in gs[:4]]
    q = random.Random(seed * 13)
    L = q.choice([100, 100, 150]); ins = max(q.choice([220, 300]), int(L * 1.6)); sd = q.choice([10, 25]); err = q.choice([0, 0.003, 0.01])
    return r, gs, reads(r, gs, L=L, ins=ins, sd=sd, err=err)

def medium(seed):
    r, gs = community(seed, scale=random.Random(seed * 7).choice([0.5, 1.0, 1.0, 2.0]))
    q = random.Random(seed * 13)
    L = q.choice([75, 100, 100, 100, 125, 150, 250]); ins = max(q.choice([220, 300, 450]), int(L * 1.6)); sd = q.choice([10, 25, 50]); err = q.choice([0, 0.002, 0.005, 0.015])
    return r, gs, reads(r, gs, L=L, ins=ins, sd=sd, err=err)

def fork(seed):
    """F3630: an edge above max_repeat_length (8000), a 200 bp repeat and two continuations at the same distance; metaSPAdes runs no RemoveContradictional here."""
    r = random.Random(seed)
    x, u = rand(r, 8400), rand(r, 1200); rep = rand(r, 200); y, v = rand(r, 1500), rand(r, 1500)
    gs = [(x + rep + y, 30), (x + rep + v, 10), (u + rep + y, 10)]
    return reads(r, gs, L=100, ins=400, sd=15, err=0)

def fastq(path, seqs, quals=None):
    with open(path, 'w') as f:
        for i, s in enumerate(seqs):
            f.write('@r%d\n%s\n+\n%s\n' % (i, s, quals[i] if quals else 'I' * len(s)))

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

def run(d, p1, p2, extra=(), quals=None, only_assembler=True):
    os.makedirs(d, exist_ok=True)
    fastq(d + '/1.fastq', p1, quals and quals[0]); fastq(d + '/2.fastq', p2, quals and quals[1])
    cmd = ['spades.py', '--meta', '-t', '1', '--disable-gzip-output', '-1', d + '/1.fastq', '-2', d + '/2.fastq', '-o', d + '/a']
    cmd += ['--only-assembler'] if only_assembler else ['--phred-offset', '33']
    subprocess.run(cmd + list(extra), check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    ks = [k for k in (21, 33, 55) if os.path.isdir('%s/a/K%d' % (d, k))]
    return {'before_rr': fasta('%s/a/K%d/before_rr.fasta' % (d, ks[-1])), 'first_pe': fasta('%s/a/K%d/first_pe_contigs.fasta' % (d, ks[-1])),
            'contigs': fasta(d + '/a/contigs.fasta'), 'scaffolds': fasta(d + '/a/scaffolds.fasta')}

def main(work, out):
    rows = []
    def add(name, p1, p2, expected, **kw):
        rows.append(dict(name=name, r1=p1, r2=p2, **kw, **expected))
    for seed in (500, 501, 502, 505, 508, 509, 512, 513):
        _, _, (p1, p2) = small(seed)
        add('small%d' % seed, p1, p2, run('%s/s%d' % (work, seed), p1, p2), mode='assembler')
    _, _, (p1, p2) = medium(105)          # the second estimation keeps the first insert-size histogram
    add('medium105', p1, p2, run(work + '/m105', p1, p2), mode='assembler')
    for seed in (501, 508):
        _, _, (p1, p2) = small(seed)
        add('rr%d' % seed, p1, p2, run('%s/rr%d' % (work, seed), p1, p2, ['--disable-rr']), mode='disable-rr')
    for seed in (502, 513):
        _, gs, (p1, p2) = small(seed)
        r = random.Random(seed)
        singles = []
        for g, c in gs:
            for _ in range(max(1, len(g) * c // 1500)):
                p = r.randint(0, len(g) - 90); singles.append(g[p:p + 90])
        d = '%s/sg%d' % (work, seed); os.makedirs(d, exist_ok=True); fastq(d + '/s.fastq', singles)
        add('singles%d' % seed, p1, p2, run(d, p1, p2, ['-s', d + '/s.fastq']), mode='singles', singles=singles)
    for seed in (502, 503):
        _, gs, (p1, p2) = small(seed)
        r = random.Random(seed)
        longs = []
        for g, c in gs:
            for _ in range(max(2, len(g) * c // 4000)):
                L = min(len(g), r.randint(600, 2500)); p = r.randint(0, len(g) - L); q = mutate(r, g[p:p + L], 0.03)
                longs.append(rc(q) if r.random() < 0.5 else q)
        d = '%s/pb%d' % (work, seed); os.makedirs(d, exist_ok=True)
        with open(d + '/long.fasta', 'w') as f:
            for i, s in enumerate(longs): f.write('>l%d\n%s\n' % (i, s))
        add('pacbio%d' % seed, p1, p2, run(d, p1, p2, ['--pacbio', d + '/long.fasta']), mode='pacbio', long=longs)
    # full pipeline (BayesHammer with count_filter_singletons)
    _, _, (p1, p2) = medium(306)
    r = random.Random(306)
    quals = [[''.join(chr(33 + r.choice([12, 20, 30, 35, 37, 38, 40, 40, 40])) for _ in s) for s in p] for p in (p1, p2)]
    add('hammer306', p1, p2, run(work + '/h306', p1, p2, quals=quals, only_assembler=False), mode='hammer', q1=quals[0], q2=quals[1])
    for seed in (900, 903):
        p1, p2 = fork(seed)
        add('fork%d' % seed, p1, p2, run('%s/f%d' % (work, seed), p1, p2), mode='assembler')
    with gzip.GzipFile(out, 'wb', mtime=0) as f:
        for row in rows:
            f.write((json.dumps(row, separators=(',', ':')) + '\n').encode())
    print(len(rows), 'rows')

if __name__ == '__main__':
    if sys.argv[1] == '--sweep':
        for seed in range(int(sys.argv[3]), int(sys.argv[4])):
            _, _, (p1, p2) = medium(seed)
            run('%s/s%d' % (sys.argv[2], seed), p1, p2)
    else:
        main(sys.argv[1], sys.argv[2])
