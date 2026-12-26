#!/usr/bin/env python3
"""Real spades.py 3.15.5 (apt) rows for --plasmid (plasmidSPAdes), B10 r34a.

usage:  python3 -I spades_plasmid_real.py OUTFILE.jsonl.gz [FIRST_SEED COUNT]

Each case: a random chromosome with repeats, one to three circular or linear plasmids of higher / equal / lower copy number (some sharing a repeat with the chromosome, some with a
short tandem loop, some chromosome sized below 10 kb), paired-end and/or single reads, sometimes --careful, --cov-cutoff, --disable-rr, an explicit -k, --trusted-contigs or a mate-pair library.
The expected values are the [header, sequence] records of contigs.fasta and scaffolds.fasta (null when spades.py writes none). --only-assembler, one thread.
Runs that spades.py aborts are dropped. Plasmid mode removes the chromosome after the last k, so before_rr.fasta of a run with --disable-rr is the edge list of the reduced graph.
"""
import json, gzip, subprocess, os, shutil, sys, random, tempfile
from concurrent.futures import ThreadPoolExecutor

def rc(s): return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
def rs(rng, n): return ''.join(rng.choice('ACGT') for _ in range(n))

def molecules(rng):
    chrom_len = rng.choice([4000, 8000, 14000, 22000, 30000])
    shared = rs(rng, rng.choice([60, 150, 300, 700, 1200]))
    reps = [rs(rng, rng.randint(40, 400)) for _ in range(3)]
    c = ''
    while len(c) < chrom_len:
        c += rs(rng, rng.randint(400, 3500))
        if rng.random() < .35: c += rng.choice(reps)
        if rng.random() < .12: c += shared
    mols = [(c, rng.random() < .5, 1.0)]
    for _ in range(rng.choice([1, 1, 2, 2, 3])):
        p = rs(rng, rng.choice([700, 1200, 2500, 5000, 5000, 9000, 14000]))
        u = rng.random()
        if u < .2: p += shared
        elif u < .4:
            r = rs(rng, rng.randint(22, 130)); l = rs(rng, rng.randint(1, 90))
            p += (r + l) * rng.randint(2, 6) + r
        elif u < .5:
            a = rs(rng, rng.randint(80, 300)); p = a + p + rc(a) + rs(rng, 600)
        circular = rng.random() < .8
        copy = rng.choice([0.5, 1.0, 1.2, 2.0, 3.0, 3.0, 5.0, 8.0])
        mols.append((p, circular, copy))
    return mols

def sample(rng, mols, n_bases, L, e, ins=None):
    weights = [len(s) * cp for s, _, cp in mols]
    total = sum(weights)
    out = []
    frag = L if ins is None else ins
    for (s, circ, cp), w in zip(mols, weights):
        t = s + s[:frag + 40] if circ else s
        count = int(n_bases * w / total / (L if ins is None else 2 * L))
        for _ in range(count):
            I = frag if ins is None else frag + rng.randint(-10, 10)
            if len(t) <= I: continue
            p = rng.randrange(0, len(s) if circ else len(t) - I)
            f = t[p:p + I]
            if len(f) < I: continue
            def err(x):
                return ''.join(rng.choice('ACGT') if rng.random() < e else ch for ch in x)
            if ins is None:
                r = err(f)
                out.append(rc(r) if rng.random() < .5 else r)
            else:
                a, b = err(f[:L]), rc(err(f[-L:]))
                if rng.random() < .5: a, b = b, a
                out.append((a, b))
    rng.shuffle(out)
    return out

def case(seed):
    rng = random.Random(seed)
    mols = molecules(rng)
    L = rng.choice([75, 100, 100, 150])
    cov = rng.choice([12, 20, 30, 45])
    e = rng.choice([0, 0, .002, .005])
    total = sum(len(s) for s, _, _ in mols)
    bases = int(total * cov)
    c = {'seed': seed, 'careful': False, 'k': None, 'cutoff': None, 'disable_rr': False}
    kind = rng.choice(['pe', 'pe', 'pe', 'pe', 'single', 'mixed'])
    ins = rng.choice([250, 350, 500])
    if kind in ('pe', 'mixed'):
        pairs = sample(rng, mols, bases, L, e, ins)
        c['r1'] = [a for a, _ in pairs]; c['r2'] = [b for _, b in pairs]
    if kind == 'single': c['reads'] = sample(rng, mols, bases, L, e)
    if kind == 'mixed': c['reads'] = sample(rng, mols, bases // 5, L, e)
    if rng.random() < .25: c['k'] = rng.choice([[21], [33], [55], [21, 33, 55]])
    if rng.random() < .06: c['careful'] = True
    if rng.random() < .06: c['cutoff'] = rng.choice(['auto', '5', '12'])
    if rng.random() < .06: c['disable_rr'] = True
    if kind == 'pe' and rng.random() < .06:
        mp = sample(rng, mols, bases // 3, min(L, 100), e, rng.choice([1500, 2500]))
        c['mp1'] = [a for a, _ in mp]; c['mp2'] = [rc(b) for _, b in mp]; c['mp1'] = [rc(a) for a, _ in mp]
    if rng.random() < .05:
        big = mols[rng.randrange(1, len(mols))][0]
        c['trusted'] = [big[:len(big) // 2 + 100], big[len(big) // 2 - 100:]]
    return c

def loop_case(seed):
    """Seeds >= 1000: a circular plasmid with a tandem loop (r l)^n r followed by a short exit edge into a repeat, beside a linear chromosome. It reaches the plasmid rule of
    ShortLoopResolver ("full loop resolving": loops * (forward + exit) < 1000)."""
    rng = random.Random(seed)
    r = rs(rng, rng.randint(35, 120)); l = rs(rng, rng.randint(1, 40)); n = rng.randint(2, 5)
    shared = rs(rng, rng.randint(90, 250)); tail = rs(rng, rng.randint(10, 120))
    p = shared + rs(rng, rng.randint(5500, 6500)) + (r + l) * n + r + tail + shared + rs(rng, rng.randint(5500, 6500))
    mols = [(rs(rng, 20000), False, 1.0), (p, True, rng.choice([2.0, 3.0, 5.0]))]
    L = rng.choice([100, 150])
    bases = int(sum(len(x) for x, _, _ in mols) * rng.choice([14, 20]))
    pairs = sample(rng, mols, bases, L, 0, rng.choice([300, 400, 500]))
    c = {'seed': seed, 'careful': False, 'k': rng.choice([None, [21], [33], [55], [21, 33]]), 'cutoff': None, 'disable_rr': False}
    c['r1'] = [a for a, _ in pairs]; c['r2'] = [b for _, b in pairs]
    return c

def readfa(p):
    if not os.path.exists(p): return None
    out = []
    for line in open(p):
        line = line.rstrip('\n')
        if line.startswith('>'): out.append([line[1:], ''])
        else: out[-1][1] += line
    return out

def write(path, seqs):
    with open(path, 'w') as f:
        for i, s in enumerate(seqs): f.write(f'>r{i}\n{s}\n')

def run(c, W):
    shutil.rmtree(W, ignore_errors=True); os.makedirs(W)
    a = ['spades.py', '--plasmid', '--only-assembler', '-t', '1', '-m', '4', '-o', 'out']
    if c['careful']: a += ['--careful']
    if c['cutoff']: a += ['--cov-cutoff', c['cutoff']]
    if c['disable_rr']: a += ['--disable-rr']
    if c['k']: a += ['-k', ','.join(map(str, c['k']))]
    for key, fl, name in (('r1', '-1', '1.fa'), ('r2', '-2', '2.fa'), ('reads', '-s', 's.fa')):
        if c.get(key): write(W + '/' + name, c[key]); a += [fl, name]
    if c.get('mp1'):
        write(W + '/m1.fa', c['mp1']); write(W + '/m2.fa', c['mp2']); a += ['--mp1-1', 'm1.fa', '--mp1-2', 'm2.fa']
    if c.get('trusted'): write(W + '/t.fa', c['trusted']); a += ['--trusted-contigs', 't.fa']
    r = subprocess.run(a, cwd=W, capture_output=True, text=True, timeout=900)
    if r.returncode: return None
    c['contigs'] = readfa(W + '/out/contigs.fasta'); c['scaffolds'] = readfa(W + '/out/scaffolds.fasta')
    ks = sorted(int(d[1:]) for d in os.listdir(W + '/out') if d.startswith('K') and d[1:].isdigit())
    c['ks'] = ks
    log = open(W + '/out/spades.log').read()
    c['removal'] = 'genomic coverage is' in log
    shutil.rmtree(W, ignore_errors=True)
    return c

if __name__ == '__main__':
    out = sys.argv[1]
    first = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    count = int(sys.argv[3]) if len(sys.argv) > 3 else 60
    tmp = tempfile.mkdtemp(prefix='plasmid_oracle_')
    def one(s): return run(loop_case(s) if s >= 1000 else case(s), f'{tmp}/c{s}')
    with ThreadPoolExecutor(4) as ex:
        rows = [r for r in ex.map(one, range(first, first + count)) if r]
    with gzip.GzipFile(out, 'wb', mtime=0) as f:
        for r in rows: f.write((json.dumps(r, separators=(',', ':')) + '\n').encode())
    shutil.rmtree(tmp, ignore_errors=True)
    print(len(rows), 'rows')
