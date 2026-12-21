#!/usr/bin/env python3
"""Real-binary oracle for SPAdes BayesHammer over SEVERAL libraries (R16-WP12, F1420-F1424): apt spades 3.15.5+dfsg-7.

hammer builds ONE k-mer index over the reads of every library, so a k-mer seen in library 1 supports a read of library 2.  Per case: a random genome (optionally with
a repeat), two or three libraries (paired-end `--pe1`/`--pe2` with different inserts, or a single-end `-s`), reads with substitutions whose Phred quality is lowered at
the error positions, tails of quality 2 on some reads.  Runs real `spades.py --phred-offset 33 -t 1 -k K --disable-gzip-output` (hammer ON, default) and
`spades.py --only-assembler` (hammer OFF) on the same reads and records the corrected reads of every library (`corrected/*.cor.fastq`, from corrected.yaml: left, right, unpaired
of each library), the contigs of both runs and `before_rr.fasta`.
Usage:  python3 -I spades_hammer_libs_real.py SEED N OUT.jsonl     (needs spades.py; nothing downloaded is built or run)"""
import json, os, random, re, subprocess, sys, tempfile


def rc(s):
    return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))


def fasta(p):
    out, cur = [], []
    for line in open(p):
        if line.startswith('>'):
            if cur: out.append(''.join(cur)); cur = []
        else: cur.append(line.strip())
    if cur: out.append(''.join(cur))
    return out


def fastq(p):
    L = open(p).read().split('\n')
    return [(L[i][1:].split()[0], L[i + 1]) for i in range(0, len(L) - 3, 4)]


def make_read(rng, g, start, strand, rl, err):
    seq = list(g[start:start + rl]); q = []
    for i in range(len(seq)):
        if rng.random() < err:
            seq[i] = rng.choice([c for c in 'ACGT' if c != seq[i]])
            q.append(rng.choice([6, 9, 12, 15, 20, 30]) if rng.random() < 0.9 else 35)
        else:
            q.append(rng.randint(25, 40))
    if rng.random() < 0.1:
        t = rng.randint(3, 12)
        for i in range(rl - t, rl): q[i] = 2
    s = ''.join(seq)
    if strand: s, q = rc(s), q[::-1]
    return s, ''.join(chr(33 + x) for x in q)


def gen_case(rng):
    k = rng.choice([[21], [21, 33], [25], [33]])
    glen = rng.choice([1000, 1200, 1400])
    g = ''.join(rng.choice('ACGT') for _ in range(glen))
    if rng.random() < 0.4:
        a = rng.randint(100, 300); ln = rng.randint(60, 150); b = rng.randint(glen // 2, glen - ln - 10)
        g = g[:b] + g[a:a + ln] + g[b + ln:]
    nl = rng.choice([2, 2, 3])
    libs = []
    for li in range(nl):
        kind = 'pe' if (li < 2 or rng.random() < 0.5) else 'se'
        rl = rng.choice([100, 100, 120]); cov = rng.choice([6, 10, 16]); err = rng.choice([0.005, 0.01, 0.02])
        ins = rng.choice([250, 300, 400, 500]); sd = 20
        n = max(10, glen * cov // (rl * (2 if kind == 'pe' else 1)))
        recs = []
        for _ in range(n):
            if kind == 'pe':
                fl = max(rl + 10, int(rng.gauss(ins, sd)))
                st = rng.randint(0, glen - fl)
                r1 = make_read(rng, g, st, 0, rl, err)
                r2 = make_read(rng, g, st + fl - rl, 1, rl, err)
                if rng.random() < 0.5: r1, r2 = r2, r1
                recs.append((r1, r2))
            else:
                st = rng.randint(0, glen - rl)
                recs.append((make_read(rng, g, st, rng.randint(0, 1), rl, err),))
        libs.append(dict(kind=kind, rl=rl, cov=cov, err=err, insert=ins, sd=sd, recs=recs))
    return k, g, libs


def run(w, ks, libs, hammer):
    args = ['spades.py', '-o', 'out', '-k', ','.join(map(str, ks)), '-t', '1', '--disable-gzip-output', '--phred-offset', '33']
    if not hammer: args.insert(1, '--only-assembler')
    pe = 0
    for li, lib in enumerate(libs):
        if lib['kind'] == 'pe':
            pe += 1
            with open(f'{w}/l{li}_1.fq', 'w') as a, open(f'{w}/l{li}_2.fq', 'w') as b:
                for j, (r1, r2) in enumerate(lib['recs']):
                    a.write(f'@l{li}p{j}/1\n{r1[0]}\n+\n{r1[1]}\n'); b.write(f'@l{li}p{j}/2\n{r2[0]}\n+\n{r2[1]}\n')
            args += [f'--pe{pe}-1', f'{w}/l{li}_1.fq', f'--pe{pe}-2', f'{w}/l{li}_2.fq', f'--pe{pe}-fr']
        else:
            with open(f'{w}/l{li}_s.fq', 'w') as a:
                for j, (r1,) in enumerate(lib['recs']): a.write(f'@l{li}s{j}\n{r1[0]}\n+\n{r1[1]}\n')
            args += ['-s', f'{w}/l{li}_s.fq']
    subprocess.run(args, cwd=w, capture_output=True, text=True)
    out = f'{w}/out'
    if not os.path.exists(f'{out}/contigs.fasta'): return None
    res = dict(contigs=fasta(f'{out}/contigs.fasta'), before_rr=fasta(f'{out}/before_rr.fasta') if os.path.exists(f'{out}/before_rr.fasta') else [])
    if hammer:
        res['corrected'] = {}
        for d in sorted(os.listdir(f'{out}/corrected')):
            if d.endswith('.fastq'): res['corrected'][d] = fastq(f'{out}/corrected/{d}')
    return res


def main():
    seed, n, outp = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    rows = []
    while len(rows) < n:
        ks, g, libs = gen_case(rng)
        with tempfile.TemporaryDirectory() as w:
            on = run(w, ks, libs, True)
        with tempfile.TemporaryDirectory() as w:
            off = run(w, ks, libs, False)
        if on is None or off is None: continue
        rows.append(dict(id=len(rows), ks=ks, genome=g, libs=[dict(kind=l['kind'], insert=l['insert'], sd=l['sd'], recs=l['recs']) for l in libs], hammer_on=on, hammer_off=off))
        print('row', len(rows), 'contigs on/off equal:', sorted(on['contigs']) == sorted(off['contigs']), flush=True)
    with open(outp, 'w') as f:
        for r in rows: f.write(json.dumps(r, separators=(',', ':')) + '\n')


def pack(outp, src, n_diff, n_same):
    """Compact corpus: rows whose contigs differ between hammer on and off (up to n_diff) plus rows where they do not (up to n_same); before_rr.fasta (graph contigs before the repeat resolution, the stage the C# port models) as given, the tests compare strand-canonically; 'differs' = hammer on vs off give different graph contigs."""
    rows, nd, ns = [], 0, 0
    for line in open(src):
        r = json.loads(line)
        a = sorted(min(c, rc(c)) for c in r['hammer_on']['before_rr']); b = sorted(min(c, rc(c)) for c in r['hammer_off']['before_rr'])
        diff = a != b
        if diff and nd >= n_diff or not diff and ns >= n_same: continue
        nd += diff; ns += not diff
        rows.append(dict(id=len(rows), ks=r['ks'], differs=diff, libs=[dict(kind=l['kind'], insert=l['insert'], sd=l['sd'], recs=l['recs']) for l in r['libs']],
                         corrected={k: [[x[0], x[1]] for x in v] for k, v in r['hammer_on']['corrected'].items()}, beforeRrOn=r['hammer_on']['before_rr'], beforeRrOff=r['hammer_off']['before_rr']))
    with open(outp, 'w') as f:
        for r in rows: f.write(json.dumps(r, separators=(',', ':')) + '\n')
    print('packed', len(rows), 'differing', nd)


if __name__ == '__main__':
    if sys.argv[1] == 'pack': pack(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))
    else: main()
