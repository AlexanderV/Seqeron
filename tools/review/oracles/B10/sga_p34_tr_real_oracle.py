#!/usr/bin/env python3
"""Real-binary oracle for `sga assemble --transitive-reduction` (B10 p34; apt sga 0.10.15, SGTransitiveReductionVisitor).

Random genomes with repeats / heterozygosity / errors, `sga preprocess`, `index`, `rmdup`, `overlap` (mostly -x = all overlaps, so the graph has transitive
edges) and `assemble` with a random option set that includes --transitive-reduction. Kept: runs that succeed, whose output the flag changes (or with
--resolve-small, which reads the lists the reduction sorted), and that give the same files under the never-reusing allocator sga_p29_bump_alloc.c
(bubble walk order is otherwise heap-address dependent, F1504), with an input ASQG of at most 25,000 characters.

  python3 -I sga_p34_tr_real_oracle.py OUT.jsonl.gz [SEED=3401] [N=40]     (needs sga and gcc on PATH)
"""
import gzip, json, os, random, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = str.maketrans('ACGT', 'TGCA')
rc = lambda s: s.translate(COMP)[::-1]


def genome(rng, G):
    g = ''.join(rng.choice('ACGT') for _ in range(G))
    for _ in range(rng.choice([1, 1, 2, 3])):
        L0 = rng.randint(20, max(21, min(120, G // 4)))
        a, b = rng.randrange(0, G - L0), rng.randrange(0, G - L0)
        rep = g[a:a + L0]
        if rng.random() < 0.3:
            rep = rc(rep)
        g = g[:b] + rep + g[b + L0:]
    return g


def asqg_case(rng, d):
    G = rng.choice([150, 250, 400, 800])
    g = genome(rng, G)
    haps = [g]
    if rng.random() < 0.4:
        h = list(g)
        for _ in range(rng.randint(1, 3)):
            p = rng.randrange(20, len(h) - 20)
            h[p] = rng.choice([c for c in 'ACGT' if c != h[p]])
        haps.append(''.join(h))
    L, cov, err, m = rng.choice([45, 60, 80]), rng.choice([4, 8, 15]), rng.choice([0, 0, 0.01]), rng.choice([15, 20, 25])
    reads = []
    for _ in range(max(4, int(G * cov / L))):
        s = rng.choice(haps)
        ll = min(len(s), rng.randint(max(40, L - 20), L + 10))
        st = rng.randrange(0, len(s) - ll + 1)
        r = s[st:st + ll]
        if err:
            r = ''.join(rng.choice([x for x in 'ACGT' if x != c]) if rng.random() < err else c for c in r)
        reads.append(rc(r) if rng.random() < 0.5 else r)
    open(d + '/reads.fa', 'w').write(''.join(f'>r{i}\n{r}\n' for i, r in enumerate(reads)))
    overlap = f'sga overlap {"-x " if rng.random() < 0.8 else ""}-m {m} -t 1 reads.pp.fa'
    for cm in ['sga preprocess -p 0 --no-primer-check -o reads.pp.fa reads.fa', 'sga index -a ropebwt -t 1 reads.pp.fa',
               'sga rmdup -t 1 -o uniq.fa reads.pp.fa', 'cp uniq.fa reads.pp.fa', 'sga index -a ropebwt -t 1 reads.pp.fa', overlap]:
        if subprocess.run(cm.split(), cwd=d, capture_output=True).returncode != 0:
            return None
    return gzip.open(d + '/reads.pp.asqg.gz', 'rt').read(), m


def assemble(d, args, bump=None):
    for f in ('out-contigs.fa', 'out-variants.fa', 'out-graph.asqg.gz'):
        if os.path.exists(d + '/' + f):
            os.remove(d + '/' + f)
    env = dict(os.environ, LD_PRELOAD=bump) if bump else None
    if subprocess.run(['sga', 'assemble', '-o', 'out'] + args + ['in.asqg'], cwd=d, capture_output=True, env=env).returncode != 0:
        return None
    v = d + '/out-variants.fa'
    return dict(contigs=open(d + '/out-contigs.fa').read(), variants=open(v).read() if os.path.exists(v) else '',
                graph=gzip.open(d + '/out-graph.asqg.gz', 'rt').read())


def main():
    out, seed, n = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 3401, int(sys.argv[3]) if len(sys.argv) > 3 else 40
    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'sga'], capture_output=True, text=True).stdout
    rng = random.Random(seed)
    rows, with_r = [], 0
    with tempfile.TemporaryDirectory() as d:
        bump = d + '/libbump.so'
        subprocess.run(['gcc', '-O2', '-shared', '-fPIC', HERE + '/sga_p29_bump_alloc.c', '-o', bump, '-lpthread'], check=True)
        while len(rows) < n:
            c = asqg_case(rng, d)
            if c is None or len(c[0]) > 25000:
                continue
            asqg, m = c
            open(d + '/in.asqg', 'w').write(asqg)
            o = dict(m=m, x=rng.choice([0, 1, 3, 10]), l=rng.choice([0, 50, 80, 150]), b=rng.choice([0, 3]), indel=rng.choice([5, 20, 50]),
                     r=rng.choice([-1, -1, 1, 5, 20]))
            args = ['-m', str(m), '-x', str(o['x']), '-l', str(o['l']), '-b', str(o['b']), '--max-indel', str(o['indel'])]
            if o['r'] > 0:
                args += ['-r', str(o['r'])]
            ref = assemble(d, args + ['--transitive-reduction'])
            if ref is None or ref != assemble(d, args + ['--transitive-reduction'], bump):
                continue
            off = assemble(d, args)
            if off is None or (off['contigs'] == ref['contigs'] and (o['r'] < 0 or with_r >= n // 2)):
                continue
            with_r += o['r'] > 0
            rows.append(dict(name=f'tr{seed}_{len(rows)}', asqg=asqg, args=args, binary='sga ' + ver, contigsWithoutTr=off['contigs'], **o, **ref))
    with gzip.GzipFile(out, 'wb', mtime=0) as f:
        f.write(''.join(json.dumps(r) + '\n' for r in rows).encode())
    print(len(rows), 'cases,', with_r, 'with -r,', sum(r['contigs'] != r['contigsWithoutTr'] for r in rows), 'changed by the reduction,',
          sum(bool(r['variants']) for r in rows), 'with variants', file=sys.stderr)


main()
