#!/usr/bin/env python3
"""Real-binary oracle for the whole ABySS 2.3.7 `abyss-pe` pipeline (R25a, F2300..): apt `abyss` 2.3.7 (`abyss-pe`, `/usr/lib/abyss/*`).

Each row is one real `abyss-pe -C DIR name=x k=K j=1 [s=.. n=.. S=.. N=.. l=.. graph=..] lib=pe1 pe1="p1.fa p2.fa" scaffolds scaffolds-graph`
(neither `np` nor `B` is given and the goals are explicit, so the recipes run the single-process `ABYSS`; `np=1` would run `ABYSS-P`, whose contig order differs)
on a generated paired library (genome with exact, diverged, inverted and tandem repeats, read errors, coverage gaps), and freezes the reads and every output file of the run.
The x-3.sam / x-6.sam alignments are not frozen (only their DistanceEst inputs, the .dist files and .hist files).
The frozen test corpus is `--select OUT.jsonl dev.jsonl variants.jsonl` of a default run of 64 libraries (seed 2500000) and a `variants` run of 120 (seed 2600000; diploid,
strand-specific, unpaired reads, graph=gfa1/gfa2/asqg, a b p d G e E t c kc m); all 184 runs were compared when it was made.
Usage: python3 -I abyss_pe_real_oracle.py OUT.jsonl [N=48] [SEED0=2500000] [variants]   (needs apt abyss 2.3.7; as root export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1). Seeds are fixed."""
import glob, gzip, json, os, random, shutil, subprocess, sys, tempfile

rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))


def gen_genome(rng, L):
    G = [rng.choice('ACGT') for _ in range(L)]
    for _ in range(rng.randint(1, 5)):
        r = rng.randint(25, 400); a = rng.randrange(0, L - r)
        for _ in range(rng.randint(1, 3)):
            b = rng.randrange(0, L - r)
            copy = list(G[a:a + r])
            if rng.random() < .4:
                for _ in range(rng.randint(1, 3)):
                    p = rng.randrange(r); copy[p] = rng.choice([c for c in 'ACGT' if c != copy[p]])
            if rng.random() < .3: copy = list(rc(''.join(copy)))
            G[b:b + r] = copy
    if rng.random() < .25:                               # a tandem repeat
        u = ''.join(rng.choice('ACGT') for _ in range(rng.randint(2, 40)))
        t = u * rng.randint(3, 8); b = rng.randrange(0, L - len(t))
        G[b:b + len(t)] = list(t)
    return ''.join(G)


def library(ci, seed0):
    rng = random.Random(seed0 + ci)
    mode = ci % 8
    k = rng.choice([21, 24, 25, 31, 32]) if mode != 7 else rng.choice([55, 63, 64])
    L = rng.randint(2500, 6000)
    G = gen_genome(rng, L)
    chroms = [G]
    if rng.random() < .3:
        cut = rng.randrange(1000, L - 1000); chroms = [G[:cut], rc(G[cut:])]
    rl = rng.randint(max(50, k + 20), 110 if mode != 7 else 130)
    errs = rng.choice([0, 0, 0.002, 0.005, 0.01])
    mut = lambda r: ''.join(rng.choice([c for c in 'ACGT' if c != x]) if errs and rng.random() < errs else x for x in r)
    ins = rng.randint(max(220, 2 * rl + 20), 600)
    step = rng.choice([2, 3, 4, 6])
    holes = []
    if mode in (2, 3, 6):                                 # coverage gaps: contigs that only scaffolding can join
        for _ in range(rng.randint(1, 3)):
            a = rng.randrange(400, L - 400); holes.append((a, a + rng.randint(1, 60)))
    r1, r2 = [], []
    offset = 0
    for ch in chroms:
        for i in range(0, len(ch) - ins - 12, step):
            frag = ch[i:i + ins + rng.randint(-20, 20)]
            if len(frag) < rl: continue
            a, b = frag[:rl], rc(frag)[:rl]
            s, e = offset + i, offset + i + len(frag)
            if any(s < h1 and s + rl > h0 for h0, h1 in holes) or any(e - rl < h1 and e > h0 for h0, h1 in holes): continue
            a, b = mut(a), mut(b)
            if rng.random() < .5: a, b = b, a
            r1.append(a); r2.append(b)
        offset += len(ch)
    params = {'k': k}
    if mode in (0, 2, 3, 4, 6, 7):
        params['s'] = rng.choice([100, 200, 300, 500]); params['n'] = rng.choice([2, 3, 5, 10])
    if mode in (2, 3, 6):
        params['S'] = rng.choice(['100-2000', '200', '500-3000', '1000-5000']); params['N'] = rng.choice(['3-6', '5', '15-20', '2-4'])
    if mode == 4: params['l'] = rng.choice([30, 40, 50])
    if mode == 6: params['q'] = rng.choice([0, 3])
    params['graph'] = 'adj' if mode in (1, 6) else 'dot'
    return params, r1, r2, []


def library2(ci, seed0):
    """The option / structure variants: diploid genomes (bubbles, indels), strand-specific libraries, unpaired reads, graph formats and further parameters."""
    rng = random.Random(seed0 + ci)
    mode = ci % 6
    k = rng.choice([21, 25, 27, 31, 33, 45, 52])
    L = rng.randint(2500, 5000)
    G = gen_genome(rng, L)
    haps = [G]
    if mode in (0, 1, 5):                                 # a second haplotype: SNPs and short indels
        H = list(G)
        for _ in range(rng.randint(2, 12)):
            p = rng.randrange(100, len(H) - 100); t = rng.random()
            if t < .7: H[p] = rng.choice([c for c in 'ACGT' if c != H[p]])
            elif t < .85: del H[p:p + rng.randint(1, 8)]
            else: H[p:p] = [rng.choice('ACGT') for _ in range(rng.randint(1, 8))]
        haps = [G, ''.join(H)]
    rl = rng.randint(max(60, k + 20), 110)
    errs = rng.choice([0, 0, 0.002, 0.005])
    mut = lambda r: ''.join(rng.choice([c for c in 'ACGT' if c != x]) if errs and rng.random() < errs else x for x in r)
    ins = rng.randint(max(220, 2 * rl + 20), 500)
    step = rng.choice([2, 3, 4]) * len(haps)
    holes = [(a, a + rng.randint(1, 50)) for a in (rng.randrange(400, L - 500),)] if mode == 4 else []
    ss = mode == 2
    r1, r2 = [], []
    for hi, ch in enumerate(haps):
        for i in range(hi, len(ch) - ins - 12, step if hi == 0 or mode != 5 else step * 3):
            frag = ch[i:i + ins + rng.randint(-20, 20)]
            if len(frag) < rl: continue
            if any(i < h1 and i + rl > h0 for h0, h1 in holes): continue
            a, b = frag[:rl], rc(frag)[:rl]
            a, b = mut(a), mut(b)
            if ss: a, b = rc(frag)[:rl] if rng.random() < .01 else b, a
            elif rng.random() < .5: a, b = b, a
            r1.append(a); r2.append(b)
    params = {'k': k, 's': rng.choice([100, 200, 500, 1000]), 'n': rng.choice([2, 4, 6, 10])}
    params['graph'] = rng.choice(['dot', 'adj', 'gfa2', 'asqg', 'gfa1'])
    se = []
    if mode == 3:
        for _ in range(rng.randint(20, 200)):
            i = rng.randrange(0, L - rl); r = mut(G[i:i + rl])
            se.append(rc(r) if rng.random() < .5 else r)
    if mode in (0, 1, 5):
        if rng.random() < .4: params['p'] = rng.choice([0, 0.8, 0.99])
        if rng.random() < .3: params['a'] = rng.choice([2, 3, 4])
        if rng.random() < .3: params['b'] = rng.choice([100, 300, 2000])
    if ss: params['ss'] = 1
    if mode == 4:
        params['S'] = rng.choice(['100-2000', '200-1000']); params['N'] = rng.choice(['2-5', '3'])
    if rng.random() < .2: params['d'] = rng.choice([0, 20])
    if rng.random() < .15: params['G'] = rng.choice([4000, 8000])
    if rng.random() < .15: params[rng.choice(['e', 'E', 't', 'c', 'kc'])] = rng.choice([0, 1, 2, 3])
    if rng.random() < .1: params['m'] = rng.choice([0, 10, 20])
    return params, r1, r2, se


def features(r):
    p = r['params']
    fs = {'graph=' + p.get('graph', 'dot'), 'k>50' if p['k'] > 50 else 'k<=50', 'even' if p['k'] % 2 == 0 else 'odd'}
    fs.update(k for k in ('ss', 'S', 'N', 'l', 'd', 'G', 'e', 'E', 't', 'c', 'kc', 'm', 'p', 'a', 'b') if k in p)
    if r.get('se'): fs.add('se')
    if r['exit']: fs.add('fail')
    for n, v in r['files'].items():
        if n.endswith(('x-2.path', 'x-4.fa', 'x-5.fa', 'x-6.path', 'x-7.fa', 'x-indel.fa')) and v: fs.add('non-empty ' + n)
        if n == 'x-8.fa' and 'N' in v: fs.add('scaffold gap')
    return fs


def select(out, inputs):
    """The frozen corpus: every feature at least three times (smallest rows first), then the smallest successful rows up to 60 successful ones."""
    rows = []
    for f in inputs:
        for line in open(f):
            rows.append((len(gzip.compress(line.encode(), 9, mtime=0)), len(rows), json.loads(line), line))
    rows.sort(key=lambda x: x[:2])
    chosen = {}
    for f in sorted(set().union(*[features(r[2]) for r in rows])):
        for x in [x for x in rows if f in features(x[2])][:3]:
            chosen[x[1]] = x
    for x in rows:
        if sum(1 for c in chosen.values() if not c[2]['exit']) >= 60: break
        if not x[2]['exit']: chosen[x[1]] = x
    with open(out, 'w') as f:
        f.write(''.join(chosen[i][3] for i in sorted(chosen)))
    print('selected', len(chosen), 'of', len(rows), file=sys.stderr)


def main():
    if sys.argv[1] == '--select':
        return select(sys.argv[2], sys.argv[3:])
    out = sys.argv[1]; n = int(sys.argv[2]) if len(sys.argv) > 2 else 48
    seed0 = int(sys.argv[3]) if len(sys.argv) > 3 else 2500000
    env = dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT='1', OMPI_ALLOW_RUN_AS_ROOT_CONFIRM='1')
    ver = subprocess.run(['/usr/lib/abyss/MergePaths', '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    variant = len(sys.argv) > 4 and sys.argv[4] == 'variants'
    rows = []; failed = 0
    for ci in range(n):
        params, r1, r2, se = (library2 if variant else library)(ci, seed0)
        td = tempfile.mkdtemp()
        try:
            with open(os.path.join(td, 'p1.fa'), 'w') as f1, open(os.path.join(td, 'p2.fa'), 'w') as f2:
                for i, (a, b) in enumerate(zip(r1, r2)):
                    f1.write('>q%d/1\n%s\n' % (i, a)); f2.write('>q%d/2\n%s\n' % (i, b))
            extra = []
            if se:
                with open(os.path.join(td, 'se.fa'), 'w') as f:
                    for i, a in enumerate(se): f.write('>s%d\n%s\n' % (i, a))
                extra = ['se=se.fa']
            cmd = ['abyss-pe', '-C', td, 'name=x', 'j=1', 'lib=pe1', 'pe1=p1.fa p2.fa'] + extra + ['%s=%s' % kv for kv in params.items()] + ['scaffolds', 'scaffolds-graph', 'stats']
            p = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=600)
            row = {'kind': 'pe', 'case': ci, 'seed': seed0 + ci, 'params': params, 'p1': r1, 'p2': r2, 'se': se, 'exit': p.returncode, 'binary': ver}
            if p.returncode != 0:
                failed += 1
                row['stderr_tail'] = p.stderr[-2000:]
            files = {}
            for path in sorted(glob.glob(os.path.join(td, '*'))):
                nm = os.path.basename(path)
                if nm in ('p1.fa', 'p2.fa', 'se.fa') or nm.endswith('.gz') or nm.endswith('.html') or os.path.islink(path): continue
                files[nm] = open(path).read()
            row['files'] = files
            rows.append(row)
        finally:
            shutil.rmtree(td, ignore_errors=True)
    with open(out, 'w') as f:
        for r in rows: f.write(json.dumps(r) + '\n')
    nonempty = {}
    for r in rows:
        for nm, v in r['files'].items():
            body = v if not v.startswith('digraph') else (v if '->' in v else '')
            if body: nonempty[nm] = nonempty.get(nm, 0) + 1
    print('rows', len(rows), 'failed', failed, 'non-empty', sorted(nonempty.items()), file=sys.stderr)


if __name__ == '__main__':
    main()
