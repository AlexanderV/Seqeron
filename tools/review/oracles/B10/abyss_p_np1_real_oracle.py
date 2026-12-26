#!/usr/bin/env python3
"""Real-binary oracle for `mpirun -np 1 ABYSS-P` (R27c): apt `abyss` 2.3.7 and openmpi. Libraries of two haplotypes with repeats, inverted
repeats, SNPs, indels and read errors; frozen per row: the reads, the parameters, the contig FASTA, the bubble file and the coverage histogram of ABYSS-P,
and whether ABYSS gives the same. Also `--nondeterminism`: runs `-np 2` 12 times on one input and prints the number of distinct outputs.
`--select OUT IN...` keeps every row whose ABYSS-P output differs from ABYSS first, then the smallest others.
Usage: python3 -I abyss_p_np1_real_oracle.py OUT.jsonl [N=300] [SEED0=2900000]   (as root: OMPI_ALLOW_RUN_AS_ROOT=1 is set here). Seeds are fixed."""
import gzip, hashlib, json, os, random, shutil, subprocess, sys, tempfile

ENV = dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT='1', OMPI_ALLOW_RUN_AS_ROOT_CONFIRM='1')
rc = lambda s: s[::-1].translate(str.maketrans('ACGT', 'TGCA'))


def case(ci, seed0):
    rng = random.Random(seed0 + ci)
    k = rng.choice([15, 17, 19, 21, 25, 31, 32])
    L = rng.randint(300, 1500)
    g = list(rng.choice('ACGT') for _ in range(L))
    for _ in range(rng.randint(0, 5)):
        r = rng.randint(10, 120); a = rng.randrange(0, L - r); b = rng.randrange(0, L - r)
        g[b:b + r] = list(rc(''.join(g[a:a + r]))) if rng.random() < .3 else g[a:a + r]
    haps = [''.join(g)]
    for _ in range(rng.choice([0, 1, 1, 2])):
        h = list(haps[0])
        for _ in range(rng.randint(1, 12)):
            p = rng.randrange(20, len(h) - 20); t = rng.random()
            if t < .7: h[p] = rng.choice('ACGT')
            elif t < .85: del h[p:p + rng.randint(1, 5)]
            else: h[p:p] = [rng.choice('ACGT') for _ in range(rng.randint(1, 5))]
        haps.append(''.join(h))
    rl = rng.randint(k + 8, k + 50); step = rng.randint(2, 6); err = rng.choice([0, .05, .15, .3])
    reads = []
    for h in haps:
        for i in range(rng.randrange(step), len(h) - rl, step):
            s = list(h[i:i + rl])
            if rng.random() < err: j = rng.randrange(rl); s[j] = rng.choice('ACGT')
            s = ''.join(s)
            reads.append(rc(s) if rng.random() < .5 else s)
    rng.shuffle(reads)
    params = {'k': k}
    if rng.random() < .2: params['c'] = rng.choice([0, 2, 4])
    if rng.random() < .2: params['e'] = rng.choice([0, 2, 4]); params['E'] = rng.choice([0, 1])
    if rng.random() < .15: params['t'] = rng.choice([0, 8, 3 * k])
    if rng.random() < .15: params['b'] = rng.choice([0, 2 * k, 500])
    if rng.random() < .1: params['kc'] = rng.choice([2, 3])
    if rng.random() < .1: params['SS'] = 1
    return params, reads


def flags(params):
    return ['-k%d' % params['k']] + ['-%s%s' % (x, params[x]) for x in 'ceEtb' if x in params] \
        + (['--kc=%d' % params['kc']] if 'kc' in params else []) + (['--SS'] if params.get('SS') else [])


def run(td, params, reads, command):
    for f in os.listdir(td): os.remove(os.path.join(td, f))
    with open(os.path.join(td, 'r.fa'), 'w') as f:
        for i, r in enumerate(reads): f.write('>r%d\n%s\n' % (i, r))
    p = subprocess.run(command + flags(params) + ['-o', 'o.fa', '-s', 'b.fa', '--coverage-hist=h.hist', 'r.fa'], cwd=td, capture_output=True, text=True, env=ENV, timeout=300)
    read = lambda n: open(os.path.join(td, n)).read() if os.path.exists(os.path.join(td, n)) else ''
    return p.returncode, read('o.fa'), read('b.fa'), read('h.hist')


def select(out, inputs):
    rows = [(len(gzip.compress(line.encode(), 9, mtime=0)), i, json.loads(line), line) for f in inputs for i, line in enumerate(open(f))]
    rows.sort(key=lambda x: x[:2])
    differ = [x for x in rows if not x[2]['same_as_abyss']]
    chosen = differ[:40] + [x for x in rows if x[2]['same_as_abyss'] and not x[2]['exit']][:20]
    with open(out, 'w') as f:
        f.write(''.join(x[3] for x in sorted(chosen, key=lambda x: x[2]['seed'])))
    print('selected', len(chosen), 'differing from ABYSS', min(40, len(differ)), 'of', len(differ), file=sys.stderr)


def main():
    if sys.argv[1] == '--select':
        return select(sys.argv[2], sys.argv[3:])
    td = tempfile.mkdtemp()
    try:
        if sys.argv[1] == '--nondeterminism':
            params, reads = case(1, 2900000)
            outputs = {hashlib.md5(run(td, {'k': params['k']}, reads, ['mpirun', '--oversubscribe', '-np', '2', '/usr/lib/abyss/ABYSS-P'])[1].encode()).hexdigest() for _ in range(12)}
            print('distinct outputs of 12 runs with -np 2:', len(outputs))
            return
        out = sys.argv[1]; n = int(sys.argv[2]) if len(sys.argv) > 2 else 300
        seed0 = int(sys.argv[3]) if len(sys.argv) > 3 else 2900000
        differ = failed = 0
        with open(out, 'w') as f:
            for ci in range(n):
                params, reads = case(ci, seed0)
                code, fasta, bubbles, hist = run(td, params, reads, ['mpirun', '-np', '1', '/usr/lib/abyss/ABYSS-P'])
                single = run(td, params, reads, ['/usr/lib/abyss/ABYSS'])
                same = (code != 0) == (single[0] != 0) and (fasta, bubbles, hist) == single[1:]
                differ += not same; failed += code != 0
                f.write(json.dumps({'kind': 'abyss-p', 'seed': seed0 + ci, 'params': params, 'reads': reads, 'exit': code, 'fasta': fasta,
                                    'bubbles': bubbles, 'hist': hist, 'same_as_abyss': same}) + '\n')
        print('rows', n, 'failed', failed, 'differ from ABYSS', differ, file=sys.stderr)
    finally:
        shutil.rmtree(td, ignore_errors=True)


if __name__ == '__main__':
    main()
