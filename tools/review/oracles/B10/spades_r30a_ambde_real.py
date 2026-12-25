#!/usr/bin/env python3
"""Real spades.py 3.15.5 (apt) with `amb_de { enabled true }` (B10 r30a, F2706): a copy of /usr/share/spades/configs with that switch, passed by --configs-dir.

Genomes have two haplotypes that differ in long stretches (bulges longer than the bulge remover takes) and paired reads with a share of chimeras across the haplotypes,
so that the crossed pair weights of neighbouring bulges are non-zero. Rows keep the reads and the final contigs / scaffolds with the switch on and off.

usage:  python3 -I spades_r30a_ambde_real.py SEED_START N OUT.jsonl
"""
import json, os, random, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_single_real as S

CONFIGS = '/usr/share/spades/configs'


def case(seed):
    r = random.Random(seed)
    a, b = [], []
    def common(n):
        s = S.rs(r, n); a.append(s); b.append(s)
    def diverged(n, step):
        s = S.rs(r, n); t = list(s)
        i = r.randint(1, step)
        while i < n:
            t[i] = r.choice([c for c in 'ACGT' if c != t[i]])
            i += r.randint(max(1, step // 2), step)
        a.append(s); b.append(''.join(t))
    common(r.randint(400, 800))
    for _ in range(r.randint(2, 4)):
        diverged(r.randint(180, 500), r.choice([10, 15, 18]))
        common(r.randint(30, 160))
    common(r.randint(400, 800))
    haps = [''.join(a), ''.join(b)]
    L = 100; ins = r.choice([350, 450, 600]); err = r.choice([0, 0.002]); chim = r.choice([0.02, 0.1, 0.25, 0.45])
    cov = r.choice([20, 40, 60]); frac = r.choice([0.5, 0.5, 0.4])

    def read(x):
        x = list(x)
        for i in range(len(x)):
            if r.random() < err:
                x[i] = r.choice('ACGT')
        return ''.join(x)

    left, right = [], []
    for _ in range(int(len(haps[0]) * cov / (2 * L))):
        h = 1 if r.random() < frac else 0
        I = min(len(haps[0]) - 1, max(L, int(r.gauss(ins, ins * 0.07)))); p = r.randrange(len(haps[0]) - I)
        other = 1 - h if r.random() < chim else h
        left.append(read(haps[h][p:p + L])); right.append(read(S.rc(haps[other][p + I - L:p + I])))
    return dict(seed=seed, k=r.choice([[21], [33], [21, 33]]), ins=ins, r1=left, r2=right)


def patched_configs(root):
    d = os.path.join(root, 'configs')
    shutil.copytree(CONFIGS, d)
    p = os.path.join(d, 'debruijn', 'distance_estimation.info')
    text, n = re.subn(r'(amb_de\s*\{\s*enabled\s+)false', r'\g<1>true', open(p).read())
    assert n == 1
    open(p, 'w').write(text)
    return d


def run(c, work, configs):
    os.makedirs(work)
    S.write(work + '/1.fa', c['r1']); S.write(work + '/2.fa', c['r2'])
    for name, extra in (('on', ['--configs-dir', configs]), ('off', [])):
        a = ['spades.py', '--only-assembler', '-t', '1', '-m', '4', '-o', name, '--disable-gzip-output', '-k', ','.join(map(str, c['k'])),
             '-1', '1.fa', '-2', '2.fa'] + extra
        p = subprocess.run(a, cwd=work, capture_output=True, text=True, timeout=900)
        if p.returncode:
            return None
        c['contigs_' + name] = S.readfa(work + '/' + name + '/contigs.fasta'); c['scaffolds_' + name] = S.readfa(work + '/' + name + '/scaffolds.fasta')
    shutil.rmtree(work)
    return c


if __name__ == '__main__':
    start, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    W = tempfile.mkdtemp(prefix='spades_amb_')
    configs = patched_configs(W)
    with ThreadPoolExecutor(2) as ex, open(out, 'w') as f:
        for row in ex.map(lambda s: run(case(s), os.path.join(W, str(s)), configs), range(start, start + n)):
            if row:
                f.write(json.dumps(row, separators=(',', ':')) + '\n'); f.flush()
    shutil.rmtree(W, ignore_errors=True)
