#!/usr/bin/env python3
"""Real spades.py 3.15.5 (apt) `--careful -1 -2 -s` WITH BayesHammer (B10 r30a, F2703): corrected.yaml gives the paired library two single-read files (the pair orphans and the
corrected -s file), which the mismatch corrector maps and couples separately. Rows keep the reads with qualities and the final contigs.fasta.

usage:  python3 -I spades_r30a_hammer_careful_real.py SEED_START N OUT.jsonl
"""
import json, os, random, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_single_real as S


def case(seed):
    r = random.Random(seed)
    g = S.rs(r, r.randint(600, 1500))
    if r.random() < 0.5:
        u = S.rs(r, r.randint(60, 200)); p = r.randrange(100, len(g) - 100)
        g = g[:p] + u + g[p:p + r.randint(50, 250)] + u + g[p:]
    h = list(g)
    for i in range(len(h)):
        if r.random() < r.choice([0, 0.002, 0.005]):
            h[i] = r.choice([c for c in 'ACGT' if c != h[i]])
    haps = [g, ''.join(h)]
    L = r.choice([70, 100]); ins = r.choice([220, 300]); err = r.choice([0.005, 0.01, 0.02]); junk = r.choice([0.05, 0.1, 0.25])

    def read(seq):
        x = list(seq); q = ['I'] * len(x)
        for i in range(len(x)):
            if r.random() < err:
                x[i] = r.choice([c for c in 'ACGT' if c != x[i]]); q[i] = r.choice('#+5I')
        if r.random() < junk:
            x = [r.choice('ACGT') for _ in x]; q = ['#'] * len(x)
        return ''.join(x), ''.join(q)

    cov = r.choice([15, 25, 40])
    left, right, single = [], [], []
    for _ in range(int(len(g) * cov / (2 * L))):
        s = r.choice(haps); I = min(len(s) - 1, max(L, int(r.gauss(ins, 15)))); p = r.randrange(len(s) - I)
        a, b = read(s[p:p + L]), read(S.rc(s[p + I - L:p + I]))
        left.append(a); right.append(b)
    for _ in range(int(len(g) * cov / L / r.choice([2, 4, 8]))):
        s = r.choice(haps); p = r.randrange(len(s) - L); x = s[p:p + L]
        single.append(read(S.rc(x) if r.random() < 0.5 else x))
    k = r.choice([[21], [33], [21, 33]])
    return dict(seed=seed, k=k, ins=ins, left=[x for x, _ in left], lq=[q for _, q in left], right=[x for x, _ in right], rq=[q for _, q in right],
                single=[x for x, _ in single], sq=[q for _, q in single])


def run(c, work):
    os.makedirs(work)
    S.write(work + '/1.fq', c['left'], c['lq']); S.write(work + '/2.fq', c['right'], c['rq']); S.write(work + '/s.fq', c['single'], c['sq'])
    a = ['spades.py', '--careful', '-t', '1', '-m', '4', '-o', 'out', '--disable-gzip-output', '-k', ','.join(map(str, c['k'])), '-1', '1.fq', '-2', '2.fq', '-s', 's.fq']
    p = subprocess.run(a, cwd=work, capture_output=True, text=True, timeout=900)
    if p.returncode:
        return None
    c['contigs'] = S.readfa(work + '/out/contigs.fasta')
    c['core_contigs'] = S.readfa(work + '/out/misc/assembled_contigs.fasta')
    shutil.rmtree(work)
    return c if c['contigs'] is not None else None


if __name__ == '__main__':
    start, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    W = tempfile.mkdtemp(prefix='spades_hc_')
    with ThreadPoolExecutor(2) as ex, open(out, 'w') as f:
        for row in ex.map(lambda s: run(case(s), os.path.join(W, str(s))), range(start, start + n)):
            if row:
                f.write(json.dumps(row, separators=(',', ':')) + '\n'); f.flush()
    shutil.rmtree(W, ignore_errors=True)
