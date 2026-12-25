#!/usr/bin/env python3
"""Real spades.py 3.15.5 (apt) rows for datasets of mate-pair libraries only (HasOnlyMP: --hqmp1-* alone, --hqmp1-* --hqmp2-*, --mp1-* --hqmp1-*) and for several single-read
libraries (--s1 --s2 [--s3], alone or next to -1 -2) (B10 r27a, F2510-F2519).

usage:  python3 -I spades_libs_r27a_real.py OUTDIR     (writes spades_r27a_libs_real.jsonl; gzip it with gzip_corpora.py)

Row: libs = [{type: pe|hqmp|mp|s, r1, r2 | reads, ins}] in the order of the command line; expected = contigs.fasta and scaffolds.fasta (--only-assembler -t 1).
"""
import json, os, random, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_single_real as S


def reads_from(rng, g, L, cov, e):
    out, _ = S.reads_of(rng, g, L, cov, e)
    return out


def pairs_from(rng, g, L, cov, e, ins, rf):
    r1 = []; r2 = []
    for _ in range(max(2, int(len(g) * cov / (2 * L)))):
        I = ins + rng.randint(-ins // 30, ins // 30)
        p = rng.randrange(0, len(g) - I)
        a = list(g[p:p + L]); b = list(g[p + I - L:p + I])
        for s in (a, b):
            for i in range(L):
                if rng.random() < e: s[i] = rng.choice('ACGT')
        a = ''.join(a); b = ''.join(b)
        if rf: r1.append(S.rc(a)); r2.append(b)
        else: r1.append(a); r2.append(S.rc(b))
    return r1, r2


def case(seed, kind):
    rng = random.Random(seed)
    g = S.genome(rng)
    while len(g) < 1500: g += S.genome(rng)
    e = rng.choice([0, 0, 0.002, 0.005])
    libs = []
    if kind in ('hqmp', 'hqmp2', 'mphqmp'):
        L = rng.choice([75, 100])
        if kind == 'mphqmp':
            ins = rng.choice([600, 800]); r1, r2 = pairs_from(rng, g, L, rng.choice([8, 20]), e, ins, True)
            libs.append({'type': 'mp', 'r1': r1, 'r2': r2, 'ins': ins})
        for _ in range(2 if kind == 'hqmp2' else 1):
            ins = rng.choice([350, 500, 800]); r1, r2 = pairs_from(rng, g, L, rng.choice([8, 20, 40]), e, ins, True)
            libs.append({'type': 'hqmp', 'r1': r1, 'r2': r2, 'ins': ins})
    else:
        if kind == 'pes':
            ins = rng.choice([250, 400]); r1, r2 = pairs_from(rng, g, rng.choice([75, 100]), rng.choice([10, 30]), e, ins, False)
            libs.append({'type': 'pe', 'r1': r1, 'r2': r2, 'ins': ins})
        n = rng.choice([1, 2]) if kind == 'pes' else rng.choice([2, 2, 3])
        for _ in range(n):
            libs.append({'type': 's', 'reads': reads_from(rng, g, rng.choice([50, 75, 100, 150]), rng.choice([4, 10, 25]), e)})
    k = [21, 33] if rng.random() < .2 else None
    return {'seed': seed, 'kind': kind, 'k': k, 'libs': libs}


def run(c, work):
    shutil.rmtree(work, ignore_errors=True); os.makedirs(work)
    a = ['spades.py', '-t', '1', '-m', '4', '-o', 'out', '--disable-gzip-output', '--only-assembler']
    if c['k']: a += ['-k', ','.join(map(str, c['k']))]
    count = {}
    for i, l in enumerate(c['libs']):
        t = l['type']; count[t] = count.get(t, 0) + 1; n = count[t]
        if t == 's':
            S.write('%s/s%d.fa' % (work, i), l['reads']); a += ['--s%d' % n, 's%d.fa' % i]
        else:
            S.write('%s/%d_1.fa' % (work, i), l['r1']); S.write('%s/%d_2.fa' % (work, i), l['r2'])
            opt = {'pe': '--pe%d' % n, 'hqmp': '--hqmp%d' % n, 'mp': '--mp%d' % n}[t]
            a += [opt + '-1', '%d_1.fa' % i, opt + '-2', '%d_2.fa' % i, opt + ('-fr' if t == 'pe' else '-rf')]
    r = subprocess.run(a, cwd=work, capture_output=True, text=True, timeout=600)
    if r.returncode: return None
    c['contigs'] = S.readfa(work + '/out/contigs.fasta'); c['scaffolds'] = S.readfa(work + '/out/scaffolds.fasta')
    c['before_rr'] = S.readfa(work + '/out/before_rr.fasta')
    return c if c['contigs'] is not None else None


def size(c): return sum(len(x) for l in c['libs'] for k in ('r1', 'r2', 'reads') for x in l.get(k, []))


if __name__ == '__main__':
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 60
    W = tempfile.mkdtemp(prefix='spades_libs_')
    cases = [case(seed, kind) for kind, start in (('hqmp', 30000), ('hqmp2', 31000), ('mphqmp', 32000), ('s', 33000), ('pes', 34000)) for seed in range(start, start + n)]
    cases = [c for c in cases if size(c) <= 60000]
    with ThreadPoolExecutor(4) as ex:
        rows = [x for x in ex.map(lambda t: run(t[1], os.path.join(W, 'c%d' % t[0])), enumerate(cases)) if x]
    shutil.rmtree(W, ignore_errors=True)
    with open(os.path.join(sys.argv[1], 'spades_r27a_libs_real.jsonl'), 'w') as f:
        for x in rows: f.write(json.dumps(x, separators=(',', ':')) + '\n')
    from collections import Counter
    print(Counter(x['kind'] for x in rows), 'contigs differ from before_rr:', Counter(x['kind'] for x in rows if sorted(x['contigs']) != sorted(x['before_rr'])))
