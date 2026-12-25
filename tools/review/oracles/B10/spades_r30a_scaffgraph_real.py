#!/usr/bin/env python3
"""Real spades.py 3.15.5 (apt) with `scaffold_graph { construct true output true }` in pe_params.info (B10 r30a, F1288): the rows keep the reads and
K<last>/path_extend/scaffold_graph.data and scaffold_graph_single.dot.

usage:  python3 -I spades_r30a_scaffgraph_real.py SEED_START N OUT.jsonl [conn|hqmp]
        conn: also `use_graph_connectivity true`; hqmp: the second library is a high-quality mate-pair library (--hqmp1-*, rf, insert 1500)
"""
import json, os, random, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_single_real as S

CONFIGS = '/usr/share/spades/configs'


def case(seed):
    r = random.Random(seed)
    g = S.rs(r, r.randint(1500, 4000))
    for _ in range(r.randint(2, 5)):
        u = S.rs(r, r.randint(60, 250))
        for _ in range(r.randint(2, 3)):
            p = r.randrange(100, len(g) - 100)
            g = g[:p] + u + g[p:]
    L = 100; libs = []
    for li in range(r.choice([1, 1, 1, 2])):
        ins = r.choice([300, 400, 600]); cov = r.choice([15, 30, 50])
        left, right = [], []
        for _ in range(int(len(g) * cov / (2 * L))):
            I = min(len(g) - 1, max(L, int(r.gauss(ins, ins * 0.07)))); p = r.randrange(len(g) - I)
            a = g[p:p + L]; b = S.rc(g[p + I - L:p + I])
            if r.random() < 0.02:
                q = r.randrange(len(g) - L); b = S.rc(g[q:q + L])
            left.append(a); right.append(b)
        libs.append(dict(ins=ins, r1=left, r2=right))
    c = dict(seed=seed, k=r.choice([[21], [33], [21, 33]]), libs=libs)
    if MODE == 'hqmp':
        del libs[1:]
        left, right = [], []
        for _ in range(int(len(g) * r.choice([8, 20]) / (2 * L))):
            I = min(len(g) - 1, max(L, int(r.gauss(1500, 120)))); p = r.randrange(len(g) - I)
            left.append(S.rc(g[p:p + L])); right.append(g[p + I - L:p + I])      # rf
        libs.append(dict(ins=1500, r1=left, r2=right, type='hqmp'))
    return c


MODE = sys.argv[4] if len(sys.argv) > 4 else ''


def patched_configs(root):
    d = os.path.join(root, 'configs')
    shutil.copytree(CONFIGS, d)
    p = os.path.join(d, 'debruijn', 'pe_params.info')
    text = open(p).read()
    i = text.index('scaffold_graph {')
    j = text.index('}', i)
    block, a = re.subn(r'(construct\s+)false', r'\g<1>true', text[i:j])
    block, b = re.subn(r'(output\s+)false', r'\g<1>true', block)
    assert a == 1 and b == 1
    if MODE == 'conn':
        block, c = re.subn(r'(use_graph_connectivity\s+)false', r'\g<1>true', block)
        assert c == 1
    open(p, 'w').write(text[:i] + block + text[j:])
    return d


def run(c, work, configs):
    os.makedirs(work)
    a = ['spades.py', '--only-assembler', '-t', '1', '-m', '4', '-o', 'out', '--disable-gzip-output', '-k', ','.join(map(str, c['k'])), '--configs-dir', configs]
    for i, lib in enumerate(c['libs'], 1):
        S.write('%s/%d_1.fa' % (work, i), lib['r1']); S.write('%s/%d_2.fa' % (work, i), lib['r2'])
        t = 'hqmp' if lib.get('type') else 'pe'
        n = 1 if lib.get('type') else i
        a += ['--%s%d-1' % (t, n), '%d_1.fa' % i, '--%s%d-2' % (t, n), '%d_2.fa' % i]
    p = subprocess.run(a, cwd=work, capture_output=True, text=True, timeout=900)
    if p.returncode:
        return None
    base = work + '/out/K%d/path_extend/' % c['k'][-1]
    if not os.path.exists(base + 'scaffold_graph.data'):
        return None
    c['data'] = open(base + 'scaffold_graph.data').read(); c['dot'] = open(base + 'scaffold_graph_single.dot').read()
    shutil.rmtree(work)
    return c


if __name__ == '__main__':
    start, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    W = tempfile.mkdtemp(prefix='spades_sg_')
    configs = patched_configs(W)
    with ThreadPoolExecutor(2) as ex, open(out, 'w') as f:
        for row in ex.map(lambda s: run(case(s), os.path.join(W, str(s)), configs), range(start, start + n)):
            if row:
                f.write(json.dumps(row, separators=(',', ':')) + '\n'); f.flush()
    shutil.rmtree(W, ignore_errors=True)
