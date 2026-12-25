#!/usr/bin/env python3
"""Real-binary oracle for `abyss-pe` with several libraries, mate-pair libraries (`mp=`), FASTQ input (`q`, `Q`, chastity, masked ends) and the
`.md` / `.html` statistics (R27c): apt `abyss` 2.3.7 and `pandoc` 3.1.3. Each row is one real run
`abyss-pe -C DIR name=x k=K j=1 lib='pa pb' pa='pa_1 pa_2' ... [mp='ma' ma='ma_1 ma_2'] [se=se] ... scaffolds scaffolds-graph stats`;
reads and every output file (except the .sam.gz alignments and the links) are frozen.
`--select OUT.jsonl IN.jsonl...` picks the frozen corpus (features at least three times, smallest rows first).
Usage: python3 -I abyss_pe_libs_real_oracle.py OUT.jsonl [N=48] [SEED0=2700000] [long]   (needs apt abyss 2.3.7). Seeds are fixed."""
import glob, gzip, importlib.util, json, os, random, shutil, subprocess, sys, tempfile

_spec = importlib.util.spec_from_file_location('pe', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'abyss_pe_real_oracle.py'))
pe = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(pe)
rc = pe.rc


def quals(rng, read, offset):
    """Mostly high qualities, some low-quality ends and internal dips."""
    q = [rng.randint(20, 40) for _ in read]
    t = rng.random()
    if t < .35:
        for i in range(rng.randint(1, 20)):
            q[-1 - i] = rng.randint(0, 6)
    if .25 < t < .45:
        for i in range(rng.randint(1, 10)):
            q[i] = rng.randint(0, 6)
    if t > .97: q = [rng.randint(0, 2) for _ in read]
    if rng.random() < .05: q[rng.randrange(len(q))] = rng.randint(0, 5)
    return ''.join(chr(offset + x) for x in q)


def case(ci, seed0):
    rng = random.Random(seed0 + ci)
    mode = ci % 6      # 0: 2 pe; 1: pe + mp; 2: 2 pe + 1-2 mp; 3: FASTQ one library; 4: FASTQ pe + mp + se; 5: a library in both pe and mp, per-library parameters
    k = rng.choice([21, 25, 31, 33, 55])
    L = rng.randint(3000, 6000)
    G = pe.gen_genome(rng, L) if rng.random() < .5 else ''.join(rng.choice('ACGT') for _ in range(L))
    rl = rng.randint(max(70, k + 20), 100)
    errs = rng.choice([0, 0, 0.002, 0.004])
    mut = lambda r: ''.join(rng.choice([c for c in 'ACGT' if c != x]) if errs and rng.random() < errs else x for x in r)
    holes = []
    if rng.random() < .7:
        for _ in range(rng.randint(1, 3)):
            a = rng.randrange(500, L - 500); holes.append((a, a + rng.randint(1, 40)))

    def pairs(ins, step, mate_pair, cover_holes):
        r1, r2 = [], []
        for i in range(0, len(G) - ins - 30, step):
            frag = G[i:i + ins + rng.randint(-20, 20)]
            s, e = i, i + len(frag)
            if not cover_holes and any(s < h1 and s + rl > h0 or e - rl < h1 and e > h0 for h0, h1 in holes): continue
            a, b = frag[:rl], rc(frag)[:rl]
            if mate_pair: a, b = rc(a), rc(b)
            a, b = mut(a), mut(b)
            if rng.random() < .5: a, b = b, a
            r1.append(a); r2.append(b)
        return r1, r2

    libs = []
    def add(name, ins, step, in_pe, in_mp, mate_pair=False):
        r1, r2 = pairs(ins, step, mate_pair, mate_pair)
        libs.append({'name': name, 'pe': in_pe, 'mp': in_mp, 'r1': r1, 'r2': r2})

    add('pa', rng.randint(2 * rl + 20, 400), rng.choice([3, 4, 6]), True, False)
    if mode in (0, 2) or mode == 5 and rng.random() < .5:
        add('pb', rng.randint(350, 600), rng.choice([4, 6, 8]), True, False)
    if mode in (1, 2, 4):
        add('ma', rng.randint(500, 900), rng.choice([3, 4, 5]), False, True, mate_pair=rng.random() < .8)
    if mode == 2 and rng.random() < .4:
        add('mb', rng.randint(700, 1200), rng.choice([4, 6]), False, True, mate_pair=True)
    if mode == 5: libs[-1]['mp'] = True
    params = {'k': k, 's': rng.choice([100, 200, 300]), 'n': rng.choice([2, 3, 5])}
    if any(l['mp'] and not l['pe'] for l in libs):
        if rng.random() < .93: params['N'] = rng.choice([2, 3, 5])      # else the default 15-20: the real pipeline stops
        if rng.random() < .6: params['S'] = rng.choice(['100-2000', '200', '500-3000', '100-5000'])
        if rng.random() < .3: params['L'] = rng.choice([30, 50])
    else:
        if rng.random() < .4: params['S'] = rng.choice(['100-2000', '200']); params['N'] = rng.choice(['3-6', '5'])
    if mode == 5:
        l = rng.choice(libs)
        for key, values in (('l', [30, 50]), ('s', [150, 400]), ('n', [2, 4])):
            if rng.random() < .5: params[l['name'] + '_' + key] = rng.choice(values)
    fastq = mode in (3, 4) or rng.random() < .15
    offset = 33
    se = []
    if mode == 4 or rng.random() < .1:
        for _ in range(rng.randint(10, 80)):
            i = rng.randrange(0, L - rl); r = mut(G[i:i + rl])
            se.append(rc(r) if rng.random() < .5 else r)
    if fastq:
        if rng.random() < .5: params['q'] = rng.choice([0, 3, 10, 20])
        if rng.random() < .3: params['Q'] = rng.choice([3, 10])
        for l in libs:
            for side in ('1', '2'):
                l['q' + side] = [quals(rng, r, offset) for r in l['r' + side]]
                # masked (lower-case) ends
                l['r' + side] = [r[:-5] + r[-5:].lower() if rng.random() < .03 else r for r in l['r' + side]]
            l['unchaste'] = sorted(rng.sample(range(2 * len(l['r1'])), rng.randint(0, 20))) if rng.random() < .5 else []
        se_q = [quals(rng, r, offset) for r in se]
    else:
        se_q = None
    if rng.random() < .1: params['G'] = rng.choice([4000, 10000])
    return params, libs, se, se_q


def long_case(ci, seed0):
    """`long=`: a paired-end library over a genome with coverage gaps and repeats, plus one or two files of long sequences (both strands, errors, indels, chimeras)."""
    rng = random.Random(seed0 + ci)
    k = rng.choice([21, 25, 31, 33])
    L = rng.randint(3000, 7000)
    G = pe.gen_genome(rng, L) if rng.random() < .6 else ''.join(rng.choice('ACGT') for _ in range(L))
    holes = []
    for _ in range(rng.randint(1, 4)):
        a = rng.randrange(300, L - 300); holes.append((a, a + rng.randint(1, 120)))
    ins, rl, step = rng.randint(220, 400), rng.randint(70, 100), rng.choice([3, 4, 5])
    r1, r2 = [], []
    for i in range(0, L - ins - 30, step):
        frag = G[i:i + ins + rng.randint(-20, 20)]
        if any(i < h1 and i + rl > h0 or i + len(frag) - rl < h1 and i + len(frag) > h0 for h0, h1 in holes): continue
        a, b = frag[:rl], rc(frag)[:rl]
        if rng.random() < .5: a, b = b, a
        r1.append(a); r2.append(b)
    libs = [{'name': 'pa', 'pe': True, 'mp': False, 'r1': r1, 'r2': r2}]
    longs = []
    for li in range(1 if rng.random() < .7 else 2):
        seqs = []
        for _ in range(rng.randint(1, 40)):
            size = rng.randint(120, 2500)
            i = rng.randrange(0, max(1, L - size))
            q = list(G[i:i + size])
            err = rng.choice([0, 0, 0.005, 0.02])
            for p in range(len(q) - 1, -1, -1):
                t = rng.random()
                if t < err: q[p] = rng.choice('ACGT')
                elif t < err * 1.3: del q[p]
                elif t < err * 1.6: q.insert(p, rng.choice('ACGT'))
            q = ''.join(q)
            if rng.random() < .1:                       # a chimera of two places
                j = rng.randrange(0, L - 400); q = q[:len(q) // 2 + 100] + G[j:j + 400]
            if rng.random() < .5: q = rc(q)
            seqs.append(q)
        longs.append({'name': 'rna%d' % li, 'seqs': seqs})
    params = {'k': k, 's': rng.choice([100, 200, 300]), 'n': rng.choice([2, 3, 5])}
    if rng.random() < .8: params['S'] = rng.choice(['100-2000', '200', '500-3000', '300', '1000-5000']); params['N'] = rng.choice(['3-6', '5', '2'])
    if rng.random() < .3: params['l'] = rng.choice([25, 30, 50])
    return params, libs, [], None, longs


def features(r):
    p = r['params']
    fs = {'mode=%d' % (r['case'] % 6), 'libs=%d' % len(r['libs'])}
    if r.get('long'):
        fs = {'long', 'long-files=%d' % len(r['long'])}
        if r['files'].get('x-10.fa') and r['files'].get('x-10.fa') != r['files'].get('x-8.fa'): fs.add('long joined')
        if any(n.endswith('-8.dist.dot') and '->' in v for n, v in r['files'].items()): fs.add('long edges')
    if any(l['mp'] and not l['pe'] for l in r['libs']): fs.add('mp')
    if 'q1' in r['libs'][0]: fs.add('fastq')
    fs.update(k for k in ('q', 'Q', 'G', 'L', 'S') if k in p)
    if any('_' in k for k in p): fs.add('per-library')
    if r.get('se'): fs.add('se')
    if r['exit']: fs.add('fail')
    for n, v in r['files'].items():
        if n == 'x-8.fa' and 'N' in v: fs.add('scaffold gap')
        if n == 'x-8.fa' and v != r['files'].get('x-6.fa'): fs.add('scaffolded')
    return fs


def select(out, inputs):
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
        if sum(1 for c in chosen.values() if not c[2]['exit']) >= (16 if rows[0][2].get('long') else 36): break
        if not x[2]['exit']: chosen[x[1]] = x
    with open(out, 'w') as f:
        f.write(''.join(chosen[i][3] for i in sorted(chosen)))
    print('selected', len(chosen), 'of', len(rows), file=sys.stderr)


def main():
    if sys.argv[1] == '--select':
        return select(sys.argv[2], sys.argv[3:])
    out = sys.argv[1]; n = int(sys.argv[2]) if len(sys.argv) > 2 else 48
    seed0 = int(sys.argv[3]) if len(sys.argv) > 3 else 2700000
    env = dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT='1', OMPI_ALLOW_RUN_AS_ROOT_CONFIRM='1', LC_ALL='C')
    long_mode = len(sys.argv) > 4 and sys.argv[4] == 'long'
    rows = []; failed = 0
    for ci in range(n):
        longs = []
        if long_mode:
            params, libs, se, se_q, longs = long_case(ci, seed0)
        else:
            params, libs, se, se_q = case(ci, seed0)
        td = tempfile.mkdtemp()
        inputs = set()
        def write(name, reads, qual, ids, unchaste=()):
            inputs.add(name)
            with open(os.path.join(td, name), 'w') as f:
                for i, a in enumerate(reads):
                    if qual is None: f.write('>%s\n%s\n' % (ids(i), a))
                    else: f.write('@%s%s\n%s\n+\n%s\n' % (ids(i), ' 1:Y:0:A' if i in unchaste else '', a, qual[i]))
        try:
            args = []
            for l in libs:
                fq = 'q1' in l
                ext = 'fq' if fq else 'fa'
                for side in (1, 2):
                    u = {j // 2 for j in l.get('unchaste', []) if j % 2 == side - 1}
                    write('%s_%d.%s' % (l['name'], side, ext), l['r%d' % side], l.get('q%d' % side), lambda i: '%sq%d/%d' % (l['name'], i, side), u)
                args.append('%s=%s_1.%s %s_2.%s' % (l['name'], l['name'], ext, l['name'], ext))
            lib = [l['name'] for l in libs if l['pe']]
            args.insert(0, 'lib=' + ' '.join(lib))
            if any(l['mp'] and not l['pe'] for l in libs) or any(l['mp'] for l in libs) and len(lib) > 1:
                args.append('mp=' + ' '.join(l['name'] for l in libs if l['mp']))
            if longs:
                args.append('long=' + ' '.join(l['name'] for l in longs))
                for l in longs:
                    write(l['name'] + '.fa', l['seqs'], None, lambda i: '%s_%d' % (l['name'], i))
                    args.append('%s=%s.fa' % (l['name'], l['name']))
            if se:
                write('se.fq' if se_q else 'se.fa', se, se_q, lambda i: 's%d' % i)
                args.append('se=' + ('se.fq' if se_q else 'se.fa'))
            cmd = ['abyss-pe', '-C', td, 'name=x', 'j=1'] + args + ['%s=%s' % kv for kv in params.items()] + ['scaffolds', 'scaffolds-graph'] + (['long-scaffs', 'long-scaffs-graph'] if longs else []) + ['stats']
            p = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=600)
            row = {'kind': 'pe-libs', 'case': ci, 'seed': seed0 + ci, 'params': params, 'libs': libs, 'se': se, 'se_q': se_q, 'exit': p.returncode}
            if longs: row['long'] = longs
            if p.returncode != 0:
                failed += 1
                row['stderr_tail'] = p.stderr[-1500:]
            files = {}
            for path in sorted(glob.glob(os.path.join(td, '*'))):
                nm = os.path.basename(path)
                if nm in inputs or nm.endswith(('.gz', '.amb', '.ann', '.bwt', '.pac', '.sa')) or os.path.islink(path): continue
                files[nm] = open(path).read()
            row['files'] = files
            rows.append(row)
        finally:
            shutil.rmtree(td, ignore_errors=True)
    with open(out, 'w') as f:
        for r in rows: f.write(json.dumps(r) + '\n')
    stats = {}
    for r in rows:
        for x in features(r): stats[x] = stats.get(x, 0) + 1
    print('rows', len(rows), 'failed', failed, sorted(stats.items()), file=sys.stderr)


if __name__ == '__main__':
    main()
