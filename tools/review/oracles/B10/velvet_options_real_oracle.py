#!/usr/bin/env python3
"""Real velveth / velvetg 1.2.10 (distro package) rows for F5700 (two paired libraries) and F5701 (-max_branch_length / -max_divergence / -max_gap_count).

F5700: scaffold.c testConnection calls expectedNumberOfConnections(..., cat = LIBRARY index), whose getInsertLength(graph, cat) returns
insertLengths[cat / 2] (graph.c): library 2 is judged with library 1's insert length and variance. Rows: two -shortPaired libraries, inputs on which
the binary's contigs differ from a port that uses library 2's own values (found by a 6000-case differential; seeds fixed here).
F5701: run2.c passes the three options to setMaxReadLength / setMaxDivergence / setMaxGaps and the setLocal* twins. Rows: diploid genomes with SNPs
and short indels (unpaired, paired, paired + -long); `default` = the contigs without the options.

Usage: velvet_options_real_oracle.py two|bubble > rows.jsonl   (gzip into tests/Seqeron/Seqeron.Genomics.Tests/TestData/Assembly/velvet_{two_lib_f5700,bubble_options_f5701}_real.jsonl.gz)
"""
import json, random, subprocess, sys, tempfile

RC = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


def rc(s):
    return s[::-1].translate(RC)


def canon(c):
    r = rc(c)
    return c if c.upper() <= r.upper() else r


def contigs_key(cs):
    return sorted((canon(c) for c in cs), key=lambda x: (x.upper(), x))


def sq(R, n):
    return ''.join(R.choice('ACGT') for _ in range(n))


def mut(R, s, p):
    return ''.join(R.choice([c for c in 'ACGT' if c != b]) if R.random() < p else b for b in s)


def velvet(k, files, opts):
    with tempfile.TemporaryDirectory() as d:
        a = ['velveth', d + '/a', str(k)]
        for i, (kind, reads) in enumerate(files):
            p = f'{d}/r{i}.fa'
            with open(p, 'w') as f:
                f.write(''.join(f'>r{j}\n{r}\n' for j, r in enumerate(reads)))
            a += ['-fasta', kind, p]
        subprocess.run(a, check=True, capture_output=True)
        subprocess.run(['velvetg', d + '/a'] + opts, check=True, capture_output=True)
        out, cur = [], None
        for line in open(d + '/a/contigs.fa'):
            if line[0] == '>':
                if cur is not None:
                    out.append(cur)
                cur = ''
            else:
                cur += line.strip()
        if cur is not None:
            out.append(cur)
        return contigs_key(out)


# ------------------------------------------------------------------ two libraries

def genome(R):
    kind = R.choice(['tandem', 'inverted', 'circular', 'dinuc', 'homopoly', 'multi', 'nested'])
    a = lambda: sq(R, R.randint(120, 450))
    if kind == 'tandem':
        u = sq(R, R.randint(5, 70)); g = a() + u * R.randint(2, 8) + a()
    elif kind == 'inverted':
        u = sq(R, R.randint(30, 200)); g = a() + u + a() + rc(u) + a()
    elif kind == 'circular':
        c = a() + a(); g = c + c[:200]
    elif kind == 'dinuc':
        g = a() + ''.join(R.choice(['AT', 'CG', 'AC'])) * R.randint(15, 80) + a()
    elif kind == 'homopoly':
        g = a() + R.choice('ACGT') * R.randint(20, 90) + a() + R.choice('AT') * R.randint(20, 60) + a()
    elif kind == 'multi':
        u = sq(R, R.randint(50, 160)); g = a() + u + a() + u + a() + u + a() + u + a()
    else:
        u = sq(R, 60); v = u + sq(R, 40) + u; g = a() + v + a() + v + a()
    return g


def sample(R, g, mean, cov, ins, err):
    out = []
    rd = lambda: max(10, int(R.gauss(mean, mean * .12)))

    def dirty(s):
        s = mut(R, s, err)
        if R.random() < .04:
            for _ in range(2):
                i = R.randrange(len(s)); s = s[:i] + 'N' + s[i + 1:]
        return s.lower() if R.random() < .1 else s

    for _ in range(int(len(g) * cov / mean / 2)):
        fl = min(len(g), max(mean + 15, int(R.gauss(ins, ins * .08))))
        p = R.randrange(len(g) - fl + 1); f = g[p:p + fl]
        if R.random() < .5:
            f = rc(f)
        a, b = f[:rd()], rc(f)[:rd()]
        out += [dirty(a), dirty(b)]
    return out


def two_case(seed, frac):
    R = random.Random(seed)
    g = genome(R)
    k = R.choice([15, 17, 21, 25, 31]); mean = R.choice([40, 60, 80]); cov = R.choice([15, 30, 60])
    exp = round(cov * (mean - k + 1) / mean, 1)
    ins = R.randint(max(180, 2 * mean + 30), 300); ins2 = R.randint(500, 900)
    r1 = sample(R, g, mean, cov, ins, 0.002); r2 = sample(R, g, mean, cov, min(ins2, len(g) - 1), 0.002)
    opts = ['-exp_cov', str(exp), '-ins_length', str(ins), '-ins_length2', str(ins2), '-cov_cutoff', '3', '-paired_exp_fraction', str(frac)]
    return dict(name=f's{seed}f{frac}', k=k, reads1=r1, reads2=r2, ins=ins, ins2=ins2, exp=exp, cov=3, frac=frac,
                velvet=velvet(k, [('-shortPaired', r1), ('-shortPaired2', r2)], opts))


# ------------------------------------------------------------------ bubble options

def dataset(seed, paired, het, err):
    R = random.Random(seed)
    rep = sq(R, R.randint(40, 150))
    g = sq(R, R.randint(200, 700)) + rep + sq(R, R.randint(150, 500)) + rep + sq(R, R.randint(150, 500))
    h = list(mut(R, g, het))
    for _ in range(R.randint(1, 4)):
        i = R.randrange(50, len(h) - 50)
        if R.random() < .5:
            del h[i:i + R.randint(1, 6)]
        else:
            h[i:i] = sq(R, R.randint(1, 6))
    h = ''.join(h)
    rl = R.choice([50, 75, 90]); cov = R.choice([20, 35, 60]); ins = R.randint(220, 320)
    reads = []
    if paired:
        for _ in range(int(len(g) * cov / (2 * rl))):
            src = g if R.random() < .65 else h
            fl = min(len(src), max(rl + 5, int(R.gauss(ins, ins * .05))))
            p = R.randrange(len(src) - fl + 1); f = src[p:p + fl]
            if R.random() < .5:
                f = rc(f)
            reads += [mut(R, f[:rl], err), mut(R, rc(f)[:rl], err)]
    else:
        for _ in range(int(len(g) * cov / rl)):
            src = g if R.random() < .65 else h
            p = R.randrange(len(src) - rl + 1); r = mut(R, src[p:p + rl], err)
            reads.append(rc(r) if R.random() < .5 else r)
    return g, h, rl, cov, ins, reads


def bubble_case(s):
    g, h, rl, cov, ins, reads = dataset(s, s % 4 != 1, random.Random(s).choice([0.005, 0.01, 0.03]), random.Random(s + 1).choice([0.002, 0.008]))
    X = random.Random(s + 77)
    k = X.choice([15, 21, 25, 31]); exp = round(cov * (rl - k + 1) / rl, 1)
    base = ['-exp_cov', str(exp), '-cov_cutoff', '3']
    j = dict(name=f'b{s}', k=k, exp=exp, cov=3)
    mode = s % 4   # 0/2 paired, 1 unpaired, 3 paired + long
    if mode == 1:
        files = [('-short', reads)]; j['reads'] = reads
    else:
        files = [('-shortPaired', reads)]; j['reads1'] = reads; j['ins'] = ins; base += ['-ins_length', str(ins)]
    if mode == 3:
        longs = []
        for _ in range(X.randint(5, 25)):
            src = X.choice([g, h]); n = X.randint(150, min(400, len(src) - 1)); p = X.randrange(len(src) - n); longs.append(src[p:p + n])
        files.append(('-long', longs)); j['longs'] = longs
    opts = {}
    for key, flag, vals in (('mbl', '-max_branch_length', [0, 20, 50, 200, 400, 1000]), ('mdiv', '-max_divergence', [0, 0.01, 0.05, 0.5, 1]),
                            ('mgc', '-max_gap_count', [0, 1, 6, 30])):
        if X.random() < .45:
            opts[key] = (flag, X.choice(vals))
    if not opts:
        opts['mbl'] = ('-max_branch_length', 400)
    full = list(base)
    for key, (flag, val) in opts.items():
        full += [flag, str(val)]; j[key] = val
    j['default'] = velvet(k, files, base)
    j['velvet'] = velvet(k, files, full)
    return j


def long_case(s):
    """-short + -long (no pairs): the ResolveRepeatsWithLongReads / resolve_repeats_with_long_reads route."""
    g, h, rl, cov, _, reads = dataset(s, False, 0.01, 0.008)
    X = random.Random(s + 5)
    k = X.choice([15, 21, 25, 31]); exp = round(cov * (rl - k + 1) / rl, 1)
    longs = []
    for _ in range(X.randint(5, 25)):
        src = X.choice([g, h]); n = X.randint(150, min(400, len(src) - 1)); p = X.randrange(len(src) - n); longs.append(src[p:p + n])
    base = ['-exp_cov', str(exp), '-cov_cutoff', '3']
    j = dict(name=f'l{s}', k=k, exp=exp, cov=3, reads=reads, longs=longs,
             mbl=X.choice([0, 20, 400]), mdiv=X.choice([0, 0.05, 0.5]), mgc=X.choice([0, 1, 30]))
    files = [('-short', reads), ('-long', longs)]
    j['default'] = velvet(k, files, base)
    j['velvet'] = velvet(k, files, base + ['-max_branch_length', str(j['mbl']), '-max_divergence', str(j['mdiv']), '-max_gap_count', str(j['mgc'])])
    return j


TWO = [(5478, 0.8), (5951, 0.8), (6568, 0.8), (5478, 0.5), (5000, 0.3), (5001, 0.8), (5002, 1.5), (5003, 0.8)]
BUBBLE = [401, 962, 316, 3220, 1586, 597, 512, 2753, 3570, 1652, 1210, 1554, 422, 2867, 164, 601, 726, 920, 813, 1503, 2582, 3563, 2277, 2823, 998]

LONG = [0, 1, 2, 3, 4, 5]

if __name__ == '__main__':
    if sys.argv[1] == 'two':
        rows = (two_case(s, f) for s, f in TWO)
    else:
        rows = [bubble_case(s) for s in BUBBLE] + [long_case(s) for s in LONG]
    for row in rows:
        print(json.dumps(row, separators=(',', ':')))
