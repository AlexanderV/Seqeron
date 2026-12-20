#!/usr/bin/env python3
"""R16-WP3 (A23-3): real MUMmer 3.23 (apt `mummer`) parity beyond the nucmer defaults: option matrices of `nucmer`, `show-coords`, `show-snps`,
`show-aligns`, `delta-filter`, the `dnadiff` file set and the `mummer` + `mgaps` stage pair. Everything below is produced by the real binaries; the C#
tests replay the same inputs and compare byte for byte (tests/.../GenomeAssemblyAnalyzer_MummerSuiteReal_R16WP3_Tests.cs).

usage:  python3 mummer_suite_real_oracle.py <kind> <seed> <n> <out.jsonl>
  kind = nucopts   nucmer option matrix (-d -D -f -r --nosimplify --banded -l -c -g -b --mum/--maxmatch ...): refs, qrys, options, delta
         tools     per case one nucmer delta and, from it, show-coords / show-snps / show-aligns / delta-filter runs over option matrices
         dnadiff   per case `dnadiff -d <delta>`: .report .1delta .mdelta .1coords .mcoords .snps .qdiff .rdiff .unref .unqry
         mgaps     real `mummer -mum|-mumreference|-maxmatch -b -l L` and `mgaps -l -s -d -f` on random sequences (200 rows is the corpus)
All file names inside the working directory are the fixed `reference.fa` / `query.fa`, so delta headers and show-snps headers are reproducible.
Run without -I.
"""
import json, os, random, re, subprocess, sys, tempfile


def rnd(rng, n, alpha='ACGT'):
    return ''.join(rng.choice(alpha) for _ in range(n))


COMP = str.maketrans('ACGTacgt', 'TGCAtgca')


def revcomp(s):
    return s[::-1].translate(COMP)


def mutate(rng, s, snp, indel):
    out = []
    for c in s:
        x = rng.random()
        if x < snp:
            out.append(rng.choice('ACGT'))
        elif x < snp + indel / 2:
            pass
        elif x < snp + indel:
            out.append(c + rng.choice('ACGT'))
        else:
            out.append(c)
    return ''.join(out)


def gen_seqs(rng, ambiguous=True):
    """Reference records made of blocks; query records re-use blocks mutated, reverse-complemented, duplicated, plus fresh sequence."""
    nb = rng.randint(3, 6)
    blocks = [rnd(rng, rng.randint(60, 220)) for _ in range(nb)]
    nref = rng.randint(1, 3)
    refs = []
    for ri in range(nref):
        parts = []
        for b in rng.sample(blocks, rng.randint(2, nb)):
            parts.append(b + rnd(rng, rng.randint(5, 60)))
        s = ''.join(parts)
        if rng.random() < .15:
            s = s.lower() if rng.random() < .5 else s[:40] + s[40:80].lower() + s[80:]
        refs.append(('r%d' % ri, s))
    qrys = []
    for qi in range(rng.randint(1, 3)):
        parts = []
        for _ in range(rng.randint(2, 6)):
            b = rng.choice(blocks)
            if rng.random() < .25:
                b = b[rng.randint(0, 20):len(b) - rng.randint(0, 20)]
            b = mutate(rng, b, rng.choice([0, .01, .03, .06]), rng.choice([0, 0, .01, .02]))
            parts.append((revcomp(b) if rng.random() < .35 else b) + rnd(rng, rng.randint(0, 40)))
        s = ''.join(parts)
        if ambiguous and rng.random() < .35:
            s = list(s)
            for _ in range(rng.randint(1, 4)):
                s[rng.randrange(len(s))] = rng.choice('NRYKMSWnrykmsw')
            s = ''.join(s)
        qrys.append(('q%d' % qi, s))
    if rng.random() < .15:
        qrys.append(('qjunk', rnd(rng, rng.randint(30, 120))))
    return refs, qrys


def write_fa(path, recs):
    with open(path, 'w') as f:
        for rid, s in recs:
            f.write('>%s description of %s\n' % (rid, rid))
            for i in range(0, len(s), 60):
                f.write(s[i:i + 60] + '\n')


def run(cmd, wd, check=True, stdin=None):
    r = subprocess.run(cmd, cwd=wd, capture_output=True, input=stdin)
    if check and r.returncode != 0:
        raise RuntimeError('%s failed: %s' % (cmd, r.stderr.decode()))
    return r.stdout.decode().replace(wd + '/', '')


def nucmer_opts(rng):
    o = {}
    if rng.random() < .3: o['mode'] = rng.choice(['mum', 'maxmatch', 'mumreference'])
    if rng.random() < .5: o['minMatch'] = rng.choice([10, 12, 15, 20, 25])
    if rng.random() < .5: o['minCluster'] = rng.choice([20, 30, 45, 65, 100])
    if rng.random() < .4: o['maxGap'] = rng.choice([30, 60, 90, 150])
    if rng.random() < .35: o['diagFactor'] = rng.choice([0.0, 0.05, 0.12, 0.3])
    if rng.random() < .35: o['diagDiff'] = rng.choice([0, 2, 5, 12])
    if rng.random() < .4: o['breakLen'] = rng.choice([30, 100, 200, 400])
    if rng.random() < .2: o['strand'] = rng.choice(['f', 'r'])
    if rng.random() < .15: o['extend'] = False
    if rng.random() < .2: o['optimize'] = False
    if rng.random() < .2: o['simplify'] = False
    if rng.random() < .1: o['banded'] = True
    return o


def nucmer_cmd(o):
    c = ['nucmer']
    if 'mode' in o: c.append('--' + o['mode'])
    if 'minMatch' in o: c += ['-l', str(o['minMatch'])]
    if 'minCluster' in o: c += ['-c', str(o['minCluster'])]
    if 'maxGap' in o: c += ['-g', str(o['maxGap'])]
    if 'diagFactor' in o: c += ['-d', repr(o['diagFactor'])]
    if 'diagDiff' in o: c += ['-D', str(o['diagDiff'])]
    if 'breakLen' in o: c += ['-b', str(o['breakLen'])]
    if o.get('strand') == 'f': c.append('--forward')
    if o.get('strand') == 'r': c.append('--reverse')
    if o.get('extend') is False: c.append('--noextend')
    if o.get('optimize') is False: c.append('--nooptimize')
    if o.get('simplify') is False: c.append('--nosimplify')
    if o.get('banded'): c.append('--banded')
    return c + ['--prefix=out', 'reference.fa', 'query.fa']


def real_nucmer(wd, refs, qrys, o):
    write_fa(os.path.join(wd, 'reference.fa'), refs)
    write_fa(os.path.join(wd, 'query.fa'), qrys)
    run(nucmer_cmd(o), wd)
    return open(os.path.join(wd, 'out.delta')).read().replace(wd + '/', '')


def delta_pairs(delta):
    seen = []
    for l in delta.split('\n'):
        if l.startswith('>'):
            p = l[1:].split()
            if (p[0], p[1]) not in seen:
                seen.append((p[0], p[1]))
    return seen


def coords_matrix(rng):
    """show-coords switch sets (getopt "bkBdhTHqrgGclowI:L:"); -k needs promer, -w only warns."""
    res = [[], ['-r'], ['-q'], ['-c'], ['-l'], ['-T'], ['-H'], ['-B'], ['-d'], ['-b'], ['-o'], ['-rcl'], ['-rclTH'], ['-THrcl'], ['-qd'], ['-bT'],
           ['-oqT'], ['-I', '95'], ['-L', '150'], ['-r', '-I', '90', '-L', '100'], ['-w', '-o']]
    for _ in range(16):
        a = [x for x in ['-r', '-q', '-c', '-l', '-T', '-H', '-d', '-o', '-b', '-B', '-g'] if rng.random() < .3]
        if rng.random() < .3: a += ['-I', rng.choice(['0', '50', '90', '97', '99.5'])]
        if rng.random() < .3: a += ['-L', rng.choice(['0', '30', '100', '250'])]
        if a: res.append(a)
    return res


def snps_matrix(rng):
    res = [[], ['-r'], ['-q'], ['-C'], ['-T'], ['-I'], ['-H'], ['-l'], ['-x', '3'], ['-x', '10', '-l'], ['-qTl'], ['-rClTH'], ['-CIq'], ['-x', '1', '-T', '-q']]
    for _ in range(8):
        a = [x for x in ['-r', '-q', '-C', '-I', '-H', '-T', '-l'] if rng.random() < .35 and not (x == '-r' and False)]
        if '-r' in a and '-q' in a: a.remove('-q')
        if rng.random() < .4: a += ['-x', str(rng.randint(0, 12))]
        res.append(a)
    return res


def filter_matrix(rng):
    res = [[], ['-1'], ['-m'], ['-q'], ['-r'], ['-g'], ['-i', '95'], ['-l', '100'], ['-u', '90'], ['-o', '20', '-q'], ['-o', '0', '-r'], ['-i', '90', '-l', '50', '-1'],
           ['-u', '50', '-m'], ['-q', '-r'], ['-g', '-1'], ['-o', '50', '-1']]
    for _ in range(10):
        a = []
        if rng.random() < .4: a += ['-i', rng.choice(['0', '80', '92', '97'])]
        if rng.random() < .4: a += ['-l', rng.choice(['0', '40', '120'])]
        if rng.random() < .3: a += ['-u', rng.choice(['0', '60', '100'])]
        if rng.random() < .3: a += ['-o', rng.choice(['0', '10', '35', '100'])]
        a += rng.choice([[], ['-q'], ['-r'], ['-g'], ['-m'], ['-1'], ['-q', '-r'], ['-q', '-g']])
        res.append(a)
    return res


BTAB_DATE = re.compile(r'(\t)[A-Z][a-z]{2} \d\d \d{4}(\t)')


def tool(cmd, wd, check=False):
    r = subprocess.run(cmd, cwd=wd, capture_output=True)
    return dict(out=r.stdout.decode().replace(wd + '/', ''), err=r.stderr.decode().replace(wd + '/', ''), rc=r.returncode)


def case_nucopts(rng, wd):
    refs, qrys = gen_seqs(rng)
    o = nucmer_opts(rng)
    return dict(refs=refs, qrys=qrys, options=o, delta=real_nucmer(wd, refs, qrys, o))


def case_tools(rng, wd):
    refs, qrys = gen_seqs(rng)
    o = nucmer_opts(rng)
    o.pop('banded', None)
    delta = real_nucmer(wd, refs, qrys, o)
    row = dict(refs=refs, qrys=qrys, options=o, delta=delta, coords=[], snps=[], aligns=[], filters=[])
    for a in coords_matrix(rng):
        r = tool(['show-coords'] + a + ['out.delta'], wd)
        row['coords'].append(dict(args=a, **r))
    for a in snps_matrix(rng):
        r = tool(['show-snps'] + a + ['out.delta'], wd)
        row['snps'].append(dict(args=a, **r))
    for a in filter_matrix(rng):
        r = tool(['delta-filter'] + a + ['out.delta'], wd)
        row['filters'].append(dict(args=a, **r))
    pairs = delta_pairs(delta)
    for (rr, qq) in pairs[:4]:
        for a in rng.sample([[], ['-r'], ['-q'], ['-w', '40'], ['-w', '100', '-r'], ['-x', '1'], ['-w', '75', '-q'], ['-w', '3']], 4):
            r = tool(['show-aligns'] + a + ['out.delta', rr, qq], wd)
            row['aligns'].append(dict(args=a, ref=rr, qry=qq, **r))
    r = tool(['show-aligns', 'out.delta', 'nosuch', 'q0'], wd)
    row['aligns'].append(dict(args=[], ref='nosuch', qry='q0', **r))
    return row


def case_dnadiff(rng, wd):
    refs, qrys = gen_seqs(rng)
    o = nucmer_opts(rng)
    o.pop('banded', None)
    delta = real_nucmer(wd, refs, qrys, o)
    for f in os.listdir(wd):
        if f.startswith('dd.'): os.remove(os.path.join(wd, f))
    r = tool(['dnadiff', '-p', 'dd', '-d', 'out.delta'], wd)
    files = {}
    for ext in ['report', '1delta', 'mdelta', '1coords', 'mcoords', 'snps', 'qdiff', 'rdiff', 'unref', 'unqry']:
        p = os.path.join(wd, 'dd.' + ext)
        files[ext] = open(p).read().replace(wd + '/', '') if os.path.exists(p) else None
    return dict(refs=refs, qrys=qrys, options=o, delta=delta, files=files, rc=r['rc'], err=r['err'])


def mgaps_rows(rng, n):
    rows = []
    with tempfile.TemporaryDirectory() as wd:
        while len(rows) < n:
            base = rnd(rng, rng.randint(200, 1200))
            parts = []
            for _ in range(rng.randint(1, 4)):
                a = rng.randint(0, len(base) // 2)
                b = mutate(rng, base[a:a + rng.randint(80, len(base) - a)], rng.choice([0, .02, .08]), rng.choice([0, .01]))
                parts.append(revcomp(b) if rng.random() < .3 else b)
                parts.append(rnd(rng, rng.randint(0, 80)))
            q = ''.join(parts)
            refs, qrys = [('r', base)], [('q', q)]
            write_fa(os.path.join(wd, 'reference.fa'), refs)
            write_fa(os.path.join(wd, 'query.fa'), qrys)
            mode = rng.choice(['-mum', '-mumreference', '-maxmatch'])
            l = rng.choice([8, 10, 12, 15, 20])
            args = dict(l=l, c=rng.choice([20, 40, 65, 100]), s=rng.choice([30, 90, 150]), d=rng.choice([2, 5, 10]), f=rng.choice([0.05, 0.12, 0.3]))
            mm = run(['mummer', mode, '-b', '-l', str(l), 'reference.fa', 'query.fa'], wd)
            gm = run(['mgaps', '-l', str(args['c']), '-s', str(args['s']), '-d', str(args['d']), '-f', repr(args['f'])], wd, stdin=mm.encode())
            rows.append(dict(refs=refs, qrys=qrys, mode=mode, args=args, mummer=mm, mgaps=gm))
    return rows


KINDS = dict(nucopts=case_nucopts, tools=case_tools, dnadiff=case_dnadiff)


def main():
    kind, seed, n, outp = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    rng = random.Random(seed)
    with open(outp, 'w') as out:
        if kind == 'mgaps':
            for r in mgaps_rows(rng, n):
                out.write(json.dumps(r) + '\n')
        else:
            with tempfile.TemporaryDirectory() as wd:
                for _ in range(n):
                    out.write(json.dumps(KINDS[kind](rng, wd)) + '\n')
    print('wrote', n, kind)


if __name__ == '__main__':
    main()
