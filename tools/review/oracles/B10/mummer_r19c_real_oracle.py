#!/usr/bin/env python3
"""R19c (F1670-F1689): real MUMmer 3.23 (apt `mummer`) for the protein-space tools and `show-tiling`.

usage:  python3 mummer_r19c_real_oracle.py <kind> <seed> <n> <out.jsonl>
  kind = promertools  per case one real `promer` delta (6-frame translation, diverged coding-like sequence) and, from it, `show-coords` / `show-snps` /
                      `show-aligns` runs over option matrices (the promer-only `-k` of show-coords included) and the `show-tiling` runs
         tiling       per case one real `nucmer` (default options, the "very similar sequence" case of show-tiling) delta of contigs of a reference and `show-tiling`
                      over its option matrix (-a, -c, -g, -i, -l, -v, -V, -R is excluded: it uses rand(), -x, and the -p / -t / -u output files)
Row fields: refs, qrys ([id, sequence]), options, delta (header lines name `reference.fa query.fa`), coords / snps / aligns / tiling ([{args, out, err, rc, files}]).
All names inside the working directory are the fixed `reference.fa` / `query.fa` / `out.delta`. Run without -I (it imports mummer_suite_real_oracle).
"""
import json, os, random, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mummer_suite_real_oracle as ms

CODONS = ['GCT', 'GAA', 'AAA', 'CTG', 'GGC', 'TTA', 'CGT', 'TGG', 'CAC', 'GAT', 'ACC', 'GTT', 'AAC', 'CCG', 'TCT', 'ATG', 'CAG', 'TAC', 'ATT', 'GAC', 'AGC', 'CCA', 'TTC', 'GTG']


def gene(rng, n):
    return ''.join(rng.choice(CODONS) for _ in range(n))


def diverge(rng, s, p, indel):
    out = []
    for i in range(0, len(s) - 2, 3):
        c = s[i:i + 3]
        x = rng.random()
        if x < p: c = rng.choice(CODONS)                     # amino acid change
        elif x < p + 0.4: c = c[:2] + rng.choice('ACGT')     # synonymous-looking third position
        if rng.random() < indel / 2: continue                 # codon deletion
        out.append(c)
        if rng.random() < indel / 2: out.append(rng.choice(CODONS))
    return ''.join(out)


def promer_case(rng, wd):
    blocks = [gene(rng, rng.randint(40, 160)) for _ in range(rng.randint(2, 5))]
    refs = []
    for ri in range(rng.randint(1, 3)):
        parts = [b + ms.rnd(rng, rng.randint(3, 40)) for b in rng.sample(blocks, rng.randint(1, len(blocks)))]
        refs.append(('r%d' % ri, ''.join(parts)))
    qrys = []
    for qi in range(rng.randint(1, 3)):
        parts = []
        for _ in range(rng.randint(1, 4)):
            b = diverge(rng, rng.choice(blocks), rng.choice([0.02, 0.08, 0.15, 0.3]), rng.choice([0, 0.02, 0.05]))
            parts.append((ms.revcomp(b) if rng.random() < .35 else b) + ms.rnd(rng, rng.randint(0, 30)))
        qrys.append(('q%d' % qi, ''.join(parts)))
    if rng.random() < .15: qrys.append(('qjunk', ms.rnd(rng, rng.randint(30, 100))))
    return refs, qrys


def run_promer(wd, refs, qrys, o):
    ms.write_fa(os.path.join(wd, 'reference.fa'), refs)
    ms.write_fa(os.path.join(wd, 'query.fa'), qrys)
    cmd = ['promer']
    if 'mode' in o: cmd.append('--' + o['mode'])
    if 'minMatch' in o: cmd += ['-l', str(o['minMatch'])]
    if 'minCluster' in o: cmd += ['-c', str(o['minCluster'])]
    if 'maxGap' in o: cmd += ['-g', str(o['maxGap'])]
    ms.run(cmd + ['--prefix=out', 'reference.fa', 'query.fa'], wd)
    return open(os.path.join(wd, 'out.delta')).read().replace(wd + '/', '')


def promer_opts(rng):
    o = {}
    if rng.random() < .3: o['mode'] = rng.choice(['mum', 'maxmatch', 'mumreference'])
    if rng.random() < .4: o['minMatch'] = rng.choice([4, 5, 6, 8])
    if rng.random() < .4: o['minCluster'] = rng.choice([6, 10, 20, 30])
    if rng.random() < .3: o['maxGap'] = rng.choice([30, 60, 120])
    return o


def coords_matrix_promer(rng):
    res = ms.coords_matrix(rng) + [['-k'], ['-kT'], ['-kcl'], ['-k', '-H'], ['-kqd'], ['-kBr'], ['-k', '-I', '60'], ['-k', '-L', '60']]
    return [a for a in res if '-g' not in a and '-G' not in a and 'g' not in ''.join(a).replace('-L', '').replace('-I', '')[1:3] or a == []]


def tiling_matrix(rng, promer):
    base = [[], ['-a'], ['-c'], ['-x'], ['-a', '-c'], ['-l', '100'], ['-l', '0'], ['-l', '-1'], ['-g', '-1'], ['-g', '100'], ['-g', '5000'], ['-i', '80'], ['-i', '95'], ['-i', '0'],
            ['-v', '50'], ['-v', '80'], ['-v', '99'], ['-v', '0'], ['-V', '0'], ['-V', '30'], ['-V', '100'], ['-a', '-v', '60'], ['-a', '-V', '5', '-i', '70']]
    for _ in range(14):
        a = [x for x in ['-a', '-c', '-x'] if rng.random() < .25]
        if rng.random() < .4: a += ['-g', rng.choice(['-1', '10', '200', '1000', '100000'])]
        if rng.random() < .4: a += ['-i', rng.choice(['0', '50', '70', '85', '95', '99'])]
        if rng.random() < .4: a += ['-l', rng.choice(['0', '50', '200', '500'])]
        if rng.random() < .4: a += ['-v', rng.choice(['0', '30', '60', '90', '99'])]
        if rng.random() < .4: a += ['-V', rng.choice(['0', '5', '20', '60', '100'])]
        base.append(a)
    return base


def tiling_runs(rng, wd, promer):
    runs = []
    for a in tiling_matrix(rng, promer):
        extra = []
        for flag, name in (('-p', 'pseudo.fa'), ('-t', 'tigr.txt'), ('-u', 'unusable.txt')):
            if rng.random() < .25: extra += [flag, name]
        for f in ('pseudo.fa', 'tigr.txt', 'unusable.txt'):
            p = os.path.join(wd, f)
            if os.path.exists(p): os.remove(p)
        r = ms.tool(['show-tiling'] + a + extra + ['out.delta'], wd)
        files = {}
        for f in ('pseudo.fa', 'tigr.txt', 'unusable.txt'):
            p = os.path.join(wd, f)
            files[f] = open(p).read().replace(wd + '/', '') if os.path.exists(p) else None
        runs.append(dict(args=a + extra, files=files, **r))
    return runs


def tiling_case(rng, wd):
    """A reference of a few kb and query contigs cut from it (some reversed, one repeated, some diverged, one unrelated): the show-tiling input of an assembly."""
    g = ms.rnd(rng, rng.randint(1500, 4000))
    rep = ms.rnd(rng, rng.randint(80, 200))
    pos = sorted(rng.sample(range(100, len(g) - 300), 2))
    g = g[:pos[0]] + rep + g[pos[0]:pos[1]] + rep + g[pos[1]:]
    refs = [('r0', g)]
    if rng.random() < .3: refs.append(('r1', ms.rnd(rng, rng.randint(500, 1500))))
    qrys, i = [], 0
    cut = 0
    while cut < len(g) - 200 and i < 9:
        ln = rng.randint(150, 900)
        s = g[cut:cut + ln]
        cut += ln - rng.randint(0, 120)
        s = ms.mutate(rng, s, rng.choice([0, .005, .02, .06]), rng.choice([0, 0, .005]))
        qrys.append(('q%d' % i, ms.revcomp(s) if rng.random() < .3 else s)); i += 1
    if rng.random() < .5: qrys.append(('qrep', ms.revcomp(rep) if rng.random() < .5 else rep))
    if rng.random() < .5:   # a contig with an inserted stretch: two alignments of one contig on one reference
        a = rng.randrange(0, len(g) - 700)
        qrys.append(('qins', g[a:a + 250] + ms.rnd(rng, rng.randint(150, 400)) + g[a + 250:a + 600]))
    if rng.random() < .4:   # a chimeric contig: two far apart stretches of the reference (alignments with a large gap)
        a = rng.randrange(0, len(g) // 3 - 100); b = rng.randrange(2 * len(g) // 3, len(g) - 300)
        qrys.append(('qchim', g[a:a + 250] + g[b:b + 250]))
    if rng.random() < .3:   # a contig spanning the origin of a circular reference
        qrys.append(('qcirc', g[-180:] + g[:150]))
    if len(refs) > 1 and rng.random() < .5:   # a contig that matches both references
        qrys.append(('qboth', g[200:400] + refs[1][1][100:300]))
    if rng.random() < .4: qrys.append(('qjunk', ms.rnd(rng, rng.randint(100, 400))))
    rng.shuffle(qrys)
    return refs, qrys


def main():
    kind, seed, n, outp = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    rng = random.Random(seed)
    with open(outp, 'w') as out, tempfile.TemporaryDirectory() as wd:
        for _ in range(n):
            if kind == 'promertools':
                refs, qrys = promer_case(rng, wd)
                o = promer_opts(rng)
                delta = run_promer(wd, refs, qrys, o)
                row = dict(refs=refs, qrys=qrys, options=o, delta=delta, coords=[], snps=[], aligns=[], tiling=[])
                for a in coords_matrix_promer(rng):
                    row['coords'].append(dict(args=a, **ms.tool(['show-coords'] + a + ['out.delta'], wd)))
                for a in ms.snps_matrix(rng)[:12]:
                    row['snps'].append(dict(args=a, **ms.tool(['show-snps'] + a + ['out.delta'], wd)))
                for (rr, qq) in ms.delta_pairs(delta)[:4]:
                    for a in rng.sample([[], ['-r'], ['-q'], ['-w', '40'], ['-w', '100', '-r'], ['-x', '1'], ['-w', '75', '-q'], ['-w', '3']], 4):
                        row['aligns'].append(dict(args=a, ref=rr, qry=qq, **ms.tool(['show-aligns'] + a + ['out.delta', rr, qq], wd)))
                row['tiling'] = tiling_runs(rng, wd, True)
            else:
                refs, qrys = tiling_case(rng, wd)
                o = {}
                delta = ms.real_nucmer(wd, refs, qrys, o)
                row = dict(refs=refs, qrys=qrys, options=o, delta=delta, tiling=tiling_runs(rng, wd, False))
            out.write(json.dumps(row) + '\n')
    print('wrote', n, kind)


if __name__ == '__main__':
    main()
