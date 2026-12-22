#!/usr/bin/env python3
"""Paired-end data generator + real-binary runner for the SPAdes paired stages (R10-WP13..15, F920-F949; A22-4).

Generates small genomes with coverage holes (gap closer), repeats (repeat resolution) and one or several paired-end libraries, runs the apt `spades.py --only-assembler`
(spades 3.15.5+dfsg-7) with `-k` and the library files and records, per case: the reads (+ library layout), `before_rr.fasta` (contigs of the graph before repeat resolution),
the final `contigs.fasta`, the `final.lib_data` insert size block of every library (mean, deviation, quantiles, median, MAD, distribution) and the spades.log counters
(min edge length for estimation, paired reads aligned to long edges, edge pairs, library index sizes before/after the clustered index filtering).

Usage:  python3 -I spades_paired_real.py SEED N OUT.jsonl [mode]      mode = gap | ins | rr | hammer   (default ins)
Reads are written as FASTA (hammer mode: FASTQ with constant quality 'I', the hammer stage runs, `-k` as given).  Nothing here is built or run from downloaded code."""
import json, os, random, re, subprocess, sys, tempfile


def rc(s):
    return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))


def rs(rng, n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


def fasta(p):
    out, cur = [], []
    for line in open(p):
        if line.startswith('>'):
            if cur:
                out.append(''.join(cur)); cur = []
        else:
            cur.append(line.strip())
    if cur:
        out.append(''.join(cur))
    return out


def noisy(rng, r, err):
    if not err:
        return r
    return ''.join(rng.choice('ACGT'.replace(c, '')) if rng.random() < err else c for c in r)


def materialize(genome, rl, spec):
    """spec = [start, strand, edits]: the read is genome[start:start+rl] with the substitutions edits = [[offset, base], ...] applied (offsets on the forward interval), reverse-complemented when strand is 1."""
    start, strand, edits = spec
    seg = list(genome[start:start + rl])
    for off, base in edits:
        seg[off] = base
    seg = ''.join(seg)
    return rc(seg) if strand else seg


def make_genome(rng, mode, k):
    """Returns (genome, segments) where segments are the covered intervals (holes between them: a gap of overlap < k)."""
    if mode == 'gap':
        ng = rng.choice([1, 2, 3])
        segs, g, ovs = [], '', []
        for i in range(ng + 1):
            ln = rng.randint(600, 1200)
            if i == 0:
                g = rs(rng, ln); segs.append([0, ln])
            else:
                ov = rng.randint(max(1, 8), k - 1)
                start = segs[-1][1] - ov
                g = g + rs(rng, ln)
                segs.append([start, len(g)]); ovs.append(ov)
        return g, segs
    if mode == 'rr':
        a, rep, b, c = rs(rng, rng.randint(700, 1200)), rs(rng, rng.choice([60, 120, 200])), rs(rng, rng.randint(700, 1200)), rs(rng, rng.randint(700, 1200))
        g = a + rep + b + rep + c
        if rng.random() < 0.4:
            g += rc(rep) + rs(rng, 600)
        return g, [[0, len(g)]]
    g = rs(rng, rng.choice([2500, 3500, 5000]))
    if rng.random() < 0.4:
        g = g[:1500] + g[300:420] + g[1500:]
    return g, [[0, len(g)]]


def sim_pairs(rng, genome, segs, rl, mean_ins, sd_ins, cov, err, orient, spanning):
    pairs = []
    for st, en in segs:
        ln = en - st
        npairs = max(2, int(cov * ln / (2 * rl)))
        for _ in range(npairs):
            ins = max(rl + 2, int(rng.gauss(mean_ins, sd_ins)))
            if ins > ln:
                continue
            f0 = rng.randint(st, en - ins)
            pairs.append((f0, f0 + ins))
    for gi in range(len(segs) - 1):
        (s0, e0), (s1, e1) = segs[gi], segs[gi + 1]
        for _ in range(spanning):
            f0 = rng.randint(max(s0, e0 - rl - 60), e0 - rl)
            f1 = rng.randint(s1 + rl, min(e1, s1 + rl + 60))
            if f1 - f0 >= rl + 2:
                pairs.append((f0, f1))
    out = []
    flags = {'fr': (False, True), 'rf': (True, False), 'ff': (False, False), 'rr': (True, True)}[orient]

    def spec(start, strand):
        edits = []
        if err:
            seg = genome[start:start + rl]
            for off, c in enumerate(seg):
                if rng.random() < err:
                    edits.append([off, rng.choice('ACGT'.replace(c, ''))])
        return [start, strand, edits]
    for f0, f1 in pairs:
        if rng.random() < 0.5:                        # fragment on the reverse strand: first mate = rc of the fragment end
            a, b = spec(f1 - rl, 1), spec(f0, 1)
        else:
            a, b = spec(f0, 0), spec(f1 - rl, 0)
        # same-strand mates (a, b); the library orientation flips the strand of the declared-reversed mate
        a = [a[0], a[1] ^ int(flags[0]), a[2]]
        b = [b[0], b[1] ^ int(flags[1]), b[2]]
        out.append((a, b))
    rng.shuffle(out)
    return out


LIBDATA = re.compile(r'insert size (mean|deviation|left quantile|right quantile|median|mad): ([\d.]+)')


def parse_lib_data(path):
    txt = open(path, 'rb').read().decode('latin-1')
    libs = []
    for block in re.split(r'\n  - type:', txt)[1:]:
        d = {}
        for m in LIBDATA.finditer(block):
            d[m.group(1).replace(' ', '_')] = float(m.group(2))
        m = re.search(r'insert size distribution: \{(.*?)\}', block, re.S)
        d['distribution'] = {int(a): int(b) for a, b in re.findall(r'(\d+): (\d+)', m.group(1))} if m else {}
        m = re.search(r'unmerged read length:\s+(\d+)', block)
        d['read_length'] = int(m.group(1)) if m else 0
        libs.append(d)
    return libs


def parse_log(path):
    txt = open(path, errors='replace').read()
    info = {}
    m = re.search(r'Min edge length for estimation: (\d+)', txt)
    info['min_edge_length'] = int(m.group(1)) if m else None
    info['aligned'] = [(int(a), float(b)) for a, b in re.findall(r'(\d+) paired reads \(([\d.e+-]+)% of all\) aligned to long edges', txt)]
    info['edge_pairs'] = [int(x) for x in re.findall(r'Edge pairs: (\d+)', txt)]
    info['index_sizes'] = [(int(a), int(b)) for a, b in re.findall(r'Start filtering; library index size: (\d+)\n.*?Done filtering; library index size: (\d+)', txt, re.S)]
    info['improver'] = [[int(a), int(b)] for a, b in re.findall(r'Paired info stats: missing = (\d+); contradictional = (\d+)', txt)]
    info['extender_index'] = [int(x) for x in re.findall(r'Creating extender; library index size: (\d+)', txt)]
    info['filled'] = [int(x) for x in re.findall(r'filled (\d+) gaps', txt)]
    info['unable'] = txt.count('Unable to estimate insert size')
    return info


def run_real(w, ks, libs, reads, hammer=False):
    args = ['spades.py', '-o', 'out', '-k', ','.join(map(str, ks)), '-t', '1', '--disable-gzip-output']
    if not hammer:
        args.insert(1, '--only-assembler')
    else:
        args += ['--phred-offset', '33']        # constant 'I' qualities: hammer cannot determine the offset itself
    ext = 'fq' if hammer else 'fa'
    for li, lib in enumerate(libs):
        idx = lib['idx']
        f1, f2 = f'{w}/l{li}_1.{ext}', f'{w}/l{li}_2.{ext}'
        with open(f1, 'w') as a, open(f2, 'w') as b:
            for j in idx:
                r1, r2 = reads[2 * j], reads[2 * j + 1]
                if hammer:
                    a.write(f'@p{j}/1\n{r1}\n+\n{"I" * len(r1)}\n'); b.write(f'@p{j}/2\n{r2}\n+\n{"I" * len(r2)}\n')
                else:
                    a.write(f'>p{j}/1\n{r1}\n'); b.write(f'>p{j}/2\n{r2}\n')
        args += [f'--pe{li + 1}-1', f1, f'--pe{li + 1}-2', f2, f'--pe{li + 1}-{lib["orient"]}']
    p = subprocess.run(args, cwd=w, capture_output=True, text=True)
    out = f'{w}/out'
    if not os.path.exists(f'{out}/before_rr.fasta'):
        return None
    res = dict(before_rr=fasta(f'{out}/before_rr.fasta'), contigs=fasta(f'{out}/contigs.fasta'), log=parse_log(f'{out}/spades.log'))
    ld = f'{out}/K{ks[-1]}/final.lib_data'
    res['lib_data'] = parse_lib_data(ld) if os.path.exists(ld) else []
    return res


def gen(seed, n, outp, mode):
    rng = random.Random(seed)
    rows = []
    while len(rows) < n:
        ks = rng.choice([[21], [21], [33], [21, 33], [25]])
        if os.environ.get('KS'):
            ks = [int(x) for x in os.environ['KS'].split(',')]
        k = ks[-1]
        rl = 100
        genome, segs = make_genome(rng, mode, k)
        err = rng.choice([0.0, 0.0, 0.002])
        if os.environ.get('ERR'):
            err = float(os.environ['ERR'])
        nl = rng.choice([1, 1, 2]) if mode in ('gap', 'ins') else 1
        libs, reads, specs = [], [], []
        for li in range(nl):
            orient = 'fr' if mode != 'ins' or rng.random() < 0.7 else rng.choice(['rf', 'ff', 'rr'])
            mean_ins = rng.choice([250, 300, 400, 500])
            sd = rng.choice([15, 25, 40])
            pairs = sim_pairs(rng, genome, segs, rl, mean_ins, sd, rng.choice([30, 40]), err, orient, rng.choice([2, 3, 6, 12]))
            idx = list(range(len(specs) // 2, len(specs) // 2 + len(pairs)))
            for a, b in pairs:
                specs += [a, b]
                reads += [materialize(genome, rl, a), materialize(genome, rl, b)]
            libs.append(dict(idx=idx, orient=orient, insert=float(mean_ins), sd=float(sd)))
        with tempfile.TemporaryDirectory() as w:
            res = run_real(w, ks, libs, reads, hammer=(mode == 'hammer'))
        if res is None:
            continue
        rows.append(dict(id=len(rows), mode=mode, ks=ks, reads=reads, libs=libs, genome=genome, segments=segs, readLength=rl, specs=specs, **res))
    with open(outp, 'w') as f:
        for r in rows:
            f.write(json.dumps(r) + '\n')
    print('rows', len(rows))


def pack(outp, inputs, keep):
    """Compact corpus rows (reads are re-materialised from genome + reads (start * 2 + strand) + edits by the tests; a library `idx` of two numbers is the pair range [a, b)): `pack OUT.jsonl IN.jsonl[:i,j,k[@mode]] ...` keeps the listed row ids (all when omitted) and may relabel their mode."""
    n = 0
    with open(outp, 'w') as f:
        for item in inputs:
            path, _, ids = item.partition(':')
            ids, _, mode = ids.partition('@')
            want = {int(x) for x in ids.split(',')} if ids else None
            for line in open(path):
                r = json.loads(line)
                if want is not None and r['id'] not in want:
                    continue
                row = dict(id=n, source=os.path.basename(path), mode=mode or r['mode'], ks=r['ks'], genome=r['genome'], readLength=r['readLength'], reads=[sp[0] * 2 + sp[1] for sp in r['specs']], edits={str(i): sp[2] for i, sp in enumerate(r['specs']) if sp[2]},
                           libs=[dict(idx=[lo[0], lo[-1] + 1] if lo == list(range(lo[0], lo[-1] + 1)) else lo, orient=l['orient'], insert=l['insert'], sd=l['sd']) for l in r['libs'] for lo in [l['idx']]],
                           beforeRr=r['before_rr'], libData=[{k: v for k, v in d.items()} for d in r['lib_data']], log=r['log'])
                f.write(json.dumps(row, separators=(',', ':')) + '\n')
                n += 1
    print('packed', n)


if __name__ == '__main__':
    if sys.argv[1] == 'pack':
        pack(sys.argv[2], sys.argv[3:], None)
    else:
        gen(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else 'ins')
