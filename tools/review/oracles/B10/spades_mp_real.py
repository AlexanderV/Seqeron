#!/usr/bin/env python3
"""Mate-pair data generator + real-binary runner for the SPAdes PathExtend mate-pair stage (R15c-WP, F1280-F1299; A22-4).

Generates genomes made of long unique segments separated by repeats (the paired-end libraries cannot cross the repeats, the high-quality mate-pair library `--hqmp` can), simulates one or two
paired-end libraries and one or two hq-mate-pair libraries with the helpers of spades_paired_real.py and records, per case: the reads, the library layout (type pe / hqmp), `before_rr.fasta`,
the final `contigs.fasta` and `scaffolds.fasta` of the apt `spades.py --only-assembler -t 1` (spades 3.15.5+dfsg), the `final.lib_data` insert size block of every library and the log counters
(unique edge storages: "With length cutoff: C, median long edge coverage: M, ..." / "Unique edges quantity: N, unique edges length L, total edges length T").

Usage:  python3 -I spades_mp_real.py SEED N OUT.jsonl [mode]      mode = long | short | multi | tangle   (default long)
  long   unique segments 3500-6000 bases, one hqmp library (insert 2500-4000)
  short  unique segments 700-2500 bases, hqmp insert 1200-2200 (only the storages of decreasing length see the edges)
  multi  as long, two hqmp libraries (different inserts) and two paired-end libraries
  tangle repeats shared by several segments (every repeat occurs three times, some reverse-complemented), errors 0.002
Nothing here is built or run from downloaded code (the binary is the installed apt package)."""
import json, os, random, re, subprocess, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_paired_real as pr  # noqa: E402

rs, rc = pr.rs, pr.rc


def make_genome(rng, mode):
    if mode == 'short':
        seg = lambda: rng.randint(700, 2500)
        nseg = rng.randint(5, 9)
        reps = [rs(rng, rng.choice([200, 350, 500])) for _ in range(rng.choice([1, 2]))]
    elif mode == 'tangle':
        seg = lambda: rng.randint(2500, 5000)
        nseg = rng.randint(6, 9)
        reps = [rs(rng, rng.choice([300, 500, 800])) for _ in range(2)]
    else:
        seg = lambda: rng.randint(3500, 6000)
        nseg = rng.randint(4, 7)
        reps = [rs(rng, rng.choice([300, 500, 800, 1100])) for _ in range(rng.choice([1, 2]))]
    g = ''
    for i in range(nseg):
        g += rs(rng, seg())
        if i < nseg - 1:
            r = rng.choice(reps)
            if mode == 'tangle' and rng.random() < 0.4:
                r = rc(r)
            g += r
    if rng.random() < 0.3:
        g += rs(rng, rng.randint(20, 60))
    return g


def run_real(w, ks, libs, reads):
    args = ['spades.py', '--only-assembler', '-o', 'out', '-k', ','.join(map(str, ks)), '-t', '1', '--disable-gzip-output']
    counts = {'pe': 0, 'hqmp': 0}
    for li, lib in enumerate(libs):
        counts[lib['type']] += 1
        n = counts[lib['type']]
        f1, f2 = f'{w}/l{li}_1.fa', f'{w}/l{li}_2.fa'
        with open(f1, 'w') as a, open(f2, 'w') as b:
            for j in lib['idx']:
                a.write(f'>p{j}/1\n{reads[2 * j]}\n')
                b.write(f'>p{j}/2\n{reads[2 * j + 1]}\n')
        args += [f'--{lib["type"]}{n}-1', f1, f'--{lib["type"]}{n}-2', f2, f'--{lib["type"]}{n}-{lib["orient"]}']
    p = subprocess.run(args, cwd=w, capture_output=True, text=True)
    out = f'{w}/out'
    if not os.path.exists(f'{out}/scaffolds.fasta'):
        return None
    txt = open(f'{out}/spades.log', errors='replace').read()
    log = pr.parse_log(f'{out}/spades.log')
    log['unique'] = [[int(a), float(b), int(c), int(d), int(e)] for a, b, c, d, e in re.findall(
        r'With length cutoff: (\d+), median long edge coverage: ([\d.e+-]+), and maximal unique coverage: [\d.e+-]+\n.*?Unique edges quantity: (\d+), unique edges length (\d+), total edges length (\d+)', txt)]
    log['mp_extenders'] = len(re.findall(r'Creating Scaffolding 2015 extender for lib', txt))
    log['mp_raw'] = len(re.findall(r'Paired unclustered indices not empty, using them', txt))
    log['extenders'] = [int(x) for x in re.findall(r'Total number of extenders is (\d+)', txt)]
    res = dict(before_rr=pr.fasta(f'{out}/before_rr.fasta'), contigs=pr.fasta(f'{out}/contigs.fasta'), scaffolds=pr.fasta(f'{out}/scaffolds.fasta'), log=log)
    ld = f'{out}/K{ks[-1]}/final.lib_data'
    res['lib_data'] = pr.parse_lib_data(ld) if os.path.exists(ld) else []
    return res


def gen(seed, n, outp, mode):
    rng = random.Random(seed)
    rows = []
    while len(rows) < n:
        ks = rng.choice([[21], [21], [33], [25], [21, 33]])
        k = ks[-1]
        rl = 100
        genome = make_genome(rng, mode)
        segs = [[0, len(genome)]]
        err = 0.002 if mode == 'tangle' else rng.choice([0.0, 0.0, 0.002])
        plan = [('pe', rng.choice(['fr', 'fr', 'fr', 'rf']) if False else 'fr', rng.choice([250, 300, 400]), rng.choice([15, 25]), 30)]
        if mode == 'multi':
            plan.append(('pe', 'fr', rng.choice([500, 600]), 30, 20))
        if mode == 'short':
            mp_ins = [rng.choice([1200, 1500, 1800, 2200])]
        elif mode == 'multi':
            mp_ins = [rng.choice([2500, 3000]), rng.choice([3500, 4500])]
        else:
            mp_ins = [rng.choice([2500, 3000, 3500, 4000])]
        for ins in mp_ins:
            plan.append(('hqmp', rng.choice(['fr', 'rf', 'rf']), ins, rng.choice([100, 150, 250]), rng.choice([15, 25, 35])))
        libs, reads, specs = [], [], []
        for typ, orient, ins, sd, cov in plan:
            pairs = pr.sim_pairs(rng, genome, segs, rl, ins, sd, cov, err, orient, 0)
            idx = list(range(len(specs) // 2, len(specs) // 2 + len(pairs)))
            for a, b in pairs:
                specs += [a, b]
                reads += [pr.materialize(genome, rl, a), pr.materialize(genome, rl, b)]
            libs.append(dict(idx=idx, orient=orient, type=typ, insert=float(ins), sd=float(sd)))
        with tempfile.TemporaryDirectory() as w:
            res = run_real(w, ks, libs, reads)
        if res is None:
            continue
        rows.append(dict(id=len(rows), mode=mode, ks=ks, genome=genome, readLength=rl, reads=[sp[0] * 2 + sp[1] for sp in specs],
                         edits={str(i): sp[2] for i, sp in enumerate(specs) if sp[2]},
                         libs=[dict(l, idx=[l['idx'][0], l['idx'][-1] + 1]) for l in libs],
                         beforeRr=res['before_rr'], contigs=res['contigs'], scaffolds=res['scaffolds'], libData=res['lib_data'], log=res['log']))
    with open(outp, 'w') as f:
        for r in rows:
            f.write(json.dumps(r, separators=(',', ':')) + '\n')
    print('rows', len(rows))


def pack(outp, inputs):
    """`pack OUT.jsonl IN.jsonl[:i,j,k] ...`: the rows listed (all when omitted) renumbered into one corpus (rows are already compact: reads = start * 2 + strand, sparse edits)."""
    n = 0
    with open(outp, 'w') as f:
        for item in inputs:
            path, _, ids = item.partition(':')
            want = {int(x) for x in ids.split(',')} if ids else None
            for line in open(path):
                r = json.loads(line)
                if want is not None and r['id'] not in want:
                    continue
                r['id'] = n
                r['source'] = os.path.basename(path)
                f.write(json.dumps(r, separators=(',', ':')) + '\n')
                n += 1
    print('packed', n)


if __name__ == '__main__':
    if sys.argv[1] == 'pack':
        pack(sys.argv[2], sys.argv[3:])
    else:
        gen(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else 'long')
