#!/usr/bin/env python3
"""Mate-pair (`--mp`, BWA-mem mapped) data generator + real-binary runner for the SPAdes PathExtend mate-pair stage (R19a-WP14, F1450-F1479; A23 B7).

Same data model as spades_mp_real.py (unique segments separated by repeats; a paired-end library cannot cross the repeats, a mate-pair library can) but the long-insert library is declared `--mp` instead of `--hqmp`:
spades-core then maps its reads with the BWA-mem mapper (`pair_info_count.cpp ChooseProperMapper`: "Mapping mate-pairs using BWA-mem mapper"), the reads do not enter the graph construction and the library is not
used for the k selection of the graph. `short` mode makes the mate reads 30-90 bases (below k for the larger k) and the genome tangled so that the BWA mapping decides the result.

Usage:  python3 -I spades_mp_bwa_real.py SEED N OUT.jsonl [mode]     mode = long | short | multi   (see spades_mp_real.py; `short` additionally uses mate reads of 36-90 bases)
Rows: reads = start * 2 + strand with sparse edits (spades_paired_real.materialize), libs (idx pair range, orient, type pe|mp, insert, sd, readLength), before_rr / contigs / scaffolds of the apt `spades.py --only-assembler -t 1`
(spades 3.15.5+dfsg) and the log counters. Nothing here is built or run from downloaded code (the binary is the installed apt package)."""
import json, os, random, re, subprocess, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_paired_real as pr  # noqa: E402
import spades_mp_real as mp  # noqa: E402

rs, rc = pr.rs, pr.rc


def run_real(w, ks, libs, reads):
    args = ['spades.py', '--only-assembler', '-o', 'out', '-k', ','.join(map(str, ks)), '-t', '1', '--disable-gzip-output']
    counts = {'pe': 0, 'mp': 0}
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
    log['bwa'] = txt.count('Mapping mate-pairs using BWA-mem mapper') + txt.count('with BWA-mem mapper')
    log['mp_extenders'] = len(re.findall(r'Creating Scaffolding 2015 extender for lib', txt))
    log['extenders'] = [int(x) for x in re.findall(r'Total number of extenders is (\d+)', txt)]
    res = dict(before_rr=pr.fasta(f'{out}/before_rr.fasta'), contigs=pr.fasta(f'{out}/contigs.fasta'), scaffolds=pr.fasta(f'{out}/scaffolds.fasta'), log=log)
    ld = f'{out}/K{ks[-1]}/final.lib_data'
    res['lib_data'] = pr.parse_lib_data(ld) if os.path.exists(ld) else []
    return res


def gen(seed, n, outp, mode):
    rng = random.Random(seed)
    rows = []
    base = 'long' if mode == 'short' else mode
    while len(rows) < n:
        ks = rng.choice([[21], [33], [25], [21, 33]]) if mode != 'short' else rng.choice([[21], [33], [55], [33, 55], [25]])
        genome = mp.make_genome(rng, 'tangle' if mode == 'short' else base)
        segs = [[0, len(genome)]]
        err = rng.choice([0.0, 0.0, 0.002])
        rl = 100
        plan = [('pe', 'fr', rng.choice([250, 300, 400]), rng.choice([15, 25]), 30, rl)]
        mp_ins = [rng.choice([2500, 3000, 3500, 4000])] if mode != 'multi' else [rng.choice([2500, 3000]), rng.choice([3500, 4500])]
        for ins in mp_ins:
            mrl = rng.choice([36, 50, 75, 90]) if mode == 'short' else rng.choice([100, 150])
            plan.append(('mp', rng.choice(['fr', 'rf', 'rf']), ins, rng.choice([100, 150, 250]), rng.choice([15, 25, 35]), mrl))
        libs, reads, specs = [], [], []
        for typ, orient, ins, sd, cov, lrl in plan:
            pairs = pr.sim_pairs(rng, genome, segs, lrl, ins, sd, cov, err, orient, 0)
            idx = list(range(len(specs) // 2, len(specs) // 2 + len(pairs)))
            for a, b in pairs:
                specs += [a, b]
                reads += [pr.materialize(genome, lrl, a), pr.materialize(genome, lrl, b)]
            libs.append(dict(idx=idx, orient=orient, type=typ, insert=float(ins), sd=float(sd), readLength=lrl))
        with tempfile.TemporaryDirectory() as w:
            res = run_real(w, ks, libs, reads)
        if res is None:
            continue
        rows.append(dict(id=len(rows), mode=mode, ks=ks, genome=genome, readLength=rl, reads=[sp[0] * 2 + sp[1] for sp in specs],
                         readLengths=[l['readLength'] for l in libs for _ in l['idx'] for _ in (0, 1)],
                         edits={str(i): sp[2] for i, sp in enumerate(specs) if sp[2]},
                         libs=[dict(l, idx=[l['idx'][0], l['idx'][-1] + 1]) for l in libs],
                         beforeRr=res['before_rr'], contigs=res['contigs'], scaffolds=res['scaffolds'], libData=res['lib_data'], log=res['log']))
    with open(outp, 'w') as f:
        for r in rows:
            f.write(json.dumps(r, separators=(',', ':')) + '\n')
    print('rows', len(rows))


if __name__ == '__main__':
    gen(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else 'long')
