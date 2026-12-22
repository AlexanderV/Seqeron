#!/usr/bin/env python3
"""Real-binary rows for `spades.py --sc` with hq-mate-pair libraries (R22b, F1843): `--sc` selects `scaffolding_mode old` (mda_mode.info), under which PathExtend uses no mate-pair extenders and no unique-edge storage.

Same generator as spades_mp_real.py (genome modes long / short / multi / tangle, one or two paired-end libraries and one or two hq-mate-pair libraries) but the real run is `spades.py --sc --only-assembler -t 1 -k K`
(no BayesHammer: FASTA reads).  Records before_rr.fasta, contigs.fasta, scaffolds.fasta and the log counters of spades_paired_real.parse_log.
Usage: python3 -I spades_sc_mp_real.py SEED N OUT.jsonl [mode]"""
import json, os, random, re, subprocess, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_paired_real as pr  # noqa: E402
import spades_mp_real as mr  # noqa: E402


def run_sc(w, ks, libs, reads, careful=False):
    args = ['spades.py', '--sc', '--only-assembler', '-o', 'out', '-k', ','.join(map(str, ks)), '-t', '1', '--disable-gzip-output'] + (['--careful'] if careful else [])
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
    subprocess.run(args, cwd=w, capture_output=True, text=True)
    out = f'{w}/out'
    if not os.path.exists(f'{out}/scaffolds.fasta'):
        return None
    log = pr.parse_log(f'{out}/spades.log')
    txt = open(f'{out}/spades.log', errors='replace').read()
    log['extenders'] = [int(x) for x in re.findall(r'Total number of extenders is (\d+)', txt)]
    return dict(before_rr=pr.fasta(f'{out}/before_rr.fasta'), contigs=pr.fasta(f'{out}/contigs.fasta'), scaffolds=pr.fasta(f'{out}/scaffolds.fasta'), log=log)


def gen(seed, n, outp, mode):
    rng = random.Random(seed)
    rows = []
    while len(rows) < n:
        ks = rng.choice([[21], [21], [33], [25], [21, 33]])
        rl = 100
        genome = mr.make_genome(rng, mode)
        segs = [[0, len(genome)]]
        err = 0.002 if mode == 'tangle' else rng.choice([0.0, 0.0, 0.002])
        plan = [('pe', 'fr', rng.choice([250, 300, 400]), rng.choice([15, 25]), 30)]
        if mode == 'multi':
            plan.append(('pe', 'fr', rng.choice([500, 600]), 30, 20))
        mp_ins = [rng.choice([1200, 1500, 1800, 2200])] if mode == 'short' else [rng.choice([2500, 3000]), rng.choice([3500, 4500])] if mode == 'multi' else [rng.choice([2500, 3000, 3500, 4000])]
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
            res = run_sc(w, ks, libs, reads)
        if res is None:
            continue
        rows.append(dict(id=len(rows), mode=mode, ks=ks, genome=genome, readLength=rl, reads=[sp[0] * 2 + sp[1] for sp in specs],
                         edits={str(i): sp[2] for i, sp in enumerate(specs) if sp[2]},
                         libs=[dict(l, idx=[l['idx'][0], l['idx'][-1] + 1]) for l in libs],
                         beforeRr=res['before_rr'], contigs=res['contigs'], scaffolds=res['scaffolds'], log=res['log']))
        print(len(rows), flush=True)
    with open(outp, 'w') as f:
        for r in rows:
            f.write(json.dumps(r, separators=(',', ':')) + '\n')


if __name__ == '__main__':
    gen(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else 'long')
