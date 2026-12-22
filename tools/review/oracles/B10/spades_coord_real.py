#!/usr/bin/env python3
"""Real-binary search for rows where `use_coordinated_coverage true` changes the SPAdes output (R22b, F1840-F1869; B4 / F1310).

`spades.py` exposes no switch, so, as in spades_pe_variants_real.py, the generated K*/configs/pe_params.info of an `--only-assembler -t 1` run is patched and the installed `spades-core` is run again.
Genomes are built so that the `CoordinatedCoverageExtensionChooser` can fire: two long unique flanks of different coverage around a short repeat (<= 300 bases, `max_edge_length_repeat`),
a path longer than `min_path_len` 1000 and coverage > 10, and a paired library whose insert does not span the repeat (the paired-info extenders then stop at the repeat, the extender runs last).
Usage: python3 -I spades_coord_real.py SEED N OUT.jsonl [mode]      mode = repeat (default) | multi."""
import json, os, random, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_paired_real as pr  # noqa: E402
import spades_mp_real as mr  # noqa: E402
import spades_pe_variants_real as pv  # noqa: E402


def gen(seed, n, outp, mode='repeat'):
    rng = random.Random(seed)
    rows = []
    while len(rows) < n:
        ks = rng.choice([[21], [25], [33], [21, 33]])
        rl = 100
        rep = pr.rs(rng, rng.randint(140, 290))
        copies = 2 if mode == 'repeat' else rng.choice([2, 3])
        parts, segs, covs = [], [], []
        genome = ''
        for c in range(copies):
            a, b = pr.rs(rng, rng.randint(1100, 1800)), pr.rs(rng, rng.randint(1100, 1800))
            st = len(genome)
            genome += a + rep + b
            segs.append([st, len(genome)])
            covs.append(rng.choice([14, 20, 30, 45]) if c else rng.choice([30, 45, 60]))
        ins = rng.choice([180, 200, 220])
        specs, reads = [], []
        for (st, en), cov in zip(segs, covs):
            for a, b in pr.sim_pairs(rng, genome, [[st, en]], rl, ins, 10, cov, rng.choice([0.0, 0.0, 0.002]), 'fr', 0):
                specs += [a, b]
                reads += [pr.materialize(genome, rl, a), pr.materialize(genome, rl, b)]
        libs = [dict(idx=list(range(0, len(specs) // 2)), orient='fr', type='pe', insert=float(ins), sd=10.0)]
        row = dict(id=len(rows), mode=mode, ks=ks, genome=genome, readLength=rl, reads=[sp[0] * 2 + sp[1] for sp in specs],
                   edits={str(i): sp[2] for i, sp in enumerate(specs) if sp[2]}, libs=[dict(libs[0], idx=[0, len(specs) // 2])], covs=covs)
        res = pv.run_variants(row, ['base', 'coord'])
        if res is None:
            continue
        row['variants'] = res
        rows.append(row)
        print(len(rows), 'diff' if res['base'] != {**res['coord'], 'rc': res['base'].get('rc')} and (res['base']['contigs'] != res['coord']['contigs'] or res['base']['scaffolds'] != res['coord']['scaffolds']) else 'same', flush=True)
    with open(outp, 'w') as f:
        for r in rows:
            f.write(json.dumps(r, separators=(',', ':')) + '\n')
    print('rows', len(rows))


if __name__ == '__main__':
    gen(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else 'repeat')
