#!/usr/bin/env python3
"""Real-binary variants of the SPAdes PathExtend configuration (R15c-WP, F1300-F1319; A22-4): `path_cleaning_presets` (path filtration) and `use_coordinated_coverage`.

spades.py exposes neither switch for the base pipeline (the presets exist only in `rna_mode.info`), so the generated `K*/configs/pe_params.info` of an ordinary `spades.py --only-assembler -t 1` run is patched and
`spades-core K*/configs/config.info` is run again on the same output directory (the technique that read the intermediate paths in R14a): the final `K*/final_contigs.fasta` and `K*/scaffolds.fasta` are the result of
the variant.  The installed apt binary is the only thing that runs.

Usage:  python3 -I spades_pe_variants_real.py OUT.jsonl IN.jsonl[:ids] ...     IN rows are the compact rows of spades_paired_real.py pack / spades_mp_real.py (reads = start * 2 + strand, sparse edits, libs idx = [a, b)).
Variants per row: base, filter_default (the `path_cleaning` block of rna_mode.info), filter_hard, filter_soft, coord (use_coordinated_coverage true)."""
import json, os, re, subprocess, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_paired_real as pr  # noqa: E402
import spades_mp_real as mr  # noqa: E402

BLOCKS = {
    'default': ('path_cleaning', dict(min_length=110, isolated_min_length=130, isolated_min_cov=4, min_length_for_low_covered=140, rel_cutoff=1.3, rel_isolated_cutoff=1.5, rel_low_covered_cutoff=1.6, min_coverage=2)),
    'hard': ('hard_path_cleaning', dict(min_length=130, isolated_min_length=180, isolated_min_cov=8, min_length_for_low_covered=180, rel_cutoff=1.5, rel_isolated_cutoff=2.0, rel_low_covered_cutoff=2.0, min_coverage=3)),
    'soft': ('soft_path_cleaning', dict(min_length=85, isolated_min_length=100, isolated_min_cov=2, min_length_for_low_covered=130, rel_cutoff=1.05, rel_isolated_cutoff=1.2, rel_low_covered_cutoff=1.5, min_coverage=1)),
}


# synthetic presets with large cutoffs (the shipped presets remove nothing on genomes whose islands SPAdes already deleted): each isolates one of the three conditions of CleanPaths
BLOCKS.update({
    'len': ('path_cleaning', dict(min_length=1500, isolated_min_length=0, isolated_min_cov=0, min_length_for_low_covered=0, rel_cutoff=0.0, rel_isolated_cutoff=0.0, rel_low_covered_cutoff=0.0, min_coverage=0)),
    'low': ('path_cleaning', dict(min_length=0, isolated_min_length=0, isolated_min_cov=0, min_length_for_low_covered=2500, rel_cutoff=0.0, rel_isolated_cutoff=0.0, rel_low_covered_cutoff=0.0, min_coverage=24)),
    'iso': ('path_cleaning', dict(min_length=0, isolated_min_length=2500, isolated_min_cov=1000, min_length_for_low_covered=0, rel_cutoff=0.0, rel_isolated_cutoff=0.0, rel_low_covered_cutoff=0.0, min_coverage=0)),
})


def block_text(name):
    key, vals = BLOCKS[name]
    return key + '\n    {\n        enabled true\n' + ''.join(f'        {k} {v}\n' for k, v in vals.items()) + '    }\n'


def patch(text, variant):
    if variant == 'base':
        return text
    if variant.startswith('filter_'):
        names = ['default'] if variant == 'filter_default' else [variant[7:]]
        custom = names[0] in ('len', 'low', 'iso')
        # the preset named "hard" / "soft" is looked up as <name>_path_cleaning; the config key of the default one is path_cleaning
        presets = 'default' if custom else ' '.join(names)
        blocks = ''
        for n in names:
            key, vals = BLOCKS[n]
            if n not in ('default', 'len', 'low', 'iso'):
                key = n + '_path_cleaning'
            blocks += key + '\n    {\n        enabled true\n' + ''.join(f'        {k} {v}\n' for k, v in vals.items()) + '    }\n'
        assert 'path_cleaning_presets ""' in text
        return text.replace('path_cleaning_presets ""', f'path_cleaning_presets "{presets}"\n    {blocks}', 1)
    if variant == 'coord':
        assert 'use_coordinated_coverage false' in text
        return text.replace('use_coordinated_coverage false', 'use_coordinated_coverage true', 1)
    raise ValueError(variant)


def rows_reads(r):
    g, rl = r['genome'], r['readLength']
    return [pr.materialize(g, rl, [v // 2, v % 2, r['edits'].get(str(i), [])]) for i, v in enumerate(r['reads'])]


def run_variants(r, variants):
    reads = rows_reads(r)
    libs = []
    for l in r['libs']:
        l = dict(l, idx=list(range(l['idx'][0], l['idx'][1])) if len(l['idx']) == 2 else l['idx'])
        l.setdefault('type', 'pe')
        libs.append(l)
    out = {}
    with tempfile.TemporaryDirectory() as w:
        base = mr.run_real(w, r['ks'], libs, reads)
        if base is None:
            return None
        k = r['ks'][-1]
        cfg = f'{w}/out/K{k}/configs/pe_params.info'
        original = open(cfg).read()
        for v in variants:
            if v == 'base':
                out[v] = dict(contigs=base['contigs'], scaffolds=base['scaffolds'])
                continue
            open(cfg, 'w').write(patch(original, v))
            for stale in (f'{w}/out/K{k}/final_contigs.fasta', f'{w}/out/K{k}/scaffolds.fasta'):
                if os.path.exists(stale):
                    os.remove(stale)          # when the cleaning removes every path the stage writes the edge sequences as contigs and no scaffolds: no stale files
            p = subprocess.run(['/usr/libexec/spades/spades-core', f'{w}/out/K{k}/configs/config.info'], cwd=w, capture_output=True, text=True)
            fc, fs_ = f'{w}/out/K{k}/final_contigs.fasta', f'{w}/out/K{k}/scaffolds.fasta'
            out[v] = dict(contigs=pr.fasta(fc) if os.path.exists(fc) else [], scaffolds=pr.fasta(fs_) if os.path.exists(fs_) else [], rc=p.returncode)
        open(cfg, 'w').write(original)
    return out


def gen_islands(seed, n, outp):
    """Rows whose genome holds a main part and 1-3 short islands (125-260 bases, read coverage 4-30 against 30 for the main part) that no read pair connects to anything: after repeat resolution the islands are
    short isolated low-covered paths, which the path-cleaning presets remove. One paired-end library (insert 300 / sd 20, fr), k 21 / 25 / 33."""
    import random
    rng = random.Random(seed)
    rows = []
    while len(rows) < n:
        ks = rng.choice([[21], [25], [33], [21, 33]])
        rl = 100
        main = pr.rs(rng, rng.randint(1500, 3500))
        genome, segs, covs = main, [[0, len(main)]], [30]
        for _ in range(rng.randint(1, 3)):
            ln = rng.randint(125, 260)
            segs.append([len(genome), len(genome) + ln])
            genome += pr.rs(rng, ln)
            covs.append(rng.choice([4, 6, 9, 12, 20, 30]))
        specs, reads = [], []
        for (st, en), cov in zip(segs, covs):
            for a, b in pr.sim_pairs(rng, genome, [[st, en]], rl, 300, 20, cov, 0.0, 'fr', 0):
                specs += [a, b]
                reads += [pr.materialize(genome, rl, a), pr.materialize(genome, rl, b)]
        libs = [dict(idx=list(range(0, len(specs) // 2)), orient='fr', type='pe', insert=300.0, sd=20.0)]
        with tempfile.TemporaryDirectory() as w:
            base = mr.run_real(w, ks, libs, reads)
            if base is None:
                continue
        row = dict(id=len(rows), mode='island', ks=ks, genome=genome, readLength=rl, reads=[sp[0] * 2 + sp[1] for sp in specs],
                   edits={str(i): sp[2] for i, sp in enumerate(specs) if sp[2]}, libs=[dict(libs[0], idx=[0, len(specs) // 2])], beforeRr=base['before_rr'], contigs=base['contigs'], scaffolds=base['scaffolds'], libData=base['lib_data'], log=base['log'])
        res = run_variants(row, ['base', 'filter_default', 'filter_hard', 'filter_soft', 'filter_len', 'filter_low', 'filter_iso', 'coord'])
        if res is None:
            continue
        row['variants'] = res
        rows.append(row)
    with open(outp, 'w') as f:
        for r in rows:
            f.write(json.dumps(r, separators=(',', ':')) + '\n')
    print('rows', len(rows))


def main(argv):
    if argv[0] == 'islands':
        gen_islands(int(argv[1]), int(argv[2]), argv[3])
        return
    outp, inputs = argv[0], argv[1:]
    variants = ['base', 'filter_default', 'filter_hard', 'filter_soft', 'filter_len', 'filter_low', 'filter_iso', 'coord']
    n = 0
    with open(outp, 'w') as f:
        for item in inputs:
            path, _, ids = item.partition(':')
            want = {int(x) for x in ids.split(',')} if ids else None
            for line in open(path):
                r = json.loads(line)
                if want is not None and r['id'] not in want:
                    continue
                res = run_variants(r, variants)
                if res is None:
                    continue
                row = dict(r, id=n, source=os.path.basename(path), variants=res)
                f.write(json.dumps(row, separators=(',', ':')) + '\n')
                n += 1
    print('rows', n)


if __name__ == '__main__':
    main(sys.argv[1:])
