#!/usr/bin/env python3
"""Writes inputs/cases.jsonl.gz: the sets of the UPGMA tree oracle (B09 WP105, A2-14f) = the option groups of scripts/alignment/generate_clustalw_tree_oracle.py with
`-CLUSTERING=UPGMA` and the verb `-TREE` (the program builds the rooted tree for -TREE only; `-BOOTSTRAP` always uses neighbour joining), and inputs/cases_align.jsonl.gz
(B09 WP110b, F424): the sets of the ALIGNMENT commands with `-CLUSTERING=UPGMA` = seven groups of scripts/alignment/generate_clustalw_align_run_oracle.py (align, newtree, quick, iteration, gaps, profile, sequences:
the groups in which the program builds a guide tree), each case with its own `-CLUSTERING=` replaced by `-CLUSTERING=UPGMA`.
Run in the repository (sandbox), NOT by the user: python3 make_cases.py   (deterministic; the committed files are reproduced byte for byte)."""
import gzip, importlib.util, json, os, random, sys

HERE = os.path.dirname(os.path.abspath(__file__))
GEN = os.path.join(HERE, '..', '..', '..', '..', '..', 'scripts', 'alignment', 'generate_clustalw_tree_oracle.py')
spec = importlib.util.spec_from_file_location('gen', GEN)
gen = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gen)

ALIGN_GEN = os.path.join(HERE, '..', '..', '..', '..', '..', 'scripts', 'alignment', 'generate_clustalw_align_run_oracle.py')
ALIGN_GROUPS = ['align', 'newtree', 'quick', 'iteration', 'gaps', 'profile', 'sequences']
GROUPS = {'upgmatree': 'tree', 'upgmaoutputtree': 'outputtree', 'upgmakimura': 'kimura', 'upgmatossgaps': 'tossgaps', 'upgmapim': 'pim', 'upgmastats': 'stats'}
PER_GROUP = 300


def cases(group, source, seed='15'):
    rnd = random.Random(f'{seed}/upgma/{group}')
    out, tries = [], 0
    while len(out) < PER_GROUP:
        tries += 1
        r = gen.GROUPS[source](rnd, tries)
        fname, text, extra = r[0], r[1], [('-TREE' if a.upper().startswith('-BOOTSTRAP') else a) for a in r[2]]
        if [a.upper() for a in extra].count('-TREE') != 1 or any(a.upper() in ('-ALIGN', '-CONVERT') for a in extra):
            continue
        files = {fname: text}
        if len(r) > 3:
            files.update(r[3])
        args = gen.case_args(rnd, fname, extra + ['-CLUSTERING=UPGMA'])
        out.append({'id': f'{group}-{len(out) + 1:04d}', 'group': group, 'mode': 'full', 'args': args, 'files': files})
    return out


def align_cases(group, align, seed='15'):
    """The cases of one group of the alignment-run generator with -CLUSTERING=UPGMA: the program's own -CLUSTERING option of the case (if any) is replaced, so that every set builds its guide tree with the UPGMA method."""
    rnd = random.Random(f'{seed}/upgmaalign/{group}')
    out, tries = [], 0
    while len(out) < PER_GROUP:
        tries += 1
        args, files = align.GEN[group](rnd, tries)
        args = [a for a in args if not a.upper().startswith('-CLUSTERING=')] + ['-CLUSTERING=UPGMA']
        out.append({'id': f'upgma{group}-{len(out) + 1:04d}', 'group': 'upgma' + group, 'mode': 'full', 'args': align.flavour(rnd, args), 'files': files})
    return out


def main():
    with open(os.path.join(HERE, 'inputs', 'cases.jsonl.gz'), 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as gz:
        for group, source in GROUPS.items():
            for c in cases(group, source):
                gz.write((json.dumps(c, ensure_ascii=True, separators=(',', ':')) + '\n').encode('ascii'))
    print('wrote inputs/cases.jsonl.gz:', len(GROUPS), 'groups x', PER_GROUP)
    spec_a = importlib.util.spec_from_file_location('genalign', ALIGN_GEN)
    align = importlib.util.module_from_spec(spec_a)
    sys.path.insert(0, os.path.dirname(ALIGN_GEN))
    spec_a.loader.exec_module(align)
    with open(os.path.join(HERE, 'inputs', 'cases_align.jsonl.gz'), 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as gz:
        for group in ALIGN_GROUPS:
            for c in align_cases(group, align):
                gz.write((json.dumps(c, ensure_ascii=True, separators=(',', ':')) + '\n').encode('ascii'))
    print('wrote inputs/cases_align.jsonl.gz:', len(ALIGN_GROUPS), 'groups x', PER_GROUP)


if __name__ == '__main__':
    main()
