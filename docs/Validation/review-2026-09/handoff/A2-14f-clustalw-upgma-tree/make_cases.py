#!/usr/bin/env python3
"""Writes inputs/cases.jsonl.gz: the sets of the UPGMA tree oracle (B09 WP105, A2-14f) = the option groups of scripts/alignment/generate_clustalw_tree_oracle.py with
`-CLUSTERING=UPGMA` and the verb `-TREE` (the program builds the rooted tree for -TREE only; `-BOOTSTRAP` always uses neighbour joining).
Run in the repository (sandbox), NOT by the user: python3 make_cases.py   (deterministic; the committed file is reproduced byte for byte)."""
import gzip, importlib.util, json, os, random

HERE = os.path.dirname(os.path.abspath(__file__))
GEN = os.path.join(HERE, '..', '..', '..', '..', '..', 'scripts', 'alignment', 'generate_clustalw_tree_oracle.py')
spec = importlib.util.spec_from_file_location('gen', GEN)
gen = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gen)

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


def main():
    with open(os.path.join(HERE, 'inputs', 'cases.jsonl.gz'), 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as gz:
        for group, source in GROUPS.items():
            for c in cases(group, source):
                gz.write((json.dumps(c, ensure_ascii=True, separators=(',', ':')) + '\n').encode('ascii'))
    print('wrote inputs/cases.jsonl.gz:', len(GROUPS), 'groups x', PER_GROUP)


if __name__ == '__main__':
    main()
