#!/usr/bin/env python3
"""Real spades.py 3.15.5 (apt) with the complex bulge remover switched on (`cbr { enabled true }`, B10 r30a): a copy of
/usr/share/spades/configs passed by --configs-dir, everything else stock.

The read sets, k values and remover parameters are those of the rows of spades_r7_cbr_oracle.jsonl.gz without an injected coverage bound
(the binary cannot take one). A row keeps the K<k>/before_rr.fasta contigs (canonical, sorted) with the remover off and on; frozen are the
rows where the switch changes the result.

usage:  python3 -I spades_r30a_cbr_real.py spades_r7_cbr_oracle.jsonl.gz OUT.jsonl
"""
import gzip, json, os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_single_real as S

CONFIGS = '/usr/share/spades/configs'


def patched_configs(root, max_rel, max_diff):
    d = os.path.join(root, f'configs_{max_rel}_{max_diff}')
    shutil.copytree(CONFIGS, d)
    p = os.path.join(d, 'debruijn', 'simplification.info')
    text, n = re.subn(r'(cbr\s*\{\s*enabled\s+)false(\s+max_relative_length\s+)\S+(\s+max_length_difference\s+)\S+',
                      lambda m: f'{m[1]}true{m[2]}{max_rel}{m[3]}{max_diff}', open(p).read())
    assert n == 1
    open(p, 'w').write(text)
    return d


def run(row, work, configs):
    c = dict(id=row['id'], reads=row['reads'], ks=row['ks'], maxRel=row['options']['cbr']['maxRel'], maxDiff=row['options']['cbr']['maxDiff'])
    for name, extra in (('off', []), ('on', ['--configs-dir', configs])):
        w = os.path.join(work, name)
        os.makedirs(w)
        S.write(w + '/s.fa', c['reads'])
        a = ['spades.py', '--only-assembler', '--disable-rr', '-t', '1', '-m', '4', '-o', 'o', '--disable-gzip-output',
             '-k', ','.join(map(str, c['ks'])), '-s', 's.fa'] + extra
        subprocess.run(a, cwd=w, capture_output=True, text=True, timeout=900)
        f = f"{w}/o/K{c['ks'][-1]}/before_rr.fasta"
        if not os.path.exists(f):
            return None
        c[name] = sorted(min(x, S.rc(x)) for x in S.readfa(f))
    shutil.rmtree(work)
    return c


if __name__ == '__main__':
    rows = [r for r in map(json.loads, gzip.open(sys.argv[1], 'rt')) if not r['ecBound']]
    W = tempfile.mkdtemp(prefix='spades_cbr_')
    params = lambda r: (r['options']['cbr']['maxRel'], r['options']['cbr']['maxDiff'])
    configs = {p: patched_configs(W, *p) for p in {params(r) for r in rows}}
    with ThreadPoolExecutor(2) as ex, open(sys.argv[2], 'w') as out:
        done = [c for c in ex.map(lambda i: run(rows[i], os.path.join(W, str(i)), configs[params(rows[i])]), range(len(rows))) if c]
        print(f'{len(rows)} rows, {len(done)} run, {sum(c["on"] != c["off"] for c in done)} changed by the remover')
        for c in done:
            if c['on'] != c['off']:
                out.write(json.dumps(c, separators=(',', ':')) + '\n')
    shutil.rmtree(W, ignore_errors=True)
