#!/usr/bin/env python3
"""Real `abyss-pe` 2.3.7 (apt `abyss`) rows for F6104 (`xtip=1`) and F6105 (`SIMPLEGRAPH_OPTIONS=--max-cost=`).

The libraries are those of abyss_pe_real_oracle.py (diploid genomes, errors); `xtip` rows switch the ABYSS erosion and trimming off (e=0 E=0 t=0) so that
tips reach abyss-filtergraph. Each row is run with and without the option and kept only when some output file differs; `changed` lists those files.

Usage: python3 abyss_pe_xtip_maxcost_real_oracle.py OUT.jsonl [N=120] [SEED0=6100000]   (gzip -n into TestData/Assembly/abyss_pe_xtip_maxcost_real_oracle.jsonl.gz
after `--select OUT.jsonl IN.jsonl`: the four smallest successful rows of each option)."""
import glob, gzip, json, os, shutil, subprocess, sys, tempfile
from abyss_pe_real_oracle import library, library2

ENV = dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT='1', OMPI_ALLOW_RUN_AS_ROOT_CONFIRM='1')


def run(params, r1, r2, se, extra):
    td = tempfile.mkdtemp()
    try:
        with open(os.path.join(td, 'p1.fa'), 'w') as f1, open(os.path.join(td, 'p2.fa'), 'w') as f2:
            for i, (a, b) in enumerate(zip(r1, r2)):
                f1.write('>q%d/1\n%s\n' % (i, a)); f2.write('>q%d/2\n%s\n' % (i, b))
        args = []
        if se:
            with open(os.path.join(td, 'se.fa'), 'w') as f:
                for i, a in enumerate(se): f.write('>s%d\n%s\n' % (i, a))
            args = ['se=se.fa']
        cmd = ['abyss-pe', '-C', td, 'name=x', 'j=1', 'lib=pe1', 'pe1=p1.fa p2.fa'] + args + ['%s=%s' % kv for kv in params.items()] + extra + ['scaffolds', 'scaffolds-graph', 'stats']
        p = subprocess.run(cmd, capture_output=True, text=True, env=ENV, timeout=600)
        files = {}
        for path in sorted(glob.glob(os.path.join(td, '*'))):
            nm = os.path.basename(path)
            if nm in ('p1.fa', 'p2.fa', 'se.fa') or nm.endswith('.gz') or nm.endswith('.html') or os.path.islink(path): continue
            files[nm] = open(path).read()
        return p.returncode, files
    finally:
        shutil.rmtree(td, ignore_errors=True)


def main():
    if sys.argv[1] == '--select':
        rows = [l for l in open(sys.argv[3])]
        chosen = []
        for option in ('xtip', 'maxCost'):
            mine = sorted((l for l in rows if option in json.loads(l) and not json.loads(l)['exit']), key=lambda l: len(gzip.compress(l.encode(), 9, mtime=0)))
            chosen += mine[:4]
        open(sys.argv[2], 'w').write(''.join(chosen))
        return
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 120
    seed0 = int(sys.argv[3]) if len(sys.argv) > 3 else 6100000
    with open(sys.argv[1], 'w') as out:
        for ci in range(n):
            params, r1, r2, se = (library2 if ci % 2 else library)(ci, seed0)
            if ci % 3 == 2:
                option, extra = {'maxCost': ci % 5}, ['SIMPLEGRAPH_OPTIONS=--max-cost=%d' % (ci % 5)]
                params['s'] = 100; params['n'] = 2
            else:
                option, extra = {'xtip': 1}, ['xtip=1']
                params.update(e=0, E=0, t=0)
            code, files = run(params, r1, r2, se, extra)
            code0, files0 = run(params, r1, r2, se, [])
            changed = sorted(k for k in set(files) | set(files0) if files.get(k) != files0.get(k))
            if not changed: continue
            out.write(json.dumps(dict(option, kind='pe', seed=seed0 + ci, params=params, p1=r1, p2=r2, se=se, exit=code, files=files, changed=changed)) + '\n')
            out.flush()


if __name__ == '__main__':
    main()
