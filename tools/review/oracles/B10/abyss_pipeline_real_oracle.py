#!/usr/bin/env python3
"""Real-binary oracle for the ABySS 2.3.7 `abyss-pe` pipeline, stage by stage (R23a, F2147): apt `abyss` 2.3.7 (`abyss-pe`, `/usr/lib/abyss/*`).

Each row is one real `abyss-pe name=x k=K np=1 lib=pe1 pe1="p1.fa p2.fa" graph=adj scaffolds` run on a generated paired library (genome with repeat families, copies with SNPs, read errors) and freezes the
INPUT and OUTPUT files of every stage whose tool is ported, so that each stage is compared with the real files given the real inputs (no error accumulates across stages):
  filtergraph  x-1-rr.adj + x-1-rr.fa   -> x-2.adj (+ x-1-rr.path)         `abyss-filtergraph --adj -kK -g x-2.adj1 ...`
  PopBubbles   x-2.fa + x-2.adj         -> x-2.path, x-3.adj               `PopBubbles --adj -j1 -kK -p0.9 -g x-3.adj ...`
  MergePaths   x-3.fa.fai x-4.fa.fai x-4.path1 -> x-4.path2                `MergePaths -j1 -kK -s1000 -o x-4.path2 - x-4.path1`
  PathOverlap  x-4.adj + x-4.path2      -> x-4.path3                       `PathOverlap --assemble -kK x-4.adj x-4.path2`
  PathConsensus#1 x-3.fa x-4.adj x-4.path3 -> x-5.path, x-5.fa, x-5.adj
  abyss-scaffold x-6.adj + pe1-6.dist.dot -> x-6.path, x-6.path.dot        `abyss-scaffold -kK -s100-5000 -n15-20 -g x-6.path.dot ...`
  PathConsensus#2 x-6.fa x-6.adj x-6.path -> x-7.path, x-7.fa, x-7.adj
plus `cmds`: the recipe lines of abyss-pe for these tools (the arguments the tests use) and `stage1`: the ABYSS output x-1.fa.
With a third argument (abyss_assembler_real_oracle.jsonl.gz) the 36 `pe` libraries of that corpus (24 single-end, 12 paired; reads are stored there) are replayed too (kind `pipe_replay`): the 4 libraries whose
final unitigs differ from the ABYSS output (cases 4, 8, 14, 27) are the ones with a non-empty `x-2.path` (PopBubbles).
Usage: python3 -I abyss_pipeline_real_oracle.py OUT.jsonl [N=40] [abyss_assembler_real_oracle.jsonl.gz]   (needs apt abyss 2.3.7, mpirun; as root export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1). Seeds are fixed."""
import json, os, random, re, shutil, subprocess, sys, tempfile

rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
FILES = ['x-1.fa', 'x-1.adj', 'x-1-rr.path', 'x-2.adj1', 'x-2.fa', 'x-2.adj', 'x-2.path', 'x-3.adj', 'x-3.fa', 'x-3.fa.fai', 'x-4.fa', 'x-4.fa.fai', 'x-4.adj', 'x-4.path1', 'x-4.path2', 'x-4.path3',
         'x-5.path', 'x-5.fa', 'x-5.adj', 'x-6.fa', 'x-6.adj', 'x-6.path', 'x-6.path.dot', 'pe1-6.dist.dot', 'x-7.path', 'x-7.fa', 'x-7.adj', 'x-8.fa']
TOOLS = ('abyss-stack-size', 'ABYSS', 'AdjList', 'abyss-filtergraph', 'MergeContigs', 'PopBubbles', 'SimpleGraph', 'MergePaths', 'PathOverlap', 'PathConsensus', 'abyss-scaffold', 'Overlap')


def gen_genome(rng, L):
    G = [rng.choice('ACGT') for _ in range(L)]
    for _ in range(rng.randint(2, 5)):
        r = rng.randint(30, 280); a = rng.randrange(0, L - r)
        for _ in range(rng.randint(1, 3)):
            b = rng.randrange(0, L - r)
            copy = list(G[a:a + r])
            if rng.random() < .5:                     # a diverged copy (bubbles)
                for _ in range(rng.randint(1, 3)):
                    p = rng.randrange(r); copy[p] = rng.choice([c for c in 'ACGT' if c != copy[p]])
            if rng.random() < .3: copy = list(rc(''.join(copy)))
            G[b:b + r] = copy
    return ''.join(G)


def main():
    out = sys.argv[1]; n = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    env = dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT='1', OMPI_ALLOW_RUN_AS_ROOT_CONFIRM='1')
    ver = subprocess.run(['/usr/lib/abyss/MergePaths', '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    rows = []; failed = 0
    for ci in range(n):
        rng = random.Random(2306000 + ci)
        k = rng.choice([21, 25, 31])
        G = gen_genome(rng, rng.randint(2500, 6000))
        rl = rng.randint(max(50, k + 15), 100)
        errs = rng.choice([0, 0, 0.002, 0.005])
        mut = lambda r: ''.join(rng.choice([c for c in 'ACGT' if c != x]) if errs and rng.random() < errs else x for x in r)
        ins = rng.randint(250, 500)
        step = rng.randint(2, 4)
        td = tempfile.mkdtemp()
        try:
            r1, r2 = [], []
            for i in range(0, len(G) - ins - 12, step):
                frag = G[i:i + ins + rng.randint(-10, 10)]
                if len(frag) < rl: continue
                a, b = mut(frag[:rl]), mut(rc(frag)[:rl])
                if rng.random() < .5: a, b = b, a
                r1.append(a); r2.append(b)
            with open(os.path.join(td, 'p1.fa'), 'w') as f1, open(os.path.join(td, 'p2.fa'), 'w') as f2:
                for i, (a, b) in enumerate(zip(r1, r2)):
                    f1.write('>q%d/1\n%s\n' % (i, a)); f2.write('>q%d/2\n%s\n' % (i, b))
            p = subprocess.run(['abyss-pe', '-C', td, 'name=x', 'k=%d' % k, 'np=1', 'lib=pe1', 'pe1=p1.fa p2.fa', 'graph=adj', 'scaffolds'], capture_output=True, text=True, env=env)
            if p.returncode != 0: failed += 1; continue
            row = {'kind': 'pipe', 'case': ci, 'k': k, 'paired': True}
            for f in FILES:
                path = os.path.join(td, f)
                row[f] = open(path).read() if os.path.exists(path) else None
            lines = (p.stdout + p.stderr).splitlines()
            cmds = []
            for i, l in enumerate(lines):
                if l.split(' ')[0] in TOOLS or l.startswith('cat x-'):
                    c = l
                    while c.endswith('\\') and i + 1 < len(lines):
                        i += 1; c = c[:-1] + lines[i].strip()
                    cmds.append(c)
            row['cmds'] = cmds
            row['binary'] = ver
            rows.append(row)
        finally:
            shutil.rmtree(td, ignore_errors=True)
    if len(sys.argv) > 3:
        import gzip
        old = [json.loads(l) for l in gzip.open(sys.argv[3], 'rt')]
        for r in old:
            if r.get('kind') != 'pe': continue
            td = tempfile.mkdtemp()
            try:
                if r['paired']:
                    with open(os.path.join(td, 'p1.fa'), 'w') as f1, open(os.path.join(td, 'p2.fa'), 'w') as f2:
                        for i, (a, b) in enumerate(zip(r['reads']['p1'], r['reads']['p2'])):
                            f1.write('>q%d/1\n%s\n' % (i, a)); f2.write('>q%d/2\n%s\n' % (i, b))
                    cmd = ['abyss-pe', '-C', td, 'name=x', 'k=%d' % r['k'], 'np=1', 'lib=pe1', 'pe1=p1.fa p2.fa', 'graph=adj', 'scaffolds']
                else:
                    with open(os.path.join(td, 'lib.fa'), 'w') as f:
                        for i, x in enumerate(r['reads']): f.write('>r%d\n%s\n' % (i, x))
                    cmd = ['abyss-pe', '-C', td, 'name=x', 'k=%d' % r['k'], 'np=1', 'in=lib.fa', 'graph=adj', 'unitigs']
                p = subprocess.run(cmd, capture_output=True, text=True, env=env)
                if p.returncode != 0: failed += 1; continue
                row = {'kind': 'pipe_replay', 'case': r['case'], 'k': r['k'], 'paired': r['paired'], 'unitigs_differ': r['stage1'] != r['unitigs']}
                for fl in FILES:
                    path = os.path.join(td, fl)
                    row[fl] = open(path).read() if os.path.exists(path) else None
                row['binary'] = ver
                rows.append(row)
            finally:
                shutil.rmtree(td, ignore_errors=True)
    with open(out, 'w') as f:
        for r in rows: f.write(json.dumps(r) + '\n')
    nonempty = {key: sum(1 for r in rows if r.get(key)) for key in ('x-4.path1', 'x-4.path2', 'x-5.path', 'x-6.path', 'x-7.path', 'x-2.path')}
    print('rows', len(rows), 'failed', failed, 'non-empty stage files', nonempty, file=sys.stderr)


if __name__ == '__main__':
    main()
