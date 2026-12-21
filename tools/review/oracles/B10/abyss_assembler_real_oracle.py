#!/usr/bin/env python3
"""Real-binary oracle for the ABySS 2.3.7 k-mer assembler (R19e, F1740-F1779): apt `abyss` 2.3.7 (`/usr/lib/abyss/ABYSS`, `abyss-pe`).

Rows (JSON lines):
  kind "abyss": generated reads + `ABYSS -k K [-e -E -t -c --kc -b --SS]` contigs (sequence + k-mer coverage, the third header field).
                modes: plain (error-containing reads of a repeat-bearing genome, both strands), n (reads with N), ss (strand-specific, `/1` reads reversed),
                hap (two haplotypes with SNPs/indels at balanced or unbalanced coverage: bubble popping).
  kind "pe":    `abyss-pe name=x k=K in=... np=1 unitigs` (single-end libraries) or `... scaffolds` (paired libraries `lib=pe1`), recording the stage-1 contigs
                (`x-1.fa`, the ABYSS output), the final unitigs (after AdjList/abyss-filtergraph/MergeContigs/PopBubbles/MergeContigs) and, for paired runs,
                the numbered stages `x-3.fa` ... `x-8.fa` and `x-scaffolds.fa`.
Usage: python3 -I abyss_assembler_real_oracle.py OUT.jsonl [N_ABYSS=140] [N_PE_SE=24] [N_PE_PAIRED=12]   (needs apt abyss 2.3.7, mpirun; sets OMPI_ALLOW_RUN_AS_ROOT for the
sandbox root user).  Seeds are fixed, the output is reproducible."""
import json, os, random, re, shutil, subprocess, sys, tempfile

ABYSS = '/usr/lib/abyss/ABYSS'
rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))


def mutate_variants(rng, G):
    H = list(G)
    for _ in range(rng.randint(1, 5)):
        p = rng.randrange(20, len(H) - 20)
        t = rng.random()
        if t < .5:
            H[p] = rng.choice([c for c in 'ACGT' if c != H[p]])
        elif t < .75:
            del H[p:p + rng.randint(1, 3)]
        else:
            H[p:p] = [rng.choice('ACGT') for _ in range(rng.randint(1, 3))]
    return ''.join(H)


def gen_reads(rng, mode, k):
    errs = rng.choice([0, 0.002, 0.005, 0.01, 0.02])
    rl = rng.randint(max(40, k + 10), 90)
    L = rng.randint(200, 900)
    G = [rng.choice('ACGT') for _ in range(L)]
    for _ in range(rng.choice([0, 1, 1, 2])):
        r = rng.randint(12, 45); a = rng.randrange(0, L - r); b = rng.randrange(0, L - r); G[b:b + r] = G[a:a + r]
    G = ''.join(G)
    sources = [(G, rng.randint(1, 4))]
    if mode == 'hap':
        ties = rng.random() < .3
        H = mutate_variants(rng, G)
        sources = [(G, 1 if ties else rng.randint(2, 4)), (H, 1)]
        errs = 0
    reads = []
    nn = 0.001 if mode == 'n' else 0
    for src, depth in sources:
        step = rng.randint(1, 5)
        for _ in range(depth):
            for i in range(0, len(src) - rl + 1, step):
                r = list(src[i:i + rl])
                for j in range(rl):
                    if errs and rng.random() < errs: r[j] = rng.choice([c for c in 'ACGT' if c != r[j]])
                    if nn and rng.random() < nn: r[j] = 'N'
                r = ''.join(r)
                if mode == 'ss': r = rc(r) if len(reads) % 2 == 0 else r
                else: r = r if rng.random() < .5 else rc(r)
                reads.append(r)
    return reads


def read_fasta(path):
    out = []
    if not os.path.exists(path): return out
    hdr = None
    for l in open(path):
        l = l.rstrip('\n')
        if l.startswith('>'): hdr = l[1:].split()
        elif hdr is not None:
            out.append([l, int(hdr[2]) if len(hdr) > 2 and hdr[2].isdigit() else None]); hdr = None
    return out


def run_abyss(td, reads, ids, k, opts, ss):
    path = os.path.join(td, 'r.fa')
    with open(path, 'w') as f:
        for i, r in enumerate(reads): f.write('>%s\n%s\n' % (ids[i], r))
    out = os.path.join(td, 'c.fa')
    if os.path.exists(out): os.remove(out)
    cmd = [ABYSS, '-k%d' % k, '-o', out, path]
    for fl, key in (('-e', 'e'), ('-E', 'E'), ('-t', 't'), ('-c', 'c'), ('-b', 'b')):
        if opts[key] is not None: cmd.insert(2, '%s%s' % (fl, opts[key]))
    if opts['kc']: cmd.insert(2, '--kc=%d' % opts['kc'])
    if ss: cmd.insert(2, '--SS')
    p = subprocess.run(cmd, capture_output=True, text=True)
    st = {}
    for key, pat in (('bubbles', r'Removed (\d+) bubbles'), ('tips', r'Pruned (\d+) tips'), ('eroded', r'Eroded (\d+) tips')):
        m = re.search(pat, p.stdout + p.stderr); st[key] = int(m.group(1)) if m else 0
    return p.returncode, read_fasta(out), st


def abyss_rows(n, rows):
    with tempfile.TemporaryDirectory() as td:
        for ci in range(n):
            rng = random.Random(1900000 + ci)
            mode = ['plain', 'n', 'ss', 'hap', 'hap'][ci % 5]
            k = rng.choice([11, 15, 16, 21, 25, 31, 41, 64])
            reads = gen_reads(rng, mode, k)
            opts = {
                'e': rng.choice([None, None, '0', '1', '2', '3', '5']), 'E': rng.choice([None, None, '0', '1', '2']),
                't': rng.choice([None, None, '0', '1', '5', str(2 * k), '50']), 'c': rng.choice([None, None, '0', '1', '2', '3.5', '5']),
                'kc': rng.choice([0, 0, 0, 2]), 'b': rng.choice([None, None, '0', str(k + 5), str(5 * k), '400'])}
            if mode == 'ss' and rng.random() < .75: opts['E'] = '0'   # SS reads are single-stranded: the default -E1 erodes every k-mer
            ids = ['r%d/%d' % (i, 1 + i % 2) if mode == 'ss' else 'r%d' % i for i in range(len(reads))]
            code, contigs, st = run_abyss(td, reads, ids, k, opts, mode == 'ss')
            rows.append({'kind': 'abyss', 'case': ci, 'mode': mode, 'k': k, **{key: opts[key] for key in ('e', 'E', 't', 'c', 'kc', 'b')},
                         'reads': reads, 'ids': ids if mode == 'ss' else None, 'exit': code, 'contigs': contigs, **st})


def gen_genome(rng, L):
    G = [rng.choice('ACGT') for _ in range(L)]
    for _ in range(rng.choice([1, 2, 3])):
        r = rng.randint(20, 60); a = rng.randrange(0, L - r); b = rng.randrange(0, L - r); G[b:b + r] = G[a:a + r]
    return ''.join(G)


def pe_rows(n_se, n_pe, rows):
    env = dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT='1', OMPI_ALLOW_RUN_AS_ROOT_CONFIRM='1')
    for ci in range(n_se + n_pe):
        paired = ci >= n_se
        rng = random.Random(1950000 + ci)
        k = rng.choice([21, 25, 31])
        G = gen_genome(rng, rng.randint(1200, 3000) if paired else rng.randint(400, 1500))
        rl = rng.randint(max(50, k + 15), 100)
        errs = rng.choice([0, 0, 0.003, 0.006])
        mut = lambda r: ''.join(rng.choice([c for c in 'ACGT' if c != x]) if errs and rng.random() < errs else x for x in r)
        td = tempfile.mkdtemp()
        try:
            if paired:
                r1, r2 = [], []
                ins = rng.randint(250, 400)
                for i in range(0, len(G) - ins, rng.randint(2, 6)):
                    frag = G[i:i + ins + rng.randint(-10, 10)]
                    if len(frag) < rl: continue
                    a, b = mut(frag[:rl]), mut(rc(frag)[:rl])
                    if rng.random() < .5: a, b = b, a
                    r1.append(a); r2.append(b)
                with open(os.path.join(td, 'p1.fa'), 'w') as f1, open(os.path.join(td, 'p2.fa'), 'w') as f2:
                    for i, (a, b) in enumerate(zip(r1, r2)):
                        f1.write('>q%d/1\n%s\n' % (i, a)); f2.write('>q%d/2\n%s\n' % (i, b))
                cmd = ['abyss-pe', '-C', td, 'name=x', 'k=%d' % k, 'np=1', 'lib=pe1', 'pe1=p1.fa p2.fa', 'scaffolds']
                reads = {'p1': r1, 'p2': r2}
            else:
                reads = []
                for _ in range(rng.randint(2, 4)):
                    for i in range(0, len(G) - rl, rng.randint(2, 6)):
                        r = mut(G[i:i + rl]); reads.append(r if rng.random() < .5 else rc(r))
                with open(os.path.join(td, 'lib.fa'), 'w') as f:
                    for i, r in enumerate(reads): f.write('>r%d\n%s\n' % (i, r))
                cmd = ['abyss-pe', '-C', td, 'name=x', 'k=%d' % k, 'np=1', 'in=lib.fa', 'unitigs']
            p = subprocess.run(cmd, capture_output=True, text=True, env=env)
            row = {'kind': 'pe', 'case': ci, 'paired': paired, 'k': k, 'exit': p.returncode, 'reads': reads,
                   'stage1': read_fasta(os.path.join(td, 'x-1.fa')), 'unitigs': read_fasta(os.path.join(td, 'x-unitigs.fa'))}
            if paired:  # x-3 unitigs, x-4 MergePaths/PathOverlap contigs, x-5 / x-6 contigs before scaffolding, x-8 scaffolds
                row['unitigs'] = read_fasta(os.path.join(td, 'x-3.fa'))
                row['stages'] = {str(i): read_fasta(os.path.join(td, 'x-%d.fa' % i)) for i in range(3, 9)}
                row['scaffolds'] = read_fasta(os.path.join(td, 'x-scaffolds.fa'))
            rows.append(row)
        finally:
            shutil.rmtree(td, ignore_errors=True)


def main():
    out = sys.argv[1]
    n_abyss = int(sys.argv[2]) if len(sys.argv) > 2 else 140
    n_se = int(sys.argv[3]) if len(sys.argv) > 3 else 24
    n_pe = int(sys.argv[4]) if len(sys.argv) > 4 else 12
    ver = subprocess.run([ABYSS, '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    rows = []
    abyss_rows(n_abyss, rows)
    pe_rows(n_se, n_pe, rows)
    with open(out, 'w') as f:
        f.write(json.dumps({'kind': 'meta', 'tool': ver, 'abyss': n_abyss, 'pe_se': n_se, 'pe_paired': n_pe}) + '\n')
        for r in rows: f.write(json.dumps(r, separators=(',', ':')) + '\n')
    print('wrote', len(rows), 'rows;', ver)


if __name__ == '__main__':
    main()
