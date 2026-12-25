#!/usr/bin/env python3
"""Real-binary oracle for the abyss-pe items of R29a (apt `abyss` 2.3.7, `bwa` 0.7.17, `bowtie2` 2.5.2).

Rows of kind "pe" are one real `abyss-pe -C DIR name=x j=1 ... lib=pe1 pe1="p1 p2" [se=..] scaffolds scaffolds-graph stats` with `K=` (abyss-paired-dbg, or with np=1
`mpirun -np 1 abyss-paired-dbg-mpi` and `AdjList -K`) or `aligner=` bwa, bwamem, map-ssq, bwasw, bowtie2; the reads ([header line, bases, quality]) and every output file.
`aligner=bowtie2`: the shipped wrapper runs `bowtie2-align INDEX READS`, which is not installed by the Debian package and whose positional form bowtie2 2.5 refuses;
a shim of that name on PATH runs `bowtie2 --local -x INDEX -U READS` instead (the only change).
Rows of kind "sam" are one `bwa aln | bwa samse` or `bowtie2 --local` run of reads against several contigs (repeats, indels, N, contig ends): the first 11 SAM columns.
Usage: python3 -I abyss_r29a_real_oracle.py OUT.jsonl   (as root export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1). Seeds are fixed."""
import glob, gzip, json, os, random, shutil, subprocess, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from abyss_pe_real_oracle import library, library2  # noqa: E402

rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))


def pe_case(mode, ci, seed):
    rng = random.Random(seed * 7919 + ci)
    params, r1, r2, se = (library if ci % 2 else library2)(ci, seed)
    params = dict(params)
    if params.get('graph') == 'asqg':
        params['graph'] = 'gfa2'
    for x in ('a', 'b', 'p', 'd', 'G', 'e', 'E', 'c', 't', 'kc', 'm'):
        params.pop(x, None)
    if mode in ('K', 'Knp'):
        if rng.random() < .85:
            params.pop('ss', None)
        k = params['k']
        if rng.random() < .25:
            k -= k % 2
            params['k'] = k
            params['K'] = k // 2
        else:
            params['K'] = rng.randint(max(2, k // 5), k // 2)
        if mode == 'Knp':
            params['np'] = 1
        if rng.random() < .1:
            params['t'] = rng.choice([0, 10, 100])
        if rng.random() < .1:
            params['kc'] = rng.choice([2, 3])
    else:
        params['aligner'] = mode
        params.pop('ss', None)
    fq = mode == 'bowtie2' or (mode in ('bwa', 'bwamem', 'map-ssq') and rng.random() < .5)
    casava = mode in ('bwa', 'bwamem', 'bowtie2', 'map-ssq') and rng.random() < .5
    qual = lambda s: ''.join(chr(33 + rng.choice([2, 10, 20, 30, 40, 40, 40, 40])) for _ in s) if fq else None
    files = []
    for j, rs in enumerate((r1, r2)):
        files.append([['q%d/%d' % (i, j + 1) + (' %d:%s:0:ACG' % (j + 1, 'Y' if rng.random() < .04 else 'N') if casava else ''), s, qual(s)] for i, s in enumerate(rs)])
    return params, files[0], files[1], se


def write(path, reads):
    with open(path, 'w') as f:
        f.write(''.join('@%s\n%s\n+\n%s\n' % tuple(r) if r[2] is not None else '>%s\n%s\n' % (r[0], r[1]) for r in reads))


def pe_row(mode, ci, seed, env):
    params, p1, p2, se = pe_case(mode, ci, seed)
    td = tempfile.mkdtemp()
    try:
        ext = 'fq' if p1[0][2] is not None else 'fa'
        write(os.path.join(td, 'p1.' + ext), p1)
        write(os.path.join(td, 'p2.' + ext), p2)
        extra = []
        if se:
            write(os.path.join(td, 'se.fa'), [['s%d' % i, s, None] for i, s in enumerate(se)])
            extra = ['se=se.fa']
        cmd = ['abyss-pe', '-C', td, 'name=x', 'j=1', 'lib=pe1', 'pe1=p1.%s p2.%s' % (ext, ext)] + extra + ['%s=%s' % kv for kv in params.items()]
        p = subprocess.run(cmd + ['scaffolds', 'scaffolds-graph', 'stats'], capture_output=True, text=True, env=env, timeout=600)
        files = {}
        skip = ('.sam.gz', '.html', '.amb', '.ann', '.bwt', '.pac', '.sa', '.bt2')
        for path in sorted(glob.glob(os.path.join(td, '*'))):
            name = os.path.basename(path)
            if name.startswith(('p1.', 'p2.', 'se.')) or name.endswith(skip) or os.path.islink(path):
                continue
            files[name] = open(path).read()
        return {'kind': 'pe', 'mode': mode, 'seed': seed, 'case': ci, 'params': params, 'p1': p1, 'p2': p2, 'se': se, 'exit': p.returncode,
                'files': files if p.returncode == 0 else {}}
    finally:
        shutil.rmtree(td, ignore_errors=True)


def sam_case(ci, seed):
    rng = random.Random(seed * 1000 + ci)
    L = rng.randint(800, 6000)
    G = [rng.choice('ACGT') for _ in range(L)]
    for _ in range(rng.randint(0, 6)):
        r = rng.randint(20, 300); a = rng.randrange(L - r); b = rng.randrange(L - r); c = G[a:a + r]
        for _ in range(rng.choice([0, 0, 1, 3])):
            c[rng.randrange(r)] = rng.choice('ACGT')
        if rng.random() < .3:
            c = list(rc(''.join(c)))
        G[b:b + r] = c
    if rng.random() < .3:
        u = ''.join(rng.choice('ACGT') for _ in range(rng.randint(1, 12))); t = u * rng.randint(4, 30); b = rng.randrange(max(1, L - len(t))); G[b:b + len(t)] = list(t)
    G = ''.join(G)
    cuts = sorted(rng.sample(range(100, len(G) - 100), rng.randint(0, 5)))
    contigs = [G[a:b] for a, b in zip([0] + cuts, cuts + [len(G)])]
    contigs = [c if rng.random() < .7 else rc(c) for c in contigs]
    if rng.random() < .2:
        i = rng.randrange(len(contigs)); c = list(contigs[i]); p = rng.randrange(len(c)); c[p:p + rng.randint(1, 20)] = 'N' * rng.randint(1, 20); contigs[i] = ''.join(c)
    rl = rng.choice([rng.randint(36, 110), rng.randint(20, 40), 100, rng.randint(100, 160)])
    errs = rng.choice([0, 0.005, 0.02, 0.05]); indel = rng.choice([0, 0, 0.003, 0.01])
    reads = []
    for n in range(rng.randint(100, 250)):
        l = rl if rng.random() < .8 else rng.randint(16, rl)
        p = rng.randrange(-10, len(G) - 10)
        s = list(G[max(0, p):p + l + 8])
        i = 0
        while i < len(s):
            if rng.random() < errs:
                s[i] = rng.choice('ACGT')
            if rng.random() < indel:
                if rng.random() < .5:
                    del s[i:i + rng.randint(1, 5)]
                else:
                    s[i:i] = [rng.choice('ACGT') for _ in range(rng.randint(1, 5))]
            i += 1
        s = ''.join(s[:l])
        if rng.random() < .05:
            s = list(s); s[rng.randrange(len(s))] = 'N'; s = ''.join(s)
        if rng.random() < .05:
            s = ''.join(rng.choice('ACGT') for _ in range(l))
        if rng.random() < .1:
            s = s[:l // 2] + ''.join(rng.choice('ACGT') for _ in range(l - l // 2))
        if rng.random() < .5:
            s = rc(s)
        q = ''.join(chr(33 + rng.choice([2, 10, 20, 30, 37, 40, 40, 40])) for _ in s)
        reads.append(['r%d/%d' % (n, 1 + n % 2), s, q])
    return contigs, reads


def sam_row(tool, ci, seed):
    contigs, reads = sam_case(ci, seed)
    if tool == 'bwa' and ci % 2:
        reads = [[n, s, None] for n, s, _ in reads]
    elif tool == 'bowtie2' and ci % 2:
        reads = [[n + ' 1:N:0:ACG', s, q] for n, s, q in reads]
    td = tempfile.mkdtemp()
    try:
        t = os.path.join(td, 't.fa')
        with open(t, 'w') as f:
            f.write(''.join('>%d\n%s\n' % (i, c) for i, c in enumerate(contigs)))
        rf = os.path.join(td, 'r')
        write(rf, reads)
        q = dict(capture_output=True, text=True, check=True)
        if tool == 'bwa':
            subprocess.run(['bwa', 'index', '-a', 'bwtsw', t], **q)
            with open(rf + '.sai', 'wb') as f:
                subprocess.run(['bwa', 'aln', t, rf], stdout=f, stderr=subprocess.DEVNULL, check=True)
            out = subprocess.run(['bwa', 'samse', t, rf + '.sai', rf], **q).stdout
        else:
            subprocess.run(['bowtie2-build', t, t], **q)
            out = subprocess.run(['bowtie2', '--local', '-x', t, '-U', rf], **q).stdout
        sam = ['\t'.join(l.split('\t')[:11]) for l in out.splitlines() if not l.startswith('@')]
        return {'kind': 'sam', 'tool': tool, 'seed': seed, 'case': ci, 'contigs': contigs, 'reads': reads, 'sam': sam}
    finally:
        shutil.rmtree(td, ignore_errors=True)


def main():
    out = sys.argv[1]
    shim = tempfile.mkdtemp()
    with open(os.path.join(shim, 'bowtie2-align'), 'w') as f:
        f.write('#!/bin/sh\n# bowtie2-align --local -pN INDEX READS\nexec /usr/bin/bowtie2 --local "$2" -x "$3" -U "$4"\n')
    os.chmod(os.path.join(shim, 'bowtie2-align'), 0o755)
    env = dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT='1', OMPI_ALLOW_RUN_AS_ROOT_CONFIRM='1', PATH=shim + ':' + os.environ['PATH'])
    rows = []
    try:
        # (mode, seed, candidates, successful rows kept, failing rows kept): the smallest rows are kept
        for mode, seed, n, good, bad in (('K', 1000, 30, 12, 3), ('Knp', 2000, 30, 10, 2), ('bwa', 5000, 24, 8, 1), ('bowtie2', 7000, 24, 8, 1),
                                         ('bwamem', 5000, 12, 4, 0), ('map-ssq', 5000, 8, 2, 0), ('bwasw', 5000, 8, 0, 3)):
            cand = [pe_row(mode, ci, seed, env) for ci in range(n)]
            size = lambda r: len(gzip.compress(json.dumps(r).encode(), 9, mtime=0))
            ok = sorted((r for r in cand if r['exit'] == 0), key=size)[:good]
            failed = sorted((r for r in cand if r['exit'] != 0), key=size)[:bad]
            print(mode, 'kept', len(ok), '+', len(failed), 'of', n, file=sys.stderr)
            rows += sorted(ok + failed, key=lambda r: r['case'])
        for tool, seed, cases in (('bwa', 1, (0, 1, 2, 3)), ('bowtie2', 11, (0, 7, 10, 11)), ('bowtie2', 1, (26,))):
            rows += [sam_row(tool, ci, seed) for ci in cases]
    finally:
        shutil.rmtree(shim, ignore_errors=True)
    with open(out, 'w') as f:
        f.write(''.join(json.dumps(r) + '\n' for r in rows))


if __name__ == '__main__':
    main()
