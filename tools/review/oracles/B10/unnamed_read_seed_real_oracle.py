#!/usr/bin/env python3
"""A22b-1 / A22b-4 / A22b-5 (B10 P31): outputs of the installed real tools for unnamed reads, FASTQ sga filter and delta-filter.

bowtie2 (2.5.2, -p 1): reads given with -r (no names) on references with repeated units; pat.cpp names an unnamed read by its 0-based
ordinal before genRandSeed, both mates of a pair by the pair ordinal. One JSON row per reference: POS / MAPQ / reverse flag / ZS of the
primary record of every read, and of both mates of every pair. Writes unnamed_read_seed_real_oracle.jsonl(.gz) next to the test data.
Also prints the sga 0.10.15 filter output for a mixed FASTQ / FASTA file and delta-filter -u on an alignment past the declared length.

Usage: unnamed_read_seed_real_oracle.py OUT.jsonl.gz
"""
import gzip, json, os, random, subprocess, sys, tempfile


def rc(s):
    return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))


def sam(args, cwd):
    out = subprocess.run(args, cwd=cwd, capture_output=True, text=True, check=True).stdout
    return [line.split('\t') for line in out.splitlines() if not line.startswith('@')]


def record(f):
    tags = dict((t.split(':', 2)[0], t.split(':', 2)[2]) for t in f[11:])
    flag = int(f[1])
    if flag & 4:
        return None
    return [int(f[3]) - 1, int(f[4]), 1 if flag & 16 else 0, int(tags['ZS'])]


def case(seed, tmp):
    r = random.Random(seed)
    rnd = lambda n: ''.join(r.choice('ACGT') for _ in range(n))
    unit, other = rnd(r.randrange(120, 200)), rnd(r.randrange(120, 200))
    ref = rnd(r.randrange(80, 200))
    for _ in range(r.randrange(2, 7)):
        ref += unit + rnd(r.randrange(20, 90)) + other + rnd(r.randrange(250, 400))

    def noisy(s):
        s = list(s)
        if r.random() < 0.3:
            s[r.randrange(len(s))] = r.choice('ACGT')
        return ''.join(s)

    def piece(u):
        n = r.randrange(30, min(100, len(u)))
        p = r.randrange(len(u) - n)
        return noisy(u[p:p + n])

    reads = [piece(unit) for _ in range(12)]
    reads = [rc(s) if r.random() < 0.5 else s for s in reads]
    pairs = [(piece(unit), rc(piece(other))) for _ in range(6)]
    open(os.path.join(tmp, 'r.fa'), 'w').write('>r\n' + ref + '\n')
    subprocess.run(['bowtie2-build', 'r.fa', 'idx'], cwd=tmp, capture_output=True, check=True)
    for name, seqs in (('u', reads), ('m1', [a for a, _ in pairs]), ('m2', [b for _, b in pairs])):
        open(os.path.join(tmp, name), 'w').write(''.join(s + '\n' for s in seqs))
    base = ['bowtie2', '-p', '1', '-x', 'idx', '-r', '--show-rand-seed']
    single = [record(f) for f in sam(base + ['-U', 'u'], tmp)]
    paired = [record(f) for f in sam(base + ['-1', 'm1', '-2', 'm2'], tmp)]
    return {'seed': seed, 'reference': ref, 'reads': reads, 'single': single, 'pairs': pairs, 'paired': paired}


def others(tmp):
    open(os.path.join(tmp, 't.fq'), 'w').write(
        '@r1 first read\nacgtacgtaggctagctagcatcgatcgatgcatgctagcatgc\n+r1\nIIIIIHHHHHGGGGGFFFFFEEEEEDDDDDCCCCCBBBBB!#5?\n'
        '>r2 fasta record\nTTGCATGCATGCAAGCATCGATCGGATCGATCGTAGC\n'
        '@r3\nACGTACGTAGGCTAGCTAGCATCGATCGATGCATGCTAGCATGC\n+\n' + '!' * 44 + '\n@r4\nGCTAGCTAGCATCGATCGATG\n+\n@@@@@IIIIIIIIIIIIIIII\n')
    subprocess.run(['sga', 'index', 't.fq'], cwd=tmp, capture_output=True, check=True)
    subprocess.run(['sga', 'filter', '--no-kmer-check', 't.fq'], cwd=tmp, capture_output=True, check=True)
    print('== sga pass\n' + open(os.path.join(tmp, 't.filter.pass.fa')).read() + '== sga discard\n' + open(os.path.join(tmp, 't.discard.fa')).read())
    open(os.path.join(tmp, 'x.delta'), 'w').write('/a /b\nNUCMER\n>r q 21 12\n5 100 1 96 0 0 0\n0\n')
    for flags in (['-u', '0.1'], ['-1']):
        p = subprocess.run(['delta-filter'] + flags + ['x.delta'], cwd=tmp, capture_output=True)
        print('== delta-filter', ' '.join(flags), 'returncode', p.returncode)


def main():
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        for seed in range(40):
            rows.append(case(seed, tmp))
        others(tmp)
    with gzip.GzipFile(sys.argv[1], 'wb', mtime=0) as out:
        out.write(''.join(json.dumps(row, separators=(',', ':')) + '\n' for row in rows).encode())
    print('rows', len(rows), 'aligned single', sum(x is not None for row in rows for x in row['single']),
          'aligned mates', sum(x is not None for row in rows for x in row['paired']))


if __name__ == '__main__':
    main()
