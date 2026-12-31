#!/usr/bin/env python3
"""Real spades.py 3.15.5 (apt, -t 1) rows for B10 R39 (F4700-):
  kind "hmm"  : `--careful --custom-hmms` (default, --sc, --plasmid). spades.py corrects raw_contigs.fasta / raw_scaffolds.fasta (misc/assembled_*.fasta keep the spades-core
                output); gene_clusters.fasta is written by spades-core, before the correction.
  kind "libs" : --trusted-contigs / --untrusted-contigs / --pacbio / --nanopore / --sanger next to the paired reads, with and without --careful and --disable-rr.
Profiles are built with the installed hmmbuild from random families (helpers of spades_hmm_real.py); nothing downloaded is built or run.

usage:  python3 -I spades_r39_careful_libs_real.py OUT.jsonl.gz
"""
import gzip, json, os, random, shutil, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_hmm_real as H

rand, rc, mutate, fasta = H.rand, H.rc, H.mutate, H.fasta


def seqs(path):
    return [s for _, s in fasta(path)] if os.path.exists(path) else None


def haplotypes(r, g, rate):
    return [(g, r.choice([20, 30])), (mutate(r, g, rate), r.choice([8, 12, 18]))]


def pairs(seed, genomes, L, err, circular):
    g = [(x + x[:L * 3], c) for x, c in genomes] if circular else genomes
    return H.reads(seed, g, L, 300, 25, err)


def spades(d, args):
    p = subprocess.run(['spades.py', '--only-assembler', '-t', '1', '-m', '4', '--disable-gzip-output', '-o', d + '/a'] + args, capture_output=True, text=True, timeout=900)
    return p.returncode == 0


def hmm_row(seed, mode, work):
    r = random.Random(seed)
    d = '%s/h_%d' % (work, seed); os.makedirs(d)
    names = r.sample(['AMP', 'AT', 'CStart', 'KS', 'KR', 'TE'], r.randint(2, 3))
    models, anc = H.build_models(seed, d, names)
    open(d + '/models.hmm', 'w').write(models)
    g = rand(r, r.randint(100, 300))
    rep = rand(r, r.randint(80, 200))
    for n in names:
        g += H.gene(r, anc[n]) + (rep if r.random() < 0.3 else rand(r, r.randint(20, 300)))
    g += rand(r, 200)
    r1, r2 = pairs(seed, haplotypes(r, g, r.choice([0.004, 0.008, 0.015])), 75, r.choice([0.005, 0.01, 0.02]), mode == 'plasmid')
    H.write_fastq(d + '/r1.fq', r1); H.write_fastq(d + '/r2.fq', r2)
    flags = {'default': [], 'sc': ['--sc'], 'plasmid': ['--plasmid']}[mode]
    if not spades(d, flags + ['--careful', '--custom-hmms', d + '/models.hmm', '-1', d + '/r1.fq', '-2', d + '/r2.fq']):
        return None
    o = d + '/a'
    last = o + '/K%d' % max(int(x[1:]) for x in os.listdir(o) if x[0] == 'K' and x[1:].isdigit())
    return dict(kind='hmm', name='hmm_%s%d' % (mode, seed), mode=mode, models=models, r1=r1, r2=r2,
                contigs=seqs(o + '/raw_contigs.fasta'), scaffolds=seqs(o + '/raw_scaffolds.fasta'),
                core_contigs=seqs(o + '/misc/assembled_contigs.fasta'), core_scaffolds=seqs(o + '/misc/assembled_scaffolds.fasta'),
                clusters=fasta(last + '/gene_clusters.fasta'))


def long_reads(r, g, coverage, sub, indel):
    out, total = [], 0
    while total < coverage * len(g):
        l = r.randint(600, min(2500, len(g)))
        s = max(0, min(len(g) - l, r.randint(-l // 3, len(g) - l // 2)))
        x = []
        for c in g[s:s + l]:
            u = r.random()
            if u < sub: x.append(r.choice([b for b in 'ACGT' if b != c]))
            elif u < sub + indel: pass
            elif u < sub + 2 * indel: x += [c, r.choice('ACGT')]
            else: x.append(c)
        x = ''.join(x)
        out.append(rc(x) if r.random() < 0.5 else x)
        total += l
    return out


def libs_row(seed, kind, careful, norr, work):
    r = random.Random(seed)
    d = '%s/l_%d' % (work, seed); os.makedirs(d)
    reps = [rand(r, r.randint(150, 400)) for _ in range(2)]
    g = rand(r, r.randint(300, 600))
    for _ in range(r.randint(2, 4)):
        g += r.choice(reps) + rand(r, r.randint(200, 600))
    # holes in the paired coverage that only the libraries span
    cuts, pos = [], 0
    while pos < len(g):
        end = min(len(g), pos + r.randint(500, 1200))
        cuts.append(g[pos:end]); pos = end + (r.randint(20, 90) if r.random() < 0.6 else 0)
    haps = [(c, 25) for c in cuts if len(c) >= 320] + [(mutate(r, c, 0.006), 8) for c in cuts if len(c) >= 320 and r.random() < 0.6]
    r1, r2 = H.reads(seed, haps, 75, 280, 20, r.choice([0.0, 0.005, 0.01]))
    if kind.endswith('contigs'):
        lib = []
        p = 0
        while p < len(g) - 200:
            l = r.randint(300, 900); x = mutate(r, g[p:p + l], r.choice([0.0, 0.002])); lib.append(rc(x) if r.random() < 0.5 else x)
            p += r.randint(200, l)
    else:
        lib = long_reads(r, g, r.randint(3, 7), r.choice([0.0, 0.01]), r.choice([0.0, 0.01]))
    H.write_fastq(d + '/r1.fq', r1); H.write_fastq(d + '/r2.fq', r2)
    open(d + '/lib.fa', 'w').write(''.join('>c%d\n%s\n' % (i, s) for i, s in enumerate(lib)))
    k = r.choice([[21], [33], [21, 33]])
    args = ['-k', ','.join(map(str, k)), '-1', d + '/r1.fq', '-2', d + '/r2.fq', '--' + kind, d + '/lib.fa']
    if careful: args.append('--careful')
    if norr: args.append('--disable-rr')
    if not spades(d, args):
        return None
    o = d + '/a'
    return dict(kind='libs', name='%s%s%s%d' % (kind, '_careful' if careful else '', '_norr' if norr else '', seed), library=kind, careful=careful, disable_rr=norr, k=k,
                r1=r1, r2=r2, lib=lib, contigs=seqs(o + '/contigs.fasta'), core_contigs=seqs(o + '/misc/assembled_contigs.fasta'))


if __name__ == '__main__':
    work = tempfile.mkdtemp(prefix='spades_r39_')
    rows = []
    for mode, base in (('default', 100), ('sc', 200), ('plasmid', 300)):
        got, seed = 0, base
        while got < 4 and seed < base + 60:
            row = hmm_row(seed, mode, work); seed += 1
            if row and row['contigs'] and (row['contigs'] != row['core_contigs'] or row['scaffolds'] != row['core_scaffolds']):
                rows.append(row); got += 1
    seed = 1000
    for kind in ('trusted-contigs', 'untrusted-contigs', 'pacbio', 'nanopore', 'sanger'):
        for careful, norr in ((False, False), (True, False), (False, True), (True, True)):
            row = None
            while row is None:
                row = libs_row(seed, kind, careful, norr, work); seed += 1
            rows.append(row)
    with gzip.GzipFile(sys.argv[1], 'wb', mtime=0) as f:
        for row in rows:
            f.write((json.dumps(row, separators=(',', ':')) + '\n').encode())
    shutil.rmtree(work, ignore_errors=True)
    print(len(rows), 'rows;', sum(1 for x in rows if x['contigs'] != x['core_contigs']), 'with corrected contigs')
