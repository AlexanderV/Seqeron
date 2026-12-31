#!/usr/bin/env python3
"""Rebuilds TestData/Epigenetics/bismark_slam_oracle.tsv.gz and the read files bismark_slam_*.fq / bismark_icpc_*.fq (B15 R6-A3.4): the unmodified `bismark` v0.24.2 perl script (black box) + bowtie2 2.5.2
with --slam (SLAM-seq: T->C / A->G in-silico conversion, `methylation_call_slam`) and --icpc (read identifiers truncated at the first space or tab), and `bismark_methylation_extractor` on the SAM files of the --slam runs.

Genome: bismark_aligner_genome.fa of TestData/Epigenetics, prepared with `bismark_genome_preparation --slam` for the --slam runs and normally for the --icpc (bisulfite) runs. The read files are simulated here
(seed 20261230): single-end reads and read pairs from both strands of the genome, a conversion of the read's own T (T->C, "slam" files) or C (C->T, "icpc" files), some A->G / G->A reads (the library types
other than directional), mismatches and small indels, FASTQ names with a comment after a space (every 3rd read) or a tab (every 7th).

usage: bismark_slam_oracle.py WORKDIR [TESTDATA_DIR]      (perl, bowtie2, samtools, bismark, bismark_genome_preparation, bismark_methylation_extractor and a no-op `sleep` on PATH)
Rows: run <TAB> kind <TAB> line number <TAB> text, kind = sam | report | ext:<file> (extractor files; --gzip not used).
"""
import gzip, os, random, shutil, subprocess, sys

W = os.path.abspath(sys.argv[1])
TD = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.abspath(os.path.join(os.path.dirname(__file__), '../../../../tests/Seqeron/Seqeron.Genomics.Tests/TestData/Epigenetics'))
os.makedirs(W, exist_ok=True)
rnd = random.Random(20261230)


def sh(cmd, cwd=W):
    r = subprocess.run(cmd, shell=True, cwd=cwd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError('%s\n%s%s' % (cmd, r.stdout[-2000:], r.stderr[-2000:]))
    return r


chroms, name = {}, None
for line in open(os.path.join(TD, 'bismark_aligner_genome.fa')):
    line = line.strip()
    if line.startswith('>'):
        name = line[1:].split()[0]; chroms[name] = []
    elif line:
        chroms[name].append(line.upper())
chroms = {k: ''.join(v) for k, v in chroms.items()}
COMP = str.maketrans('ACGT', 'TGCA')
OTHER = {'TC': 'AG', 'AG': 'TC', 'CT': 'GA', 'GA': 'CT'}  # the conversion of the other strand's read


def revcomp(s):
    return s.translate(COMP)[::-1]


def convert(seq, kind, rate):
    """kind 'TC': T->C, 'AG': A->G, 'CT': C->T, 'GA': G->A with probability rate per base."""
    a, b = kind[0], kind[1]
    return ''.join(b if (ch == a and rnd.random() < rate) else ch for ch in seq)


def damage(seq):
    out = []
    for ch in seq:
        r = rnd.random()
        if r < 0.008:
            out.append(rnd.choice('ACGT'))
        else:
            out.append(ch)
    s = ''.join(out)
    if rnd.random() < 0.05 and len(s) > 30:
        i = rnd.randint(10, len(s) - 10)
        s = s[:i] + (s[i + 1:] if rnd.random() < 0.5 else rnd.choice('ACGT') + s[i:])
    return s


def qual(n):
    return ''.join(chr(33 + rnd.choice([20, 30, 35, 38, 40, 40, 40])) for _ in range(n))


def label(i, prefix, comment_every=3, tab_every=7):
    n = '%s%04d' % (prefix, i)
    if i % tab_every == 0:
        return n + '\tBC:Z:ACGT'
    if i % comment_every == 0:
        return n + ' 1:N:0:ACGT'
    return n


def fastq(path, records):
    with open(path, 'w') as f:
        for n, s, q in records:
            f.write('@%s\n%s\n+\n%s\n' % (n, s, q))


def make_se(prefix, conv):
    recs = []
    for i in range(1, 221):
        c = rnd.choice(list(chroms)); g = chroms[c]
        L = rnd.choice([36, 50, 75, 100]); s = rnd.randint(0, len(g) - L)
        seq = g[s:s + L]
        if rnd.random() < 0.5: seq = revcomp(seq)
        kind = conv if rnd.random() < 0.65 else OTHER[conv]  # the other conversion: G->A / A->G reads for the non-directional and PBAT runs
        seq = damage(convert(seq, kind, 0.85 if conv == 'CT' else 0.2))
        recs.append((label(i, prefix), seq, qual(len(seq))))
    return recs


def make_pe(prefix, conv):
    r1s, r2s = [], []
    for i in range(1, 181):
        c = rnd.choice(list(chroms)); g = chroms[c]
        F = rnd.randint(130, 350); L1 = rnd.choice([36, 50, 75]); L2 = rnd.choice([36, 50, 75])
        s = rnd.randint(0, len(g) - F); frag = g[s:s + F]
        top = rnd.random() < 0.5
        a = frag[:L1] if top else revcomp(frag[-L1:])
        b = revcomp(frag[-L2:]) if top else frag[:L2]
        kind = conv if rnd.random() < 0.65 else OTHER[conv]
        rate = 0.85 if conv == 'CT' else 0.2
        r1 = damage(convert(a, kind, rate)); r2 = damage(convert(b, OTHER[kind], rate))
        n = label(i, prefix)
        r1s.append((n, r1, qual(len(r1)))); r2s.append((n, r2, qual(len(r2))))
    return r1s, r2s


fastq(os.path.join(TD, 'bismark_slam_reads.fq'), make_se('s', 'TC'))
a, b = make_pe('sp', 'TC'); fastq(os.path.join(TD, 'bismark_slam_pairs_1.fq'), a); fastq(os.path.join(TD, 'bismark_slam_pairs_2.fq'), b)
fastq(os.path.join(TD, 'bismark_icpc_reads.fq'), make_se('i', 'CT'))
a, b = make_pe('ip', 'CT'); fastq(os.path.join(TD, 'bismark_icpc_pairs_1.fq'), a); fastq(os.path.join(TD, 'bismark_icpc_pairs_2.fq'), b)

for g in ('genome', 'genome_slam'):
    os.makedirs(os.path.join(W, g), exist_ok=True)
    shutil.copy(os.path.join(TD, 'bismark_aligner_genome.fa'), os.path.join(W, g, 'g.fa'))
if not os.path.exists(os.path.join(W, 'genome', 'Bisulfite_Genome')): sh('bismark_genome_preparation --bowtie2 genome')
if not os.path.exists(os.path.join(W, 'genome_slam', 'Bisulfite_Genome')): sh('bismark_genome_preparation --bowtie2 --slam genome_slam')
for fn in ('bismark_slam_reads.fq', 'bismark_slam_pairs_1.fq', 'bismark_slam_pairs_2.fq', 'bismark_icpc_reads.fq', 'bismark_icpc_pairs_1.fq', 'bismark_icpc_pairs_2.fq'):
    shutil.copy(os.path.join(TD, fn), os.path.join(W, fn))

# name, genome folder, paired, files, bismark arguments
RUNS = [
    ('slam_se_d', 'genome_slam', False, 'bismark_slam_reads.fq', '--slam'),
    ('slam_se_nd', 'genome_slam', False, 'bismark_slam_reads.fq', '--slam --non_directional'),
    ('slam_se_pb', 'genome_slam', False, 'bismark_slam_reads.fq', '--slam --pbat'),
    ('slam_se_nd_local', 'genome_slam', False, 'bismark_slam_reads.fq', '--slam --non_directional --local'),
    ('slam_se_icpc', 'genome_slam', False, 'bismark_slam_reads.fq', '--slam --non_directional --icpc'),
    ('slam_pe_d', 'genome_slam', True, 'bismark_slam_pairs', '--slam'),
    ('slam_pe_nd', 'genome_slam', True, 'bismark_slam_pairs', '--slam --non_directional'),
    ('slam_pe_pb', 'genome_slam', True, 'bismark_slam_pairs', '--slam --pbat'),
    ('slam_pe_icpc', 'genome_slam', True, 'bismark_slam_pairs', '--slam --non_directional --icpc'),
    ('icpc_se_d', 'genome', False, 'bismark_icpc_reads.fq', '--icpc'),
    ('icpc_se_nd', 'genome', False, 'bismark_icpc_reads.fq', '--non_directional --icpc'),
    ('icpc_se_off', 'genome', False, 'bismark_icpc_reads.fq', '--non_directional'),
    ('icpc_pe_nd', 'genome', True, 'bismark_icpc_pairs', '--non_directional --icpc'),
    ('icpc_pe_off', 'genome', True, 'bismark_icpc_pairs', '--non_directional'),
]
EXT = {'default': '', 'ign': '--ignore 3 --ignore_3prime 2', 'compmerge': '--comprehensive --merge_non_CpG'}
out = ['#oracle: Bismark v0.24.2 `bismark --bowtie2 --sam` --slam / --icpc (perl script, bowtie2 2.5.2) and bismark_methylation_extractor on the --slam SAM files; reads: bismark_slam_*.fq, bismark_icpc_*.fq.',
       '#columns: run, kind (sam | report | ext:<set>/<file>), 1-based line number, text. The genome folder of the report is written as genome/. Runs: see bismark_slam_oracle.py (RUNS).']
for name, gdir, paired, files, args in RUNS:
    d = os.path.join(W, 'out_' + name); shutil.rmtree(d, ignore_errors=True)
    gabs = os.path.join(W, gdir)
    if paired:
        sh('bismark --bowtie2 --sam %s -o out_%s %s -1 %s_1.fq -2 %s_2.fq' % (args, name, gdir, files, files))
        sam = [f for f in os.listdir(d) if f.endswith('.sam')][0]; rep = [f for f in os.listdir(d) if f.endswith('_PE_report.txt')][0]
    else:
        sh('bismark --bowtie2 --sam %s -o out_%s %s %s' % (args, name, gdir, files))
        sam = [f for f in os.listdir(d) if f.endswith('.sam')][0]; rep = [f for f in os.listdir(d) if f.endswith('_SE_report.txt')][0]
    for kind, fn in (('sam', sam), ('report', rep)):
        for i, line in enumerate(open(os.path.join(d, fn)).read().split('\n')[:-1], 1):
            out.append('%s\t%s\t%d\t%s' % (name, kind, i, line.replace(gabs + '/', 'genome/')))
    if name.startswith('slam_'):
        for set_name, eargs in EXT.items():
            ed = os.path.join(W, 'ext_%s_%s' % (name, set_name)); shutil.rmtree(ed, ignore_errors=True); os.makedirs(ed)
            sh('bismark_methylation_extractor %s %s -o %s %s' % ('-p' if paired else '-s', eargs, ed, os.path.join(d, sam)))
            for fn in sorted(os.listdir(ed)):
                if fn.endswith('.png') or fn == 'log': continue
                for i, line in enumerate(open(os.path.join(ed, fn)).read().split('\n')[:-1], 1):
                    out.append('%s\text:%s/%s\t%d\t%s' % (name, set_name, fn, i, line))
with gzip.GzipFile(os.path.join(TD, 'bismark_slam_oracle.tsv.gz'), 'wb', mtime=0) as z:
    z.write(('\n'.join(out) + '\n').encode())
print(len(out), 'rows')
