#!/usr/bin/env python3
"""Rebuilds TestData/Epigenetics/bismark_bam2nuc_oracle.tsv.gz (B15 R5-A2.3): `bam2nuc` v0.24.2 (perl, unmodified, black box; needs samtools) on the BAM of each SAM of bismark_main_oracle.py,
and its genomic_nucleotide_frequencies.txt. Rows: run <TAB> file <TAB> line number <TAB> text.
usage: bismark_bam2nuc_oracle.py WORKDIR [TESTDATA_DIR]   (WORKDIR of bismark_main_oracle.py)
"""
import glob, gzip, os, shutil, subprocess, sys

W = os.path.abspath(sys.argv[1])
TD = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.abspath(os.path.join(os.path.dirname(__file__), '../../../../tests/Seqeron/Seqeron.Genomics.Tests/TestData/Epigenetics'))
out = ['#oracle: Bismark v0.24.2 bam2nuc (perl) on the BAM of each run of bismark_main_oracle.tsv.gz. Columns: run, file (stats = *.nucleotide_stats.txt, genome = genomic_nucleotide_frequencies.txt), line number, text.']
genome = os.path.join(W, 'genome')
for run in ['se_d', 'se_nd', 'se_pb', 'se_nd_local', 'pe_d', 'pe_nd', 'pe_pb', 'pe_nd_local']:
    sam = glob.glob(os.path.join(W, 'out_' + run, '*.sam'))[0]
    d = os.path.join(W, 'nuc_' + run); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    bam = os.path.join(d, os.path.basename(sam)[:-3] + 'bam')
    subprocess.run(['samtools', 'view', '-b', '-o', bam, sam], check=True)
    r = subprocess.run(['bam2nuc', '--genome_folder', genome + '/', '--dir', d, bam], capture_output=True, text=True, cwd=W)
    if r.returncode: raise RuntimeError(r.stderr[-2000:])
    for kind, fn in (('stats', glob.glob(os.path.join(d, '*.nucleotide_stats.txt'))[0]), ('genome', os.path.join(genome, 'genomic_nucleotide_frequencies.txt'))):
        for i, line in enumerate(open(fn).read().split('\n')[:-1], 1):
            out.append('%s\t%s\t%d\t%s' % (run, kind, i, line))
with gzip.GzipFile(os.path.join(TD, 'bismark_bam2nuc_oracle.tsv.gz'), 'wb', mtime=0) as z:
    z.write(('\n'.join(out) + '\n').encode())
print(len(out), 'rows')
