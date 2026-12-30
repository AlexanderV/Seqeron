#!/usr/bin/env python3
"""Rebuilds TestData/Epigenetics/bismark_genome_conversion_oracle.tsv.gz (B15 R5-A2.4): the converted genome FASTA files of `bismark_genome_preparation` v0.24.2 (perl, unmodified, black box; bowtie2-build
indexing runs as part of the script) for (1) the corpus genome (TestData/Epigenetics/bismark_aligner_genome.fa) and (2) an edge-case genome of two files (lower case, IUPAC codes, blank lines, descriptions after the
name, CRLF line ends, a last line without newline), each default (one multi-FASTA per conversion), --single_fasta and --slam.
Rows: genome set, option set, file (CT_conversion/..., GA_conversion/...), line number, text (a \\r is written as <CR>), plus 'totals' rows with the script's C->T / G->A totals.
usage: bismark_genome_conversion_oracle.py WORKDIR [TESTDATA_DIR]    (perl, bismark_genome_preparation, bowtie2-build, a no-op `sleep` on PATH)
"""
import gzip, os, shutil, subprocess, sys

W = os.path.abspath(sys.argv[1])
TD = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.abspath(os.path.join(os.path.dirname(__file__), '../../../../tests/Seqeron/Seqeron.Genomics.Tests/TestData/Epigenetics'))
EDGE = {
    'a.fa': ">chrA description words\r\nACGTacgtNNRYacgtCCGG\r\n\r\nGGccAATTnnKMACGT\r\nTTTTCCCCGGGGAAAA\r\n>chrB\r\nCGCGCGCG\r\nacgtsw",
    'b.fa': ">chrC\tTAB desc\nCCCCCCCCGGGGGGGGAAAATTTT\nacgtacgtacgtacgtacgtacgt\n",
}
SETS = {'default': '', 'single': '--single_fasta', 'slam': '--slam'}
out = ['#oracle: Bismark v0.24.2 bismark_genome_preparation (perl): genome set (corpus = bismark_aligner_genome.fa, edge = two edge-case FASTA files, see bismark_genome_conversion_oracle.py), option set, file, line number, text (CR written as <CR>). Rows `totals`: the printed conversion totals.']
for gset in ('corpus', 'edge'):
    for sname, args in SETS.items():
        g = os.path.join(W, 'g_%s_%s' % (gset, sname)); shutil.rmtree(g, ignore_errors=True); os.makedirs(g)
        if gset == 'corpus':
            shutil.copy(os.path.join(TD, 'bismark_aligner_genome.fa'), os.path.join(g, 'g.fa'))
        else:
            for n, t in EDGE.items():
                open(os.path.join(g, n), 'w', newline='').write(t)
        r = subprocess.run('bismark_genome_preparation --bowtie2 %s %s' % (args, g), shell=True, capture_output=True, text=True, cwd=W)
        if r.returncode: raise RuntimeError(r.stdout[-1500:] + r.stderr[-1500:])
        for line in r.stdout.split('\n'):
            if line.startswith(('C->T', 'G->A', 'T->C', 'A->G')): out.append('%s\t%s\ttotals\t0\t%s' % (gset, sname, line))
        for sub in ('CT_conversion', 'GA_conversion'):
            d = os.path.join(g, 'Bisulfite_Genome', sub)
            for fn in sorted(f for f in os.listdir(d) if f.endswith('.fa')):
                text = open(os.path.join(d, fn), newline='').read()
                for i, line in enumerate(text.split('\n'), 1):
                    if i == text.count('\n') + 1 and line == '': continue
                    out.append('%s\t%s\t%s/%s\t%d\t%s' % (gset, sname, sub, fn, i, line.replace('\r', '<CR>')))
                out.append('%s\t%s\t%s/%s\tEOF\t%s' % (gset, sname, sub, fn, 'newline' if text.endswith('\n') else 'no-newline'))
with gzip.GzipFile(os.path.join(TD, 'bismark_genome_conversion_oracle.tsv.gz'), 'wb', mtime=0) as z:
    z.write(('\n'.join(out) + '\n').encode())
print(len(out), 'rows')
