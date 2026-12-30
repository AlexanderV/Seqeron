#!/usr/bin/env python3
"""Rebuilds TestData/Epigenetics/bismark_summary_oracle.tsv.gz (B15 R5-A2.5): the text table `bismark_summary_report.txt` of `bismark2summary` v0.24.2 (perl, unmodified, black box).
The script needs its plotly/ templates only for the HTML (an "algorithm-free" page, not reproduced); here dummy template files are placed next to a copy of the script.

Samples (BAM names as given on the command line; the script reads the *_SE_report.txt / *_PE_report.txt, *.deduplication_report.txt and *_splitting_report.txt next to them):
  s1 SE report + splitting report; s2 PE report + splitting report; s3 SE with deduplicate_bismark -s and the extractor on the deduplicated BAM; s4 the same for PE (pbat);
  s5 alignment report only; s6 an alignment report without any alignment (no methylation calls).
Rows: kind (input = a file the script reads, summary = a line of bismark_summary_report.txt), file name, line number, text.
usage: bismark_summary_oracle.py WORKDIR_OF_bismark_main_oracle.py [TESTDATA_DIR]   (perl, bismark2summary, deduplicate_bismark, bismark_methylation_extractor, samtools, a no-op sleep on PATH)
"""
import glob, gzip, os, shutil, subprocess, sys

W = os.path.abspath(sys.argv[1])
TD = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.abspath(os.path.join(os.path.dirname(__file__), '../../../../tests/Seqeron/Seqeron.Genomics.Tests/TestData/Epigenetics'))
S = os.path.join(W, 'summary'); shutil.rmtree(S, ignore_errors=True)
for d in ('s1', 's2', 's3', 's4', 's5', 's6'): os.makedirs(os.path.join(S, d))


def sh(cmd, cwd):
    r = subprocess.run(cmd, shell=True, cwd=cwd, capture_output=True, text=True)
    if r.returncode: raise RuntimeError(cmd + '\n' + r.stderr[-2000:])


def stage(d, run, extract=True):
    src = os.path.join(W, 'out_' + run); dst = os.path.join(S, d)
    for f in glob.glob(os.path.join(src, '*.sam')) + glob.glob(os.path.join(src, '*report.txt')): shutil.copy(f, dst)
    for f in glob.glob(os.path.join(dst, '*.sam')): sh('samtools view -b -o %s %s' % (f[:-3] + 'bam', f), dst)
    if extract:
        paired = run.startswith('pe_')
        for f in glob.glob(os.path.join(dst, '*.sam')): sh('bismark_methylation_extractor %s %s' % ('-p' if paired else '-s', os.path.basename(f)), dst)


stage('s1', 'se_nd'); stage('s2', 'pe_nd'); stage('s5', 'se_nd_local', extract=False)
for d, run, flag in (('s3', 'se_d', '-s'), ('s4', 'pe_pb', '-p')):
    stage(d, run, extract=False)
    bam = glob.glob(os.path.join(S, d, '*.bam'))[0]
    sh('deduplicate_bismark %s --bam %s' % (flag, os.path.basename(bam)), os.path.join(S, d))
    sh('bismark_methylation_extractor %s %s' % (flag, os.path.basename(glob.glob(os.path.join(S, d, '*.deduplicated.bam'))[0])), os.path.join(S, d))
# s6: reads that cannot align
junk = os.path.join(S, 's6', 'junk.fq')
open(junk, 'w').write(''.join('@j%d\n%s\n+\n%s\n' % (i, 'ACACACACACACACACACACACACACAC', 'I' * 28) for i in range(3)))
sh('bismark --bowtie2 --sam -o . %s %s' % (os.path.join(W, 'genome'), junk), os.path.join(S, 's6'))
sh('samtools view -b -o junk_bismark_bt2.bam junk_bismark_bt2.sam', os.path.join(S, 's6'))

bams = []
for d in ('s1', 's2', 's3', 's4', 's5', 's6'):
    for b in sorted(glob.glob(os.path.join(S, d, '*bismark_bt2.bam')) + glob.glob(os.path.join(S, d, '*bismark_bt2_pe.bam'))):
        bams.append(os.path.relpath(b, S))
# the script refuses to plot samples with and without deduplication together (after writing the table), so the two kinds are summarised separately
groups = {'raw': [b for b in bams if b.split('/')[0] in ('s1', 's2', 's5', 's6')], 'dedup': [b for b in bams if b.split('/')[0] in ('s3', 's4')]}
for name, group in groups.items():
    sh('bismark2summary -o summary_%s %s' % (name, ' '.join(group)), S)

out = ['#oracle: Bismark v0.24.2 bismark2summary (perl): kind (input = a report file the script reads, summary_raw / summary_dedup = the text table of the run on the listed BAM files), file name, line number, text. BAM files given: '
       + '; '.join('%s: %s' % (k, ' '.join(v)) for k, v in groups.items())]
files = []
for d in ('s1', 's2', 's3', 's4', 's5', 's6'):
    files += sorted(glob.glob(os.path.join(S, d, '*report.txt')))
for f in files:
    for i, line in enumerate(open(f).read().split('\n')[:-1], 1):
        out.append('input\t%s\t%d\t%s' % (os.path.relpath(f, S), i, line.replace(os.path.join(W, 'genome') + '/', 'genome/')))
for name in groups:
    for i, line in enumerate(open(os.path.join(S, 'summary_%s.txt' % name)).read().split('\n')[:-1], 1):
        out.append('summary_%s\tsummary_%s.txt\t%d\t%s' % (name, name, i, line))
with gzip.GzipFile(os.path.join(TD, 'bismark_summary_oracle.tsv.gz'), 'wb', mtime=0) as z:
    z.write(('\n'.join(out) + '\n').encode())
print(len(out), 'rows')
