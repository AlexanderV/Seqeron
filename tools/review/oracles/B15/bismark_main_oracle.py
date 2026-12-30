#!/usr/bin/env python3
"""Rebuilds TestData/Epigenetics/bismark_main_oracle.tsv.gz (B15 R5-A1): the SAM text and the alignment report of the real `bismark` v0.24.2 Perl script.

Black box only: the script `bismark` (+ `bismark_genome_preparation`) of https://github.com/FelixKrueger/Bismark (tag v0.24.2, GPL, public source, downloaded from
raw.githubusercontent.com, unmodified) and bowtie2 2.5.2 are run on the genome / read files of TestData/Epigenetics (bismark_aligner_genome.fa, bismark_aligner_reads.fq, bismark_pairs_reads_1/2.fq).
Needs perl, bowtie2, samtools and the scripts on PATH (`bismark` needs `sleep` only for cosmetic pauses: put an executable no-op `sleep` first on PATH).

Output rows: run <TAB> kind <TAB> line number <TAB> text, kind = sam | report. The absolute genome folder of the run is replaced by `genome/` in the report.
The runs are listed in RUNS (name, paired, bismark arguments).

usage: bismark_main_oracle.py WORKDIR [TESTDATA_DIR]
"""
import gzip, os, shutil, subprocess, sys

W = os.path.abspath(sys.argv[1])
TD = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.abspath(os.path.join(os.path.dirname(__file__), '../../../../tests/Seqeron/Seqeron.Genomics.Tests/TestData/Epigenetics'))
os.makedirs(W, exist_ok=True)

RUNS = [
    ('se_d', False, ''),
    ('se_nd', False, '--non_directional'),
    ('se_pb', False, '--pbat'),
    ('se_nd_xa_rg', False, '--non_directional --non_bs_mm --rg_id grp1 --rg_sample sample1'),
    ('se_nd_local', False, '--non_directional --local'),
    ('se_d_nohd', False, '--sam-no-hd'),
    ('se_nd_opts', False, '--non_directional --rdg 4,2 --rfg 6,4 -N 1 -L 20 --score_min L,0,-0.4'),
    ('pe_d', True, ''),
    ('pe_nd', True, '--non_directional'),
    ('pe_pb', True, '--pbat'),
    ('pe_nd_local', True, '--non_directional --local'),
    ('pe_nd_xa_rg', True, '--non_directional --non_bs_mm --rg_tag'),
    ('pe_nd_ys', True, '--non_directional --strandID --rg_tag'),
    ('pe_nd_nodove', True, '--non_directional --no_dovetail'),
    ('pe_nd_old', True, '--non_directional --old_flag --no_dovetail'),
    ('pe_nd_ix', True, '--non_directional -I 60 -X 450'),
]


def sh(cmd, cwd=W):
    r = subprocess.run(cmd, shell=True, cwd=cwd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError('%s\n%s%s' % (cmd, r.stdout[-2000:], r.stderr[-2000:]))
    return r


g = os.path.join(W, 'genome'); os.makedirs(g, exist_ok=True)
shutil.copy(os.path.join(TD, 'bismark_aligner_genome.fa'), os.path.join(g, 'g.fa'))
for src, dst in (('bismark_aligner_reads.fq', 'reads.fq'), ('bismark_pairs_reads_1.fq', 'reads_1.fq'), ('bismark_pairs_reads_2.fq', 'reads_2.fq')):
    shutil.copy(os.path.join(TD, src), os.path.join(W, dst))
if not os.path.exists(os.path.join(g, 'Bisulfite_Genome')):
    sh('bismark_genome_preparation --bowtie2 genome')

out = ['#oracle: Bismark v0.24.2 `bismark --bowtie2 --sam` (perl script, bowtie2 2.5.2) on genome=bismark_aligner_genome.fa, reads=bismark_aligner_reads.fq (se_*) or bismark_pairs_reads_1/2.fq (pe_*).',
       '#columns: run, kind (sam = the SAM file, report = the _SE_report.txt / _PE_report.txt file), 1-based line number, text of the line (may contain tabs). The genome folder of the report is written as genome/.',
       '#runs: see bismark_main_oracle.py (RUNS): the bismark arguments of each run.']
for name, paired, args in RUNS:
    d = os.path.join(W, 'out_' + name); shutil.rmtree(d, ignore_errors=True)
    if paired:
        sh('bismark --bowtie2 --sam %s -o out_%s genome -1 reads_1.fq -2 reads_2.fq' % (args, name))
        sam, rep = 'reads_1_bismark_bt2_pe.sam', 'reads_1_bismark_bt2_PE_report.txt'
    else:
        sh('bismark --bowtie2 --sam %s -o out_%s genome reads.fq' % (args, name))
        sam, rep = 'reads_bismark_bt2.sam', 'reads_bismark_bt2_SE_report.txt'
    for kind, fn in (('sam', sam), ('report', rep)):
        with open(os.path.join(d, fn)) as f:
            for i, line in enumerate(f.read().split('\n')[:-1], 1):
                out.append('%s\t%s\t%d\t%s' % (name, kind, i, line.replace(g + '/', 'genome/')))
with gzip.GzipFile(os.path.join(TD, 'bismark_main_oracle.tsv.gz'), 'wb', mtime=0) as z:
    z.write(('\n'.join(out) + '\n').encode())
print(len(out), 'rows')
