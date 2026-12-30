#!/usr/bin/env python3
"""Rebuilds TestData/Epigenetics/bismark_c2c_layout_oracle.tsv.gz (B15 R4-A9): the file layout of coverage2cytosine v0.24.2
(--split_by_chromosome, --gzip, the -o suffix drop) from the real Perl script, run as a black box on the edge-case corpus of
bismark_postalign_simulate.py (chromosomes A-F, a chromosome that returns later in the coverage, a chromosome absent from the genome).

Black box only: https://github.com/FelixKrueger/Bismark tag v0.24.2 (GPL, public source, raw.githubusercontent.com); only perl and gzip are needed.

usage: bismark_c2c_layout_oracle.py WORKDIR COVERAGE2CYTOSINE_SCRIPT BISMARK2BEDGRAPH_SCRIPT [TESTDATA_DIR]
"""
import gzip, os, shutil, subprocess, sys

W = os.path.abspath(sys.argv[1])
SCRIPT = os.path.abspath(sys.argv[2])
BEDGRAPH = os.path.abspath(sys.argv[3])
TD = os.path.abspath(sys.argv[4]) if len(sys.argv) > 4 else os.path.abspath(os.path.join(os.path.dirname(__file__), '../../../../tests/Seqeron/Seqeron.Genomics.Tests/TestData/Epigenetics'))
os.makedirs(W, exist_ok=True)
genome = os.path.join(W, 'g'); os.makedirs(genome, exist_ok=True)
shutil.copy(os.path.join(TD, 'bismark_postalign_edge_genome.fa'), os.path.join(genome, 'e.fa'))
COV = {'edge': os.path.join(TD, 'bismark_postalign_edge.cov'), 'edge_clean': os.path.join(TD, 'bismark_postalign_edge_clean.cov')}

# (setting, coverage, options, -o name)
RUNS = [
    ('split_cpg', 'edge', '--split_by_chromosome', 'x'),
    ('split_cpg_zero_ff', 'edge', '--split_by_chromosome --zero_based --ff', 'x'),
    ('split_cx', 'edge', '--split_by_chromosome --CX', 'x'),
    ('split_cx_thr2', 'edge', '--split_by_chromosome --CX --coverage_threshold 2', 'x'),
    ('split_clean_cx', 'edge_clean', '--split_by_chromosome --CX', 'x'),
    ('split_nome', 'edge', '--split_by_chromosome --nome-seq', 'x'),
    ('split_nome_zero_thr2', 'edge', '--split_by_chromosome --nome-seq --zero_based --coverage_threshold 2', 'x'),
    ('split_gc', 'edge', '--split_by_chromosome --gc', 'x'),
    ('split_drach', 'edge', '--split_by_chromosome --drach', 'x'),
    ('split_drach_thr2', 'edge', '--split_by_chromosome --drach --coverage_threshold 2', 'x'),
    ('gzip_cpg', 'edge', '--gzip', 'x'),
    ('gzip_cx_ff', 'edge', '--gzip --CX --ff', 'x'),
    ('gzip_nome', 'edge', '--gzip --nome-seq', 'x'),
    ('gzip_gc', 'edge', '--gzip --gc', 'x'),
    ('gzip_merge_disc30', 'edge_clean', '--gzip --merge_CpG --discordance 30', 'x'),
    ('gzip_drach', 'edge', '--gzip --drach', 'x'),
    ('split_gzip_cx_zero_ff', 'edge', '--split_by_chromosome --gzip --CX --zero_based --ff', 'x'),
    ('split_gzip_nome', 'edge', '--split_by_chromosome --gzip --nome-seq', 'x'),
    ('split_gzip_gc', 'edge', '--split_by_chromosome --gzip --gc', 'x'),
    ('split_gzip_drach', 'edge', '--split_by_chromosome --gzip --drach', 'x'),
    ('name_suffix_cpg', 'edge', '', 'x.CpG_report.txt'),
    ('name_suffix_cx', 'edge', '--CX', 'x.CX_report.txt'),
    ('name_suffix_split_cpg', 'edge', '--split_by_chromosome', 'x.CpG_report.txt'),
    ('name_suffix_merge', 'edge_clean', '--merge_CpG', 'x.CpG_report.txt'),
]


def read(path):
    if path.endswith('.gz'):
        with gzip.open(path, 'rt') as f: return f.read()
    with open(path) as f: return f.read()


out = ['#oracle: Bismark v0.24.2 coverage2cytosine (perl, black box) on bismark_postalign_edge_genome.fa with bismark_postalign_edge.cov / bismark_postalign_edge_clean.cov; bismark_c2c_layout_oracle.py\n'
       '#columns: setting, options, -o name, coverage input, file name, line  (a line "#file" marks an existing file; gzip files are stored decompressed under their .gz name)\n']
for setting, cov, opts, name in RUNS:
    d = os.path.join(W, 'run_' + setting); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    r = subprocess.run('perl %s --genome_folder %s -o %s %s --dir %s %s' % (SCRIPT, genome, name, opts, d, COV[cov]), shell=True, capture_output=True, text=True)
    if r.returncode != 0: raise RuntimeError(setting + r.stderr[-1500:])
    for fn in sorted(os.listdir(d)):
        out.append('%s\t%s\t%s\t%s\t%s\t#file\n' % (setting, opts or '-', name, cov, fn))
        for l in read(os.path.join(d, fn)).split('\n'):
            if l: out.append('%s\t%s\t%s\t%s\t%s\t%s\n' % (setting, opts or '-', name, cov, fn, l))
# bismark2bedGraph output file names (gzip by default, the zero-based coverage is plain text and named after the .gz bedGraph name) on a hand-written extractor file
HAND = ['r1\t+\tchr2\t100\tZ', 'r2\t-\tchr2\t100\tz', 'r3\t+\tchr2\t5\tZ', 'r4\t+\tchr1\t7\tZ', 'r5\t+\tchr1\t7\tz', 'r6\t-\tchr1\t7\tz',
        'r8\t-\tchr2\t100\tZ', 'r9\t-\tchr1\t30\tz', 'r9b\t+\tchr1\t30\tZ']
hd = os.path.join(W, 'hand'); shutil.rmtree(hd, ignore_errors=True); os.makedirs(hd)
open(os.path.join(hd, 'CpG_context_hand.txt'), 'w').write('Bismark methylation extractor version v0.24.2\n' + '\n'.join(HAND) + '\n')
for l in HAND: out.append('bg_input\t-\t-\t-\tCpG_context_hand.txt\t%s\n' % l)
for setting, opts, name in (('bg_x', '', 'x.bedGraph'), ('bg_zero', '--zero_based', 'x.bedGraph'), ('bg_noext', '', 'y'), ('bg_noext_zero', '--zero_based', 'y'), ('bg_gzname_zero', '--zero_based', 'z.bedGraph.gz')):
    d = os.path.join(W, 'run_' + setting); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    r = subprocess.run('perl %s %s -o %s --dir %s %s' % (BEDGRAPH, opts, name, d, os.path.join(hd, 'CpG_context_hand.txt')), shell=True, capture_output=True, text=True)
    if r.returncode != 0: raise RuntimeError(setting + r.stderr[-1500:])
    for fn in sorted(os.listdir(d)):
        out.append('%s\t%s\t%s\tbed\t%s\t#file\n' % (setting, opts or '-', name, fn))
        for l in read(os.path.join(d, fn)).split('\n'):
            if l: out.append('%s\t%s\t%s\tbed\t%s\t%s\n' % (setting, opts or '-', name, fn, l))
with gzip.open(os.path.join(TD, 'bismark_c2c_layout_oracle.tsv.gz'), 'wt') as f: f.write(''.join(out))
print('done')
