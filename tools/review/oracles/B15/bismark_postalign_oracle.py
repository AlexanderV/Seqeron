#!/usr/bin/env python3
"""Rebuilds the oracle files of the Bismark stages after the aligner (B15 R3-A5) from the real Bismark v0.24.2 Perl scripts.

Black box only: the scripts `bismark`, `bismark_genome_preparation`, `bismark_methylation_extractor`, `deduplicate_bismark`, `filter_non_conversion`,
`bismark2bedGraph` and `coverage2cytosine` of https://github.com/FelixKrueger/Bismark (tag v0.24.2, GPL, public source, downloaded from
raw.githubusercontent.com) are run on the synthetic reads of TestData/Epigenetics/bismark_postalign_*.fq and their output files are condensed into
TestData/Epigenetics/bismark_postalign_*_oracle.tsv[.gz]. Needs perl, bowtie2 2.5.2, samtools and the scripts on PATH (bismark needs `sleep` only for
cosmetic pauses: put an executable no-op `sleep` first on PATH).

usage: bismark_postalign_oracle.py WORKDIR [TESTDATA_DIR]
"""
import gzip, os, shutil, subprocess, sys

W = os.path.abspath(sys.argv[1])
TD = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.abspath(os.path.join(os.path.dirname(__file__), '../../../../tests/Seqeron/Seqeron.Genomics.Tests/TestData/Epigenetics'))
os.makedirs(W, exist_ok=True)


def sh(cmd, cwd=W, check=True):
    r = subprocess.run(cmd, shell=True, cwd=cwd, capture_output=True, text=True)
    if check and r.returncode != 0:
        raise RuntimeError('%s\n%s%s' % (cmd, r.stdout[-2000:], r.stderr[-2000:]))
    return r


def read(path):
    if path.endswith('.gz'):
        with gzip.open(path, 'rt') as f: return f.read()
    with open(path) as f: return f.read()


def sam_names(path, paired):
    names = []
    for l in read(path).split('\n'):
        if not l or l.startswith('@'): continue
        names.append(l.split('\t')[0])
    return names[::2] if paired else names


def bam_names(path, paired):
    out = sh('samtools view %s' % path).stdout
    names = [l.split('\t')[0] for l in out.split('\n') if l]
    return names[::2] if paired else names


# ------------------------------------------------------------------ alignments (the corpus of the oracle)
g = os.path.join(W, 'genome'); os.makedirs(g, exist_ok=True)
shutil.copy(os.path.join(TD, 'bismark_aligner_genome.fa'), os.path.join(g, 'g.fa'))
shutil.copy(os.path.join(TD, 'bismark_postalign_reads.fq'), os.path.join(W, 'reads.fq'))
shutil.copy(os.path.join(TD, 'bismark_postalign_reads_1.fq'), os.path.join(W, 'reads_1.fq'))
shutil.copy(os.path.join(TD, 'bismark_postalign_reads_2.fq'), os.path.join(W, 'reads_2.fq'))
if not os.path.exists(os.path.join(g, 'Bisulfite_Genome')):
    sh('bismark_genome_preparation --bowtie2 genome')
SAM = {}
for lib, opt in (('d', ''), ('nd', '--non_directional')):
    if not os.path.exists('%s/out_se_%s' % (W, lib)):
        sh('bismark --bowtie2 --sam %s -o out_se_%s genome reads.fq' % (opt, lib))
        sh('bismark --bowtie2 --sam %s -o out_pe_%s genome -1 reads_1.fq -2 reads_2.fq' % (opt, lib))
    SAM['se_' + lib] = '%s/out_se_%s/reads_bismark_bt2.sam' % (W, lib)
    SAM['pe_' + lib] = '%s/out_pe_%s/reads_1_bismark_bt2_pe.sam' % (W, lib)

header = '#oracle: Bismark v0.24.2 (perl scripts as black box; bowtie2 2.5.2) on genome=bismark_aligner_genome.fa, reads=bismark_postalign_reads.fq / _1.fq / _2.fq (bismark_postalign_simulate.py).\n'

# ------------------------------------------------------------------ deduplicate_bismark
out = [header + '#commands: bismark --bowtie2 --sam [--non_directional] ; deduplicate_bismark -s|-p --sam [--barcode] -o X in.sam\n'
       '#columns: mode (se_d, se_nd, pe_d, pe_nd), barcode (0/1), read (QNAME of the alignment in the input SAM), kept (1 = in the .deduplicated.sam)\n'
       '#report lines: "#counts mode barcode analysed removed positions leftover"\n']
for mode in ('se_d', 'se_nd', 'pe_d', 'pe_nd'):
    paired = mode.startswith('pe')
    for barcode in (0, 1):
        d = os.path.join(W, 'dd_%s_%d' % (mode, barcode)); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
        sh('deduplicate_bismark %s --sam %s -o x %s' % ('-p' if paired else '-s', '--barcode' if barcode else '', SAM[mode]), cwd=d)
        kept_names = sam_names(os.path.join(d, 'x.deduplicated.sam'), paired)
        rep = read(os.path.join(d, 'x.deduplication_report.txt'))
        nums = {}
        for line in rep.split('\n'):
            if line.startswith('Total number of alignments analysed'): nums['a'] = int(line.split('\t')[1])
            elif line.startswith('Total number duplicated'): nums['r'] = int(line.split('\t')[1].split(' ')[0])
            elif line.startswith('Duplicated alignments were found at'): nums['p'] = int(line.split('\t')[1].split(' ')[0])
            elif line.startswith('Total count of dedup'): nums['l'] = int(line.split(': ')[1].split(' ')[0])
        out.append('#counts\t%s\t%d\t%d\t%d\t%d\t%d\n' % (mode, barcode, nums['a'], nums['r'], nums['p'], nums['l']))
        kept = {}
        for n in kept_names: kept[n] = kept.get(n, 0) + 1
        for n in sam_names(SAM[mode], paired):
            out.append('%s\t%d\t%s\t%d\n' % (mode, barcode, n, 1 if kept.get(n, 0) > 0 else 0))
            if kept.get(n, 0) > 0: kept[n] -= 1
open(os.path.join(TD, 'bismark_postalign_dedup_oracle.tsv'), 'w').write(''.join(out))

# ------------------------------------------------------------------ XM tags (the methylation call strings Bismark writes)
out = [header + '#columns: mode, read, XM:Z of the alignment (pairs: XM of mate 1 and XM of mate 2, tab separated)\n']
for mode in ('se_d', 'se_nd', 'pe_d', 'pe_nd'):
    paired = mode.startswith('pe')
    lines = [l.split('\t') for l in read(SAM[mode]).split('\n') if l and not l.startswith('@')]
    def xm(f): return [x[5:] for x in f[11:] if x.startswith('XM:Z:')][0]
    if paired:
        for a, b in zip(lines[::2], lines[1::2]): out.append('%s\t%s\t%s\t%s\n' % (mode, a[0], xm(a), xm(b)))
    else:
        for a in lines: out.append('%s\t%s\t%s\n' % (mode, a[0], xm(a)))
open(os.path.join(TD, 'bismark_postalign_xm_oracle.tsv'), 'w').write(''.join(out))

# ------------------------------------------------------------------ filter_non_conversion
settings = {
    'thr3': '', 'thr1': '--threshold 1', 'thr5': '--threshold 5', 'cons3': '--consecutive', 'cons2': '--consecutive --threshold 2',
    'pct20': '--percentage_cutoff 20', 'pct10m3': '--percentage_cutoff 10 --minimum_count 3', 'pct50m1': '--percentage_cutoff 50 --minimum_count 1',
    'pct0m2': '--percentage_cutoff 0 --minimum_count 2', 'pct100m1': '--percentage_cutoff 100 --minimum_count 1', 'pct25m4': '--percentage_cutoff 25 --minimum_count 4',
}
out = [header + '#commands: samtools view -b in.sam > in.bam ; filter_non_conversion -s|-p [setting options] in.bam ; samtools view *.nonCG_removed_seqs.bam\n'
       '#columns: mode (se_nd, pe_nd), setting, read, removed (1 = in nonCG_removed_seqs.bam); "#opts" lines give the options of a setting\n']
for mode in ('se_nd', 'pe_nd'):
    paired = mode.startswith('pe')
    d = os.path.join(W, 'fnc_' + mode); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    sh('samtools view -b -h %s > in.bam' % SAM[mode], cwd=d)
    for name, opts in settings.items():
        sd = os.path.join(d, name); os.makedirs(sd)
        shutil.copy(os.path.join(d, 'in.bam'), os.path.join(sd, 'in.bam'))
        sh('filter_non_conversion %s %s in.bam' % ('-p' if paired else '-s', opts), cwd=sd)
        removed = {}
        for n in bam_names(os.path.join(sd, 'in.nonCG_removed_seqs.bam'), paired): removed[n] = removed.get(n, 0) + 1
        out.append('#opts\t%s\t%s\n' % (name, opts))
        rep = read(os.path.join(sd, 'in.non-conversion_filtering.txt'))
        out.append('#report\t%s\t%s\t%s\n' % (mode, name, rep.strip().replace('\n\n', ' || ').replace('\n', ' | ')))
        for n in bam_names(os.path.join(d, 'in.bam'), paired):
            out.append('%s\t%s\t%s\t%d\n' % (mode, name, n, 1 if removed.get(n, 0) > 0 else 0))
            if removed.get(n, 0) > 0: removed[n] -= 1
open(os.path.join(TD, 'bismark_postalign_filter_oracle.tsv'), 'w').write(''.join(out))

# ------------------------------------------------------------------ bismark_methylation_extractor + bismark2bedGraph (+ coverage2cytosine inputs)
out = [header + '#commands: bismark_methylation_extractor -s|-p --comprehensive [--no_overlap] -o ex in.sam ; bismark2bedGraph [--cutoff N] [--CX] [--zero_based] -o x.bedGraph --dir bg [CpG file | CHG CHH CpG files]\n'
       '#columns: mode, setting, file (bedGraph | cov | zero.cov), line\n']
for mode in ('se_d', 'se_nd', 'pe_nd'):
    paired = mode.startswith('pe')
    ex = os.path.join(W, 'ex_' + mode); shutil.rmtree(ex, ignore_errors=True); os.makedirs(ex)
    sh('bismark_methylation_extractor %s --comprehensive %s -o %s %s' % ('-p' if paired else '-s', '--no_overlap' if paired else '', ex, SAM[mode]))
    cpg = [os.path.join(ex, f) for f in os.listdir(ex) if f.startswith('CpG_context')][0]
    chg = [os.path.join(ex, f) for f in os.listdir(ex) if f.startswith('CHG_context')][0]
    chh = [os.path.join(ex, f) for f in os.listdir(ex) if f.startswith('CHH_context')][0]
    bg = {
        'cpg': ('', [cpg]), 'cut3': ('--cutoff 3', [cpg]), 'cx': ('--CX', [chg, chh, cpg]), 'cx_cpgfirst': ('--CX --cutoff 2', [cpg, chg, chh]), 'cpg_zero': ('--zero_based', [cpg]),
    }
    for name, (opts, files) in bg.items():
        d = os.path.join(W, 'bg_%s_%s' % (mode, name)); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
        sh('bismark2bedGraph %s -o x.bedGraph --dir %s %s' % (opts, d, ' '.join(files)))
        for kind, fn in (('bedGraph', 'x.bedGraph.gz'), ('cov', 'x.bismark.cov.gz')):
            for l in read(os.path.join(d, fn)).split('\n'):
                if l: out.append('%s\t%s\t%s\t%s\n' % (mode, name, kind, l))
        if '--zero_based' in opts:
            zc = [f for f in os.listdir(d) if f.endswith('zero.cov')][0]
            for l in read(os.path.join(d, zc)).split('\n'):
                if l: out.append('%s\t%s\tzero.cov\t%s\n' % (mode, name, l))
        if name in ('cpg', 'cx') and mode == 'se_nd':
            shutil.copy(os.path.join(d, 'x.bismark.cov.gz'), os.path.join(W, 'se_nd_%s.cov.gz' % name))
    if mode == 'se_nd':      # the extractor's own context files of the single-end non-directional run, for the parser test
        for nm, fn in (('CpG', cpg),):
            lines = read(fn).split('\n')[:41]
            open(os.path.join(TD, 'bismark_postalign_extractor_cpg_head.txt'), 'w').write('\n'.join(lines) + '\n')
# hand-written extractor files: chromosome order of --CX depends on the name of the first file holding the chromosome; an inconsistent line is dropped; the header line is skipped
HAND = {
    'CpG_context_hand.txt': ['r1\t+\tchr2\t100\tZ', 'r2\t-\tchr2\t100\tz', 'r3\t+\tchr2\t5\tZ', 'r4\t+\tchr1\t7\tZ', 'r5\t+\tchr1\t7\tz', 'r6\t-\tchr1\t7\tz',
                             'r7\t+\tctg|7\t3\tZ', 'r8\t-\tchr2\t100\tZ', 'r9\t-\tchr1\t30\tz', 'r9b\t+\tchr1\t30\tZ'],
    'CHG_context_hand.txt': ['r10\t+\tchr1\t50\tX', 'r11\t-\tchrM\t9\tx', 'r12\t-\tchrM\t9\tx', 'r13\t+\tchr2\t100\tX'],
    'CHH_context_hand.txt': ['r14\t+\tchr10\t11\tH', 'r15\t-\tchr10\t11\th', 'r16\t-\tchr10\t12\th', 'r17\t+\tchr2\t77\tH', 'r18\t+\tchr2\t78\tx'],
}
hd = os.path.join(W, 'hand'); shutil.rmtree(hd, ignore_errors=True); os.makedirs(hd)
for fn, lines in HAND.items():
    open(os.path.join(hd, fn), 'w').write('Bismark methylation extractor version v0.24.2\n' + '\n'.join(lines) + '\n')
    for l in lines: out.append('hand\tinput\t%s\t%s\n' % (fn, l))
for name, opts, files in (('cpg', '', ['CpG']), ('cx_chg_chh_cpg', '--CX', ['CHG', 'CHH', 'CpG']), ('cx_cpg_chg_chh', '--CX', ['CpG', 'CHG', 'CHH']), ('cx_chh_chg', '--CX --cutoff 2', ['CHH', 'CHG', 'CpG'])):
    d = os.path.join(W, 'bg_hand_' + name); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    sh('bismark2bedGraph %s -o x.bedGraph --dir %s %s' % (opts, d, ' '.join(os.path.join(hd, f + '_context_hand.txt') for f in files)))
    for kind, fn in (('bedGraph', 'x.bedGraph.gz'), ('cov', 'x.bismark.cov.gz')):
        for l in read(os.path.join(d, fn)).split('\n'):
            if l: out.append('hand\t%s\t%s\t%s\n' % (name, kind, l))
with gzip.open(os.path.join(TD, 'bismark_postalign_bedgraph_oracle.tsv.gz'), 'wt') as f: f.write(''.join(out))

# ------------------------------------------------------------------ coverage2cytosine
# genome of the pipeline corpus with the coverage files of the se_nd run; and the edge-case genome of bismark_postalign_simulate.py
def c2c(tag, genome_dir, cov, name, opts):
    d = os.path.join(W, 'c2c_%s_%s' % (tag, name)); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    sh('coverage2cytosine --genome_folder %s -o x %s --dir %s %s' % (genome_dir, opts, d, cov))
    res = {}
    for fn in sorted(os.listdir(d)):
        res[fn] = read(os.path.join(d, fn))
    return res


C2C = [
    ('cpg', 'cpg', ''), ('cpg_zero', 'cpg', '--zero_based'), ('cpg_ff', 'cpg', '--ff'), ('cpg_thr2', 'cpg', '--coverage_threshold 2'),
    ('cx', 'cx', '--CX'), ('cx_zero_ff', 'cx', '--CX --zero_based --ff'), ('cx_thr3', 'cx', '--CX --coverage_threshold 3'),
    ('merge', 'cpg', '--merge_CpG'), ('merge_disc20', 'cpg', '--merge_CpG --discordance 20'), ('merge_zero_disc50', 'cpg', '--merge_CpG --zero_based --discordance 50'),
    ('nome', 'cx', '--nome-seq'), ('nome_zero_thr2', 'cx', '--nome-seq --zero_based --coverage_threshold 2'), ('gc', 'cx', '--gc'), ('drach', 'cx', '--drach'),
]
EDGE = [
    ('cpg', 'edge', ''), ('cpg_zero_ff', 'edge', '--zero_based --ff'), ('cpg_thr2', 'edge', '--coverage_threshold 2'),
    ('cx', 'edge', '--CX'), ('cx_zero_ff', 'edge', '--CX --zero_based --ff'), ('cx_thr2', 'edge', '--CX --coverage_threshold 2'),
    ('merge', 'edge_clean', '--merge_CpG'), ('merge_disc30', 'edge_clean', '--merge_CpG --discordance 30'), ('merge_zero_disc10', 'edge_clean', '--merge_CpG --zero_based --discordance 10'),
    ('nome', 'edge', '--nome-seq'), ('nome_zero_thr2', 'edge', '--nome-seq --zero_based --coverage_threshold 2'), ('gc', 'edge', '--gc'),
    ('drach', 'edge', '--drach'), ('drach_thr2', 'edge', '--drach --coverage_threshold 2'), ('clean_cx', 'edge_clean', '--CX'),
]
out = [header + '#commands: coverage2cytosine --genome_folder genome -o x [options] --dir out in.cov (pipeline: in.cov = bismark2bedGraph .cov of the se_nd run, cpg = CpG context, cx = --CX; edge: bismark_postalign_edge[_clean].cov on bismark_postalign_edge_genome.fa)\n'
       '#columns: corpus (pipeline | edge), setting, options, coverage input, file (report, cov, summary ...), line\n']
eg = os.path.join(W, 'egenome'); os.makedirs(eg, exist_ok=True)
shutil.copy(os.path.join(TD, 'bismark_postalign_edge_genome.fa'), os.path.join(eg, 'e.fa'))
covs = {'cpg': os.path.join(W, 'se_nd_cpg.cov.gz'), 'cx': os.path.join(W, 'se_nd_cx.cov.gz'),
        'edge': os.path.join(TD, 'bismark_postalign_edge.cov'), 'edge_clean': os.path.join(TD, 'bismark_postalign_edge_clean.cov')}
for corpus, gdir, table in (('pipeline', os.path.join(W, 'genome'), C2C), ('edge', eg, EDGE)):
    for name, cov, opts in table:
        for fn, text in c2c(corpus, gdir, covs[cov], name, opts).items():
            kind = fn.replace('x.', '', 1)
            if kind.endswith('.gz'): kind = kind[:-3]
            for l in text.split('\n'):
                if l: out.append('%s\t%s\t%s\t%s\t%s\t%s\n' % (corpus, name, opts or '-', cov, kind, l))
with gzip.open(os.path.join(TD, 'bismark_postalign_cytosine_oracle.tsv.gz'), 'wt') as f: f.write(''.join(out))
print('done')
