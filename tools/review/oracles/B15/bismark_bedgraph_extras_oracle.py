#!/usr/bin/env python3
"""Rebuilds TestData/Epigenetics/bismark_bedgraph_extras_oracle.tsv.gz (B15 R6-A3.3): the unmodified `bismark2bedGraph` v0.24.2 (perl, black box; GNU sort 9.4 behind it) with the options
--ucsc, --scaffolds / --gazillion, --ample_memory, --buffer_size, --remove_spaces (plus --CX, --cutoff, --zero_based) on synthetic methylation extractor files, and GNU `sort -V` (the key of --scaffolds) on a list of
chromosome names.

usage: bismark_bedgraph_extras_oracle.py WORKDIR [TESTDATA_DIR]      (perl, bismark2bedGraph and a no-op `sleep` on PATH)
Rows: kind <TAB> name <TAB> sub <TAB> line number <TAB> text
  kind=in       name=case, sub=<file name>               an input file
  kind=out      name=case/<option set>, sub=<file name>  every file written by the script (gz decompressed; temporary files are removed by the script)
  kind=versort  name=list, sub=-                         the names, one per line, in the order of `sort -k3,3V -k4,4n` (C locale)
"""
import glob, gzip, os, random, shutil, subprocess, sys

W = os.path.abspath(sys.argv[1])
TD = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.abspath(os.path.join(os.path.dirname(__file__), '../../../../tests/Seqeron/Seqeron.Genomics.Tests/TestData/Epigenetics'))
os.makedirs(W, exist_ok=True)
out = ['#oracle: Bismark v0.24.2 bismark2bedGraph (perl, unmodified; GNU sort 9.4). Columns: kind, name, sub, line number, text. See bismark_bedgraph_extras_oracle.py.']


def rows(kind, name, sub, text):
    for i, line in enumerate(text.split('\n')[:-1], 1):
        out.append('%s\t%s\t%s\t%d\t%s' % (kind, name, sub, i, line))


def read(p):
    return gzip.open(p, 'rt').read() if p.endswith('.gz') else open(p).read()


rnd = random.Random(20261230)
NAMES = ['chr1', 'chr2', 'chr10', 'chr11', 'chr9', 'chrX', 'chrY', 'chrMT', 'MT', '1', '2', '10', 'X', 'GL000191.1', 'KI270728.1', 'KI270728.10', 'chrUn_gl000220', 'scaffold_9', 'scaffold_10', 'scaffold_100',
         'chr1_random', 'chr1_gl000191_random', 'contig~2', 'contig2', 'a.b', 'a.b.c', 'v1.2.10', 'v1.2.9', 'Zeta', 'alpha', 'Alpha']


def make_input(case, names, files, spaces=False):
    d = os.path.join(W, case); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    for fn, letters in files:
        lines = ['Bismark methylation extractor version v0.24.2']
        for k in range(160):
            chrom = rnd.choice(names)
            pos = rnd.randint(1, 60)
            meth = rnd.random() < 0.5
            letter = rnd.choice(letters)
            rid = 'r%d' % k + (' 1:N:0:ACGT' if spaces and k % 3 == 0 else '')
            lines.append('\t'.join([rid, '+' if meth else '-', chrom, str(pos), letter.upper() if meth else letter.lower()]))
        # a few inconsistent lines (script: state and call disagree, the line is skipped)
        lines.append('\t'.join(['bad1', '+', names[0], '5', 'z']))
        lines.append('\t'.join(['bad2', '-', names[0], '6', 'Z']))
        text = '\n'.join(lines) + '\n'
        open(os.path.join(d, fn), 'w').write(text)
        rows('in', case, fn, text)
    return d


def run(case, label, args, d, files):
    # the script sorts the input file by its bare name inside --dir (--scaffolds), so the inputs are copied there (as the extractor leaves them)
    od = os.path.join(W, 'o_%s_%s' % (case, label)); shutil.rmtree(od, ignore_errors=True); os.makedirs(od)
    for f in files:
        shutil.copy(os.path.join(d, f), os.path.join(od, f))
    r = subprocess.run('bismark2bedGraph %s -o x.bedGraph --dir %s %s' % (args, od, ' '.join(files)), shell=True, capture_output=True, text=True, cwd=od)
    if r.returncode:
        raise RuntimeError(r.stderr[-2000:])
    for fn in sorted(os.listdir(od)):
        if fn in files:
            continue
        rows('out', '%s/%s' % (case, label), fn, read(os.path.join(od, fn)))


# case a: one CpG file, names with mixed ordering
d = make_input('a', NAMES[:14] + ['chrMT'][:0], [('CpG_context_a.txt', 'Z')])
for label, args in [('default', ''), ('ucsc', '--ucsc'), ('scaffolds', '--scaffolds'), ('gazillion_ucsc', '--gazillion --ucsc'), ('ample', '--ample_memory'), ('ample_ucsc', '--ample_memory --ucsc'),
                    ('buffer', '--buffer_size 10M'), ('buffer_pct', '--buffer_size 20%'), ('cutoff2', '--cutoff 2'), ('zero', '--zero_based --ucsc')]:
    run('a', label, args, d, ['CpG_context_a.txt'])
# case b: three files, --CX
d = make_input('b', NAMES[8:], [('CpG_context_b.txt', 'Z'), ('CHG_context_b.txt', 'X'), ('CHH_context_b.txt', 'H')])
files = ['CpG_context_b.txt', 'CHG_context_b.txt', 'CHH_context_b.txt']
for label, args in [('cx', '--CX'), ('cx_scaffolds', '--CX --scaffolds'), ('cx_ucsc', '--CX --ucsc'), ('cx_ample', '--CX --ample_memory'), ('cx_scaffolds_cutoff3_ucsc', '--CX --scaffolds --cutoff 3 --ucsc')]:
    run('b', label, args, d, files)
# case c: read ids with spaces, --remove_spaces
d = make_input('c', NAMES[:10], [('CpG_context_c.txt', 'Z')], spaces=True)
for label, args in [('remove', '--remove_spaces'), ('remove_ucsc', '--remove_spaces --ucsc'), ('remove_scaffolds', '--remove_spaces --scaffolds'), ('remove_ample', '--remove_spaces --ample_memory')]:
    run('c', label, args, d, ['CpG_context_c.txt'])
# case d: the same data without --remove_spaces (the script's sort key is the wrong field): recorded to show the effect
run('c', 'no_remove', '', d, ['CpG_context_c.txt'])

# version sort of names
names = NAMES + ['chr3', 'chr20', 'chr100', 'a1', 'a10', 'a2', 'a-1', 'a_1', 'a.1', 'a~', 'a', 'b', '~', 'x1y2', 'x1y10', 'x01z', 'x2z', 'Contig_00123', 'Contig_123a', 'scaffold.fa', 'scaffold1.fa', 'scaffold.tar.gz',
                 'Un_gl000195.1', 'Un_gl000195.2', 'chr1.2', 'chr1.10', 'chr1.a', 'chr1.b1', '.hidden', '..', '.', 'chr 1'.replace(' ', '')]
names = list(dict.fromkeys(names))
rnd.shuffle(names)
lines = ['id\t+\t%s\t1\tZ\n' % n for n in names]
r = subprocess.run('LC_ALL=C sort -k3,3V -k4,4n', shell=True, input=''.join(lines), capture_output=True, text=True)
ordered = [l.split('\t')[2] for l in r.stdout.split('\n') if l]
rows('versort', 'names', '-', '\n'.join(ordered) + '\n')

with gzip.GzipFile(os.path.join(TD, 'bismark_bedgraph_extras_oracle.tsv.gz'), 'wb', mtime=0) as z:
    z.write(('\n'.join(out) + '\n').encode())
print(len(out), 'rows')
