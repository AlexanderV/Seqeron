#!/usr/bin/env python3
"""Rebuilds TestData/Epigenetics/ChromHmmPrep/jar_layout_oracle.txt (B15 R4-A9): the file layer of ChromHMM v1.28 (gzip input, -gzip output, the directory walks of
MergeBinary and LearnModel) from the real jar code, run as a black box.

Black box only: ChromHMM v1.28 Java source (https://github.com/jernst98/ChromHMM, master, files edu/mit/compbio/ChromHMM/*.java, GPL-3) compiled with javac into CLASSES
(javac -d CLASSES *.java); the inputs are the files of TestData/Epigenetics/ChromHmmPrep (reads, tables, the merge sets of jar_oracle.txt) and ChromHmmLearn (cellA/cellB binary files).
Every output file is stored decompressed under the name the jar gave it ("##### case/<dir>/<name>"); a name ending in .gz proves the -gzip naming.

usage: chromhmm_layout_oracle.py WORKDIR CLASSES [TESTDATA_DIR]
"""
import gzip, os, shutil, subprocess, sys

W = os.path.abspath(sys.argv[1]); CP = os.path.abspath(sys.argv[2])
TD = os.path.abspath(sys.argv[3]) if len(sys.argv) > 3 else os.path.abspath(os.path.join(os.path.dirname(__file__), '../../../../tests/Seqeron/Seqeron.Genomics.Tests/TestData/Epigenetics'))
PREP = os.path.join(TD, 'ChromHmmPrep'); LEARN = os.path.join(TD, 'ChromHmmLearn')
shutil.rmtree(W, ignore_errors=True); os.makedirs(W)


def jar(*args):
    r = subprocess.run(['java', '-cp', CP, 'edu.mit.compbio.ChromHMM.ChromHMM'] + list(args), capture_output=True, text=True, cwd=W)
    if r.returncode != 0 or 'Exception' in r.stdout + r.stderr.replace('Picked up', ''):
        raise RuntimeError(' '.join(args) + '\n' + r.stdout[-1500:] + r.stderr[-1500:])


def gz_copy(src, dst):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    with open(src, 'rb') as f, gzip.open(dst, 'wb') as g: g.write(f.read())


out = ['#oracle: ChromHMM v1.28 (compiled from the public Java source) on gzip inputs / -gzip outputs; chromhmm_layout_oracle.py. Files are stored decompressed under the name the jar wrote.\n']


def collect(case, root):
    for d, _, fs in sorted(os.walk(root)):
        for f in sorted(fs):
            p = os.path.join(d, f)
            rel = os.path.relpath(p, root)
            data = gzip.open(p, 'rt').read() if f.endswith('.gz') else open(p).read()
            out.append('##### %s/%s\n%s' % (case, rel, data if data.endswith('\n') or not data else data + '\n'))


# --- BinarizeBed from gzip read files, -gzip output (binary, -t signal, -o control), also row split -j 7
table = open(os.path.join(PREP, 'table_matched_control.txt')).read().splitlines()
gtable = []
for line in table:
    cells = line.split('\t')
    for i in (2, 3):
        gz_copy(os.path.join(PREP, cells[i]), os.path.join(W, 'readsgz', cells[i] + '.gz'))
        cells[i] += '.gz'
    gtable.append('\t'.join(cells))
open(os.path.join(W, 'table_gz.txt'), 'w').write('\n'.join(gtable) + '\n')
for case, extra in (('bin_gz', []), ('bin_gz_split7', ['-splitrows', '-j', '7'])):
    d = os.path.join(W, case); os.makedirs(d)
    jar('BinarizeBed', '-gzip', '-t', os.path.join(d, 'sig'), '-o', os.path.join(d, 'ctl'), *extra, os.path.join(PREP, 'chromlengths.txt'), os.path.join(W, 'readsgz'), os.path.join(W, 'table_gz.txt'), os.path.join(d, 'bin'))
    collect(case, d)

# --- MergeBinary -gzip on gzip-compressed sets, with decoys (hidden directory, hidden file, unrelated file)
blocks = {}
for block in open(os.path.join(PREP, 'jar_oracle.txt')).read().split('##### ')[1:]:
    name, _, text = block.partition('\n'); blocks[name] = text
mroot = os.path.join(W, 'mergegz')
for name, text in blocks.items():
    if name.startswith('merge/in/'):
        dst = os.path.join(mroot, name[len('merge/in/'):] + '.gz')
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        with gzip.open(dst, 'wt') as f: f.write(text)
os.makedirs(os.path.join(mroot, '.hidden'))
open(os.path.join(mroot, '.hidden', 'A_chr1_binary.txt'), 'w').write('X\tchrX\nBAD\n1\n')
open(os.path.join(mroot, 's1', '.A_chr9_binary.txt.gz'), 'w').write('not gzip')
open(os.path.join(mroot, 's1', 'notes.txt'), 'w').write('not a data file\n')
open(os.path.join(mroot, 'loose_binary.txt'), 'w').write('a file next to the sub-directories is not a set\n')
for case, extra in (('merge_gz', []), ('merge_gz_split9', ['-splitrows', '-j', '9'])):
    d = os.path.join(W, case)
    jar('MergeBinary', '-gzip', *extra, mroot, d)
    collect(case, d)

# --- LearnModel on a directory of gzip files plus decoys (a hidden file, an unrelated file)
lroot = os.path.join(W, 'learngz')
for f in sorted(os.listdir(LEARN)):
    if f.endswith('_binary.txt'): gz_copy(os.path.join(LEARN, f), os.path.join(lroot, f + '.gz'))
open(os.path.join(lroot, '.cellZ_chr9_binary.txt'), 'w').write('bad file that is hidden\n')
open(os.path.join(lroot, 'readme.txt'), 'w').write('not a binary file\n')
d = os.path.join(W, 'learn_gz'); os.makedirs(d)
jar('LearnModel', '-noimage', '-nobrowser', '-noenrich', '-nobed', lroot, d, '5', 'hg19')
for f in ('model_5.txt',):
    out.append('##### learn_gz/%s\n%s' % (f, open(os.path.join(d, f)).read()))
open(os.path.join(PREP, 'jar_layout_oracle.txt'), 'w').write(''.join(out))
print('done')
