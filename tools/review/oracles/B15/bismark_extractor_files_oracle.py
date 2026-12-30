#!/usr/bin/env python3
"""Rebuilds TestData/Epigenetics/bismark_extractor_files_oracle.tsv.gz (B15 R5-A2.1/A2.2): every file the real `bismark_methylation_extractor` v0.24.2 (perl, unmodified, black box) writes
for the SAM files of bismark_main_oracle.py (WORKDIR of that script: out_<run>/<sam>) under several option sets.

usage: bismark_extractor_files_oracle.py WORKDIR [TESTDATA_DIR]      (perl, bismark_methylation_extractor and a no-op `sleep` on PATH)
Rows: run <TAB> option set <TAB> file name <TAB> line number <TAB> text.  For --gzip runs the .gz files are decompressed.
"""
import glob, gzip, os, shutil, subprocess, sys

W = os.path.abspath(sys.argv[1])
TD = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.abspath(os.path.join(os.path.dirname(__file__), '../../../../tests/Seqeron/Seqeron.Genomics.Tests/TestData/Epigenetics'))
SE = ['se_d', 'se_nd', 'se_pb', 'se_nd_local']
PE = ['pe_d', 'pe_nd', 'pe_pb', 'pe_nd_local']
SETS_SE = {'default': '', 'comp': '--comprehensive', 'merge': '--merge_non_CpG', 'compmerge': '--comprehensive --merge_non_CpG', 'nohd': '--no_header',
           'ign': '--ignore 3 --ignore_3prime 2', 'gz': '--gzip'}
SETS_PE = {**SETS_SE, 'ign': '--ignore 3 --ignore_3prime 2 --ignore_r2 4 --ignore_3prime_r2 1', 'ovl': '--include_overlap'}
out = ['#oracle: Bismark v0.24.2 bismark_methylation_extractor (perl) on the SAM files of bismark_main_oracle.tsv.gz. Columns: run, option set (see bismark_extractor_files_oracle.py), file name, line number, text.']
for run in SE + PE:
    paired = run.startswith('pe_')
    sam = glob.glob(os.path.join(W, 'out_' + run, '*.sam'))[0]
    for name, args in (SETS_PE if paired else SETS_SE).items():
        d = os.path.join(W, 'x_%s_%s' % (run, name)); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
        r = subprocess.run('bismark_methylation_extractor %s %s -o %s %s' % ('-p' if paired else '-s', args, d, sam), shell=True, capture_output=True, text=True, cwd=W)
        if r.returncode: raise RuntimeError(r.stderr[-2000:])
        for fn in sorted(os.listdir(d)):
            if fn.endswith('.png') or fn == 'log': continue
            p = os.path.join(d, fn)
            raw = gzip.open(p, 'rt').read() if fn.endswith('.gz') else open(p).read()
            for i, line in enumerate(raw.split('\n')[:-1], 1):
                out.append('%s\t%s\t%s\t%d\t%s' % (run, name, fn, i, line))
with gzip.GzipFile(os.path.join(TD, 'bismark_extractor_files_oracle.tsv.gz'), 'wb', mtime=0) as z:
    z.write(('\n'.join(out) + '\n').encode())
print(len(out), 'rows')
