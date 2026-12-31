#!/usr/bin/env python3
"""Rebuilds TestData/Epigenetics/bismark_yacht_nome_oracle.tsv.gz (B15 R6-A3.1 / A3.2): the unmodified Bismark v0.24.2 perl scripts (black boxes)
 - `bismark_methylation_extractor -s --yacht ...` on the SAM files of bismark_main_oracle.py (WORKDIR of that script: out_<run>/<sam>), several option sets, and
 - `NOMe_filtering --genome_folder ...` on (a) the real --yacht files of those runs and (b) synthetic --yacht files (random reads incl. chromosome edges, wrong-context calls, a genome with N,
   lower-case and three chromosomes) so that every branch of the script is exercised.

usage: bismark_yacht_nome_oracle.py WORKDIR [TESTDATA_DIR]      (perl, bismark_methylation_extractor, NOMe_filtering and a no-op `sleep` on PATH)
Rows: kind <TAB> name <TAB> sub <TAB> line number <TAB> text
  kind=yacht      name=run, sub=<option set>/<file name>            every file of the extractor (gz decompressed)
  kind=nome_in    name=case, sub=any_C_context.txt                   input of NOMe_filtering (synthetic cases only; a real case reads the any_C_context file of its yacht run / option set)
  kind=nome_genome name=case, sub=genome.fa                          the genome folder of the case (synthetic cases only; the real cases use bismark_aligner_genome.fa)
  kind=nome_out   name=case, sub=<output file name>                  the .manOwar.txt.gz file, decompressed
"""
import glob, gzip, os, random, shutil, subprocess, sys

W = os.path.abspath(sys.argv[1])
TD = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.abspath(os.path.join(os.path.dirname(__file__), '../../../../tests/Seqeron/Seqeron.Genomics.Tests/TestData/Epigenetics'))
SE = ['se_d', 'se_nd', 'se_pb', 'se_nd_local']
SETS = {'yacht': '--yacht', 'nohd': '--yacht --no_header', 'gz': '--yacht --gzip', 'ign': '--yacht --ignore 3 --ignore_3prime 2',
        'ign5': '--yacht --ignore 4', 'ign3': '--yacht --ignore_3prime 3'}
out = ['#oracle: Bismark v0.24.2 bismark_methylation_extractor --yacht and NOMe_filtering (perl, unmodified). Columns: kind, name, sub, line number, text. See bismark_yacht_nome_oracle.py.']


def rows(kind, name, sub, text):
    for i, line in enumerate(text.split('\n')[:-1], 1):
        out.append('%s\t%s\t%s\t%d\t%s' % (kind, name, sub, i, line))


def read(p):
    return gzip.open(p, 'rt').read() if p.endswith('.gz') else open(p).read()


def run(cmd, cwd):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True, cwd=cwd)
    if r.returncode:
        raise RuntimeError(cmd + '\n' + r.stderr[-2000:])


def nome(case, indir, infile, genome_dir):
    run('NOMe_filtering --genome_folder %s %s' % (genome_dir, infile), indir)
    for fn in sorted(os.listdir(indir)):
        if fn.endswith('.manOwar.txt.gz'):
            rows('nome_out', case, fn, read(os.path.join(indir, fn)))


for r in SE:
    sam = glob.glob(os.path.join(W, 'out_' + r, '*.sam'))[0]
    for name, args in SETS.items():
        d = os.path.join(W, 'y_%s_%s' % (r, name)); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
        run('bismark_methylation_extractor -s %s -o %s %s' % (args, d, sam), W)
        for fn in sorted(os.listdir(d)):
            if fn.endswith('.png') or fn == 'log':
                continue
            rows('yacht', r, name + '/' + fn, read(os.path.join(d, fn)))
        if name in ('yacht', 'ign', 'ign5', 'ign3'):
            anyfile = [f for f in os.listdir(d) if f.startswith('any_C_context')][0]
            case = 'real_%s_%s' % (r, name)
            # the real cases take their input from the 'yacht' rows of the same run / option set (no copy in the oracle)
            nd = os.path.join(W, 'n_' + case); shutil.rmtree(nd, ignore_errors=True); os.makedirs(nd)
            shutil.copy(os.path.join(d, anyfile), os.path.join(nd, 'any_C_context.txt'))
            nome(case, nd, 'any_C_context.txt', os.path.join(W, 'genome'))

# synthetic NOMe cases
rnd = random.Random(20261230)
comp = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
chroms = {}
for name, n in (('chrA', 700), ('chrB', 450), ('3', 520)):
    s = ''.join(rnd.choice('ACGTGCGC') for _ in range(n))
    chroms[name] = s
chroms['chrB'] = chroms['chrB'][:200] + 'NNNN' + chroms['chrB'][204:]
chroms['3'] = chroms['3'][:100] + chroms['3'][100:160].lower() + chroms['3'][160:]
fa = ''.join('>%s some description\n%s\n' % (k, '\n'.join(v[i:i + 60] for i in range(0, len(v), 60))) for k, v in chroms.items())
gdir = os.path.join(W, 'syn_genome'); shutil.rmtree(gdir, ignore_errors=True); os.makedirs(gdir)
open(os.path.join(gdir, 'g.fa'), 'w').write(fa)
up = {k: v.upper() for k, v in chroms.items()}


def context(seq, i, rev):
    if not rev:
        if seq[i] != 'C':
            return None
        t = seq[i:i + 3]
        if len(t) < 3: return None
        return 'CG' if t[1] == 'G' else ('CHG' if t[2] == 'G' else 'CHH')
    if seq[i] != 'G':
        return None
    t = seq[max(i - 2, 0):i + 1]
    if len(t) < 3: return None
    return 'CG' if t[1] == 'C' else ('CHG' if t[0] == 'C' else 'CHH')


for case in range(3):
    lines = ['Bismark methylation extractor version v0.24.2']
    for k in range(260 if case == 0 else 120):
        chrom = rnd.choice(list(chroms) + ['chrUnknown'] if case == 2 else list(chroms))
        seq = up.get(chrom, up['chrA'])
        n = len(seq)
        length = rnd.choice([1, 2, 5, 20, 36, 50, 80])
        edge = rnd.random()
        if edge < 0.2: left = rnd.randint(1, 6)
        elif edge < 0.4: left = max(1, n - length - rnd.randint(0, 6))
        else: left = rnd.randint(1, max(1, n - length))
        right = min(n, left + length - 1)
        rev = rnd.random() < 0.5
        start, end = (right, left) if rev else (left, right)
        rid = 'syn%d_%d' % (case, k)
        ncalls = 0
        for p in range(left, right + 1):
            c = seq[p - 1]
            if c == ('G' if rev else 'C') and rnd.random() < 0.8:
                ctx = context(seq, p - 1, rev)
                if ctx is None: continue
                letter = {'CG': 'z', 'CHG': 'x', 'CHH': 'h'}[ctx]
                if rnd.random() < 0.15:  # call of a different context than the genome
                    letter = rnd.choice('zxh')
                meth = rnd.random() < 0.5
                lines.append('\t'.join([rid, '+' if meth else '-', chrom, str(p), letter.upper() if meth else letter, str(start), str(end), '-' if rev else '+']))
                ncalls += 1
        if ncalls == 0: continue
    text = '\n'.join(lines) + '\n'
    name = 'syn%d' % case
    rows('nome_in', name, 'any_C_context.txt', text)
    rows('nome_genome', name, 'genome.fa', fa)
    nd = os.path.join(W, 'n_' + name); shutil.rmtree(nd, ignore_errors=True); os.makedirs(nd)
    open(os.path.join(nd, 'any_C_context.txt'), 'w').write(text)
    nome(name, nd, 'any_C_context.txt', gdir)

with gzip.GzipFile(os.path.join(TD, 'bismark_yacht_nome_oracle.tsv.gz'), 'wb', mtime=0) as z:
    z.write(('\n'.join(out) + '\n').encode())
print(len(out), 'rows')
