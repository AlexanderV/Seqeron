#!/usr/bin/env python3
"""B09 WP112r4 (F471 -) oracle of the command lines of the five EMBOSS 6.6.0 programs diffseq distmat dotmatcher est2genome megamerger (family pairwise, sets `<group>_pairwise.r4`):
    group = acdcmd | acdsquick | acdvar | acdfun | acdrun   (the groups of generate_emboss_prog_wp112r2_oracle.py; acdrun = ORDINARY accepted runs only)
The base rows (an ordinary run of the installed program, status 0) are made here from random sequences, alignments and feature files of our own; the groups and the classes of changes are those of
generate_emboss_prog_wp112r_oracle.py (this file registers its BASES and reuses its `make_gen`). Every row is run twice (byte-compared), under the faketime shim, and the rows that read or write invalid memory
(valgrind) are stored with the status -11 (the port refuses them). dotmatcher is always run with a data / none graph device (`-graph data`, `-graph none`, `-stretch -xygraph data`): the plplot devices (png, ps, ...) are
the row R15-12c and rows that would need them are skipped.
The generator writes only into its own work directories (a temporary directory); it REFUSES (SystemExit) an output path that is absolute, starts with `~` or has a `..` component.
Usage: python3 scripts/alignment/generate_emboss_prog_wp112r4_oracle.py SET OUT.jsonl.gz [n] [seed]      (needs EMBOSS 6.6.0; OUT is a relative path without `..`)"""
import os, random, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_emboss_prog_wp112r_oracle as R  # noqa: E402
import generate_emboss_prog_wp112r2_oracle as G  # noqa: E402
from generate_emboss_prog_wp112r_oracle import base, maybe  # noqa: E402,F401
from generate_emboss_prog_wp112r2_oracle import rseq, varied, fasta, rname, rdesc, seq_quals, custom_matrix, float_text, DNA_MATRICES, PROT_MATRICES  # noqa: E402

FAMILIES = {'pairwise': ['diffseq', 'distmat', 'dotmatcher', 'est2genome', 'megamerger']}
GROUPS = G.GROUPS
ROWS_PER_PROGRAM = {'acdcmd': 45, 'acdsquick': 42, 'acdvar': 42, 'acdfun': 45, 'acdrun': 115}          # 5 programs: 225 / 210 / 210 / 225 rows (every group over 200), 575 ordinary runs
NUC = 'ACGT'


def wrap(s, w=60):
    return '\n'.join(s[i:i + w] for i in range(0, len(s), w))


def fasta1(rnd, name, seq, desc=None):
    d = rdesc(rnd) if desc is None else desc
    return '>' + name + (' ' + d if d else '') + '\n' + (wrap(seq, 60) if maybe(rnd, 0.5) else seq) + '\n'


def seqout_args(rnd, prefix='-o'):
    """-outseq and its associated qualifiers"""
    a = []
    if maybe(rnd, 0.55):
        a += ['-outseq', rnd.choice(['o.fa', 'stdout', 'stdout', 'o.seq', 'stderr', 'sub/o.fa'])]
    if maybe(rnd, 0.35):
        a += ['-osformat', rnd.choice(['fasta', 'embl', 'genbank', 'gcg', 'raw', 'pir', 'swiss', 'staden', 'strider', 'fastq', 'nbrf', 'ncbi', 'codata', 'msf', 'phylip', 'clustal', 'gff', 'text'])]
    if maybe(rnd, 0.1):
        a += ['-osname', rnd.choice(['mm', 'merged'])]
    if maybe(rnd, 0.08):
        a += ['-osextension', rnd.choice(['x', 'seq'])]
    if maybe(rnd, 0.06):
        a += ['-osdbname', 'db']
    if maybe(rnd, 0.06):
        a += ['-ossingle']
    if maybe(rnd, 0.06):
        a += ['-osdirectory', 'sub']
    return a


def outfile_args(rnd, item='-outfile', names=('o.out', 'stdout', 'stdout', 'out.txt', 'stderr', 'sub/o.txt')):
    return [item, rnd.choice(list(names))] if maybe(rnd, 0.6) else []


def report_args(rnd, numbered):
    """the report qualifiers of -outfile (numbered: the number the program gives the qualifier group)"""
    a = []
    n = str(numbered)
    if maybe(rnd, 0.5):
        a += ['-rformat' + n, rnd.choice(['diffseq', 'diffseq', 'table', 'gff', 'embl', 'genbank', 'swissprot', 'pir', 'listfile', 'dbmotif', 'excel', 'feattable', 'motif', 'nametable', 'regions', 'seqtable', 'simple', 'srs', 'tagseq', 'fasta', 'debug', 'draw', 'restrict', 'summary'])]
    for q in ('-raccshow', '-rdesshow', '-rusashow'):
        if maybe(rnd, 0.1):
            a.append(q + n)
    for q in ('-rscoreshow', '-rstrandshow'):
        if maybe(rnd, 0.08):
            a.append('-no' + q[1:] + n)
    if maybe(rnd, 0.1):
        a += ['-rmaxall' + n, str(rnd.randint(1, 3))]
    if maybe(rnd, 0.05):
        a += ['-rmaxseq' + n, str(rnd.randint(1, 3))]
    return a


# ---------------------------------------------------------------------------------------------------------------- megamerger

@base('megamerger')
def base_megamerger(rnd):
    n1 = rnd.randint(60, 260)
    a = rseq(rnd, False, n1)
    overlap = rnd.randint(20, min(n1, 140))
    kind = rnd.choice(['suffix', 'suffix', 'prefix', 'inner', 'mutated', 'mutated', 'indel'])
    core = a[-overlap:]
    if kind in ('mutated', 'indel'):
        core = varied(rnd, core, False, rnd.choice([0.02, 0.05, 0.1])) if kind == 'indel' else ''.join(c if rnd.random() > 0.06 else rnd.choice(NUC) for c in core)
    b = core + rseq(rnd, False, rnd.randint(20, 120))
    if kind == 'prefix':
        a, b = b, a
        b = b
    if kind == 'inner':
        b = rseq(rnd, False, rnd.randint(5, 40)) + a[10:10 + overlap] + rseq(rnd, False, rnd.randint(5, 40))
    files = {'a.fa': fasta1(rnd, rname(rnd, 0), a), 'b.fa': fasta1(rnd, rname(rnd, 1), b)}
    args = ['-asequence', 'a.fa', '-bsequence', 'b.fa'] if maybe(rnd, 0.7) else ['a.fa', 'b.fa']
    args += seq_quals(rnd, True, False)
    if maybe(rnd, 0.8):
        args += ['-wordsize', str(rnd.choice([3, 4, 5, 6, 8, 10, 12, 15, 20, min(overlap, 30)]))]
    if maybe(rnd, 0.3):
        args.append('-prefer')
    args += seqout_args(rnd)
    args += outfile_args(rnd, '-outfile', ('o.out', 'stdout', 'out.txt', 'stderr', 'o.mm'))
    if any(x.startswith('sub') for x in args):
        files['sub/keep'] = ''
    return args, files, {}


# ---------------------------------------------------------------------------------------------------------------- diffseq

def embl_entry(rnd, name, seq):
    """an EMBL entry of our own with a few features (gene, CDS, misc_feature, variation, repeat_region)"""
    n = len(seq)
    lines = ['ID   %s; SV 1; linear; genomic DNA; STD; UNC; %d BP.' % (name, n), 'XX', 'AC   X%05d;' % rnd.randint(1, 99999), 'XX', 'DE   %s' % (rdesc(rnd) or 'test sequence'), 'XX',
             'FH   Key             Location/Qualifiers', 'FH']
    for _ in range(rnd.randint(1, 4)):
        s = rnd.randint(1, max(1, n - 10))
        e = min(n, s + rnd.randint(3, 40))
        key = rnd.choice(['gene', 'CDS', 'misc_feature', 'variation', 'repeat_region', 'exon'])
        loc = '%d..%d' % (s, e) if maybe(rnd, 0.8) else 'complement(%d..%d)' % (s, e)
        lines.append('FT   %-15s %s' % (key, loc))
        if maybe(rnd, 0.7):
            lines.append('FT                   /note="%s"' % rnd.choice(['alpha', 'beta site', 'x1']))
        if key == 'gene' and maybe(rnd, 0.5):
            lines.append('FT                   /gene="%s"' % rnd.choice(['abc', 'xyz1']))
    lines.append('XX')
    lines.append('SQ   Sequence %d BP; 0 A; 0 C; 0 G; 0 T; 0 other;' % n)
    low = seq.lower()
    for i in range(0, n, 60):
        chunk = low[i:i + 60]
        groups = ' '.join(chunk[k:k + 10] for k in range(0, len(chunk), 10))
        lines.append('     %-66s %9d' % (groups, min(n, i + 60)))
    lines.append('//')
    return '\n'.join(lines) + '\n'


def gff_features(rnd, name, n):
    rows = ['##gff-version 3']
    for _ in range(rnd.randint(1, 4)):
        s = rnd.randint(1, max(1, n - 10))
        e = min(n, s + rnd.randint(2, 30))
        rows.append('\t'.join([name, 'test', rnd.choice(['gene', 'region', 'exon', 'misc_feature']), str(s), str(e), '.', rnd.choice('+-'), '.', 'ID=f%d;Note=%s' % (rnd.randint(1, 9), rnd.choice(['aa', 'bb']))]))
    return '\n'.join(rows) + '\n'


@base('diffseq')
def base_diffseq(rnd):
    protein = maybe(rnd, 0.35)
    n = rnd.randint(40, 200)
    anc = rseq(rnd, protein, n)
    rate = rnd.choice([0.02, 0.05, 0.1])
    s1 = varied(rnd, anc, protein, rate) if maybe(rnd, 0.4) else anc
    s2 = varied(rnd, anc, protein, rate)
    if maybe(rnd, 0.15):
        s2 = s2[rnd.randint(0, 10):]
    if maybe(rnd, 0.1):
        s2 = s2 + rseq(rnd, protein, rnd.randint(3, 25))
    n1, n2 = rname(rnd, 0), rname(rnd, 1)
    files, args = {}, []
    use_embl = not protein and maybe(rnd, 0.3)
    files['a.fa'] = embl_entry(rnd, n1, s1) if use_embl else fasta1(rnd, n1, s1)
    files['b.fa'] = embl_entry(rnd, n2, s2) if use_embl and maybe(rnd, 0.7) else fasta1(rnd, n2, s2)
    args += ['-asequence', 'a.fa', '-bsequence', 'b.fa'] if maybe(rnd, 0.7) else ['a.fa', 'b.fa']
    if maybe(rnd, 0.15):
        files['fa.gff'] = gff_features(rnd, n1, len(s1))
        args += ['-ufo1', 'fa.gff', '-fformat1', 'gff']
    if maybe(rnd, 0.1):
        files['fb.gff'] = gff_features(rnd, n2, len(s2))
        args += ['-ufo2', 'fb.gff', '-fformat2', 'gff']
    args += seq_quals(rnd, True, protein)
    if maybe(rnd, 0.9):
        args += ['-wordsize', str(rnd.choice([2, 3, 4, 5, 6, 8, 10, 12]))]
    if maybe(rnd, 0.3):
        args.append('-globaldifferences')
    args += outfile_args(rnd, '-outfile')
    args += report_args(rnd, 3)
    for item, num in (('-aoutfeat', 4), ('-boutfeat', 5)):
        if maybe(rnd, 0.3):
            args += [item, rnd.choice(['fa.out', 'stdout', 'f.gff', 'sub/f.gff', 'stderr'])] if item == '-aoutfeat' else [item, rnd.choice(['fb.out', 'stdout', 'g.gff', 'stderr'])]
        if maybe(rnd, 0.15):
            args += ['-offormat%d' % num, rnd.choice(['gff', 'gff3', 'embl', 'genbank', 'swiss', 'pir', 'tagseq', 'debug'])]
        if maybe(rnd, 0.06):
            args += ['-ofname%d' % num, 'nm%d' % num]
        if maybe(rnd, 0.04):
            args += ['-ofextension%d' % num, 'ext']
    if any(x.startswith('sub') for x in args):
        files['sub/keep'] = ''
    return args, files, {}


# ---------------------------------------------------------------------------------------------------------------- distmat

def aligned_rows(rnd, protein, count):
    n = rnd.randint(20, 90)
    anc = rseq(rnd, protein, n)
    rows = []
    for _ in range(count):
        out = []
        for c in anc:
            r = rnd.random()
            if r < 0.12:
                out.append(rnd.choice('ACDEFGHIKLMNPQRSTVWY' if protein else NUC))
            elif r < 0.17:
                out.append('-')
            elif r < 0.18 and not protein:
                out.append(rnd.choice('NRYWSKM'))
            else:
                out.append(c)
        rows.append(''.join(out))
    return rows


def clustal_text(rnd, names, rows):
    out = ['CLUSTAL W (1.83) multiple sequence alignment', '', '']
    for i in range(0, len(rows[0]), 60):
        for nme, r in zip(names, rows):
            out.append('%-16s%s' % (nme, r[i:i + 60]))
        out.append('')
    return '\n'.join(out) + '\n'


def msf_text(names, rows):
    n = len(rows[0])
    out = ['!!NA_MULTIPLE_ALIGNMENT 1.0', '', ' MSF: %d  Type: N  Check: 0 ..' % n, '']
    for nme in names:
        out.append(' Name: %s oo  Len: %d  Check: 0  Weight: 1.00' % (nme, n))
    out += ['', '//', '']
    for i in range(0, n, 50):
        for nme, r in zip(names, rows):
            out.append('%-12s %s' % (nme, ' '.join(r[k:k + 10] for k in range(i, min(n, i + 50), 10))))
        out.append('')
    return '\n'.join(out) + '\n'


@base('distmat')
def base_distmat(rnd):
    protein = maybe(rnd, 0.4)
    count = rnd.randint(2, 6)
    rows = aligned_rows(rnd, protein, count)
    names = [('s%d' % (i + 1)) if maybe(rnd, 0.5) else rname(rnd, i).replace('|', '_') for i in range(count)]
    names = [n if len(set(names)) == len(names) else 's%d' % (i + 1) for i, n in enumerate(names)]
    kind = rnd.choice(['fasta', 'fasta', 'clustal', 'msf'])
    if kind == 'fasta':
        text = ''.join('>%s\n%s\n' % (n, r) for n, r in zip(names, rows))
    elif kind == 'clustal':
        text = clustal_text(rnd, [n[:16] for n in names], rows)
    else:
        text = msf_text([n[:12] for n in names], rows)
    files = {'in.aln': text}
    args = ['-sequence', 'in.aln'] if maybe(rnd, 0.7) else ['in.aln']
    if maybe(rnd, 0.1):
        args += ['-sformat', kind if kind != 'clustal' else 'clustal']
    if maybe(rnd, 0.06):
        args += ['-sreverse']
    if maybe(rnd, 0.06):
        args += [rnd.choice(['-slower', '-supper'])]
    if protein:
        if maybe(rnd, 0.6):
            args += ['-protmethod', rnd.choice(['0', '1', '2', 'Uncorrected', 'Jukes-Cantor', 'Kimura Protein'])]
    else:
        if maybe(rnd, 0.7):
            args += ['-nucmethod', rnd.choice(['0', '1', '2', '3', '4', '5', 'Uncorrected', 'Jukes-Cantor', 'Kimura', 'Tamura', 'Tajima-Nei', 'Jin-Nei Gamma'])]
    if maybe(rnd, 0.3):
        args.append('-ambiguous')
    if maybe(rnd, 0.35):
        args += ['-gapweight', rnd.choice(['0', '1', '0.5', '2.5', '0.25', '-1'])]
    if maybe(rnd, 0.3):
        args += ['-position', rnd.choice(['1', '2', '3', '12', '123', '123', '13'])]
    if maybe(rnd, 0.15):
        args.append('-calculatea')
    if maybe(rnd, 0.2):
        args += ['-parametera', rnd.choice(['1.0', '0.5', '2', '3.25'])]
    args += outfile_args(rnd, '-outfile', ('o.out', 'stdout', 'out.txt', 'stderr', 'o.dist'))
    if any(x.startswith('sub') for x in args):
        files['sub/keep'] = ''
    return args, files, {}


# ---------------------------------------------------------------------------------------------------------------- est2genome

def genomic_with_introns(rnd):
    exons = [rseq(rnd, False, rnd.randint(25, 80)) for _ in range(rnd.randint(2, 4))]
    pieces = [rseq(rnd, False, rnd.randint(10, 80))]
    for i, ex in enumerate(exons):
        pieces.append(ex)
        if i < len(exons) - 1:
            pieces.append('GT' + rseq(rnd, False, rnd.randint(15, 60)) + 'AG')
    pieces.append(rseq(rnd, False, rnd.randint(10, 80)))
    return ''.join(pieces), ''.join(exons)


@base('est2genome')
def base_est2genome(rnd):
    genome, est = genomic_with_introns(rnd)
    if maybe(rnd, 0.3):
        genome = ''.join(c if rnd.random() > 0.01 else rnd.choice(NUC) for c in genome)
    ests = []
    for k in range(rnd.choice([1, 1, 2, 3])):
        e = est if k == 0 else est[rnd.randint(0, 10):len(est) - rnd.randint(0, 10)]
        if maybe(rnd, 0.3):
            e = varied(rnd, e, False, 0.04)
        if maybe(rnd, 0.3):
            e = ''.join({'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}[c] for c in reversed(e))           # the EST of the other strand
        if maybe(rnd, 0.06):
            e = rseq(rnd, False, rnd.randint(30, 100))
        ests.append(e)
    files = {'e.fa': ''.join(fasta1(rnd, rname(rnd, i), e) for i, e in enumerate(ests)), 'g.fa': fasta1(rnd, rname(rnd, 7), genome)}
    args = ['-estsequence', 'e.fa', '-genomesequence', 'g.fa'] if maybe(rnd, 0.7) else ['e.fa', 'g.fa']
    args += seq_quals(rnd, True, False)
    for q, vals in (('-match', ['1', '2', '3', '5']), ('-mismatch', ['1', '2', '3', '-1']), ('-gappenalty', ['1', '2', '3', '5', '-2']), ('-intronpenalty', ['10', '20', '40', '60', '-40']),
                    ('-splicepenalty', ['5', '10', '20', '30']), ('-minscore', ['0', '10', '30', '60', '100'])):
        if maybe(rnd, 0.3):
            args += [q, rnd.choice(vals)]
    if maybe(rnd, 0.25):
        args.append('-reverse')
    if maybe(rnd, 0.25):
        args.append('-nousesplice')
    if maybe(rnd, 0.35):
        args += ['-mode', rnd.choice(['both', 'forward', 'reverse', 'f', 'rev'])]
    if maybe(rnd, 0.25):
        args.append('-nobest')
    if maybe(rnd, 0.2):
        args += ['-space', rnd.choice(['0.001', '0.5', '1', '10', '100', '0'])]
    if maybe(rnd, 0.12):
        args += ['-shuffle', rnd.choice(['1', '2', '5'])]
    if maybe(rnd, 0.08):
        args += ['-seed', rnd.choice(['0', '1', '-5', '777'])]
    args += outfile_args(rnd, '-outfile', ('o.out', 'stdout', 'stdout', 'out.txt', 'stderr', 'o.e2g'))
    if maybe(rnd, 0.4):
        args.append('-align')
    if maybe(rnd, 0.25):
        args += ['-width', rnd.choice(['10', '20', '30', '60', '100', '1'])]
    if any(x.startswith('sub') for x in args):
        files['sub/keep'] = ''
    return args, files, {}


# ---------------------------------------------------------------------------------------------------------------- dotmatcher

@base('dotmatcher')
def base_dotmatcher(rnd):
    protein = maybe(rnd, 0.4)
    n = rnd.randint(30, 160)
    anc = rseq(rnd, protein, n)
    s1 = varied(rnd, anc, protein, 0.1)
    s2 = varied(rnd, anc[rnd.randint(0, 10):], protein, 0.1)
    files = {'a.fa': fasta1(rnd, rname(rnd, 0), s1), 'b.fa': fasta1(rnd, rname(rnd, 1), s2)}
    args = ['-asequence', 'a.fa', '-bsequence', 'b.fa'] if maybe(rnd, 0.7) else ['a.fa', 'b.fa']
    args += seq_quals(rnd, True, protein)
    if maybe(rnd, 0.35):
        if maybe(rnd, 0.3):
            files['my.mat'] = custom_matrix(rnd, protein)
            args += ['-matrixfile', 'my.mat']
        else:
            args += ['-matrixfile', rnd.choice(PROT_MATRICES if protein else DNA_MATRICES)]
    if maybe(rnd, 0.6):
        args += ['-windowsize', str(rnd.choice([3, 4, 5, 8, 10, 15, 20, 40]))]
    if maybe(rnd, 0.6):
        args += ['-threshold', str(rnd.choice([0, 5, 10, 15, 23, 30, 50, 80]))]
    stretch = maybe(rnd, 0.3)
    if stretch:
        args.append('-stretch')
    args += ['-xygraph' if stretch else '-graph', rnd.choice(['data', 'data', 'none'])]
    # the associated qualifiers of the graph item (they do not change the data device's file names but the titles in the file)
    if maybe(rnd, 0.25):
        args += ['-gtitle', rnd.choice(['T1', 'a title', 'x y'])]
    if maybe(rnd, 0.15):
        args += ['-gsubtitle', 'sub']
    if maybe(rnd, 0.1):
        args += ['-gxtitle', 'xt']
    if maybe(rnd, 0.1):
        args += ['-gytitle', 'yt']
    if maybe(rnd, 0.15):
        args += ['-goutfile', rnd.choice(['plot', 'my_plot', 'p.dat'])]
    if maybe(rnd, 0.05):
        args += ['-gdirectory', 'sub']
        files['sub/keep'] = ''
    if maybe(rnd, 0.05):
        args += ['-gdesc', 'description']
    return args, files, {}


for _p in FAMILIES['pairwise']:
    pass

if __name__ == '__main__':
    name = sys.argv.pop(1)
    R.safe_output(sys.argv[1])
    group, rest = name.split('_', 1)
    family = rest.split('.', 1)[0]
    assert group in GROUPS and family in FAMILIES and rest.endswith('.r4'), name
    progs = FAMILIES[family]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else ROWS_PER_PROGRAM[group] * len(progs)
    L.enable_unbounded()
    L.main(progs[0], R.make_gen(group, progs), n)
    print('rows skipped:', R.STATS, file=sys.stderr)
