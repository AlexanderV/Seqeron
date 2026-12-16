"""B09 WP112r2 (F467 -): the BASES (ordinary accepted runs) of fuzznuc, fuzzpro and fuzztran for generate_emboss_prog_wp112r2_oracle.py. Imported by that file (it registers the three bases into
generate_emboss_prog_wp112r_oracle.BASES with `register`); it can not be run by itself. The sequences, the patterns, the pattern files (@file, -pformat simple / fasta, <mismatch=n> headers) and the report qualifiers are our own."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import generate_emboss_prog_wp112r_oracle as R  # noqa: E402
from generate_emboss_prog_wp112r_oracle import maybe  # noqa: E402

G = None            # the module generate_emboss_prog_wp112r2_oracle (set by register: it is usually the __main__ module)

REPORT_FORMATS = ['simple', 'embl', 'genbank', 'gff', 'gff3', 'pir', 'swiss', 'dasgff', 'debug', 'listfile', 'dbmotif', 'draw', 'restrict', 'excel', 'feattable', 'motif', 'nametable', 'regions',
                  'seqtable', 'srs', 'summary', 'table', 'tagseq']
NUC_CLASSES = ['R', 'Y', 'S', 'W', 'K', 'M', 'N', 'B', 'D', 'H', 'V']
FRAMES = ['1', '2', '3', 'F', '-1', '-2', '-3', 'R', '6']
TABLES = ['0', '0', '0', '1', '2', '3', '4', '5', '6', '9', '10', '11', '12', '13', '14', '15', '16', '21', '22', '23']


HOSTILE_GLUE = ['', '', '', '', '-', '-', '.', ' ', '<', '>', '(', ')', '[', ']', '{', '}', ',', '?', '*', 'x', 'X', '0', '1', '2', '3', '(2)', '(1,3)', '(2,1)', '(0)', '(3,)', '(,3)', '[AC]', '{G}', '[A-C]',
                'N(2)', 'x(2)', 'Zz', 'x(1,12)', 'x(2,20)']


def hostile_pattern(rnd, protein):
    """a pattern the classification of the library accepts or refuses in the ways of its own: periods, blanks and anchors in the middle, ranges, wildcards, unbalanced brackets (our own text)"""
    alpha = 'ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWXBZ' if protein else 'ACGTACGTACGTNRYSWKMBDHV'
    out = ''
    for _ in range(rnd.randint(1, 7)):
        out += rnd.choice(HOSTILE_GLUE) if rnd.random() < 0.45 else rnd.choice(alpha)
    return out.lower() if rnd.random() < 0.05 else out


def nuc_pattern(rnd, seq):
    """a nucleotide pattern of the notation of fuzznuc, mostly one that occurs in seq"""
    st = rnd.randint(0, max(0, len(seq) - 8))
    w = seq[st:st + rnd.randint(3, 7)]
    kind = rnd.randint(0, 13)
    if kind == 0:
        return w
    if kind == 1:
        return w[:2] + rnd.choice(NUC_CLASSES) + w[3:]
    if kind == 2:
        return w[:2] + '[' + w[2] + rnd.choice('ACGT') + ']' + w[3:]
    if kind == 3:
        return w[:2] + '{' + rnd.choice('ACGT') + '}' + w[3:]
    if kind == 4:
        return w[0] + '(' + str(rnd.randint(1, 3)) + ')' + w[1:]
    if kind == 5:
        return w[:2] + 'N(' + str(rnd.randint(1, 2)) + ',' + str(rnd.randint(2, 4)) + ')' + w[2:]
    if kind == 6:
        return '<' + w
    if kind == 7:
        return w + '>'
    if kind == 8:
        return '-'.join(w)
    if kind == 9:
        return w.lower()
    if kind == 10:
        return w + '.'
    if kind == 11:
        return rnd.choice(['RYR', 'ACNGT', 'GATC', 'GAATTC', 'TATAAT', 'NNNN', 'AAAA', 'CCCC'])
    if kind == 12:
        return w[:1] + '[' + ''.join(rnd.sample('ACGT', rnd.randint(2, 3))) + ']' + w[2:] + 'N'
    return ''.join(rnd.choice('ACGT') for _ in range(rnd.randint(2, 5)))


def pro_pattern(rnd, seq):
    """a protein pattern of the notation of fuzzpro / fuzztran, mostly one that occurs in seq"""
    st = rnd.randint(0, max(0, len(seq) - 8))
    w = seq[st:st + rnd.randint(2, 5)]
    kind = rnd.randint(0, 12)
    if kind == 0:
        return '-'.join(w)
    if kind == 1:
        return w
    if kind == 2:
        return w[0] + '-x-' + w[-1]
    if kind == 3:
        return '[' + w[0] + rnd.choice('ACDEFGHIKLMNPQRSTVWY') + ']-' + w[1:]
    if kind == 4:
        return '{' + rnd.choice('ACDEFGHIKLMNPQRSTVWY') + '}-' + w
    if kind == 5:
        return 'x(' + str(rnd.randint(1, 3)) + ')-' + w[-1]
    if kind == 6:
        return w[0] + '-x(' + str(rnd.randint(1, 2)) + ',' + str(rnd.randint(2, 4)) + ')-' + w[-1]
    if kind == 7:
        return '<' + '-'.join(w)
    if kind == 8:
        return '-'.join(w) + '>'
    if kind == 9:
        return '-'.join(w) + '.'
    if kind == 10:
        return w[0] + '(' + str(rnd.randint(1, 2)) + ')-' + w[1:]
    if kind == 11:
        return '[' + ''.join(rnd.sample('LIVMAGST', rnd.randint(2, 4))) + ']-x-' + w[-1]
    return rnd.choice(['L-x-S', 'S-S', 'G-R', 'M', 'K-K', 'x(2)-K', '[LV]-T'])


def pattern_files(rnd, files, make):
    """-pattern @file with -pformat simple / fasta / none; returns the argument"""
    kind = rnd.choice(['simple', 'fasta', 'fasta2', 'plain'])
    n = rnd.randint(2, 4)
    pats = [make() for _ in range(n)]
    if kind == 'simple':
        files['pat.txt'] = '\n'.join(pats) + '\n'
        return ['-pattern', '@pat.txt'] + (['-pformat', 'simple'] if maybe(rnd, 0.7) else [])
    if kind == 'plain':
        files['pat.txt'] = '\n'.join(pats) + '\n'
        return ['-pattern', '@pat.txt']
    out = []
    for i, p in enumerate(pats):
        head = '>' + rnd.choice(['pa', 'pb', 'site%d' % i, 'name with space', '']) + (' <mismatch=%d>' % rnd.randint(0, 2) if maybe(rnd, 0.5) else '')
        out.append(head + '\n' + (p if len(p) < 4 else p[:len(p) // 2] + '\n' + p[len(p) // 2:]) + '\n')
    files['pat.txt'] = ''.join(out)
    return ['-pattern', '@pat.txt'] + (['-pformat', 'fasta'] if kind == 'fasta' and maybe(rnd, 0.7) else [])


def report_args(rnd):
    """the report output item: -outfile and its associated qualifiers"""
    a = []
    out = rnd.choice(['o.rep', 'stdout', 'stdout', 'stderr', 'sub/o.txt', 'o.out']) if maybe(rnd, 0.65) else None
    if out:
        a += ['-outfile', out]
    if maybe(rnd, 0.5):
        a += ['-rformat', rnd.choice(REPORT_FORMATS)]
    for q in ('-raccshow', '-rdesshow', '-rusashow'):
        if maybe(rnd, 0.12):
            a.append(q if rnd.random() < 0.7 else q.replace('-r', '-nor'))
    for q in ('-rscoreshow', '-rstrandshow'):
        if maybe(rnd, 0.1):
            a.append(q if rnd.random() < 0.5 else q.replace('-r', '-nor'))
    if maybe(rnd, 0.12):
        a += ['-rmaxall', str(rnd.randint(1, 6))]
    if maybe(rnd, 0.1):
        a += ['-rmaxseq', str(rnd.randint(1, 3))]
    if out is None and maybe(rnd, 0.12):
        a += ['-rname', rnd.choice(['nm', 'res'])]
        if maybe(rnd, 0.5):
            a += ['-rextension', rnd.choice(['x', 'rep'])]
    if maybe(rnd, 0.05):
        a += ['-rdirectory', 'sub']
    return a


def motif_base(rnd, prog):
    protein = prog == 'fuzzpro'
    nseq = rnd.choice([1, 1, 2, 3, 4])
    seqs = []
    for _ in range(nseq):
        n = rnd.randint(25, 120)
        s = G.rseq(rnd, protein, n)
        seqs.append(s)
    base_seq = seqs[0]
    files = {'a.fa': G.fasta(rnd, seqs, 60 if maybe(rnd, 0.3) else None)}
    args = ['-sequence', 'a.fa'] if maybe(rnd, 0.7) else ['a.fa']
    args += G.seq_quals(rnd, False, protein, 1)
    pro_source = G.rseq(rnd, True, 60)
    if prog == 'fuzznuc':
        make = lambda: hostile_pattern(rnd, False) if maybe(rnd, 0.25) else nuc_pattern(rnd, base_seq)
        mismatch_ok = True
    elif prog == 'fuzzpro':
        make = lambda: hostile_pattern(rnd, True) if maybe(rnd, 0.25) else pro_pattern(rnd, base_seq)
        mismatch_ok = True
    else:
        make = lambda: hostile_pattern(rnd, True) if maybe(rnd, 0.25) else pro_pattern(rnd, pro_source)
        mismatch_ok = True
    if maybe(rnd, 0.22):
        args += pattern_files(rnd, files, make)
    else:
        args += ['-pattern', make()]
    if mismatch_ok and maybe(rnd, 0.3):
        args += ['-pmismatch', str(rnd.choice([0, 1, 1, 2]))]
    if maybe(rnd, 0.1):
        args += ['-pname', rnd.choice(['site', 'my pat', 'p1', 'x'])]
    if prog == 'fuzznuc' and maybe(rnd, 0.4):
        args += [rnd.choice(['-complement', '-nocomplement'])]
    if prog == 'fuzztran':
        if maybe(rnd, 0.6):
            args += ['-frame', rnd.choice(FRAMES)]
        if maybe(rnd, 0.4):
            args += ['-table', rnd.choice(TABLES)]
    args += report_args(rnd)
    if any(a.startswith('sub/') for a in args):
        files['sub/keep'] = ''
    return args, files, {}


def register(module):
    global G
    G = module
    for p in module.FAMILIES['motifs']:
        R.BASES[p] = (lambda q: lambda rnd: motif_base(rnd, q))(p)
