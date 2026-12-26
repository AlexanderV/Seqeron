#!/usr/bin/env python3
"""B09 WP112r2 (F466 -) oracle of the command lines of the nine EMBOSS 6.6.0 programs fuzznuc fuzzpro fuzztran (family motifs) and needle needleall water stretcher matcher supermatcher (family pairwise):
    <group>_<family>.r2      group = acdcmd | acdsquick | acdvar | acdfun (the four groups of WP112r, see generate_emboss_prog_wp112r_oracle.py)  or  acdrun (ORDINARY runs only: no change of the command line,
                             every row an accepted run of the program over its options: sequence qualifiers, report / alignment qualifiers, matrices, penalties, patterns ...)
The base rows (an ordinary run of the installed program, status 0) are made here from random sequences of our own; the groups and the classes of changes are those of generate_emboss_prog_wp112r_oracle.py (this
file registers its BASES and reuses its `make_gen`). Every row is run twice (byte-compared), under the faketime shim, and the rows that read or write invalid memory (valgrind) are stored with the status -11 (the port refuses them).
The generator writes only into its own work directories (a temporary directory); it REFUSES (SystemExit) an output path that is absolute, starts with `~` or has a `..` component.
Usage: python3 scripts/alignment/generate_emboss_prog_wp112r2_oracle.py SET OUT.jsonl.gz [n] [seed]      (needs EMBOSS 6.6.0; OUT is a relative path without `..`)"""
import os, random, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_emboss_prog_wp112r_oracle as R  # noqa: E402
from generate_emboss_prog_wp112r_oracle import base, maybe, outname  # noqa: E402,F401

FAMILIES = {
    'motifs': ['fuzznuc', 'fuzzpro', 'fuzztran'],
    'pairwise': ['needle', 'needleall', 'water', 'stretcher', 'matcher', 'supermatcher'],
}
GROUPS = ('acdcmd', 'acdsquick', 'acdvar', 'acdfun', 'acdrun')
ROWS_PER_PROGRAM = {'acdcmd': 45, 'acdsquick': 36, 'acdvar': 36, 'acdfun': 40, 'acdrun': 115}          # 9 programs: 405 / 324 / 324 / 360 rows (every group over 200 also by the six aligners alone), 1035 ordinary runs
R.GENS['acdrun'] = lambda rnd, prog, b, items: (list(b['args']), dict(b['files']), {})

NUC, AA = 'ACGT', 'ACDEFGHIKLMNPQRSTVWY'
NAMES = ['seq%d', 'sp|P%05d|X_HUMAN', 'gi|%d|ref', 'q%d_a', 'AB%06d.1', 'id_%d', 'chr%d']
WORDS = ['alpha', 'kinase', 'putative', 'protein', 'from', 'human', 'fragment', 'region', 'Zn', 'x']
DNA_MATRICES = ['EDNAFULL', 'EDNAFULL', 'EDNAMAT', 'EDNASIMPLE', 'ENUC.4.4', 'ENUC.4.2']
PROT_MATRICES = ['EBLOSUM62', 'EBLOSUM62', 'EBLOSUM30', 'EBLOSUM45', 'EBLOSUM80', 'EPAM250', 'EPAM30', 'EBLOSUM50']
ALIGN_FORMATS = ['simple', 'pair', 'fasta', 'markx0', 'markx1', 'markx2', 'markx3', 'markx10', 'srs', 'srspair', 'score', 'match', 'sam', 'tcoffee', 'a2m', 'msf', 'clustal', 'mega', 'nexus', 'phylip', 'treecon', 'debug']
EDATA = '/usr/share/EMBOSS/data'


def rname(rnd, i=0):
    pat = rnd.choice(NAMES)
    name = pat % tuple(rnd.randint(1000, 99999) for _ in range(pat.count('%'))) if '%' in pat else pat
    if rnd.random() < 0.3:
        name = 'seq%d' % (i + 1)
    return name


def rdesc(rnd):
    return ' '.join(rnd.choice(WORDS) for _ in range(rnd.randint(1, 4))) if rnd.random() < 0.6 else ''


def rseq(rnd, protein, n):
    return ''.join(rnd.choice(AA if protein else NUC) for _ in range(n))


def varied(rnd, s, protein, rate=0.12):
    """a copy of s with substitutions, insertions and deletions (related sequences give alignments with gaps)"""
    out = []
    alpha = AA if protein else NUC
    for c in s:
        r = rnd.random()
        if r < rate * 0.5:
            out.append(rnd.choice(alpha))
        elif r < rate * 0.75:
            continue
        elif r < rate:
            out.append(c + ''.join(rnd.choice(alpha) for _ in range(rnd.randint(1, 3))))
        else:
            out.append(c)
    return ''.join(out) or s[:5]


def fasta(rnd, seqs, wrap=None):
    out = []
    for i, s in enumerate(seqs):
        if rnd.random() < 0.15:
            s = s.lower()
        d = rdesc(rnd)
        out.append('>' + rname(rnd, i) + (' ' + d if d else '') + '\n' + (s if not wrap else '\n'.join(s[k:k + wrap] for k in range(0, len(s), wrap))) + '\n')
    return ''.join(out)


def custom_matrix(rnd, protein):
    """a matrix file of our own: the installed matrix with some scores changed (the oracle is the program's reading of OUR file)"""
    name = rnd.choice(['EBLOSUM62', 'EPAM250'] if protein else ['EDNAFULL', 'EDNAMAT'])
    lines = open(os.path.join(EDATA, name)).read().split('\n')
    out = []
    for ln in lines:
        if ln.startswith('#') or not ln.strip() or not re.match(r'^\s*[A-Za-z*]\s', ln):
            out.append(ln)
            continue
        parts = ln.split()
        out.append(parts[0] + ' ' + ' '.join(str(int(x) + (rnd.choice([-1, 0, 0, 1]) if rnd.random() < 0.2 else 0)) if re.fullmatch(r'-?\d+', x) else x for x in parts[1:]))
    return '\n'.join(out) + '\n'


def aln_args(rnd):
    """the alignment output item: -outfile and its associated qualifiers"""
    a = []
    out = rnd.choice(['o.out', 'stdout', 'stdout', 'o.aln', 'stderr', 'sub/o.txt']) if maybe(rnd, 0.6) else None
    if out:
        a += ['-outfile', out]
    if maybe(rnd, 0.55):
        a += ['-aformat', rnd.choice(ALIGN_FORMATS)]
    if maybe(rnd, 0.2):
        a += ['-awidth', str(rnd.choice([5, 10, 15, 30, 60, 100]))]
    for q in ('-aaccshow', '-adesshow', '-ausashow'):
        if maybe(rnd, 0.15):
            a.append(q if rnd.random() < 0.7 else q.replace('-a', '-noa'))
    if maybe(rnd, 0.12):
        a += [rnd.choice(['-aglobal', '-noaglobal'])]
    if out is None and maybe(rnd, 0.15):
        a += ['-aname', rnd.choice(['nm', 'res'])]
        if maybe(rnd, 0.5):
            a += ['-aextension', rnd.choice(['x', 'aln'])]
    if maybe(rnd, 0.06):
        a += ['-adirectory', 'sub']
    return a


def seq_quals(rnd, numbered, protein, count=2):
    """-sbegin -send -sreverse -slower -supper -sformat of the inputs (numbered: the program has two sequence items)"""
    q = []
    for k in range(1, count + 1):
        sfx = str(k) if numbered else ''
        if maybe(rnd, 0.16):
            q += ['-sbegin' + sfx, str(rnd.randint(1, 12))]
        if maybe(rnd, 0.16):
            q += ['-send' + sfx, str(rnd.choice([rnd.randint(25, 60), -rnd.randint(1, 10)]))]
        if not protein and maybe(rnd, 0.1):
            q += ['-sreverse' + sfx]
        if maybe(rnd, 0.08):
            q += [rnd.choice(['-slower', '-supper']) + sfx]
        if maybe(rnd, 0.05):
            q += ['-sformat' + sfx, 'fasta']
        if maybe(rnd, 0.04):
            q += ['-sprotein' + sfx if protein else '-snucleotide' + sfx]
    return q


def pair_inputs(rnd, protein, n_a, n_b):
    """the two input files: n_a sequences in a.fa, n_b in b.fa, related to one ancestor"""
    n = rnd.randint(30, 110)
    anc = rseq(rnd, protein, n)
    a = [varied(rnd, anc, protein, rnd.choice([0.05, 0.12, 0.25])) for _ in range(n_a)]
    b = [varied(rnd, anc[rnd.randint(0, 8):], protein, rnd.choice([0.05, 0.12, 0.25])) for _ in range(n_b)]
    if maybe(rnd, 0.1):
        b[0] = rseq(rnd, protein, rnd.randint(10, 60))               # unrelated: low scores, no local alignment
    return fasta(rnd, a, 60 if maybe(rnd, 0.3) else None), fasta(rnd, b, 60 if maybe(rnd, 0.3) else None)


def matrix_args(rnd, protein, files, integer=False):
    if maybe(rnd, 0.45):
        return []
    if maybe(rnd, 0.2):
        files['my.mat'] = custom_matrix(rnd, protein)
        return ['-datafile', 'my.mat']
    return ['-datafile', rnd.choice(PROT_MATRICES if protein else DNA_MATRICES)]


def float_text(rnd, lo, hi, dflt):
    return rnd.choice([str(dflt), str(lo), str(hi), '%.1f' % rnd.uniform(lo, hi), str(rnd.randint(int(lo), int(hi))), '%.2f' % rnd.uniform(lo, hi)])


def pair_base(rnd, prog):
    protein = maybe(rnd, 0.45)
    n_a = {'needleall': rnd.choice([1, 2, 3]), 'supermatcher': rnd.choice([1, 2, 3])}.get(prog, 1)
    n_b = {'needle': rnd.choice([1, 1, 2]), 'water': rnd.choice([1, 1, 2]), 'needleall': rnd.choice([1, 2]), 'supermatcher': rnd.choice([1, 2, 3])}.get(prog, 1)
    if prog == 'supermatcher':
        n_a, n_b = n_b, n_a                       # asequence is the stream of queries, bsequence the set of targets
    fa, fb = pair_inputs(rnd, protein, n_a, n_b)
    if prog == 'supermatcher':
        fa, fb = fb, fa
    files = {'a.fa': fa, 'b.fa': fb}
    first, second = ('a.fa', 'b.fa')
    args = ['-asequence', first, '-bsequence', second] if maybe(rnd, 0.7) else [first, second]
    args += seq_quals(rnd, True, protein)
    args += matrix_args(rnd, protein, files)
    if prog in ('needle', 'needleall', 'water', 'supermatcher'):
        if maybe(rnd, 0.55):
            args += ['-gapopen', float_text(rnd, 0, 100, 10)]
        if maybe(rnd, 0.55):
            args += ['-gapextend', float_text(rnd, 0, 10, 0.5)]
    if prog in ('needle', 'needleall'):
        if maybe(rnd, 0.3):
            args += ['-endweight']
            args += ['-endopen', float_text(rnd, 0, 100, 10)] if maybe(rnd, 0.6) else []
            args += ['-endextend', float_text(rnd, 0, 10, 0.5)] if maybe(rnd, 0.6) else []
    if prog in ('needle', 'needleall', 'water') and maybe(rnd, 0.3):
        args.append(rnd.choice(['-nobrief', '-brief', '-nobrief']))
    if prog in ('stretcher', 'matcher'):
        if maybe(rnd, 0.5):
            args += ['-gapopen', str(rnd.choice([0, 1, 5, 10, 12, 14, 16, 20, 30]))]
        if maybe(rnd, 0.5):
            args += ['-gapextend', str(rnd.choice([0, 1, 2, 4, 6, 10]))]
    if prog == 'matcher' and maybe(rnd, 0.5):
        args += ['-alternatives', str(rnd.choice([1, 2, 3]))]
    if prog in ('needleall', 'supermatcher'):
        if maybe(rnd, 0.5):
            args += ['-minscore', rnd.choice(['0', '5', '20', '50', '-5', '100'])]
        if maybe(rnd, 0.5):
            args += ['-errfile', rnd.choice(['e.err', 'stdout', 'stderr', 'e.txt'])]
    if prog == 'supermatcher':
        if maybe(rnd, 0.5):
            args += ['-width', str(rnd.choice([1, 4, 8, 16, 30, 60]))]
        if maybe(rnd, 0.5):
            args += ['-wordlen', str(rnd.choice([3, 4, 5, 6, 8]))]
    args += aln_args(rnd)
    if any(a.startswith('sub/') for a in args):
        files['sub/keep'] = ''
    return args, files, {}


for _p in FAMILIES['pairwise']:
    R.BASES[_p] = (lambda p: lambda rnd: pair_base(rnd, p))(_p)

if os.path.exists(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'generate_emboss_prog_wp112r2_motifs.py')):
    import generate_emboss_prog_wp112r2_motifs as M  # noqa: E402
    M.register(sys.modules[__name__])                 # the BASES of fuzznuc, fuzzpro, fuzztran

if __name__ == '__main__':
    name = sys.argv.pop(1)
    R.safe_output(sys.argv[1])
    group, rest = name.split('_', 1)
    family = rest.split('.', 1)[0]
    assert group in GROUPS and family in FAMILIES and rest.endswith('.r2'), name
    progs = FAMILIES[family]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else ROWS_PER_PROGRAM[group] * len(progs)
    L.enable_unbounded()
    L.main(progs[0], R.make_gen(group, progs), n)
    print('rows skipped:', R.STATS, file=sys.stderr)
