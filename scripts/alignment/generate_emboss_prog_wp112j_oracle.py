#!/usr/bin/env python3
"""B09 WP112j (F456 -) oracle of the programs of EMBOSS 6.6.0 that write sets of sequences with the feature output of the sequence output:
    nthseqset.features seqretsetall sizeseq splitsource
    <program> -auto ARGS ...      every row: arguments, input files, standard output, error stream, exit status, written files (see emboss_prog_oracle_lib.py)
nthseqset -feature (the sets of the input read with their features, the -number-th written by ajSeqoutWriteSet: the features go into the sequence file or to a feature file), seqretsetall (all sets),
sizeseq (the sequences of one set sorted by length without gaps) and splitsource (a sequence of its own for every `source` feature of every sequence).
The inputs are our own generated entries (the reader oracle of seqret: embl, genbank, swiss, ... entries made and converted by the installed seqret; hand-made GenBank / EMBL entries with source features
that hold the tags organism, strain, clone in many spellings); no text of any data file is used.
The clock of the run is fixed (time() = the epoch of the row), every row is run twice and a row whose two runs differ is dropped; a row whose run reads or writes invalid memory (valgrind) or dies
by a signal is stored with the status -11 (the port refuses it).
Usage: python3 scripts/alignment/generate_emboss_prog_wp112j_oracle.py SET OUT.jsonl.gz [n] [seed]      (needs EMBOSS 6.6.0)
The committed splitsource file is the run `splitsource OUT 320` plus `splitsource OUT 200 9`, merged by scripts/alignment/merge_oracle_runs.py. The first run of nthseqset.features had 360 rows; the one row that is a MEGA file with identity
characters read beyond the first sequence (two runs of the reference differ for the longer inputs) was dropped: 359 rows."""
import os, re, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_emboss_prog_seq_oracle as G  # noqa: E402
import generate_emboss_prog_report_oracle as RP  # noqa: E402
import generate_emboss_prog_wp112d_oracle as D  # noqa: E402
import generate_emboss_prog_wp112f_oracle as F  # noqa: E402
import generate_seqret_oracle as S  # noqa: E402

SEQ_Q = re.compile(r'^-(sbegin|send|sreverse|slower|supper|sformat|ufo|fformat|fopenfile)1$')


def set_text(rnd, d):
    """(text, format): a file that the set readers read as one or several sets: entries with features, or the alignment / set formats of the nthseqset oracle"""
    r = rnd.random()
    if r < 0.6:
        text, fmt = D.feature_text(rnd, d, D.either(rnd), rnd.randint(1, 4))
    else:
        kind = rnd.choice(['n', 'n', 'p'])
        fmt = rnd.choice(RP.SET_FORMATS)
        nsets = rnd.choice([1, 2, 2, 3]) if fmt in ('clustal', 'msf', 'selex', 'stockholm') else rnd.choice([1, 1, 1, 2, 3]) if fmt == 'phylip' else 1
        if nsets > 1:
            text = ''.join(RP.multi_set_text(rnd, d, kind, fmt, nsets))
        else:
            text, fmt = G.seq_file(rnd, d, G.seqs_for(rnd, 'x', kind, rnd.randint(1, 5), (1, 80)), fmt)
    if rnd.random() < 0.06:
        text = S.damaged(rnd, text)
    return text, fmt


def unsuffix(rnd, args):
    """the qualifiers of the first input may be written with or without the number"""
    if rnd.random() < 0.3:
        return [a[:-1] if SEQ_Q.match(a) else a for a in args]
    return args


def gen_set_program(prog, param, extra=None, vgrate=1.0):
    def g(rnd, i, d):
        text, fmt = set_text(rnd, d)
        files = {'in.dat': text, 'sub/keep': 'x'}
        args = D.feature_args(rnd, fmt, files, d)
        args[args.index('-sequence')] = '-' + param
        args = unsuffix(rnd, args)
        if extra:
            args = extra(rnd, args)
        args += D.out_feature_args(rnd, files)
        # valgrind classifies the rows (a status -11 must be a read or write of invalid memory); the MEGA reader reads the memory behind the first sequence for an identical character (zeros in every measured run, the policy of the seqret oracle of the format)
        return args, files, {} if text.startswith('#mega') else {'vg': True}
    return g


def nthseqset_args(rnd, args):
    r = rnd.random()
    if r < 0.85:
        args += ['-number', str(rnd.choice([1, 1, 1, 1, 2, 2, 3]))]
    elif r < 0.92:
        args += ['-number', rnd.choice(['0', '-1', '99'])]
    return args


def sizeseq_args(rnd, args):
    r = rnd.random()
    if r < 0.5:
        args.append('-descending')
    elif r < 0.6:
        args.append('-nodescending')
    return args


# ---------------------------------------------------------------------------------------------------------------- splitsource

ORGS = ['Homo sapiens', 'Escherichia coli', 'Mus musculus', 'Saccharomyces cerevisiae', 'Bacillus subtilis', 'synthetic construct', 'unidentified', 'a "quoted" name', 'Arabidopsis thaliana subsp. thaliana', '', ' ', 'x' * 90, 'Homo sapiens; with semicolon']
STRAINS = ['K-12', 'ATCC 25922', 'DH5alpha', 'B6', '', 'N2', 'strain with  two spaces', 'S288C']
CLONES = ['pUC19', 'c12', '1', 'RP11-%d' % 123, '', 'clone-A', 'x/y']
OTHER_Q = [('mol_type', 'genomic DNA'), ('db_xref', 'taxon:9606'), ('chromosome', '3'), ('note', 'a note'), ('isolate', 'iso1'), ('tissue_type', 'liver'), ('sex', 'male'), ('country', 'USA: Boston')]


def source_qualifiers(rnd):
    quals = []
    for name, vals in (('organism', ORGS), ('strain', STRAINS), ('clone', CLONES)):
        if rnd.random() < 0.7:
            quals.append((rnd.choice([name, name, name, name.upper(), name.capitalize()]), rnd.choice(vals), rnd.random() < 0.95))
            if rnd.random() < 0.12:
                quals.append((name, rnd.choice(vals), True))                # a second tag of the same name (the first is taken)
    if rnd.random() < 0.15:
        quals.append(('note', '*%s: %s' % (rnd.choice(['organism', 'strain', 'clone', 'Organism']), rnd.choice(['Foo bar', 'baz', ''])), True))     # the note form of a tag
    if rnd.random() < 0.12:
        quals.append((rnd.choice(['organism_x', 'strains', 'clones', 'organelle']), rnd.choice(['x', 'mitochondrion']), True))
    for _ in range(rnd.choice([0, 0, 1, 2, 3])):
        n, v = rnd.choice(OTHER_Q)
        quals.append((n, v, True))
    rnd.shuffle(quals)
    return quals


def source_lines(rnd, n, fmt):
    """the lines of one to three source features (and a decoy of another key) in the layout of GenBank ('genbank') or EMBL ('embl')"""
    out = []
    for _ in range(rnd.choice([1, 1, 1, 2, 2, 3])):
        key = rnd.choice(['source'] * 12 + ['Source', 'sourc', 'misc_feature'])
        r = rnd.random()
        if r < 0.55:
            loc = '1..%d' % n
        elif r < 0.62:
            loc = '1..%d' % (n + rnd.randint(1, 20))                          # beyond the sequence
        else:
            loc = F.gb_loc(rnd, n, False)
        out.append(('     %-15s %s' % (key, loc)) if fmt == 'genbank' else ('FT   %-16s%s' % (key, loc)))
        pad = ' ' * 21 if fmt == 'genbank' else 'FT' + ' ' * 19
        for name, val, quoted in source_qualifiers(rnd):
            out.extend(pad + x for x in F.gb_qual(rnd, name, val, quoted=quoted, col=21, width=79))
    return out


def entry_with_sources(rnd, fmt):
    """a GenBank / EMBL entry whose feature table holds source features and some other features"""
    text = F.gb_entry(rnd, nfeat=rnd.choice([0, 0, 1, 2, 4])) if fmt == 'genbank' else F.embl_entry(rnd, nfeat=rnd.choice([0, 0, 1, 2, 4]))
    lines = text.split('\n')
    n = int(re.search(r'(\d+) (?:bp|BP)', lines[0]).group(1)) if re.search(r'(\d+) (?:bp|BP)', lines[0]) else 30
    marker = next(i for i, l in enumerate(lines) if l.startswith('FEATURES') or l.startswith('FH   Key'))
    at = marker + (1 if fmt == 'genbank' else 2)
    lines[at:at] = source_lines(rnd, n, fmt)
    return '\n'.join(lines)


def conv(text, infmt, outfmt, d):
    """the entries in another format, by the installed seqret (the features stay)"""
    if infmt == outfmt:
        return text
    open(os.path.join(d, 'c.in'), 'w', newline='\n', encoding='latin-1').write(text)
    r = subprocess.run(['seqret', '-auto', '-sequence', 'c.in', '-sformat1', infmt, '-feature', '-osformat', outfmt, '-outseq', 'stdout'], cwd=d, capture_output=True, timeout=10)
    return r.stdout.decode('latin-1') if r.returncode == 0 and r.stdout else text


OUTFMTS = ['embl'] * 3 + ['genbank'] * 3 + ['gff3'] * 3 + ['gff2', 'gff', 'refseq', 'ddbj', 'em', 'gb', 'nbrf', 'pir', 'codata', 'gcg', 'fasta', 'swiss', 'genpept']


def source_input(rnd, d):
    base = rnd.choice(['genbank', 'embl'])
    nent = rnd.choice([1, 1, 2, 2, 3])
    outfmt = rnd.choice(OUTFMTS)
    parts = [entry_with_sources(rnd, base) for _ in range(nent)]
    text = ''.join(p if p.endswith('\n') else p + '\n' for p in parts)
    if outfmt in ('gff3', 'gff2', 'gff') and nent > 1:
        text = parts[0] + ('' if parts[0].endswith('\n') else '\n')
    text = conv(text, base, outfmt, d)
    if rnd.random() < 0.05:
        text = S.damaged(rnd, text)
    return text, outfmt


def gen_splitsource(rnd, i, d):
    text, fmt = source_input(rnd, d)
    files = {'in.dat': text, 'sub/keep': 'x'}
    args = D.feature_args(rnd, fmt, files, d)
    if '-sbegin1' in args and rnd.random() < 0.75:               # -sbegin1 N moves the start of the source feature before the trimmed sequence: a piece that ends before it starts, the program never ends (20 s per run): only some rows
        k = args.index('-sbegin1')
        del args[k:k + 2]
    if rnd.random() < 0.1:
        args.remove('-feature') if '-feature' in args else None
    elif '-feature' not in args:
        args.append('-feature')
    args = unsuffix(rnd, args)
    args += D.out_feature_args(rnd, files)
    return args, files, {'vg': True, 'beyond': True}


GENS = {
    'nthseqset.features': ('nthseqset', gen_set_program('nthseqset', 'sequence', nthseqset_args), 360, None),
    'seqretsetall': ('seqretsetall', gen_set_program('seqretsetall', 'sequence'), 320, None),
    'sizeseq': ('sizeseq', gen_set_program('sizeseq', 'sequences', sizeseq_args), 320, None),
    'splitsource': ('splitsource', gen_splitsource, 320, None),
}

if __name__ == '__main__':
    name = sys.argv.pop(1)
    prog, gen, n, binary = GENS[name]
    L.enable_unbounded()
    L.main(prog, gen, n, binary=binary)
