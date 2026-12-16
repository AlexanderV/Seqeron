#!/usr/bin/env python3
"""B09 WP112r (F462 -) oracle of the command lines of the 29 EMBOSS 6.6.0 programs that had only a library API and now run through the shared `EmbossProgramRunner.Run` / qualifier parser:
    <group>_<family>.r      group = acdcmd (command-line errors and ordinary runs, WP112l classes) | acdsquick (-squick, WP112n F460 classes) | acdvar (ACD `variable:` references, WP112n F461 classes)
    family = sequenceformats (seqret seqretsplit union descseq entret)  featuretools (coderet extractfeat featreport maskfeat showfeat twofeat)  repeats (equicktandem etandem)
             motifs (fuzznuc fuzzpro fuzztran preg dreg)  pairwise (needle needleall water stretcher matcher supermatcher diffseq distmat dotmatcher est2genome megamerger)
    <program> -auto ARGS ...      every row: arguments, input files, standard output, error stream, exit status, written files (see emboss_prog_oracle_lib.py)
A row starts from an ORDINARY run of the program (a command line of its own options and input files made here, run on the installed program: status 0), then gets the changes of its group: the classes of
generate_emboss_prog_wp112l_oracle.py (`mutate`: unknown / ambiguous qualifiers, missing values, the `no` prefix, parameters, bad values, the general qualifiers; one row in five stays unchanged),
and the rows of generate_emboss_prog_wp112n_oracle.py (`squick_row`, `var_row`). The clock of the run is fixed (time() = the epoch of the row), every row is run twice and a row whose two runs differ is dropped;
a row whose run reads or writes invalid memory (valgrind; only rows that get beyond the command line) or dies by a signal is stored with the status -11 (the port refuses it), a run that does not end -25.
The generator writes only into its own work directories (a temporary directory). It REFUSES (SystemExit) an output path (the first argument) that is absolute, starts with `~` or has a `..` component, and the library
(emboss_prog_oracle_lib.py `refuse_unsafe`, `run`) refuses to run a row whose arguments name an absolute path (but /dev/null, /dev/stdout, /dev/stderr), a `..` component or `~`, and stops when a run changed the root
directory or the directory of the work directory.
Usage: python3 scripts/alignment/generate_emboss_prog_wp112r_oracle.py SET OUT.jsonl.gz [n] [seed]      (needs EMBOSS 6.6.0; OUT is a relative path without `..`)"""
import glob, gzip, json, os, random, re, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_emboss_prog_wp112l_oracle as W  # noqa: E402
import generate_emboss_prog_wp112n_oracle as N  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
FAMILIES = {
    'sequenceformats': ['seqret', 'seqretsplit', 'union', 'descseq', 'entret'],
    'featuretools': ['coderet', 'extractfeat', 'featreport', 'maskfeat', 'showfeat', 'twofeat'],
    'repeats': ['equicktandem', 'etandem'],
    'motifs': ['fuzznuc', 'fuzzpro', 'fuzztran', 'preg', 'dreg'],
    'pairwise': ['needle', 'needleall', 'water', 'stretcher', 'matcher', 'supermatcher', 'diffseq', 'distmat', 'dotmatcher', 'est2genome', 'megamerger'],
}
GROUPS = ('acdcmd', 'acdsquick', 'acdvar', 'acdfun')
ROWS_PER_PROGRAM = {'acdcmd': 14, 'acdsquick': 9, 'acdvar': 9, 'acdfun': 22}          # 29 programs: 406 / 261 / 261 rows, every group over 200
STATS = {}
TESTDATA = os.path.join(ROOT, 'tests', 'Seqeron', 'Seqeron.Genomics.Emboss.SequenceFormats.Tests', 'TestData', 'Alignment')

# the programs whose base rows come from the BASES registry: name -> function(rnd) -> (args, files, extra)
BASES = {}


def base(*names):
    def deco(fn):
        for n in names:
            BASES[n] = fn
        return fn
    return deco


def safe_output(path):
    return W.safe_output(path)


# ---------------------------------------------------------------------------------------------------------------- pools of inputs (our own earlier oracle sets of the library API: texts of sequence files in many formats)

_POOLS = {}


def pool(name):
    """[(text, spec, qualifier arguments)] of the rows of an earlier API oracle set that the installed program read without an error"""
    if name not in _POOLS:
        rows = []
        for line in gzip.open(os.path.join(TESTDATA, name + '.jsonl.gz'), 'rt'):
            r = json.loads(line)
            text = r.get('text') if r.get('text') is not None else (r.get('files') or {}).get('in.dat')
            if r.get('rc', 0) != 0 or r.get('hang') or text is None or len(text) > 2500 or 'damaged' in (r.get('how') or '') or len(r.get('files') or {}) > 1:
                continue
            spec = r.get('spec') or 'in.dat'
            if '/' in spec.replace('::', '') or spec.startswith('@') or '..' in spec:
                continue
            rows.append((text, spec, list(r.get('args') or [])))
        _POOLS[name] = rows
    return _POOLS[name]


def seq_pool_input(rnd, names=('seqret_oracle', 'descseq_oracle', 'entret_oracle')):
    return rnd.choice(pool(rnd.choice(names)))


def clean_qualifiers(args):
    """the sequence qualifiers of a pool row that name the first input as `-sformat1` ... become the unnumbered spelling of the program"""
    return [re.sub(r'^-(s[a-z]+|i[a-z]+|u[a-z]+|f[a-z]+)1$', r'-\1', a) for a in args]


def rnd_name(rnd):
    return ''.join(rnd.choice('abcdefghijklmnopqrstuvwxyz') for _ in range(rnd.randint(3, 8)))


def outname(rnd):
    return rnd.choice(['o.out', 'out.txt', 'stdout', 'stdout', 'o.dat', 'stderr', 'sub/o.txt'])


def maybe(rnd, p=0.5):
    return rnd.random() < p


# ---------------------------------------------------------------------------------------------------------------- base rows of the sequenceformats family

FORMATS_OUT = ['fasta', 'fasta', 'embl', 'genbank', 'swiss', 'pir', 'nbrf', 'gcg', 'raw', 'staden', 'strider', 'msf', 'clustal', 'phylip', 'fastq', 'ncbi', 'gff', 'ig', 'codata', 'text', 'plain', 'gifasta', 'pearson']


def base_seqret(rnd, prog='seqret'):
    text, spec, quals = seq_pool_input(rnd, ('seqret_oracle', 'seqret_oracle', 'descseq_oracle', 'entret_oracle'))
    files = {'in.dat': text}
    args = ['-sequence', spec] + clean_qualifiers(quals)
    if maybe(rnd, 0.3):
        args.append('-feature')
    if maybe(rnd, 0.2):
        args.append('-firstonly')
    out = outname(rnd)
    if prog == 'seqret' or maybe(rnd, 0.3):
        args += ['-outseq', out]
    if maybe(rnd, 0.7):
        args += ['-osformat', rnd.choice(FORMATS_OUT)]
    if maybe(rnd, 0.12):
        args += ['-osdbname', rnd.choice(['db', 'xx'])]
    if maybe(rnd, 0.1):
        args += ['-ossingle']
    if maybe(rnd, 0.1):
        args += ['-osextension', rnd.choice(['x', 'seq'])]
    if maybe(rnd, 0.1):
        args += ['-osdirectory', 'sub']
        files['sub/keep'] = ''
    return args, files, {}


def base_union(rnd):
    args, files, extra = base_seqret(rnd, 'union')
    args = [a for a in args if a != '-firstonly']
    # union has no -firstonly, -ossingle ... keeps them as options of its seqout item
    for flag in ('-source', '-findoverlap'):
        if maybe(rnd, 0.3):
            args.append(flag)
    if maybe(rnd, 0.3):
        args += ['-overlapfile', rnd.choice(['ov.txt', 'stdout', 'stderr', 'sub/ov.txt'])]
    return args, files, extra


@base('descseq')
def base_descseq(rnd):
    text, spec, quals = seq_pool_input(rnd, ('descseq_oracle', 'descseq_oracle', 'seqret_oracle'))
    files = {'in.dat': text}
    args = ['-sequence', spec] + clean_qualifiers(quals)
    if maybe(rnd, 0.6):
        args += ['-name', rnd.choice(['newname', 'n1', 'x.y', 'A B', ''])]
    if maybe(rnd, 0.6):
        args += ['-description', rnd.choice(['a new description', 'd', 'x y z', ''])]
    if maybe(rnd, 0.3):
        args.append('-append')
    args += ['-outseq', outname(rnd)]
    if maybe(rnd, 0.5):
        args += ['-osformat', rnd.choice(FORMATS_OUT)]
    return args, files, {}


@base('entret')
def base_entret(rnd):
    text, spec, quals = seq_pool_input(rnd, ('entret_oracle', 'entret_oracle', 'seqret_oracle'))
    files = {'in.dat': text}
    args = ['-sequence', spec] + clean_qualifiers(quals)
    if maybe(rnd, 0.2):
        args.append('-firstonly')
    args += ['-outfile', rnd.choice(['o.out', 'stdout', 'out.txt', 'stderr'])]
    return args, files, {}


BASES['seqret'] = lambda rnd: base_seqret(rnd, 'seqret')
BASES['seqretsplit'] = lambda rnd: base_seqret(rnd, 'seqretsplit')
BASES['union'] = base_union


# ---------------------------------------------------------------------------------------------------------------- base rows of the featuretools family (pools: the rows of the earlier oracle sets of their library APIs)

FEATDATA = os.path.join(ROOT, 'tests', 'Seqeron', 'Seqeron.Genomics.Emboss.FeatureTools.Tests', 'TestData', 'Alignment')
_FPOOLS = {}


def fpool(name):
    """[(row)] of an oracle set of the feature programs (status 0, one input text of less than 3000 characters)"""
    if name not in _FPOOLS:
        rows = []
        for line in gzip.open(os.path.join(FEATDATA, name + '_oracle.jsonl.gz'), 'rt'):
            r = json.loads(line)
            if r.get('rc', 0) != 0 or r.get('hang') or r.get('memerr') or r.get('text') is None or len(r['text']) > 3000 or len(r.get('ftext') or '') > 3000:
                continue
            if '/' in (r.get('spec') or '').replace('::', '') or (r.get('spec') or '').startswith('@') or '..' in (r.get('spec') or ''):
                continue
            rows.append(r)
        _FPOOLS[name] = rows
    return _FPOOLS[name]


def feature_row(rnd, name):
    r = rnd.choice(fpool(name))
    files = {'in.dat': r['text']}
    if r.get('ftext'):
        files['f.dat'] = r['ftext']
    args = [a for a in r['args'] if a != '-auto']
    if '-sequence' not in args:
        args = ['-sequence', r.get('spec') or 'in.dat'] + args
    if any('sub/' in a or 'dir/' in a for a in args):
        files['sub/keep'] = ''
        files['dir/keep'] = ''
    return args, files, r


@base('coderet')
def base_coderet(rnd):
    args, files, r = feature_row(rnd, 'coderet')
    args = ['-seqall' if a == '-sequence' else a for a in args]          # the input item of coderet is called seqall
    if maybe(rnd, 0.4):
        args += ['-outfile', rnd.choice(['log.txt', 'stdout', 'stderr', 'sub/log.txt'])]
        files['sub/keep'] = ''
    return args, files, {}


@base('extractfeat')
def base_extractfeat(rnd):
    args, files, r = feature_row(rnd, 'extractfeat')
    if '-outseq' not in args and maybe(rnd, 0.7):
        args += ['-outseq', rnd.choice(['o.out', 'stdout', 'out.fa'])]
    return args, files, {}


@base('maskfeat')
def base_maskfeat(rnd):
    args, files, r = feature_row(rnd, 'maskfeat')
    if '-outseq' not in args and maybe(rnd, 0.7):
        args += ['-outseq', rnd.choice(['o.out', 'stdout', 'out.fa'])]
    if maybe(rnd, 0.5):
        args += ['-osformat', rnd.choice(FORMATS_OUT)]
    return args, files, {}


@base('showfeat')
def base_showfeat(rnd):
    args, files, r = feature_row(rnd, 'showfeat')
    if '-outfile' not in args and maybe(rnd, 0.7):
        args += ['-outfile', rnd.choice(['o.out', 'stdout', 'out.txt', 'stderr'])]
    return args, files, {}


@base('featreport')
def base_featreport(rnd):
    args, files, r = feature_row(rnd, 'featreport')
    return args, files, {}


@base('twofeat')
def base_twofeat(rnd):
    args, files, r = feature_row(rnd, 'twofeat')
    return args, files, {}


# ---------------------------------------------------------------------------------------------------------------- base rows of the repeats family

def dna(rnd, n):
    return ''.join(rnd.choice('ACGT') for _ in range(n))


def tandem_text(rnd):
    """FASTA text of one or two sequences with planted tandem repeats"""
    out = []
    for k in range(1 if maybe(rnd, 0.7) else 2):
        unit = dna(rnd, rnd.randint(2, 12))
        body = dna(rnd, rnd.randint(10, 60)) + unit * rnd.randint(3, 14) + dna(rnd, rnd.randint(5, 60))
        if maybe(rnd, 0.5):
            body = body + dna(rnd, rnd.randint(5, 30)) + unit * rnd.randint(2, 6) + dna(rnd, rnd.randint(0, 20))
        if maybe(rnd, 0.3):
            body = ''.join(c if rnd.random() > 0.04 else rnd.choice('ACGTN') for c in body)
        seq = body.lower() if maybe(rnd, 0.2) else body
        out.append('>s%d test %s\n%s\n' % (k + 1, rnd_name(rnd), '\n'.join(seq[i:i + 60] for i in range(0, len(seq), 60))))
    return ''.join(out)


def tandem_input(rnd):
    if maybe(rnd, 0.25):
        text, spec, quals = seq_pool_input(rnd, ('seqret_oracle', 'descseq_oracle'))
        return {'in.dat': text}, ['-sequence', spec] + clean_qualifiers(quals)
    args = ['-sequence', 'in.dat']
    for q in ('-sbegin', '-send'):
        if maybe(rnd, 0.1):
            args += [q, str(rnd.randint(1, 40))]
    if maybe(rnd, 0.08):
        args.append('-sreverse')
    return {'in.dat': tandem_text(rnd)}, args


def report_options(rnd):
    args = []
    if maybe(rnd, 0.5):
        args += ['-rformat', rnd.choice(['table', 'gff', 'embl', 'genbank', 'swissprot', 'pir', 'listfile', 'dbmotif', 'diffseq', 'excel', 'feattable', 'motif', 'nametable', 'regions', 'seqtable', 'simple', 'srs', 'tagseq', 'fasta'])]
    for q in ('-raccshow', '-rdesshow', '-rusashow'):
        if maybe(rnd, 0.08):
            args.append(q)
    for q in ('-rscoreshow', '-rstrandshow'):
        if maybe(rnd, 0.06):
            args.append('-no' + q[1:])
    if maybe(rnd, 0.1):
        args += ['-rmaxall', str(rnd.randint(1, 3))]
    return args


@base('etandem')
def base_etandem(rnd):
    files, args = tandem_input(rnd)
    lo = rnd.randint(2, 6)
    args += ['-minrepeat', str(lo), '-maxrepeat', str(lo + rnd.randint(0, 8)), '-threshold', str(rnd.choice([5, 10, 15, 20, 30]))]
    for flag in ('-mismatch', '-uniform'):
        if maybe(rnd, 0.25):
            args.append(flag)
    args += ['-outfile', rnd.choice(['o.out', 'stdout', 'out.txt', 'stderr', 'o.tan'])] if maybe(rnd, 0.7) else []
    args += report_options(rnd)
    if maybe(rnd, 0.35):
        args += ['-origfile', rnd.choice(['orig.txt', '', 'stdout', 'o.old'])]
    return args, files, {}


@base('equicktandem')
def base_equicktandem(rnd):
    files, args = tandem_input(rnd)
    args += ['-maxrepeat', str(rnd.choice([5, 10, 20, 50, 600])), '-threshold', str(rnd.choice([5, 10, 20, 30]))]
    args += ['-outfile', rnd.choice(['o.out', 'stdout', 'out.txt', 'stderr', 'o.qtan'])] if maybe(rnd, 0.7) else []
    args += report_options(rnd)
    if maybe(rnd, 0.35):
        args += ['-origfile', rnd.choice(['orig.txt', '', 'stdout', 'o.old'])]
    return args, files, {}


# ---------------------------------------------------------------------------------------------------------------- the generator

def base_row(rnd, prog):
    """an ordinary run of the program that the installed program accepts (status 0): arguments, files, extras"""
    for _ in range(40):
        args, files, extra = BASES[prog](rnd)
        with tempfile.TemporaryDirectory() as t:
            w = os.path.join(t, 'w')
            os.mkdir(w)
            rc, o, e, of, hang = L.run(prog, list(args), files, w, env=dict(os.environ, TZ='UTC'))
        if rc == 0 and not hang:
            return {'args': list(args), 'files': dict(files), **extra}
    raise SystemExit('no ordinary run found for ' + prog)


# ---- acdfun: the values of items and the functions @(...) of the ACD expressions (R15-12t) -----------------------------------------------------------

TARGET_TYPES = ('integer', 'float', 'boolean', 'toggle', 'string', 'list', 'select', 'outfile', 'seqout', 'report', 'outfile')
WORDS = ['abc', 'Fasta', 'embl', 'x1', 'GenBank', 'a_b', 'seq', 'N', 'y', 'No', 'TRUE', 'Z9', 'b', 'aa', 'a.b']


def int_text(rnd):
    return str(rnd.choice([0, 1, 2, 3, 5, 7, 10, 12, 20, 33, 100, 4, 6, 9, 15, -1, -3, +8]))


def float_text(rnd):
    return rnd.choice(['0.5', '1.5', '2.25', '10.0', '3.', '.5', '7.125', '0.1', '100.0', '-2.5', '1.0', '0.0'])


def ref_atoms(refs):
    return [r for r in refs]


def atom(rnd, refs, kind):
    """an operand: a literal of the kind or a reference"""
    if refs and rnd.random() < 0.4:
        return rnd.choice(refs)
    if kind == 'int':
        return int_text(rnd)
    if kind == 'float':
        return float_text(rnd)
    if kind == 'bool':
        return rnd.choice(['Y', 'N', 'yes', 'no', 'true', 'false', '1', '0', 'T', 'f'])
    return rnd.choice(WORDS)


def function_text(rnd, refs, safe_div=True):
    """the text between @( and ): one of the 17 functions or a text that is none"""
    r = rnd.random()
    if r < 0.06:
        return rnd.choice(['foo', 'x y', 'a+', '+', 'abc def', '1 2', '==', '5 %% 2', 'is', 'case', '1 + + 2', '3 ++ 4'])
    if r < 0.40:
        kind = rnd.choice(['int', 'int', 'int', 'float'])
        op = rnd.choice(['+', '-', '*', '/', '+', '*'])
        a, b = atom(rnd, refs, kind), atom(rnd, refs, kind)
        if op == '/' and safe_div and rnd.random() < 0.9 and b in ('0', '0.0', '-0.0'):
            b = '4' if kind == 'int' else '4.0'
        sp = rnd.choice(['', ' ', '  '])
        return a + sp + op + sp + b
    if r < 0.47:
        return rnd.choice(['!', 'not ', 'NOT ', 'not']) + atom(rnd, refs, 'bool')
    if r < 0.62:
        kind = rnd.choice(['int', 'float', 'word', 'word'])
        return atom(rnd, refs, kind) + rnd.choice(['==', '!=', '>', '<', ' == ', ' != ', ' > ', ' < ']) + atom(rnd, refs, kind)
    if r < 0.70:
        kind = rnd.choice(['int', 'float', 'bool', 'word'])
        return atom(rnd, refs, kind) + rnd.choice(['|', '&', ' | ', ' & ']) + atom(rnd, refs, kind)
    if r < 0.78:
        return atom(rnd, refs, 'bool') + rnd.choice(['?', ' ? ']) + rnd.choice(['1', 'abc', '7', 'fasta', 'x']) + rnd.choice([':', ' : ']) + rnd.choice(['2', 'def', '0', 'embl', 'y'])
    if r < 0.85:
        names = rnd.sample(WORDS, rnd.randint(1, 4))
        t = atom(rnd, refs, 'word')
        return t + rnd.choice(['==', '!=']) + '{' + rnd.choice(['|', ' | ']).join(names) + rnd.choice(['}', '|}', ' }', ''])
    if r < 0.92:
        cases = ['%s:%s' % (rnd.choice(WORDS + ['f', 'ge', 'em']), rnd.choice(['1', '2', 'one', 'x'])) for _ in range(rnd.randint(1, 4))]
        if rnd.random() < 0.6:
            cases.append('else:%s' % rnd.choice(['9', 'dflt', 'z']))
        return atom(rnd, refs, 'word') + rnd.choice(['=', ' = ']) + rnd.choice([',', ', ', ' ']).join(cases)
    if r < 0.96:
        return rnd.choice(['file:', 'FILE: ', 'File:']) + rnd.choice(['a/b/c.txt', 'x.fasta', 'dir/file', 'embl::my.file:ent1', 'a.b.c', 'Only', 'UPPER.TXT', '/p/q-r_s.t', 'x:y', '..', '9.9']) if rnd.random() < 0.8 else 'file:' + atom(rnd, refs, 'word')
    if r < 0.98:
        return rnd.choice(['is:', 'IS: ', 'is:x', 'Is: abc']) + ('' if rnd.random() < 0.7 else atom(rnd, refs, 'word'))
    return 'value:' + rnd.choice(['nosuchvariable', 'installdirectory', 'rootdirectory', 'BASEDIRECTORY', 'emboss_installdirectory', 'zzz'])


def fun_value(rnd, refs, plain_refs):
    r = rnd.random()
    if r < 0.30:
        return rnd.choice(plain_refs) if plain_refs else '$(today)'
    if r < 0.40 and plain_refs:
        return rnd.choice(['a', '1', 'x_', '']) + rnd.choice(plain_refs) + rnd.choice(['', 'b', '2', '_z'])
    if r < 0.46 and plain_refs:
        return rnd.choice(plain_refs) + rnd.choice(plain_refs)
    if r < 0.88:
        return '@(' + function_text(rnd, refs) + ')'
    if r < 0.94:
        return rnd.choice(['x', '1', '']) + '@(' + function_text(rnd, refs) + ')' + rnd.choice(['', 'y', '7']) + '@(' + function_text(rnd, refs) + ')'
    if r < 0.97:
        return '@(' + function_text(rnd, refs) + rnd.choice([')@(', ') @(']) + function_text(rnd, refs) + ')'
    return rnd.choice(['@(', '@()', '@(x', 'a@b', '@ (1+2)', '$(today', '@(1+2', '@((1+2))'])


def fun_row(rnd, prog, base, items):
    args = list(base['args'])
    order = N.acd_order(prog)
    keys = [e[2] for e in order]
    name_of = lambda it: it[2]
    cands = [i for i in items if i[0] in ('P', 'Q', 'A') and i[4] in TARGET_TYPES]
    seq_params = [i for i in items if i[0] == 'P' and i[4] in ('sequence', 'seqall')]
    general = ['auto', 'warning', 'stdout', 'verbose', 'filter']
    for _ in range(rnd.choice([1, 1, 1, 2, 2, 3])):
        it = rnd.choice(cands)
        here = keys.index(N.item_key(it))
        refs, plain = [], []
        # references to items defined earlier: an item given on the command line (or an associated qualifier of the sequence) and the variables
        pre = [i for i in items if i[0] in ('Q', 'A') and i[4] in ('integer', 'float', 'boolean', 'string') and N.item_key(i) in keys and keys.index(N.item_key(i)) < here]
        for _ in range(rnd.choice([0, 1, 1, 2])):
            if not pre:
                break
            ref = rnd.choice(pre)
            if rnd.random() < 0.7:
                val = {'integer': int_text, 'float': float_text}.get(ref[4], lambda r: rnd.choice(['Y', 'n', 'yes', 'No', 'true', '0']) if ref[4] == 'boolean' else rnd.choice(WORDS))(rnd)
                nm = W.numbered(ref, rnd)
                args = W.insert(rnd, args, items, ['-%s=%s' % (nm, val)] if ref[4] in ('boolean', 'toggle') else ['-' + nm, val])
            text = '$(%s)' % (ref[2] + (str(ref[3]) if ref[0] == 'A' and ref[3] and rnd.random() < 0.5 else ''))
            refs.append(text)
            plain.append(text)
        for sp in seq_params:
            if keys.index(N.item_key(sp)) < here and rnd.random() < 0.6:
                a = rnd.choice(['', '.length', '.begin', '.end', '.name', '.usa', '.protein', '.nucleic', '.isdefined', '.bogus'])
                text = '$(%s%s)' % (sp[2], a)
                plain.append(text)
                if a in ('.length', '.begin', '.end', '.protein', '.nucleic'):
                    refs.append(text)
        if rnd.random() < 0.35:
            extra = rnd.choice(['$(today)', '$(acdprotein)', '$(%s)' % prog, '$(%s)' % rnd.choice(general), '$(today.isdefined)', '$(acdprotein.isdefined)', '$(today.x)'])
            plain.append(extra)
            if rnd.random() < 0.5:
                refs.append(extra)
        v = fun_value(rnd, refs, plain)
        nme = W.numbered(it, rnd)
        if it[4] in ('outfile', 'seqout', 'report') or (it[0] == 'P' and it[4] in ('outfile', 'seqout', 'report')):
            v = 'o_' + v if rnd.random() < 0.7 else v                       # a relative name: the value of the expression names a file of the work directory (a value with a slash is a directory that does not exist)
        if it[4] in ('boolean', 'toggle') or rnd.random() < 0.3:
            args = W.insert(rnd, args, items, ['-%s=%s' % (nme, v)])
        else:
            args = W.insert(rnd, args, items, ['-' + nme, v])
    return args, dict(base['files']), {'sigfpe': True}


GENS = dict(N.GENS, acdfun=fun_row)


def make_gen(group, progs):
    cache = {}

    def gen(rnd, i, d):
        prog = progs[i % len(progs)]
        if prog not in cache:
            cache[prog] = W.profile(prog)
        items = cache[prog]
        b = base_row(rnd, prog)
        if group == 'acdcmd':
            args, files = list(b['args']), dict(b['files'])
            if rnd.random() >= 0.2:
                for _ in range(1 + (rnd.random() < 0.25)):
                    args = W.mutate(rnd, args, items)
            if W.mentions_squick(args):
                STATS['squick'] = STATS.get('squick', 0) + 1
                return gen(rnd, i, d)
            extra = {}
        else:
            args, files, extra = GENS[group](rnd, prog, b, items)
        extra = dict(extra)
        extra.update({k: v for k, v in b.items() if k not in ('args', 'files') and k not in W.SKIP_EXTRAS})
        extra['prog'] = prog
        with tempfile.TemporaryDirectory() as t:
            w = os.path.join(t, 'w')
            os.mkdir(w)
            rc, o, e, of, hang = L.run(prog, args, files, w, env=dict(os.environ, TZ='UTC'))
        skipped = W.classify_unported(e, of, prog) if group == 'acdcmd' else ''
        if skipped and skipped != 'variable':
            STATS[skipped] = STATS.get(skipped, 0) + 1
            return gen(rnd, i, d)
        if skipped == 'variable' and group == 'acdcmd':
            STATS[skipped] = STATS.get(skipped, 0) + 1
            return gen(rnd, i, d)
        if (rc == 0 and not hang and 'Version: EMBOSS' not in e and e != 'EMBOSS:6.6.0.0\n') or (rc == 1 and 'terminated:' in e):
            extra['vg'] = True
        return args, files, extra
    return gen


if __name__ == '__main__':
    name = sys.argv.pop(1)
    safe_output(sys.argv[1])
    group, rest = name.split('_', 1)
    family = rest.split('.', 1)[0]
    assert group in GROUPS and family in FAMILIES and rest.endswith('.r'), name
    progs = FAMILIES[family]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else ROWS_PER_PROGRAM[group] * len(progs)
    L.enable_unbounded()
    L.main(progs[0], make_gen(group, progs), n)
    print('rows skipped:', STATS, file=sys.stderr)
