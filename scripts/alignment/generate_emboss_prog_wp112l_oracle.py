#!/usr/bin/env python3
"""B09 WP112l (F458 -) oracle of the command-line layer of the ACD library of EMBOSS 6.6.0 for every ported program (the programs of the six Seqeron.Genomics.Emboss.* assemblies that have a command-line runner):
    acdcmd_sequenceformats acdcmd_repeats acdcmd_orf acdcmd_motifs acdcmd_pairwise acdcmd_emma
    <program> -auto ARGS ...      every row: arguments, input files, standard output, error stream, exit status, written files (see emboss_prog_oracle_lib.py)
Every row is an ordinary run of the program (a row of its earlier oracle set: valid input and options) with one or two changes at the command line, of these classes:
    unknown qualifiers (random names, misspelt real names, `-no` + unknown, `--x`, `/x`, `-x=1`, numbered and mastered forms: -sbegin9, -bogus_sequence), ambiguous and unique abbreviations of the real qualifiers (the
    warnings `ambiguous qualifier ...`), a missing value (last token, before another qualifier, `-qual=`), the `no` prefix (on a boolean with a value, on a non-boolean), parameters that are too many, and bad values of every
    type of the ACD (integer, float, boolean, list / select / menu, range, string, files; the messages of the library, the `Died:` line) and the general qualifiers (-help, -version, -verbose, -warning, ...).
The rows are generated over the full list of ported programs (every program gets the same number of rows of each class); the profile of every program (its ACD items) is read from the installed program (generate_emboss_acd_profiles.py).
The clock of the run is fixed (time() = the epoch of the row), every row is run twice and a row whose two runs differ is dropped; a row whose run reads or writes invalid memory (valgrind; only rows that get beyond the
command line) or dies by a signal is stored with the status -11 (the port refuses it).
The generator writes only into its own work directories (a temporary directory). It REFUSES (SystemExit) an output path (the first argument) that is absolute or has a `..` component, and the library (emboss_prog_oracle_lib.py
`refuse_unsafe`, `run`) refuses to run a row whose arguments name an absolute path (but /dev/null, /dev/stdout, /dev/stderr) or a `..` component, and stops when a run changed the root directory or the directory of the work directory.
Usage: python3 scripts/alignment/generate_emboss_prog_wp112l_oracle.py SET OUT.jsonl.gz [n] [seed]      (needs EMBOSS 6.6.0; OUT is a relative path without `..`)"""
import glob, gzip, json, os, re, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_emboss_acd_profiles as P  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
FAMILIES = {
    'acdcmd_sequenceformats': ['revseq', 'transeq', 'extractseq', 'extractalign', 'cutseq', 'degapseq', 'trimseq', 'skipseq', 'nthseq', 'notseq', 'pasteseq', 'trimest', 'newseq', 'yank', 'seqcount', 'splitter', 'maskseq', 'maskambignuc', 'maskambigprot',
                               'trimspace', 'nospace', 'notab', 'noreturn', 'shuffleseq', 'msbar', 'makenucseq', 'makeprotseq', 'nthseqset', 'seqretsetall', 'sizeseq', 'splitsource', 'listor', 'infoseq', 'wordcount', 'seqxref', 'showorf', 'prettyseq',
                               'drfinddata', 'dbtell', 'showdb'],
    'acdcmd_repeats': ['wordmatch', 'seqmatchall', 'einverted', 'palindrome', 'polydot', 'dottup', 'dotpath'],
    'acdcmd_orf': ['checktrans', 'getorf', 'plotorf', 'sixpack', 'tcode'],
    'acdcmd_motifs': ['consambig', 'marscan', 'patmatdb', 'patmatmotifs', 'prosextract', 'showseq', 'tfscan', 'vectorstrip'],
    'acdcmd_pairwise': ['aligncopy', 'aligncopypair', 'cons', 'infoalign', 'merger', 'plotcon', 'prettyplot', 'profit', 'prophecy', 'prophet', 'tranalign', 'wordfinder'],
    'acdcmd_emma': ['emma'],
}
NUMBER = {'acdcmd_sequenceformats': 480, 'acdcmd_repeats': 252, 'acdcmd_orf': 220, 'acdcmd_motifs': 240, 'acdcmd_pairwise': 240, 'acdcmd_emma': 240}
SKIP_EXTRAS = {'vg', 'beyond', 'user_run', 'without', 'emboss_clustalw', 'clustalw_link', 'rc_home', 'rc_dir', 'rchome_env'}
OUTPUT_TYPES = {'outfile', 'seqout', 'seqoutall', 'seqoutset', 'report', 'align', 'featout', 'graph', 'xygraph', 'outdir', 'outcodon', 'outcpdb', 'outdata', 'outmatrix', 'outmatrixf', 'outproperties', 'outdiscrete', 'outdistance',
                'outfreq', 'outtree', 'outscop', 'dirlist'}


def safe_output(path):
    """the generator writes nowhere but below the current directory: an absolute path or a `..` component is refused"""
    if os.path.isabs(path) or '..' in path.replace('\\', '/').split('/') or path.startswith('~'):
        raise SystemExit('refused: the output path must be relative and must not contain ..: ' + path)
    return path


def base_rows(prog):
    rows = []
    for f in glob.glob(os.path.join(ROOT, 'tests', 'Seqeron', '*', 'TestData', 'Alignment', 'emboss_prog_%s_oracle.jsonl.gz' % prog)):
        for line in gzip.open(f, 'rt'):
            r = json.loads(line)
            if r['rc'] == 0 and not r.get('hang') and not any(k.startswith('/') or '..' in k for k in r['files']) and not any(t.startswith('/') or '..' in t for t in r['args']):
                rows.append(r)
    rows.sort(key=lambda r: sum(len(v) for v in r['files'].values()))
    return rows[:max(40, len(rows) * 2 // 3)] if len(rows) > 40 else rows            # the smaller inputs (the runs are repeated and valgrind-checked)


def profile(prog):
    items = []                                              # (kind, master, name, pnum, type)
    for line in P.profile(prog):
        f = line.split(' ')
        if f[0] == 'P':
            items.append(('P', None, f[1], int(f[2]), f[3]))
        elif f[0] == 'Q':
            items.append(('Q', None, f[1], 0, f[2]))
        elif f[0] == 'A':
            items.append(('A', f[1], f[2], int(f[3]), f[4]))
        elif f[0] == 'G':
            items.append(('G', None, f[1], 0, f[2]))
    return items


def units(args, items):
    """the arguments as units (a qualifier with its value)"""
    types = {i[2]: i[4] for i in items}
    out, k = [], 0
    while k < len(args):
        t = args[k]
        if t.startswith('-') and len(t) > 1 and k + 1 < len(args) and types.get(t.lstrip('-')) not in ('boolean', 'toggle') and (not args[k + 1].startswith('-') or re.match(r'^-\d', args[k + 1])):
            out.append([t, args[k + 1]])
            k += 2
        else:
            out.append([t])
            k += 1
    return out


def insert(rnd, args, items, new):
    us = units(args, items)
    us.insert(rnd.randint(0, len(us)), new)
    return [t for u in us for t in u]


def random_word(rnd):
    return ''.join(rnd.choice('abcdefghijklmnopqrstuvwxyz') for _ in range(rnd.randint(2, 9)))


def misspell(rnd, name):
    if len(name) < 3:
        return name + 'x'
    k = rnd.randrange(len(name))
    r = rnd.random()
    if r < 0.33:
        return name[:k] + name[k + 1:]
    if r < 0.66:
        return name[:k] + rnd.choice('qxzjk') + name[k:]
    return name + rnd.choice('xyz')


def value_for(rnd, typ):
    return {'integer': rnd.choice(['1', '5', '30', '-1', '0', '100']), 'float': rnd.choice(['1.5', '0.5', '2', '-1']), 'boolean': 'y', 'toggle': 'y'}.get(typ, rnd.choice(['1', 'abc', 'in.dat', 'x']))


BAD = {
    'integer': ['abc', '1.5', '', '7x', '99999999999999999999', '-1', '0', '+5', ' 3', '0x1f', '1e3', '3 4', '-', '2147483648', '-2147483649'],
    'float': ['abc', '1e999', '.5', '-0.0', 'nan', 'inf', '1,5', '', '1e-999', '0x1p3', '3.4e39', '-3.4e39', '1.', 'e5'],
    'boolean': ['maybe', '2', 'yes', 'NO', '', 'tru', '0', '1', 'N', 'False', 'tRUE', '-1', '1.5', '0.0'],
    'list': ['zzz', '', '0', '1', 'a,b', '2', 'A', '-1', '1;2', 'all'],
    'range': ['a-b', '5-', '@nofile', '1-3,7-9', '0-5', '-3', '3-1', '1', '1-', '2,4', '1:5', 'x', '', '1-2-3', '7-4,1-2'],
    'string': ['', ' ', '*', 'x' * 40, 'a b', '$(x)', '@x', '[', '\\'],
    'file': ['', 'nosuch.dat', '.', 'in.dat', 'sub/x', 'stdout', '/dev/null', '-'],
    'seq': ['', 'nosuch.dat', 'asis::ACGT', 'fasta::in.dat', 'x::in.dat', '@nolist', 'in.dat:1-3', 'in.dat[2:3]', 'embl::in.dat', 'in.dat:foo', 'in.dat:', 'nosuch::in.dat', 'in.dat[', 'in.dat[1:', 'in.dat[:1'],
}


def bad_pool(typ):
    if typ in ('integer', 'float', 'boolean', 'range', 'string'):
        return BAD[typ]
    if typ == 'toggle':
        return BAD['boolean']
    if typ in ('list', 'select', 'menu'):
        return BAD['list']
    if typ in ('sequence', 'seqall', 'seqset', 'seqsetall'):
        return BAD['seq']
    if typ in ('infile', 'datafile', 'matrix', 'matrixf', 'directory', 'features', 'codon', 'cpdb', 'array', 'regexp', 'pattern', 'properties', 'filelist', 'discretestates', 'distances', 'frequencies'):
        return BAD['file']
    return BAD['string']


def numbered(item, rnd):
    """the spelling of an associated qualifier: with the number of its input, without it, or with `_master`"""
    kind, master, nme, pnum, typ = item
    if kind != 'A':
        return nme
    r = rnd.random()
    if r < 0.5 and pnum:
        return nme + str(pnum)
    if r < 0.75:
        return nme + '_' + master
    return nme


def mutate(rnd, args, items):
    names = [i for i in items if i[0] in ('P', 'Q', 'A')]
    allnames = sorted({i[2] for i in items})
    r = rnd.random()
    if r < 0.22:                                                                                  # unknown qualifiers
        kind = rnd.randrange(9)
        w = random_word(rnd)
        real = rnd.choice(allnames)
        if kind == 0:
            new = ['-' + w]
        elif kind == 1:
            new = ['-' + misspell(rnd, real), value_for(rnd, 'integer')]
        elif kind == 2:
            new = ['-no' + w]
        elif kind == 3:
            new = ['--' + w, '1']
        elif kind == 4:
            new = ['/' + w, '1']
        elif kind == 5:
            new = ['-%s=%s' % (w, rnd.choice(['1', '', 'x']))]
        elif kind == 6:
            new = ['-' + rnd.choice(['sbegin', 'send', 'sformat', 'sreverse', 'ufo']) + str(rnd.choice([3, 4, 7, 9])), '1']
        elif kind == 7:
            new = ['-%s_%s' % (rnd.choice(['sbegin', 'send', 'x', w]), rnd.choice(['nosuch', 'sequence', 'outseq', w])), '1']
        else:
            new = ['-' + real + rnd.choice(['9', '_x', '0', '00'])]
        return insert(rnd, args, items, new)
    if r < 0.42:                                                                                  # abbreviations
        it = rnd.choice(items)
        name = it[2]
        n = rnd.randint(1, max(1, len(name) - 1)) if rnd.random() < 0.7 else max(1, len(name) - 1)
        pre = name[:n]
        if rnd.random() < 0.2:
            pre = pre.upper()
        typ = it[4]
        if typ in ('boolean', 'toggle'):
            new = [rnd.choice(['-', '-no', '--', '-']) + pre] + ([rnd.choice(['y', 'n', 'true', 'maybe'])] if rnd.random() < 0.25 else [])
        elif rnd.random() < 0.25:
            new = ['-%s=%s' % (pre, value_for(rnd, typ))]
        else:
            new = ['-' + pre, value_for(rnd, typ)]
        return insert(rnd, args, items, new)
    if r < 0.54:                                                                                  # a missing value
        nb = [i for i in names if i[4] not in ('boolean', 'toggle')]
        it = rnd.choice(nb)
        nme = numbered(it, rnd)
        k = rnd.randrange(4)
        if k == 0:
            return args + ['-' + nme]
        if k == 1:
            return args + ['-' + nme, '-' + rnd.choice(names)[2]]
        if k == 2:
            return insert(rnd, args, items, ['-%s=' % nme])
        return insert(rnd, args, items, ['-' + nme, ''])
    if r < 0.62:                                                                                  # the "no" prefix
        k = rnd.randrange(4)
        nb = [i for i in names if i[4] not in ('boolean', 'toggle')]
        bo = [i for i in names if i[4] in ('boolean', 'toggle')]
        if k == 0 and bo:
            return insert(rnd, args, items, ['-no' + rnd.choice(bo)[2], rnd.choice(['y', 'n', 'x'])])
        if k == 1 and bo:
            return insert(rnd, args, items, ['-no%s=%s' % (rnd.choice(bo)[2], rnd.choice(['y', 'n', '1']))])
        if k == 2 and nb:
            it = rnd.choice(nb)
            return insert(rnd, args, items, ['-no' + numbered(it, rnd), value_for(rnd, it[4])])
        return insert(rnd, args, items, ['-no' + rnd.choice(names)[2]])
    if r < 0.68:                                                                                  # parameters
        extra = rnd.choice([['in.dat'], ['x', 'y'], [''], ['-'], ['--'], ['in.dat', 'in.dat', 'in.dat'], ['asis::ACGT']])
        return insert(rnd, args, items, extra) if rnd.random() < 0.5 else args + extra
    if r < 0.92:                                                                                  # bad values
        it = rnd.choice([i for i in names if i[4] not in OUTPUT_TYPES or rnd.random() < 0.1])
        nme = numbered(it, rnd)
        v = rnd.choice(bad_pool(it[4]))
        if it[4] in ('boolean', 'toggle') or rnd.random() < 0.25:
            return insert(rnd, args, items, ['-%s=%s' % (nme, v)])
        return insert(rnd, args, items, ['-' + nme, v])
    g = rnd.choice(['help', 'version', 'verbose', 'warning', 'error', 'fatal', 'die', 'filter', 'options', 'stdout', 'auto', 'debug'])      # the general qualifiers
    new = [rnd.choice(['-', '-no', '--', '-', '/']) + g]
    if rnd.random() < 0.2:
        new.append(rnd.choice(['y', 'n']))
    return insert(rnd, args, items, new)


STATS = {}


def description(prog):
    """the documentation line of the application item of the ACD file: -noauto (or an abbreviation of it) prints it first"""
    with open(f'/usr/share/EMBOSS/acd/{prog}.acd', encoding='utf-8') as f:
        for line in f:
            m = re.match(r'\s*documentation:\s*"(.*)"\s*$', line)
            if m:
                return m.group(1)
    return ''


def mentions_squick(args):
    """a token that names -squick (read the id and the sequence only) or an abbreviation of it: this generator still skips such rows; the minimal mode is done in B09 WP112n (F460, sets acdsquick_*, generate_emboss_prog_wp112n_oracle.py)"""
    for a in args:
        m = re.match(r'^[-/]-?(no)?([a-z]+)(_[a-z]+)?[0-9]*(=.*)?$', a, re.I)
        if m:
            q = m.group(2).lower()
            if len(q) >= 3 and 'squick'.startswith(q):
                return True
    return False


def classify_unported(err, outfiles, prog=''):
    """the classes of runs that the port does not reproduce yet (the rows R15-12n help text and R15-12o prompts of the worklist; the variable errors are done in B09 WP112n, F461, sets acdvar_*; the debug trace is BLOCKED, R15-12s): the help text (-help), the prompts of the interactive mode (-noauto, a missing parameter), the debug trace (<program>.dbg) and the
    expansion of an ACD variable in a value (`$(x)`: the library names the line of the ACD file)"""
    if err.startswith('Version: EMBOSS:'):
        return 'help'
    if prog and err.startswith(description(prog) + '\n'):
        return 'noauto'
    if 'Unable to get reply from user' in err:
        return 'prompt'
    if any(name.endswith('.dbg') for name in outfiles):
        return 'debug'
    if 'Failed to resolve variable' in err:
        return 'variable'
    return ''


def make_gen(progs):
    cache = {}

    def gen(rnd, i, d):
        prog = progs[i % len(progs)]
        if prog not in cache:
            cache[prog] = (base_rows(prog), profile(prog))
        rows, items = cache[prog]
        base = rnd.choice(rows)
        args = list(base['args'])
        files = dict(base['files'])
        for _ in range(1 + (rnd.random() < 0.25)):
            args = mutate(rnd, args, items)
        if mentions_squick(args):
            STATS['squick'] = STATS.get('squick', 0) + 1
            return gen(rnd, i, d)
        extra = {k: v for k, v in base.items() if k not in ('id', 'prog', 'args', 'files', 'rc', 'out', 'err', 'outfiles', 'hang', 'epoch') and k not in SKIP_EXTRAS}
        extra['prog'] = prog
        # valgrind only for a run that gets beyond the command line (the others end in the library before any data is read)
        with tempfile.TemporaryDirectory() as t:
            w = os.path.join(t, 'w')
            os.mkdir(w)
            rc, o, e, of, hang = L.run('em_cons' if prog == 'cons' else prog, args, files, w, env=dict(os.environ, TZ='UTC'), timetoday=extra.get('timetoday'), edata=extra.get('edata', False))
        skipped = classify_unported(e, of, prog)
        if skipped:
            STATS[skipped] = STATS.get(skipped, 0) + 1
            return gen(rnd, i, d)                                   # a row of a class that the port does not have yet (the rows R15-12n, R15-12o, R15-12q, R15-12s): another one
        if (rc == 0 and not hang and 'Version: EMBOSS' not in e and e != 'EMBOSS:6.6.0.0\n') or (rc == 1 and 'terminated:' in e):
            extra['vg'] = True
        return args, files, extra
    return gen


if __name__ == '__main__':
    name = sys.argv.pop(1)
    safe_output(sys.argv[1])
    progs = FAMILIES[name]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else NUMBER[name]
    L.enable_unbounded()
    L.main(progs[0], make_gen(progs), n)
    print('rows skipped (classes not ported yet):', STATS, file=sys.stderr)
