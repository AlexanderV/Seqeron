#!/usr/bin/env python3
"""ALIGN-MULTI-001 (WP110 leftover, B09 WP110b / F420) oracle: DAMAGED comparison-matrix files of ClustalW 2.1 (`-MATRIX=file`, `-PWMATRIX=file`, `-DNAMATRIX=file`, `-PWDNAMATRIX=file`, matrix SERIES files)
as a process (stdout / stderr / exit status / files), run for real.

Seqeron API: ClustalWProgram.Execute / ClustalWProgram.Run, through ClustalWCommandLine (the messages of SubMatrix::readUserMatrix and SubMatrix::readMatrixSeries: `WARNING: residue x in matrix f not recognised`,
`ERROR: wrong format in matrix f`, `ERROR: too many entries in matrix f`, `ERROR: in f - single matrix expected.`, `ERROR: Bad format in file f`, `ERROR: in file f: lower limit is greater than upper (a-b)`, the series' own
member-file errors, and the continuation of the run after a warning).

Reference (run here): the installed `clustalw` 2.1 (Debian 2.1+lgpl-7).  Every case is run TWICE in two fresh temporary directories; a case whose two runs differ in stdout / stderr / exit status / any file is NOT an oracle row
(side file `<OUT>.nondeterministic.txt`); a case on which the program dies by a signal or never ends is not a row (it has no defined output: e.g. a matrix row with fewer values than the header).  Masked: the clock of `-STATS`,
the random names `/tmp/fileXXXXXX.dnd` of the temporary guide trees.

Groups (>= 300 sets each):
  warn     matrices whose header letters ClustalW does not know (J, O, U, lower case, repeated letters): the warning per letter, then the run goes on with the shifted values
  error    matrices the program refuses: empty / comment-only / digit-only header, missing or surplus rows, rows with too few values, a header of more than 32 letters, a series in a single-matrix option, damage after a warning
  series   `-MATRIX=series-file` (CLUSTAL_SERIES): bad MATRIX lines, limits out of range or inverted, member files missing / damaged / with unknown letters, more than 10 entries
  crossed  (B09 WP110d, F433 / R15-6c) the combinations the groups above leave out: an alignment of a PROTEIN set with `-DNAMATRIX=file` / `-PWDNAMATRIX=file` (CommandLineParser.cpp passes `Protein` to
           setCurrentNameAndNum, so the file name becomes the PROTEIN matrix name: the run uses the never-read zero matrix, the matrix of -MATRIX / -PWMATRIX file / series that was read, or a built-in matrix when the
           file is called exactly blosum / pam / gonnet / id), together with every protein matrix option, damaged files, -QUICKTREE / -TREE / -BOOTSTRAP / -CONVERT; DNA sets with all four options

Output: JSON lines (gzip) {"id","group","mode":"full","args":[...],"files":{name:text},"stdout","stderr","rc","out":{name:text}}.
Usage: python3 scripts/alignment/generate_clustalw_matrix_files_oracle.py OUTFILE.jsonl.gz [setsPerGroup=300] [seed=21]      (needs `clustalw` on PATH)
"""
import gzip, json, os, random, re, sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import generate_clustalw_tree_oracle as T  # noqa: E402

TMP_RE = re.compile(r'/tmp/file[A-Za-z0-9]{6}\.dnd')
GROUPS = ['warn', 'error', 'series', 'crossed', 'typed']
AA = 'ARNDCQEGHILKMFPSTWYVBZX'
NT = 'ACGTUNRYKMSWBDHV'
UNKNOWN = 'JOUjouacgtxb'          # letters the program's amino-acid code list does not hold (U is in it only for some builds: the oracle decides), and lower case


def mask(res):
    rc, so, se, out = T.mask(res)
    return rc, TMP_RE.sub('/tmp/file<TMP>.dnd', so), TMP_RE.sub('/tmp/file<TMP>.dnd', se), {n: TMP_RE.sub('/tmp/file<TMP>.dnd', t) for n, t in out.items()}


def run_case(case):
    a = T.run_once(case['args'], case['files'])
    b = T.run_once(case['args'], case['files'])
    if a is None or b is None:
        return case, 'hang'
    if a[0] < 0 or b[0] < 0:
        return case, 'crash'
    a, b = mask(a), mask(b)
    if a != b:
        return case, 'nondeterministic'
    case['rc'], case['stdout'], case['stderr'], case['out'] = a[0], a[1], a[2], a[3]
    return case, None


# ----------------------------------------------------------------------------------------------------------------------- matrix files
def value(rnd, i, j, mode):
    v = 5 if i == j else rnd.randint(-4, 3)
    return f'{v / 2:.1f}' if mode == 'float' else str(v)


def matrix_text(rnd, letters, mode=None, labelled=None, star=True, comments=True, trailer=None):
    """the EMBOSS / NCBI layout: header of letters, one row per letter (lower triangle, then the rest as the file wants), a '*' row"""
    mode = mode or rnd.choice(['int', 'int', 'float'])
    labelled = rnd.random() < 0.7 if labelled is None else labelled
    k = len(letters)
    lines = []
    if comments:
        lines += rnd.choice([[], ['# matrix written by a test'], ['#', '# two comment lines'], ['', '# after a blank line']])
    sep = rnd.choice([' ', '  ', '\t'])
    lines.append(sep.join([' '] + list(letters) + (['*'] if star else [])).replace('  ', ' ', 1) if rnd.random() < 0.5 else ' ' + sep.join(list(letters) + (['*'] if star else [])))
    for i in range(k + (1 if star else 0)):
        cells = [value(rnd, i, j, mode) for j in range(k + (1 if star else 0))]
        row = ([letters[i] if i < k else '*'] if labelled else []) + cells
        lines.append(sep.join(row))
    if trailer:
        lines += trailer
    return lines


def letters_for(rnd, kind):
    pool = AA if kind == 'protein' else NT
    n = rnd.choice([3, 4, 5, 8, 12, 20, 23]) if kind == 'protein' else rnd.choice([3, 4, 5, 8, 10, 16])
    return ''.join(rnd.sample(pool, min(n, len(pool))))


def join(lines, rnd=None):
    return '\n'.join(lines) + '\n'


def with_unknown(rnd, letters, count=None):
    """insert unknown letters into the header (rows follow, so the matrix itself stays consistent)"""
    count = count or rnd.choice([1, 1, 2, 3])
    out = list(letters)
    for _ in range(count):
        out.insert(rnd.randint(0, len(out)), rnd.choice(UNKNOWN))
    if rnd.random() < 0.15 and out:
        out.insert(rnd.randint(0, len(out)), rnd.choice(out))       # a repeated letter
    return ''.join(out)


# damage on a consistent file (list of lines)
def first_data(lines):
    return next((n for n, l in enumerate(lines) if l.strip() and not l.startswith('#')), None)


def d_empty(rnd, lines):
    return rnd.choice([[], [''], ['# nothing'], ['# a', '', '# b'], ['   '], ['\n']])


def d_digit_header(rnd, lines):
    out = list(lines)
    i = first_data(out)
    if i is None:
        return out
    out[i] = ' ' + ' '.join(str(rnd.randint(1, 30)) for _ in range(rnd.randint(2, 6)))
    return out


def d_header_only(rnd, lines):
    i = first_data(lines)
    if i is None:
        return lines
    return lines[:i + 1]


def d_drop_rows(rnd, lines):
    i = first_data(lines)
    if i is None:
        return lines
    rows = lines[i + 1:]
    if len(rows) < 2:
        return lines
    for _ in range(rnd.choice([1, 1, 2])):
        if len(rows) > 1:
            rows.pop(rnd.randrange(len(rows)))
    return lines[:i + 1] + rows


def d_drop_star_row(rnd, lines):
    out = list(lines)
    for n in range(len(out) - 1, -1, -1):
        if out[n].strip():
            out.pop(n)
            break
    return out


def d_extra_rows(rnd, lines):
    i = first_data(lines)
    if i is None:
        return lines
    row = lines[i + 1] if len(lines) > i + 1 else '0 0'
    return lines + [row] * rnd.choice([1, 2])


def d_short_row(rnd, lines):
    """a row with fewer values than the header (the program stops at 'wrong format' while it still has >= as many as the known residues)"""
    out = list(lines)
    i = first_data(out)
    if i is None:
        return out
    rows = list(range(i + 1, len(out)))
    if not rows:
        return out
    n = rnd.choice(rows)
    toks = out[n].split()
    cut = rnd.randint(1, max(1, len(toks) - 1))
    out[n] = ' '.join(toks[:cut])
    return out


def d_series_in_single(rnd, lines):
    return ['CLUSTAL_SERIES', 'MATRIX 0 50 own', 'MATRIX 50 100 own2'][:rnd.choice([2, 3])]


def d_too_many(rnd, lines):
    i = first_data(lines)
    if i is None:
        return lines
    letters = ''.join(rnd.choice('ABCDEFGHIJKLMNOPQRSTUVWXYZ') for _ in range(rnd.choice([32, 33, 34, 40])))
    return lines[:i] + [' ' + ' '.join(letters)] + lines[i + 1:]


def d_trailing_lines(rnd, lines):
    return lines + rnd.choice([['!'], ['#'], ['! end', '1 1 1'], ['', '# x']])


DAMAGE = [d_empty, d_digit_header, d_header_only, d_drop_rows, d_drop_rows, d_drop_star_row, d_extra_rows, d_short_row, d_series_in_single, d_too_many, d_trailing_lines]


# ----------------------------------------------------------------------------------------------------------------------- the runs
OPTS = {'protein': ['-MATRIX', '-PWMATRIX'], 'dna': ['-DNAMATRIX', '-PWDNAMATRIX']}


def sequences(rnd, kind):
    kind, seqs = T.make_set(rnd, kind=kind, n=rnd.choice([3, 4, 5]), minlen=14, maxlen=50)
    names = T.make_names(rnd, len(seqs))
    return kind, names, seqs


VERBS = ['-ALIGN', '-ALIGN', '-ALIGN', '-TREE', '-BOOTSTRAP=5', '-CONVERT', '-QUICKTREE', '']


def command(rnd, kind, names, seqs, opts, verb=None):
    """a command that reads the matrices; the matrix options are given as typed (-MATRIX=file)"""
    files = {'in.fa': T.fasta(names, seqs)}
    args = ['-INFILE=in.fa', '-TYPE=' + kind.upper()]
    verb = rnd.choice(VERBS) if verb is None else verb
    if verb:
        args.append(verb)
    if verb == '-CONVERT':
        args.append('-OUTPUT=' + rnd.choice(['FASTA', 'GCG']))
    elif rnd.random() < 0.3:
        args.append('-OUTPUT=FASTA')
    args += opts
    if rnd.random() < 0.1:
        args.append('-QUIET')
    return args, files


def choose_options(rnd, kind, verb):
    """the matrix options of a command. ClustalW sets the PROTEIN matrix name from -DNAMATRIX / -PWDNAMATRIX files as well (CommandLineParser.cpp passes `Protein` to setCurrentNameAndNum), so an alignment of a protein
    set with such an option runs on a never-read protein matrix: the groups warn / error / series keep to the options of the sequence type (their rows are those of WP110b); the group `crossed` (WP110d) holds the combinations."""
    pool = OPTS['protein'] + OPTS['dna'] if verb in ('-CONVERT', '-TREE', '-BOOTSTRAP=5') else OPTS[kind]
    return rnd.sample(pool, min(len(pool), rnd.choice([1, 1, 2, 2])))


def g_warn(rnd, i):
    kind, names, seqs = sequences(rnd, rnd.choice(['protein', 'protein', 'dna']))
    opts, extra = [], {}
    verb = rnd.choice(VERBS)
    chosen = choose_options(rnd, kind, verb)
    for n, o in enumerate(chosen):
        k = 'protein' if o in OPTS['protein'] else 'dna'
        letters = with_unknown(rnd, letters_for(rnd, k))
        fname = f'm{n}.mat'
        extra[fname] = join(matrix_text(rnd, letters))
        opts.append(f'{o}={fname}')
    args, files = command(rnd, kind, names, seqs, opts, verb)
    files.update(extra)
    return args, files


def g_error(rnd, i):
    kind, names, seqs = sequences(rnd, rnd.choice(['protein', 'protein', 'dna']))
    opts, extra = [], {}
    verb = rnd.choice(VERBS)
    chosen = choose_options(rnd, kind, verb)
    bad = rnd.randrange(len(chosen))
    for n, o in enumerate(chosen):
        k = 'protein' if o in OPTS['protein'] else 'dna'
        letters = letters_for(rnd, k)
        if rnd.random() < 0.35:
            letters = with_unknown(rnd, letters)                                  # a warning before the error
        lines = matrix_text(rnd, letters)
        if n == bad or rnd.random() < 0.2:
            for _ in range(rnd.choice([1, 1, 1, 2])):
                lines = rnd.choice(DAMAGE)(rnd, lines)
        fname = f'm{n}.mat'
        extra[fname] = join(lines)
        opts.append(f'{o}={fname}')
    args, files = command(rnd, kind, names, seqs, opts, verb)
    files.update(extra)
    return args, files


def series_file(rnd, files, members):
    lines = rnd.choice([[], ['# series'], ['', '# series']]) + ['CLUSTAL_SERIES', '']
    for n, (lo, hi, name) in enumerate(members):
        # a lowercase "matrix" line is not an entry for the program; the first line is always one, because a series without any entry makes the program read the uninitialised variable n of readMatrixSeries (exit 1, exit 0 or a crash, depending on the call): no defined output
        forms = [f'MATRIX {lo} {hi} {name}', f'MATRIX {lo}  {hi}\t{name}'] + ([f'matrix {lo} {hi} {name}'] if n else [])
        lines.append(rnd.choice(forms) if rnd.random() < 0.9 or len(members) > 10 else f'MATRIX {lo} {hi}')
    return lines


def g_series(rnd, i):
    kind, names, seqs = sequences(rnd, 'protein')
    files = {}
    members = []
    ranges = [(0, 30), (30, 60), (60, 100), (0, 100)]
    count = rnd.choice([1, 2, 2, 3, 4, 11, 12])
    for n in range(count):
        lo, hi = ranges[n % 4] if rnd.random() < 0.85 or count > 10 else rnd.choice([(-5, 20), (10, 101), (50, 20), (30, 30), (0, 200), (7, 7)])
        fname = f's{n}.mat'
        r = rnd.random() if count < 11 else 0.9   # a series longer than ten entries is read whole, to reach "more entries than allowed"
        if r < 0.15:
            pass                                                                   # a member file that is not there
        else:
            letters = letters_for(rnd, 'protein')
            if r < 0.3:
                letters = with_unknown(rnd, letters)
            lines = matrix_text(rnd, letters)
            if r < 0.5:
                lines = rnd.choice(DAMAGE[:-4] + [d_short_row, d_extra_rows])(rnd, lines)
            files[fname] = join(lines)
        members.append((lo, hi, fname))
    files['series.mat'] = join(series_file(rnd, files, members))
    args, extra = command(rnd, kind, names, seqs, ['-MATRIX=series.mat'] + (['-PWMATRIX=' + rnd.choice(['id', 'blosum', 'pam'])] if rnd.random() < 0.2 else []))
    files.update(extra)
    return args, files


BUILTIN_NAMES = ['blosum', 'pam', 'gonnet', 'id']


def dna_option_file(rnd, fname, kind_of_letters):
    letters = letters_for(rnd, kind_of_letters)
    if kind_of_letters == 'dna' and rnd.random() < 0.6:
        letters = rnd.choice(['ABCDGHKMNRSTUVWXY', 'ATGCSWRYKMBVHDNU', 'ACGTRYKMSWBDHVN'])    # the layouts a nucleotide matrix really has (13 letters or more: the transition weights index it)
    if rnd.random() < 0.15:
        letters = with_unknown(rnd, letters)
    lines = matrix_text(rnd, letters)
    if rnd.random() < 0.08:
        lines = rnd.choice(DAMAGE)(rnd, lines)                                                # the file is read and refused whatever the sequence type
    return join(lines)


def g_crossed(rnd, i, typed=False):
    """protein sets (mostly) with DNA-matrix files and every protein matrix option; DNA sets with all of them.
    typed (group `typed`, B09 WP110e F436): only the protein alignments `-ALIGN` whose options the typed MCP tool multiple_align_clustalw can be given (the matrix options, -GAPOPEN / -PWGAPOPEN, -NEGATIVE, -NOWEIGHTS, -MAXDIV, -OUTPUT=CLUSTAL|FASTA),
    each with at least one nucleotide-matrix option"""
    kind, names, seqs = sequences(rnd, 'protein' if typed else rnd.choice(['protein'] * 8 + ['dna'] * 2))
    files, opts = {}, []
    # protein matrix options: built-in, one file, a series, none
    pw = rnd.choice(['none', 'none', 'builtin', 'file'])
    pr = rnd.choice(['none', 'builtin', 'file', 'series'])
    if pw == 'builtin':
        opts.append('-PWMATRIX=' + rnd.choice(BUILTIN_NAMES))
    elif pw == 'file':
        files['pw.mat'] = join(matrix_text(rnd, letters_for(rnd, 'protein')))
        opts.append('-PWMATRIX=pw.mat')
    if pr == 'builtin':
        opts.append('-MATRIX=' + rnd.choice(BUILTIN_NAMES))
    elif pr == 'file':
        files['pr.mat'] = join(matrix_text(rnd, letters_for(rnd, 'protein')))
        opts.append('-MATRIX=pr.mat')
    elif pr == 'series':
        members = []
        for n, (lo, hi) in enumerate(rnd.choice([[(0, 40), (40, 100)], [(0, 100)], [(0, 30), (30, 60), (60, 100)]])):
            files[f's{n}.mat'] = join(matrix_text(rnd, letters_for(rnd, 'protein')))
            members.append((lo, hi, f's{n}.mat'))
        files['series.mat'] = join(series_file(rnd, files, members))
        opts.append('-MATRIX=series.mat')
    # nucleotide matrix options: files (the point of the group), now and then built-in names
    which = rnd.choice(['both', 'both', 'dna', 'pwdna', 'dna', 'pwdna'])
    for opt, tag in (('-DNAMATRIX', 'd'), ('-PWDNAMATRIX', 'p')):
        if which not in ('both', 'dna' if tag == 'd' else 'pwdna'):
            continue
        r = rnd.random()
        if r < 0.07:
            opts.append(f'{opt}=' + rnd.choice(['IUB', 'CLUSTALW', 'iub', 'clustalw']))
        elif r < 0.2:
            name = rnd.choice(BUILTIN_NAMES + ['PAM', 'Gonnet'])                          # a file whose NAME is a built-in protein matrix: the name decides (exact, lower case)
            files[name] = dna_option_file(rnd, name, rnd.choice(['dna', 'protein']))
            opts.append(f'{opt}={name}')
        else:
            files[f'{tag}.mat'] = dna_option_file(rnd, f'{tag}.mat', rnd.choice(['dna', 'dna', 'protein']))
            opts.append(f'{opt}={tag}.mat')
    rnd.shuffle(opts)
    if typed:
        if not any(o.upper().startswith(('-DNAMATRIX=', '-PWDNAMATRIX=')) for o in opts):
            files['d.mat'] = dna_option_file(rnd, 'd.mat', rnd.choice(['dna', 'protein']))
            opts.append('-DNAMATRIX=d.mat')
        verb = rnd.choice(['-ALIGN'] * 10 + ['-ALIGN -NEGATIVE', '-ALIGN -NOWEIGHTS', '-ALIGN -MAXDIV=40', '-ALIGN -GAPOPEN=5 -PWGAPOPEN=5'])
    else:
        verb = rnd.choice(['-ALIGN'] * 12 + ['-QUICKTREE'] * 2 + ['-TREE', '-BOOTSTRAP=5', '-CONVERT', '-ALIGN -NEGATIVE', '-ALIGN -NOWEIGHTS', '-ALIGN -MAXDIV=40', '-ALIGN -GAPOPEN=5 -PWGAPOPEN=5'])
    args, f2 = command(rnd, kind, names, seqs, opts, '')
    args[2:2] = verb.split()                                                              # command() adds the options after the verb: the verb goes right after -TYPE
    if verb == '-CONVERT':
        args.append('-OUTPUT=FASTA')
    elif rnd.random() < 0.4:
        args.append('-OUTPUT=' + rnd.choice(['FASTA', 'CLUSTAL'] if typed else ['FASTA', 'CLUSTAL', 'GCG', 'PHYLIP']))
    files.update(f2)
    return args, files


GEN = {'warn': g_warn, 'error': g_error, 'series': g_series, 'crossed': g_crossed, 'typed': lambda rnd, i: g_crossed(rnd, i, True)}


def make_cases(group, count, seed):
    rnd = random.Random(f'{seed}/{group}')
    cases = []
    while len(cases) < count:
        args, files = GEN[group](rnd, len(cases))
        cases.append({'id': f'{group}-{len(cases) + 1:04d}', 'group': group, 'mode': 'full', 'args': [T.casing(rnd, a) for a in args], 'files': files})
    return cases


def main():
    out = sys.argv[1]
    per = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    seed = sys.argv[3] if len(sys.argv) > 3 else '21'
    groups = os.environ.get('CW_GROUPS', ','.join(GROUPS)).split(',')
    over = int(per * 1.4) + 8
    allcases = []
    for g in groups:
        allcases += make_cases(g, over, seed)
    results = {g: [] for g in groups}
    bad = []
    with ThreadPoolExecutor(max_workers=os.cpu_count() or 4) as ex:
        for case, problem in ex.map(run_case, allcases):
            if problem:
                bad.append((case['id'], problem, case['args']))
            else:
                results[case['group']].append(case)
    with open(out, 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as gz:
        for g in groups:
            rows = results[g][:per]
            if len(rows) < per:
                print(f'WARNING group {g}: only {len(rows)} deterministic cases', file=sys.stderr)
            print(f'{g}: {len(rows)} oracle rows; rc {sorted(Counter(r["rc"] for r in rows).items())}', file=sys.stderr)
            for row in rows:
                gz.write((json.dumps(row, ensure_ascii=True, separators=(',', ':')) + '\n').encode('ascii'))
    with open(out + '.nondeterministic.txt', 'w') as f:
        for b in bad:
            f.write(f'{b[0]}\t{b[1]}\t{" ".join(b[2])}\n')
    print('not oracle rows:', sorted(Counter(b[1] for b in bad).items()), file=sys.stderr)


if __name__ == '__main__':
    main()
