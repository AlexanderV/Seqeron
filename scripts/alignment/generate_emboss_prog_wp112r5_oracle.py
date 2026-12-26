#!/usr/bin/env python3
"""B09 WP113 (F491 -) oracle of the command lines of the two EMBOSS 6.6.0 programs preg and dreg (family regexp, sets `<group>_regexp.r5`):
    group = acdcmd | acdsquick | acdvar | acdfun | acdrun   (the groups of generate_emboss_prog_wp112r2_oracle.py; acdrun = ORDINARY accepted runs only, every row with a regular expression of its own)
The base rows (an ordinary run of the installed program, status 0) are made here from random sequences and regular expressions of our own (literals, classes, quantifiers, lazy and possessive items, anchors, alternation, groups,
back references, look-around, named groups, options, escapes, patterns the compiler of the PCRE refuses, pattern files `@file` with -pformat simple / fasta and -pname); the groups and the classes of changes are those of
generate_emboss_prog_wp112r_oracle.py (this file registers its BASES and reuses its `make_gen`). Every row is run twice (byte-compared), under the faketime shim, and the rows that read or write invalid memory (valgrind) are stored
with the status -11 (the port refuses them); a run that does not end (the search loop of embPatternRegexSearchAll that meets a start with more matches than the result vector holds) is stored as a hanging row (-25).
Expressions of the classes that the matcher of the repository is known not to reproduce (a repeated atomic or possessive group, B09 WP113b) are left out.
The generator writes only into its own work directories (a temporary directory); it REFUSES (SystemExit) an output path that is absolute, starts with `~` or has a `..` component.
Usage: python3 scripts/alignment/generate_emboss_prog_wp112r5_oracle.py SET OUT.jsonl.gz [n] [seed]      (needs EMBOSS 6.6.0; OUT is a relative path without `..`)"""
import os, random, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_emboss_prog_wp112r_oracle as R  # noqa: E402
import generate_emboss_prog_wp112r2_oracle as G  # noqa: E402
import generate_emboss_prog_wp112r2_motifs as M  # noqa: E402
from generate_emboss_prog_wp112r_oracle import base, maybe  # noqa: E402,F401

FAMILIES = {'regexp': ['preg', 'dreg']}
GROUPS = G.GROUPS
ROWS_PER_PROGRAM = {'acdcmd': 110, 'acdsquick': 105, 'acdvar': 105, 'acdfun': 110, 'acdrun': 200}          # 2 programs: 220 / 210 / 210 / 220 rows (every group over 200), 400 ordinary runs with 400 expressions
R.GENS['acdrun'] = lambda rnd, prog, b, items: (list(b['args']), dict(b['files']), {})
NUC, AA = 'ACGT', 'ACDEFGHIKLMNPQRSTVWY'

QUOTED_REPEAT = re.compile(r'\(\?>.*\)(?:[*+?]|\{\d)')
POSSESSIVE_GROUP = re.compile(r'\)(?:[*+?]|\{\d+(?:,\d*)?\})\+')

ERRORS = ['(A', 'A)', '[A', '*A', 'A**', '(?<', '\\', 'A{2,1}', '(?P=n)', '\\1', 'A{99999}', '(?<n>A)(?<n>C)', '[Z-A]', '(?', '(?P<1>A)', '(?<=A+)C', 'A(?=', '\\k<n>', '(?#', '[[:foo:]]', '(?(1)A|B|C)', '\\p{L', '+A', '?', 'A{1,2}{3}', '(?R', 'A\\x{FFFFFFF}', '\\c', '(*FOO)A', '(?C256)A', '(?+0)', '[\\d-z]']
CURATED = ['\\bA', 'A\\B', '^A', 'A$', '\\AA', 'A\\Z', 'A\\z', '\\G\\w', '(?i)ac', '(?s).C', '(?m)^A', '(?x) A C', '(?U)A+', '(?-i)A', '(?:A|C)G', '(*FAIL)', 'A(*FAIL)|C', '(*COMMIT)A', 'A\\K', '\\C', '\\Qa.c\\E', '\\x41', '\\x{41}', '\\101', '\\d', '\\w+', '\\s', '\\S+', '\\h', '\\v',
           '\\R', '\\N', '\\X', '\\p{L}', '[[:alpha:]]+', '[[:^digit:]]+', '[]A]', '[^]A]+', '(?#c)A', '(?|(A)|(C))', '(A)|(C)', '(?<n>A)\\k<n>', '(?P<n>A)(?P=n)', "(?'q'A)\\g{q}", '(?1)', '(A)(?1)', '(?R)', '(A)?(?(1)C|G)', '(?(?=A)AC|G)', '(?(DEFINE)(?<d>A))(?&d)',
           '(A|AC)(C|CG)', 'A|AC|ACG', '(?:A|AC|ACG)+', '(A*)*', '(A*)+', '(A+)+C', '(A|AA)+', '(?>A+)C', 'A++C', '(?:A?){3}A{3}']


def wrap(s, w):
    return '\n'.join(s[i:i + w] for i in range(0, len(s), w))


def subject(rnd, protein):
    """a sequence with repeated motifs (the expressions find something in it)"""
    alpha = AA if protein else NUC
    unit = ''.join(rnd.choice(alpha) for _ in range(rnd.randint(2, 5)))
    parts = []
    for _ in range(rnd.randint(4, 14)):
        r = rnd.random()
        if r < 0.3:
            parts.append(unit * rnd.randint(1, 4))
        elif r < 0.45:
            parts.append(rnd.choice(alpha) * rnd.randint(2, 7))
        else:
            parts.append(''.join(rnd.choice(alpha) for _ in range(rnd.randint(3, 14))))
    return ''.join(parts)


def regex_pattern(rnd, seq, protein):
    """a regular expression of the notation of PCRE: mostly one that occurs in seq, sometimes an expression of the syntax tests, sometimes one the compiler refuses"""
    alpha = AA if protein else NUC
    r = rnd.random()
    if r < 0.05:
        return rnd.choice(ERRORS)
    if r < 0.22:
        return rnd.choice(CURATED)
    st = rnd.randint(0, max(0, len(seq) - 8))
    w = seq[st:st + rnd.randint(2, 6)]
    a, b = w[0], w[-1]
    c = rnd.choice(alpha)
    kind = rnd.randint(0, 33)
    table = [
        lambda: w, lambda: w.lower(), lambda: '[' + a + c + ']' + w[1:], lambda: '[^' + a + ']+', lambda: a + '.' + w[2:], lambda: a + '.*' + b, lambda: a + '.*?' + b, lambda: a + '+',
        lambda: a + '{2,3}', lambda: a + '*?' + b, lambda: a + '?' + w[1:], lambda: '(' + w[:2] + '|' + c + w[1:2] + ')' + w[2:], lambda: '(' + a + ')(' + w[1:2] + ')' + w[2:], lambda: '((' + a + ')(' + w[1:2] + '))',
        lambda: '^' + w, lambda: w + '$', lambda: '\\b' + w, lambda: w + '\\B', lambda: a + '(?=' + w[1:2] + ')', lambda: a + '(?!' + c + ')', lambda: '(?<=' + a + ')' + w[1:], lambda: '(?<!' + c + ')' + w,
        lambda: '(?<n>' + a + ')' + w[1:], lambda: '(?P<n>' + a + ')' + w[1:], lambda: '(' + a + ')\\1', lambda: a + '*', lambda: a + '{0,3}', lambda: '[' + ''.join(rnd.sample(alpha, rnd.randint(2, min(5, len(alpha))))) + ']{2,4}',
        lambda: '(?:' + w + ')+', lambda: '(' + w[:2] + ')+', lambda: a + '|' + w, lambda: '.' + w[1:], lambda: w[:2] + '.{1,3}' + b, lambda: '(?i)' + w, lambda: a + '++' + w[1:], lambda: '\\w' + a,
    ]
    if protein and kind >= 29:
        return rnd.choice(['[KR]{2}', 'C.{2,4}C', 'N[^P][ST]', '[LIVM]{3}', 'G.G..G', '[ST]P', '(?:[LIVM]){2,}', 'K[RK]', '^M', 'A{3,}', '[DE]{2}.[KR]', 'P.P', 'L+', 'S.S'])
    return table[kind % len(table)]()


def clean(rnd, seq, protein):
    p = regex_pattern(rnd, seq, protein)
    for _ in range(8):
        up = p.upper()
        if not (QUOTED_REPEAT.search(up) or POSSESSIVE_GROUP.search(up)):
            return p
        p = regex_pattern(rnd, seq, protein)
    return 'A+' if not protein else 'K[RK]'


def regex_files(rnd, files, make):
    """-pattern @file with -pformat simple / fasta / none"""
    kind = rnd.choice(['simple', 'fasta', 'fasta2', 'plain', 'headless'])
    n = rnd.randint(2, 4)
    pats = [make() for _ in range(n)]
    if kind in ('simple', 'plain'):
        files['pat.txt'] = '\n'.join(pats) + '\n'
        return ['-pattern', '@pat.txt'] + (['-pformat', rnd.choice(['simple', 'SIMPLE', 'Simple'])] if kind == 'simple' and maybe(rnd, 0.7) else [])
    if kind == 'headless':
        files['pat.txt'] = '\n'.join(pats[:1]) + '\n'
        return ['-pattern', '@pat.txt', '-pformat', 'fasta']
    out = []
    for i, p in enumerate(pats):
        head = '>' + rnd.choice(['pa', 'pb', 'site%d' % i, 'name with space', '', 'x>y'])
        out.append(head + '\n' + (p if len(p) < 4 else p[:len(p) // 2] + '\n' + p[len(p) // 2:]) + '\n')
    files['pat.txt'] = ''.join(out)
    return ['-pattern', '@pat.txt'] + (['-pformat', rnd.choice(['fasta', 'FASTA'])] if kind == 'fasta' and maybe(rnd, 0.7) else [])


def regexp_base(rnd, prog):
    protein = prog == 'preg'
    seqs = [subject(rnd, protein) for _ in range(rnd.choice([1, 1, 2, 3, 4]))]
    base_seq = seqs[0]
    files = {'a.fa': G.fasta(rnd, seqs, 60 if maybe(rnd, 0.3) else None)}
    args = ['-sequence', 'a.fa'] if maybe(rnd, 0.7) else ['a.fa']
    args += G.seq_quals(rnd, False, protein, 1)
    make = lambda: clean(rnd, base_seq, protein)
    if maybe(rnd, 0.2):
        args += regex_files(rnd, files, make)
    else:
        args += ['-pattern', make()]
    if maybe(rnd, 0.12):
        args += ['-pname', rnd.choice(['site', 'my pat', 'p1', 'x'])]
    args += M.report_args(rnd)
    if any(a.startswith('sub/') or a == 'sub' for a in args):
        files['sub/keep'] = ''
    return args, files, {}


for _p in FAMILIES['regexp']:
    R.BASES[_p] = (lambda q: lambda rnd: regexp_base(rnd, q))(_p)

if __name__ == '__main__':
    name = sys.argv.pop(1)
    R.safe_output(sys.argv[1])
    group, rest = name.split('_', 1)
    family = rest.split('.', 1)[0]
    assert group in GROUPS and family in FAMILIES and rest.endswith('.r5'), name
    progs = FAMILIES[family]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else ROWS_PER_PROGRAM[group] * len(progs)
    L.enable_unbounded()
    L.main(progs[0], R.make_gen(group, progs), n)
    print('rows skipped:', R.STATS, file=sys.stderr)
