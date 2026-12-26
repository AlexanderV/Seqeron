#!/usr/bin/env python3
"""Builds the oracles of the alignment-accuracy programs (B09 WP116, R15-16) with the installed reference programs:

  * tests/Seqeron/Seqeron.Genomics.TCoffee.Tests/TestData/Alignment/aln_compare_oracle.tsv.gz    `t_coffee -other_pg aln_compare` (T-Coffee 13.41, Debian package t-coffee)
  * tests/Seqeron/Seqeron.Genomics.TCoffee.Tests/TestData/Alignment/probcons_extra_oracle.tsv.gz `pc-compare`, `pc-project`, `pc-makegnuplot` (ProbCons 1.12-14, Debian package probcons-extra)
  * tests/Seqeron/Seqeron.Genomics.Tests/TestData/Alignment/msa_qscore_oracle.tsv                `muscle -qscore` (MUSCLE 5.1, Debian package muscle): Q and TC

The input files are random (python `random.Random`, fixed seeds): families of sequences, random gapped alignments of them and perturbed copies, in FASTA, Clustal, MSF and PIR form, with the options of the programs; behind the random aln_compare runs stand the hand-made cases of `quirk_cases` (ids K...: empty and header-only
records, odd '>' lines, characters outside the letters, -lib field rules).
Every program runs in an empty directory that holds its input files. Each run is done twice: a run whose result differs between the two is dropped. Where aln_compare reads a second structure that does not give every
residue a character, or pc-compare -col / -annot compares alignments without a common sequence name, the program reads memory it never set or already freed: these inputs are not generated (the port refuses them,
see the unit tests).

Columns of the .tsv.gz files: id, tool, args (joined by U+001F), files (name=content joined by U+001F), rc (0, 1 = the program's error exit, 139 = the program crashes), stdout, stderr (aln_compare: the
`-print_pair` lines only), outfiles. Escaping: backslash -> \\\\, newline -> \\n, tab -> \\t, carriage return -> \\r. The CPU time and the names of aln_compare's temporary files are normalized.
Run: python3 scripts/alignment/generate_msa_accuracy_oracle.py
"""
import gzip
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir))
TCOFFEE_DATA = os.path.join(ROOT, 'tests', 'Seqeron', 'Seqeron.Genomics.TCoffee.Tests', 'TestData', 'Alignment')
CORE_DATA = os.path.join(ROOT, 'tests', 'Seqeron', 'Seqeron.Genomics.Tests', 'TestData', 'Alignment')
SEP = '\x1f'
AA = 'ACDEFGHIKLMNPQRSTVWY'
NT = 'ACGT'


def esc(s):
    return s.replace('\\', '\\\\').replace('\n', '\\n').replace('\t', '\\t').replace('\r', '\\r')


def write_gz(path, lines):
    data = ''.join(line + '\n' for line in lines).encode('utf-8')
    with open(path, 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, compresslevel=9, mtime=0) as out:
        out.write(data)


# ---------- aln_compare ----------


def rand_seqs(rng, n, length, alphabet):
    base = ''.join(rng.choice(alphabet) for _ in range(length))
    seqs = []
    for _ in range(n):
        s = [c if rng.random() > 0.35 else rng.choice(alphabet) for c in base]
        s = [c for c in s if rng.random() > 0.08]
        if not s:
            s = [rng.choice(alphabet)]
        seqs.append(''.join(s))
    return seqs


def align(rng, seqs, extra):
    width = max(len(s) for s in seqs) + extra
    rows = []
    for s in seqs:
        pos = sorted(rng.sample(range(width), len(s)))
        row = ['-'] * width
        for p, c in zip(pos, s):
            row[p] = c
        rows.append(''.join(row))
    keep = [c for c in range(width) if any(r[c] != '-' for r in rows)]
    return [''.join(r[c] for c in keep) for r in rows]


def perturb(rng, rows, moves):
    rows = [list(r) for r in rows]
    for _ in range(moves):
        r = rng.choice(rows)
        i = rng.randrange(len(r))
        if r[i] == '-':
            j = i + rng.choice([-1, 1])
            if 0 <= j < len(r) and r[j] != '-':
                r[i], r[j] = r[j], r[i]
    rows = [''.join(r) for r in rows]
    width = len(rows[0])
    keep = [c for c in range(width) if any(r[c] != '-' for r in rows)]
    return [''.join(r[c] for c in keep) for r in rows]


def fasta(names, rows):
    return ''.join('>%s\n%s\n' % (n, '\n'.join(r[i:i + 30] for i in range(0, len(r), 30))) for n, r in zip(names, rows))


def clustal(names, rows):
    out = 'CLUSTAL W (1.83) multiple sequence alignment\n\n'
    for start in range(0, len(rows[0]), 40):
        for n, r in zip(names, rows):
            out += '%-16s%s\n' % (n, r[start:start + 40])
        out += '%-16s%s\n\n' % ('', ' ' * len(rows[0][start:start + 40]))
    return out


def msf(names, rows):
    out = 'PileUp\n\n MSF: %d  Type: P  Check: 0 ..\n\n' % len(rows[0])
    for n, r in zip(names, rows):
        out += ' Name: %s  Len: %d  Check: 0  Weight: 1.00\n' % (n, len(r))
    out += '\n//\n\n'
    for start in range(0, len(rows[0]), 40):
        for n, r in zip(names, rows):
            out += '%-12s %s\n' % (n, r[start:start + 40].replace('-', '.'))
        out += '\n'
    return out


def pir(names, rows):
    return ''.join('>P1;%s\ndesc\n%s\n*\n' % (n, r) for n, r in zip(names, rows))


FORMATS = {'fa': fasta, 'aln': clustal, 'msf': msf, 'pir': pir}


def names_for(rng, n):
    pool = ['a', 'b', 'c', 'seq_d', 'e_long_name_here', 'F', 'g1', 'h2', 'ii', 'j']
    return rng.sample(pool, n)


def structure(rng, names, seqs, alphabet, gaps):
    rows = []
    for s in seqs:
        rows.append(''.join(rng.choice(alphabet) for _ in s))
    if gaps:
        rows = align(rng, rows, rng.randrange(0, 3))
    return rows


def case(rng, k):
    n = rng.choice([2, 3, 3, 4, 5])
    length = rng.choice([1, 2, 5, 12, 30, 55, 90])
    alphabet = NT if rng.random() < 0.2 else AA
    names = names_for(rng, n)
    seqs = rand_seqs(rng, n, length, alphabet)
    ref = align(rng, seqs, rng.randrange(0, max(2, length // 3)))
    test = perturb(rng, ref, rng.randrange(0, 3 * length + 2)) if rng.random() < 0.7 else align(rng, seqs, rng.randrange(0, 4))
    tnames, trows = list(names), list(test)
    files, args = {}, []
    kind = rng.random()
    if kind < 0.12 and n > 2:  # sequences missing / extra / reordered in the test alignment
        i = rng.randrange(n)
        del tnames[i], trows[i]
    if rng.random() < 0.3:
        order = list(range(len(tnames)))
        rng.shuffle(order)
        tnames = [tnames[i] for i in order]
        trows = [trows[i] for i in order]
    if rng.random() < 0.1:  # differing residues: reconciliation
        i = rng.randrange(len(trows))
        row = list(trows[i])
        res = [p for p, c in enumerate(row) if c != '-']
        if len(res) > 3:
            p = rng.choice(res[1:-1])
            if rng.random() < 0.5:
                row[p] = '-'
            else:
                del row[res[-1]]
                row.append('-')
            trows[i] = ''.join(row)
    if rng.random() < 0.15:
        trows = [r.lower() for r in trows]
    f1 = rng.choice(['fa'] * 6 + ['aln'] * 3 + ['msf'] * 3 + ['pir'])
    f2 = rng.choice(['fa'] * 8 + ['aln'] * 3 + ['msf'] * 3 + ['pir'])
    files['ref.' + f1] = FORMATS[f1](names, ref)
    files['test.' + f2] = FORMATS[f2](tnames, trows)
    args = ['-al1', 'ref.' + f1, '-al2', 'test.' + f2]

    mode = rng.choice(['sp', 'sp', 'column', 'tc', 'foo'] if rng.random() < 0.1 else ['sp', 'column', 'tc'])
    if mode != 'sp' or rng.random() < 0.3:
        args += ['-compare_mode', mode]
    if rng.random() < 0.05:
        args[2] = '-al'
    if rng.random() < 0.12:
        args += ['-pep'] if rng.random() < 0.5 else ['-count']
    if rng.random() < 0.08:
        pn, pr = list(names), [r.replace('-', '') for r in ref]
        if rng.random() < 0.4:
            i = rng.randrange(len(pr))
            pr[i] = pr[i][:-1] + 'W' if rng.random() < 0.5 else pr[i] + 'AC'
        if rng.random() < 0.3:
            del pn[0], pr[0]
        fp = rng.choice(['fa', 'fa', 'aln', 'msf'])
        if pn:
            files['pep.' + fp] = FORMATS[fp](pn, align(rng, pr, 0) if fp != 'fa' else pr)
            args += [rng.choice(['-pep2'] * 8 + ['-pep1']), 'pep.' + fp]
    if rng.random() < 0.35:
        nst = rng.choice([1, 1, 2])
        for s in range(nst):
            alpha = rng.choice(['he-', 'heb', 'hgi', 'ex'])
            gaps = rng.random() < 0.5
            st = structure(rng, names, [r.replace('-', '') for r in ref], alpha.replace('-', 'c'), gaps)
            fn = 'st%d.fa' % s
            snames = list(names)
            srows = list(st)
            if nst == 1 and rng.random() < 0.15:
                i = rng.randrange(len(snames))
                del snames[i], srows[i]
            if snames:
                files[fn] = fasta(snames, srows)
                spec = [fn]
                if gaps:
                    spec.append('aln')
                elif rng.random() < 0.5:
                    spec.append('pep')
                sym = rng.choice([[], [], ['3d_ali'], ['conv', 'he', '#x'], ['set1'], ['all'], ['any']])
                args += ['-st'] + spec + sym
        cat = rng.choice([None, '[h][h]=[h];[*][*]=[tot]', '[e][e]=[e];[h][e]=[he]', '3d_ali', '[he][#]=[x];[*][*]=[all]',
                          '[h][h]+[e][e]=[struc]', '[h.*][e.*]=[two]'])
        if cat:
            args += ['-io_cat', cat]
        if rng.random() < 0.3:
            args += ['-sim_cat', rng.choice(['3d_ali', '[h][h]=[h]', '[*][*]=[all]'])]
        if rng.random() < 0.2:
            args += ['-print_pair']
    elif rng.random() < 0.15:
        args += ['-io_cat', rng.choice(['[*][*]=[tot]', '[*][*]=[a];[*][*]=[b]'])]
    if rng.random() < 0.4:
        args += ['-io_format', rng.choice(['Hhtsp', 'hsp', 't', 'htx', 'ps', 'Hh'])]
    if rng.random() < 0.2:
        args += ['-sim_aln', 'al2']
    if rng.random() < 0.2:
        args += ['-sim_matrix', rng.choice(['idmat', 'cov', 'clean', 'blosum62mt'])]
    if rng.random() < 0.15:
        args += ['-sep'] + rng.choice([['('], ['{'], ['|'], []])
    if rng.random() < 0.4:
        args += ['-output_aln']
        if rng.random() < 0.7:
            args += ['-output_aln_format', rng.choice(['clustalw', 'aln', 'fasta', 'msf', 'pir', 'phylip', 'clustal', 'gcg', 'msa', 'no', 'zzz'])]
        if rng.random() < 0.5:
            args += ['-output_aln_threshold', rng.choice(['0', '50', '75', '100', '101'])]
        if rng.random() < 0.3:
            args += ['-output_aln_modif', rng.choice(['x', '*', 'lower', '.'])]
        if rng.random() < 0.4:
            args += ['-output_aln_file', 'out.aln']
    if rng.random() < 0.1:
        args += ['-f', 'res.txt']
    return files, args


def library_case(rng, k):
    n = rng.choice([2, 3, 4])
    length = rng.choice([4, 12, 30])
    names = names_for(rng, n)
    seqs = rand_seqs(rng, n, length, AA)
    test = align(rng, seqs, rng.randrange(0, 4))
    tnames = list(names)
    order = list(range(n))
    rng.shuffle(order)
    tnames = [names[i] for i in order]
    trows = [test[i] for i in order]
    lib = '! TC_LIB_FORMAT_01\n%d\n' % n
    for nm, s in zip(names, seqs):
        lib += '%s %d %s\n' % (nm, len(s), s)
    for i in range(n):
        for j in range(i + 1, n):
            lib += '#%d %d\n' % (i + 1, j + 1)
            for _ in range(rng.randrange(1, 3 * length)):
                lib += '%5d %5d %5d 1 0\n' % (rng.randrange(1, len(seqs[i]) + 1), rng.randrange(1, len(seqs[j]) + 1), rng.randrange(0, 101))
    lib += '! SEQ_1_TO_N\n'
    return {'x.tc_lib': lib, 't.fa': fasta(tnames, trows)}, ['-lib', 'x.tc_lib', rng.choice(['-al', '-al2']), 't.fa']


# ---------- probcons-extra ----------


def rows_for(rng, n, width, core):
    base = [rng.choice(AA) for _ in range(width)]
    out = []
    for _ in range(n):
        r = []
        for c in base:
            x = rng.random()
            ch = c if x > 0.3 else rng.choice(AA)
            if rng.random() < 0.2:
                ch = '-'
            elif core == 'h' and rng.random() < 0.3:
                ch = 'h'
            elif core == 'caps' and rng.random() < 0.3:
                ch = ch.lower()
            r.append(ch)
        out.append(''.join(r))
    return out


def wrapped_fasta(names, rows, rng):
    text = ''
    for n, r in zip(names, rows):
        if rng.random() < 0.1:
            text += '\n'
        text += '>%s\n' % n
        w = rng.choice([7, 60, 1000])
        for i in range(0, len(r), w):
            text += r[i:i + w].replace('-', '.' if rng.random() < 0.05 else '-') + '\n'
    return text


def compare_case(rng):
    n = rng.choice([1, 2, 3, 4, 6])
    width = rng.choice([1, 3, 10, 40, 130])
    core = rng.choice(['', 'h', 'caps'])
    pool = ['a', 'b', 'c d', 'e e', 'F', 'z9', 'a1', ' pad ']
    names = rng.sample(pool, n)
    ref = rows_for(rng, n, width, core)
    test = rows_for(rng, n, width + rng.randrange(0, 4), core) if rng.random() < 0.5 else list(ref)
    tn = list(names)
    if rng.random() < 0.3:
        i = rng.randrange(len(tn))
        del tn[i], test[i]
    if rng.random() < 0.2:
        tn.append('extra')
        test.append(test[0] if test else 'ACD')
    order = list(range(len(tn)))
    rng.shuffle(order)
    tn = [tn[i] for i in order]
    test = [test[i] for i in order]
    if rng.random() < 0.3 and len(test) > 1:
        test = list(test)
        for i in range(len(test)):
            if rng.random() < 0.5 and len(test[i]) > 1:
                row = list(test[i])
                p = rng.randrange(len(row) - 1)
                row[p], row[p + 1] = row[p + 1], row[p]
                test[i] = ''.join(row)
    files = {'ref.dir.fa': wrapped_fasta(names, ref, rng), 'test.fa': wrapped_fasta(tn, test, rng) if tn else 'x'}
    args = ['test.fa', 'ref.dir.fa']
    if rng.random() < 0.3:
        args.append('-col')
    if rng.random() < 0.35:
        args.append('-core')
    if rng.random() < 0.2:
        args.append('-caps')
    if rng.random() < 0.3:
        args += ['-annot', 'ann.txt']
    if rng.random() < 0.25:
        L = len(ref[0].replace('-', '').replace('.', ''))
        lines = 'junk line\n'
        for _ in range(rng.randrange(1, 3)):
            toks = []
            for _ in range(rng.randrange(1, 4)):
                a = rng.randrange(0, L + 1)
                b = rng.randrange(0, L + 1)
                toks.append('%d=%d%s' % (a, b, rng.choice(['', '', 'x'])))
            lines += 'BPOS %s\n' % ' '.join(toks)
        files['core.ann'] = lines
        args.append('core.ann')
    if rng.random() < 0.04:
        args[0] = 'nofile'
    return 'pc-compare', files, args


def project_case(rng):
    n = rng.choice([1, 2, 3, 4])
    width = rng.choice([1, 5, 60, 61, 120, 137])
    names = rng.sample(['a', 'b', 'c d', 'e', 'F', 'a/b', 'z'], n)
    rows = rows_for(rng, n, width, rng.choice(['', 'caps']))
    if rng.random() < 0.2:
        rows = [r + 'A' * i for i, r in enumerate(rows)]
    args = ['in.fa'] + (['-nocompressgaps'] if rng.random() < 0.3 else [])
    if rng.random() < 0.05:
        args.append('-x')
    return 'pc-project', {'in.fa': wrapped_fasta(names, rows, rng)}, args


def plot_case(rng):
    def numbers():
        toks = [str(rng.randrange(-5, 101)) for _ in range(rng.randrange(0, 12))]
        if rng.random() < 0.2:
            toks.insert(rng.randrange(0, len(toks) + 1), rng.choice(['x', '1.5', '7y', '99999999999', '+3']))
        return ' '.join(toks) + rng.choice(['\n', '', '\n\n'])
    files = {'a1': numbers(), 'a2': numbers()}
    args = rng.choice([['a1'], ['a1', 'a2'], ['a1', 'nofile'], ['nofile'], [], ['a1', 'a2', 'a1']])
    return 'pc-makegnuplot', files, args


# ---------- muscle -qscore ----------


def qscore_rows(rng, seqs, width):
    rows = []
    for s in seqs:
        pos = sorted(rng.sample(range(width), len(s)))
        r = ['-'] * width
        for p, c in zip(pos, s):
            r[p] = c
        rows.append(''.join(r))
    keep = [i for i in range(width) if any(r[i] != '-' for r in rows)]
    return [''.join(r[i] for i in keep) for r in rows]


def shifted(rng, rows):
    """Moves a few residues into a neighbouring gap (the sequences stay the same)."""
    rows = [list(r) for r in rows]
    for _ in range(rng.randrange(0, 6)):
        r = rng.choice(rows)
        spots = [p for p in range(len(r) - 1) if (r[p] == '-') != (r[p + 1] == '-')]
        if spots:
            p = rng.choice(spots)
            r[p], r[p + 1] = r[p + 1], r[p]
    return [''.join(r) for r in rows]


def lowered(rng, rows, mode):
    if mode == 1:  # whole columns
        columns = {i for i in range(len(rows[0])) if rng.random() < 0.3}
        return [''.join(c.lower() if i in columns else c for i, c in enumerate(r)) for r in rows]
    if mode == 2:  # single letters
        return [''.join(c.lower() if rng.random() < 0.15 else c for c in r) for r in rows]
    return rows


def qscore_case(rng, mode, test_mode):
    n = rng.choice([2, 3, 4, 6])
    length = rng.choice([1, 3, 8, 30])
    seqs = [''.join(rng.choice(AA) for _ in range(max(1, length + rng.randrange(-2, 3)))) for _ in range(n)]
    width = max(map(len, seqs)) + rng.randrange(0, 6)
    ref = qscore_rows(rng, seqs, width)
    test = shifted(rng, ref) if rng.random() < 0.6 else qscore_rows(rng, seqs, width)
    ref = lowered(rng, ref, mode)
    test = lowered(rng, test, test_mode)
    return tuple(''.join('>s%d\n%s\n' % (i, r) for i, r in enumerate(rows)) for rows in (ref, test))


def normalize(s):
    s = re.sub(r'CPU=\d+\.\d\d sec', 'CPU=0.00 sec', s)
    return re.sub(r'(DIFFERENCES found between:\n)\t[^\n]*\n\t[^\n]*\n', r'\1\t<1>\n\t<2>\n', s)


def run_once(tmp, command, files):
    work = os.path.join(tmp, 'work')
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    for name, text in files.items():
        with open(os.path.join(work, name), 'w', newline='') as f:
            f.write(text)
    p = subprocess.run(command, cwd=work, capture_output=True, timeout=120, env=dict(os.environ, HOME=os.path.join(tmp, 'home'), LC_ALL='C'))
    written = {}
    for name in sorted(os.listdir(work)):
        path = os.path.join(work, name)
        if name not in files and os.path.isfile(path) and 'ErrorReport' not in name:
            written[name] = open(path, 'rb').read().decode('latin-1')
    return p.returncode, p.stdout.decode('latin-1'), p.stderr.decode('latin-1'), written


def run(tmp, tool, files, args):
    """The normalized result (rc, stdout, stderr, written files), or None when two runs differ."""
    command = (['t_coffee', '-other_pg', 'aln_compare'] if tool == 'aln_compare' else [tool]) + args
    results = []
    for _ in range(2):
        rc, out, err, written = run_once(tmp, command, files)
        if tool == 'aln_compare':
            if rc == 0:
                err = ''.join(line + '\n' for line in err.splitlines() if line.startswith('HERE:'))
                out = normalize(out)
                written = {k: normalize(v) for k, v in written.items()}
            else:
                rc, out, err, written = 1, '', '', {}
        else:
            err = ''.join(line + '\n' for line in err.splitlines() if not line.startswith('sh:'))
            if rc < 0 or rc >= 128:
                rc, out, err, written = 139, '', '', {}
            elif rc != 0:
                rc, out, written = 1, '', {}
        results.append((rc, out, err, written))
    return results[0] if results[0] == results[1] else None


def row(identifier, tool, args, files, result):
    rc, out, err, written = result
    joined = SEP.join('%s=%s' % (k, v) for k, v in files.items())
    outputs = SEP.join('%s=%s' % (k, v) for k, v in written.items())
    return '\t'.join([identifier, tool, esc(SEP.join(args)), esc(joined), str(rc), esc(out), esc(err), esc(outputs)])


def version(command, pattern):
    p = subprocess.run(command, capture_output=True, text=True)
    m = re.search(pattern, p.stdout + p.stderr)
    return m.group(0) if m else command[0]


def quirk_cases():
    """Hand-made inputs for the readers' corners (found by mutating the random ones): records without residues or without a name, a '>' inside a line, characters outside the letters in a sequence that has to
    be reconciled, and irregular library lines. Cases on which the program reads memory it never set are not among them (the port refuses them)."""
    full = '>a\nACGTAC\n>b\nACG-AC\n'

    def pair(ref, test, *options):
        return {'r.fa': ref, 't.fa': test}, ['-al1', 'r.fa', '-al2', 't.fa'] + list(options)

    cases = []
    for odd in ('>a\n', '>a\n\n>b\nACG-AC\n', '>a\n------\n', '>a\n------\n>b\n------\n', '>a\n------\n>b\nACG-AC\n', '>a\n>b\n', 'CLUSTAL W\n\na ------\nb ------\n'):
        for ref, test in ((odd, full), (full, odd), (odd, odd)):
            cases.append(pair(ref, test))
            cases.append(pair(ref, test, '-output_aln'))
    for text in ('>\n>a\nACGTAC\n>b\nACG-AC\n', '>a\nACGTAC\n>b\nACG-AC\n>\n', '>a\nACGTAC\n>\n>b\nACG-AC\n', '>a\nACG>x\nTAC\n>b\nACG-AC\n', '>a\nACGTAC\n >b\nACG-AC\n', '> a\nACGTAC\n> b\nACG-AC\n',
                 '>a\r\nACGTAC\r\n>b\r\nACG-AC\r\n'):
        cases += [pair(text, full), pair(full, text), pair(text, text)]
    tail = '>b\nACGTACGTGCAT\n'
    plain = '>a\nACGTACGTGCAT\n' + tail
    for char in ('1', '?', '+', ',', '@', 'C', '{', '[', '|'):
        odd = '>a\nACGTAC%sTGCAT\n' % char + tail
        short = '>a\nACGTAC%sTG---\n' % char + tail
        # where the two forms differ and the character is not in the matrix the program reads memory outside it: the outcome depends on what lies there (the port refuses these, see the unit tests)
        if char in 'C{[|':
            cases += [pair(odd, plain), pair(plain, odd), pair(odd, short), pair(short, odd)]
        cases.append(pair(odd, odd))
    names = '2\ns1 4 ACDE\ns2 4 ACDE\n'
    aln = {'t.fa': '>s1\nACDE\n>s2\nACDE\n'}
    for header, body in ((names, '#1 2\n 1 1 50 1 0\n 2 2 40 1 0\n'), (names, '#1 2\n 1 1 50 1 0,\n 2 2 40\n'), (names, '#1 2\n 1 1 50 1 0\n\n'), (names, '\n#1 2\n 1 1 50 1 0\n'),
                         (names, '#1 2\n 1 :1 50 1 0\n'), (names, '#1 2\n +BLOCK+ 3 1 1 20 1 0\n'), (names, '#1 2\n +BLOCK+ 9 1 1 20\n'), (names, '#1 2\n 0 1 50 1 0\n'), (names, '#2 1\n 0 1 50 1 0\n 3 3 7 1 0\n'),
                         (names, '#1 2\n 5 1 50 1 0\n'), ('2\ns1 4!ACD\ns2 4 ACDE\n', '#1 2\n 4 4 50 1 0\n'), ('2\n!note\ns1 4 ACDE\n!SG x\ns2 4 ACDE\n', '#1 2\n 4 4 50 1 0\n'),
                         ('2\ns1 4\nACDE s2\n4 ACDE\n', '#1 2\n 4 4 50 1 0\n'), ('2\ns1 4 ACDE\n!SX 1\ns2 4 ACDE\n!ST 5\n', '#1 2\n 4 4 50 1 0\n')):
        files = dict(aln)
        files['x.tc_lib'] = '! TC_LIB_FORMAT_01\n' + header + body + '! SEQ_1_TO_N\n'
        cases.append((files, ['-lib', 'x.tc_lib', '-al2', 't.fa']))
    cases.append(({'x.tc_lib': '! TC_LIB_FORMAT_01\n' + names + '#1 2\n 1 1 50 1 0\n! SEQ_1_TO_N\n', 't.fa': '>s1\nACDEF\n>s2\nACDE-\n'}, ['-lib', 'x.tc_lib', '-al2', 't.fa']))
    return cases


def build_aln_compare(tmp, count):
    rng = random.Random(20261224)
    rows = ['# %s; t_coffee -other_pg aln_compare' % version(['t_coffee', '-version'], r'Version_\S+'), 'id\ttool\targs\tfiles\trc\tstdout\tstderr\toutfiles']
    failures = 0
    n = 0
    while n < count:
        files, args = library_case(rng, n) if rng.random() < 0.05 else case(rng, n)
        result = run(tmp, 'aln_compare', files, args)
        if result is None:
            continue
        if result[0] != 0:
            if failures >= count // 8:
                continue
            failures += 1
        n += 1
        rows.append(row('A%04d' % n, 'aln_compare', args, files, result))
    quirks = 0
    for files, args in quirk_cases():
        result = run(tmp, 'aln_compare', files, args)
        if result is None:
            continue
        quirks += 1
        rows.append(row('K%04d' % quirks, 'aln_compare', args, files, result))
    write_gz(os.path.join(TCOFFEE_DATA, 'aln_compare_oracle.tsv.gz'), rows)
    print('aln_compare:', n, 'runs,', failures, 'error exits;', quirks, 'hand-made cases')


def build_probcons_extra(tmp, count):
    rng = random.Random(20261225)
    rows = ['# probcons-extra 1.12; pc-compare, pc-project, pc-makegnuplot', 'id\ttool\targs\tfiles\trc\tstdout\tstderr\toutfiles']
    n = failures = 0
    while n < count:
        tool, files, args = rng.choice([compare_case] * 6 + [project_case] * 3 + [plot_case])(rng)
        result = run(tmp, tool, files, args)
        if result is None:
            continue
        if tool == 'pc-compare' and ('-col' in args or '-annot' in args) and no_common_name(files, args):
            continue
        if result[0] != 0:
            if failures >= count // 8:
                continue
            failures += 1
        n += 1
        rows.append(row('P%04d' % n, tool, args, files, result))
    write_gz(os.path.join(TCOFFEE_DATA, 'probcons_extra_oracle.tsv.gz'), rows)
    print('probcons-extra:', n, 'runs,', failures, 'error exits')


def no_common_name(files, args):
    headers = [set(line[1:] for line in files.get(name, '').split('\n') if line.startswith('>')) for name in args[:2]]
    return args[0] in files and not headers[0] & headers[1]


def build_qscore(tmp, count):
    rng = random.Random(20261226)
    rows = ['# MUSCLE 5.1 (-qscore): Q and TC as printed; lower-case letters of the reference are unaligned', 'id\tref\ttest\tq\ttc']
    n = 0
    while n < count:
        mode, test_mode = rng.choice([(0, 0), (0, 0), (1, 0), (1, 1), (2, 0), (0, 2)])
        ref, test = qscore_case(rng, mode, test_mode)
        files = {'ref.fa': ref, 'test.fa': test}
        _, out, err, _ = run_once(tmp, ['muscle', '-qscore', 'test.fa', '-ref', 'ref.fa'], files)
        m = re.search(r'Q=([-\w.]+), TC=([-\w.]+)', out + err)
        if not m:
            continue  # MUSCLE refuses a reference column with letters of both cases
        n += 1
        rows.append('\t'.join(['Q%04d' % n, esc(ref), esc(test), m.group(1), m.group(2)]))
    with open(os.path.join(CORE_DATA, 'msa_qscore_oracle.tsv'), 'w', newline='') as f:
        f.write(''.join(line + '\n' for line in rows))
    print('muscle qscore:', n, 'runs')


def main():
    with tempfile.TemporaryDirectory(prefix='msaacc') as tmp:
        os.makedirs(os.path.join(tmp, 'home'))
        build_aln_compare(tmp, 800)
        build_probcons_extra(tmp, 500)
        build_qscore(tmp, 600)


if __name__ == '__main__':
    sys.exit(main())
