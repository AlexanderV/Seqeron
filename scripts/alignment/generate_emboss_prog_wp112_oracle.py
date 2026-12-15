#!/usr/bin/env python3
"""B09 WP112 (F441 -) oracle of the display and scan programs of EMBOSS 6.6.0 ported in WP112:
    sixpack showseq vectorstrip tfscan makenucseq(-codonfile) skipseq / maskambignuc / maskambigprot / splitter (-feature) seqxref
    <program> -auto ARGS ...      every row: arguments, input files, standard output, error stream, exit status, written files (see emboss_prog_oracle_lib.py)
The clock of the run is fixed (time() = the epoch of the row), every row is run twice and a row whose two runs differ is dropped; a row whose run reads or writes invalid memory (valgrind) or dies by a signal
is stored with the status -11 (the port refuses it).
Usage: python3 scripts/alignment/generate_emboss_prog_wp112_oracle.py PROGRAM OUT.jsonl.gz [n] [seed]      (needs EMBOSS 6.6.0)"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_emboss_prog_seq_oracle as G  # noqa: E402
import generate_seqret_oracle as S  # noqa: E402
import generate_coderet_oracle as C  # noqa: E402
import generate_extractfeat_oracle as E  # noqa: E402
import generate_emboss_prog_wp63_oracle as W  # noqa: E402

COLOURS = ['red', 'blue', 'green', 'orange', 'BLACK', 'lime', 'x', '#ff0000', 'maroon', 'yellow']


def finish(args, files, vg='underflow'):
    if 'sub' in ' '.join(args):
        files['sub/keep'] = 'x'
    return args, files, ({'vg': vg} if vg and not os.environ.get('NOVG') else {})


def num_val(rnd, good, bad_p=0.05):
    if rnd.random() < bad_p:
        return rnd.choice(['x', '', '1.5', '-3', '0', '99999999999', ' 7', '1e2', '0x10', '+4', '2147483647', '-2147483648', '.5', '5.', '-0'])
    return str(rnd.choice(good))


def ranges(rnd, n, k=None, colours=False, bad_p=0.05, rev_p=0.1):
    """a range specification of the ACD type range (positions of a sequence of n residues)"""
    if rnd.random() < bad_p:
        return rnd.choice(['0-3', '5-3', '3', 'a-b', '1-', '-5', '1,2,3', '1-3,2-9', 'x', '', ' ', '1-2,,3-4', '9999999999-3', '4-57 red 78-94 green', '1-3 ,4-6'] if not colours else
                          ['0-3 red', '5-3 red', '3', '3 red', 'a-b blue', '1-4', 'red', '1-3 red 2-6 blue', '4-9 ', '1-5 red,', '', '7 7 green'])
    k = k or rnd.choice([1, 1, 2, 3, 4])
    parts = []
    for _ in range(k):
        a = rnd.randint(1, max(1, n + 3)); b = rnd.randint(a, max(a, n + 5)) if rnd.random() >= rev_p else rnd.randint(1, a)
        sep = rnd.choice(['-', '-', ':', '..', '='])
        parts.append('%d%s%d' % (a, sep, b) + ((rnd.choice([' ', '  ']) + rnd.choice(COLOURS)) if colours else ''))
    return rnd.choice([',', ' ', ';', ', ']).join(parts) if not colours else rnd.choice([' ', ',', ';', ', ']).join(parts)


def width_val(rnd):
    return num_val(rnd, [60, 60, 30, 20, 10, 50, 100, 7, 1, 2, 3, 5, 13, 1000, 0, -1], 0.04)


def range_file(rnd, n, colours=False):
    """the text of a file of ranges (one per line): comments, blank lines, '-' and white space between the numbers, texts, damaged lines"""
    lines = []
    for _ in range(rnd.randint(1, 4)):
        r = rnd.random()
        a = rnd.randint(1, max(1, n + 2)); b = rnd.randint(a, max(a, n + 4))
        if r < 0.08:
            lines.append('# a comment ' + str(a))
        elif r < 0.14:
            lines.append(rnd.choice(['', '   ', '\t']))
        elif r < 0.2:
            lines.append(rnd.choice(['%d' % a, '%d-' % a, '-%d %d' % (a, b), '%d..%d' % (a, b), 'x y', '%d y' % a, '%d %d' % (b + 1, a), '0 %d' % b, '+%d +%d' % (a, b),
                                     '%d %d' % (a, 3000000000), '3000000000 4000000000', '4294967296 5', '%d  %d - red' % (a, b), '99999999999999999999 4', '%d %d  \t  green blue' % (a, b)]))
        else:
            sep = rnd.choice([' ', '\t', '-', ' - ', '  ', '--'])
            lines.append(('%d%s%d' % (a, sep, b)) + ((rnd.choice([' ', '  ', ' - ', '\t']) + rnd.choice(COLOURS + ['dark red', 'sea green'])) if colours or rnd.random() < 0.1 else ''))
    if rnd.random() < 0.1:
        lines = [ln + '\r' for ln in lines]
    return '\n'.join(lines) + rnd.choice(['\n', '', '\n\n'])


def gen_sixpack(rnd, i, d):
    lens = rnd.choice([(1, 12), (1, 40), (20, 120), (60, 400), (0, 10)])
    items = G.seqs_for(rnd, 'x', 'n', rnd.choice([1, 1, 1, 2]), lens)
    text, fmt = G.seq_file(rnd, d, items)
    n = len(items[0][2])
    files = {'in.dat': text}
    args = ['-sequence', 'in.dat'] + G.seq_quals(rnd, fmt, '', 0.12)
    if rnd.random() < 0.3:
        args += ['-table', rnd.choice(G.TABLES + ['Standard', '7', 'x', ''])]
    for o in ['-nofirstorf', '-nolastorf', '-mstart', '-noreverse', '-nonumber', '-noname', '-nodescription', '-html']:
        if rnd.random() < (0.2 if o != '-html' else 0.15):
            args.append(o)
    if rnd.random() < 0.4:
        args += ['-orfminsize', num_val(rnd, [1, 2, 3, 5, 8, 10, 20, 50, 100, 1000])]
    if rnd.random() < 0.3:
        args += ['-uppercase', ranges(rnd, n)]
    if rnd.random() < 0.3:
        args += ['-highlight', ranges(rnd, n, colours=True)]
    if rnd.random() < 0.18:
        which = rnd.choice(['-uppercase', '-highlight'])
        files['rng.txt'] = range_file(rnd, n, which == '-highlight')
        args += [which, rnd.choice(['@rng.txt'] * 6 + ['@nofile.txt', '@', '@ rng.txt', '@sub/keep', '@in.dat'])]
    if rnd.random() < 0.45:
        args += ['-width', width_val(rnd)]
    if rnd.random() < 0.2:
        args += ['-length', num_val(rnd, [0, 10, 20, 50, 100, 5, 1, -2])]
    if rnd.random() < 0.3:
        args += ['-margin', num_val(rnd, [10, 0, 5, 12, 20, 1, 2, 3, 15, -4])]
    if rnd.random() < 0.3:
        args += ['-offset', num_val(rnd, [1, 0, 5, 100, -3, 1000, 12345, -2000, 2147483647], 0.03)]
    r = rnd.random()
    if r < 0.45:
        args += ['-outfile', 'stdout']
    elif r < 0.75:
        args += ['-outfile', 'out.txt']
    elif r < 0.85:
        pass
    else:
        args += ['-outfile', rnd.choice(['sub/o.txt', 'nodir/o.txt', ''])] + (['-odirectory', rnd.choice(['sub', 'nodir'])] if rnd.random() < 0.3 else [])
    r = rnd.random()
    if r < 0.4:
        args += ['-outseq', 'stdout']
    elif r < 0.7:
        args += ['-outseq', 'orf.out']
    elif r < 0.75:
        args += ['-outseq', 'sub/orf.out']
    if rnd.random() < 0.2:
        args += G.out_quals(rnd, 0.6) + (['-ossingle'] if rnd.random() < 0.1 else [])
    return finish(args, files)


THINGS = ['S', 'B', '1', '2', '3', '-1', '-2', '-3', 'T', 'N', 'C', 'F', 'R', '-R', 'A']
IUB_NUC = 'RYKMSWBDHVN'


def _real_names():
    """the enzyme names of the equivalence file of the installation (the rows without an equivalence file of their own use it)"""
    try:
        out = []
        for l in open('/usr/share/EMBOSS/data/REBASE/embossre.equ', encoding='latin-1'):
            out += l.split()[:2]
        return sorted({n.rstrip('*') for n in out})
    except OSError:
        return []


REAL_NAMES = _real_names()


def enzyme_text(rnd, seq, with_equ=False, real=False):
    """(embossre.enz, embossre.equ): enzymes whose sites are cut from the sequence (so that they cut), some with ambiguity codes, spacers, upper case (commercial) or lower case names of the patterns;
    the damaged entries of the file are included now and then (comments, short lines, empty cuts)"""
    base = ''.join(c for c in seq.upper() if c in 'ACGT') or 'ACGTACGTAAGCTT'
    lines = ['# enzymes of the test', '! rebase test']
    names = []
    for k in range(rnd.randint(1, 14)):
        ln = rnd.choice([4, 4, 4, 5, 6, 6, 6, 6, 7, 8, 5, 6])
        if rnd.random() < 0.7 and len(base) > ln:
            at = rnd.randrange(len(base) - ln + 1)
            pat = base[at:at + ln]
        else:
            pat = ''.join(rnd.choice('ACGT') for _ in range(ln))
        pat = list(pat)
        for _ in range(rnd.choice([0, 0, 0, 1, 2])):
            pat[rnd.randrange(len(pat))] = rnd.choice(IUB_NUC)
        if rnd.random() < 0.15:
            pat[rnd.randrange(len(pat))] = 'N'
        if rnd.random() < 0.1:
            mid = len(pat) // 2
            pat = pat[:mid] + ['N'] * rnd.randint(1, 5) + pat[mid:]
        pat = ''.join(pat)
        ln = len(pat)
        name = rnd.choice(['Aa', 'Bb', 'Cc', 'Eco', 'Hin', 'Sau', 'Taq', 'Xma', 'Bam', 'Not']) + rnd.choice(['I', 'II', 'RI', 'III', 'dI', 'aI', 'V']) + (str(k) if rnd.random() < 0.5 else '')
        if real and REAL_NAMES and rnd.random() < 0.5:
            name = rnd.choice(REAL_NAMES)
        names.append(name)
        c1 = rnd.randint(1, ln)
        r = rnd.random()
        if r < 0.3:
            c2 = c1
        elif r < 0.6:
            c2 = ln - c1 if ln - c1 > 0 else 1
        else:
            c2 = rnd.randint(1, ln + 2)
        ncuts = rnd.choice([2, 2, 2, 2, 4])
        c3 = c4 = 0
        if ncuts == 4:
            c3 = rnd.randint(1, ln + 3); c4 = rnd.randint(1, ln + 3)
        blunt = 1 if c1 == c2 else 0
        if rnd.random() < 0.04:
            blunt = 1 - blunt
        if rnd.random() < 0.05:
            ncuts = 0
        shown = pat if rnd.random() < 0.55 else pat.lower()
        if rnd.random() < 0.04:
            ln = max(1, ln - rnd.randint(1, 2))
        lines.append('\t'.join([name, shown, str(ln), str(ncuts), str(blunt), str(c1), str(c2), str(c3), str(c4)]) + rnd.choice(['', '', '\t0', '\t2\t1']))
        if rnd.random() < 0.03:
            lines.append(rnd.choice(['', '   ', 'Short\tGATC\t4', 'Bad\tGGCC\tx\t2\t1\t2\t2\t0\t0', '#' + name]))
    equ = []
    if with_equ:
        equ = ['# equivalents']
        for nm in names:
            if rnd.random() < 0.3:
                equ.append('%s %s' % (nm, rnd.choice(names + ['Zzz1'])))
        if rnd.random() < 0.4 and names:
            equ.append(names[0] + ' ' + names[-1] + ' extra')
    return '\n'.join(lines) + rnd.choice(['\n', '', '\n\n']), '\n'.join(equ) + '\n'


def methyl_text(rnd, seq):
    lines = ['# methylation sites']
    base = ''.join(c for c in seq.upper() if c in 'ACGT') or 'GATC'
    for _ in range(rnd.randint(1, 5)):
        ln = rnd.choice([4, 5, 6])
        at = rnd.randrange(max(1, len(base) - ln + 1))
        pat = list(base[at:at + ln] if rnd.random() < 0.7 and len(base) >= ln else 'GATC'[:ln].ljust(ln, 'A'))
        pos = rnd.randrange(len(pat))
        pat.insert(pos, 'm')
        lines.append('%s %s' % (rnd.choice(['dam', 'dcm', 'MEcoKI', 'xx']), ''.join(pat)))
    if rnd.random() < 0.06:
        lines.append(rnd.choice(['onlyone', 'a b c', 'dam GATm', '', '! x']))
    return '\n'.join(lines) + '\n'


def annotation_spec(rnd, n):
    parts = []
    for _ in range(rnd.randint(1, 3)):
        a = rnd.randint(1, max(1, n + 2)); b = rnd.randint(a, max(a, n + 4))
        parts.append('%d-%d %s' % (a, b, rnd.choice(['promoter', 'first exon', 'x', 'a long annotation text', 'y z', ''])))
    return rnd.choice([' ', ', ', ',', '; ']).join(parts)


EDATA = [False]
REBASE = [False]        # the set showseq.rebase: restriction maps that use the equivalence and methylation files of the installation


def gen_showseq(rnd, i, d):
    EDATA[0] = False
    kind = 'n'
    r = rnd.random()
    lens = rnd.choice([(1, 30), (20, 120), (60, 400), (1, 12), (150, 600)])
    if r < 0.28:
        fmt = rnd.choice(['embl', 'genbank', 'embl-own', 'embl-own', 'embl-own', 'genbank', 'gff3'])
        if fmt == 'embl-own':
            text, how = ''.join(C.embl_entry(rnd, rnd.choice(['X%d' % rnd.randint(1, 99), 'AB%06d' % rnd.randint(1, 999999)])) for _ in range(rnd.randint(1, 2))), 'own'
            fmt = 'embl'
        else:
            text, how = S.make_input(rnd, d, fmt)
        if rnd.random() < 0.06:
            text = S.damaged(rnd, text)
        seq = ''.join(c for c in text if c in 'acgtACGT') or 'ACGT'
        n = min(len(seq), 400)
        files = {'in.dat': text}
        args = ['-sequence', 'in.dat'] + (['-sformat', fmt] if rnd.random() < 0.3 else [])
    else:
        items = G.seqs_for(rnd, 'x', 'p' if rnd.random() < 0.04 else 'n', rnd.choice([1, 1, 1, 2]), lens)
        text, fmt = G.seq_file(rnd, d, items)
        seq = items[0][2]
        n = len(seq)
        files = {'in.dat': text}
        args = ['-sequence', 'in.dat'] + G.seq_quals(rnd, fmt, '', 0.1)
    fm = 0.0 if REBASE[0] else rnd.random()
    restrict = False
    if fm < 0.6:
        f = rnd.choice(['7', '7', '8'] if REBASE[0] else ['0', '1', '2', '2', '3', '4', '5', '6', '7', '7', '8', '8'])
        args += ['-format', f]
        restrict = f in ('7', '8')
        if f == '0' or rnd.random() < 0.05:
            things = ','.join(rnd.choice(THINGS) for _ in range(rnd.choice([1, 2, 3, 4, 6, 8, 12])))
            if rnd.random() < 0.05:
                things = rnd.choice(['X', 'S,Q', '', 'S,,B', '1;2', 'S B', '4', 'all'])
            args += ['-things', things]
            restrict = restrict or any(t in ('R', '-R') for t in things.split(','))
    elif fm < 0.7:
        f = rnd.choice(['9', '-1', 'x', '', '2.5'])
        args += ['-format', f]
    for o, p in [('-threeletter', 0.2), ('-number', 0.25), ('-html', 0.12), ('-noname', 0.1), ('-nodescription', 0.1), ('-flatreformat', 0.2), ('-stricttags', 0.1)]:
        if rnd.random() < p:
            args.append(o)
    if rnd.random() < 0.4:
        args += ['-translate', ranges(rnd, n, rev_p=0.02, bad_p=0.03)]
    if rnd.random() < 0.3:
        args += ['-revtranslate', ranges(rnd, n, rev_p=0.02, bad_p=0.03)]
    if rnd.random() < 0.3:
        args += ['-uppercase', ranges(rnd, n, rev_p=0.02, bad_p=0.03)]
    if rnd.random() < 0.3:
        args += ['-highlight', ranges(rnd, n, colours=True, rev_p=0.02, bad_p=0.03)]
    if rnd.random() < 0.3:
        args += ['-annotation', annotation_spec(rnd, n) if rnd.random() > 0.05 else ranges(rnd, n, rev_p=0.02, bad_p=0.03)]
    if rnd.random() < 0.15:
        which = rnd.choice(['-uppercase', '-highlight', '-translate', '-annotation'])
        files['rng.txt'] = range_file(rnd, n, which == '-highlight')
        args += [which, rnd.choice(['@rng.txt'] * 5 + ['@nofile.txt', '@', '@sub/keep'])]
    if rnd.random() < 0.3:
        args += ['-table', rnd.choice(G.TABLES + ['x', '7', ''])]
    if rnd.random() < 0.25:
        args += ['-sourcematch', rnd.choice(E.SOURCES)]
    if rnd.random() < 0.3:
        args += ['-typematch', rnd.choice(E.TYPES)]
    if rnd.random() < 0.2:
        args += ['-sensematch', num_val(rnd, [-1, 0, 1, 2, -2], 0.1)]
    if rnd.random() < 0.15:
        args += ['-minscore', num_val(rnd, [0, 1, 0.5, -3, 10, 100.25], 0.05)]
    if rnd.random() < 0.15:
        args += ['-maxscore', num_val(rnd, [0, 1, 5, -3, 10, 99.5], 0.05)]
    if rnd.random() < 0.2:
        args += ['-tagmatch', rnd.choice(E.TAGS)]
    if rnd.random() < 0.15:
        args += ['-valuematch', rnd.choice(E.VALUES)]
    if rnd.random() < 0.25:
        args += ['-orfminsize', num_val(rnd, [0, 1, 2, 3, 5, 8, 10, 20, 50, -1])]
    if rnd.random() < 0.4:
        args += ['-width', width_val(rnd)]
    if rnd.random() < 0.2:
        args += ['-length', num_val(rnd, [0, 10, 20, 50, 100, 5, 1, -2])]
    if rnd.random() < 0.3:
        args += ['-margin', num_val(rnd, [10, 0, 5, 12, 20, 1, 2, 3, 15, -4])]
    if rnd.random() < 0.3:
        args += ['-offset', num_val(rnd, [1, 0, 5, 100, -3, 1000, 12345, -2000, 2147483647], 0.03)]
    if restrict or rnd.random() < 0.1:
        edata = rnd.random() < 0.12 and not REBASE[0]
        pre = 'edata/' if edata else ''
        has_enz = rnd.random() > 0.05
        limit_opt = rnd.random() < (0.05 if REBASE[0] else 0.15)
        with_equ = not limit_opt and rnd.random() < 0.7
        installed_equ = not limit_opt and not edata and rnd.random() < (0.9 if REBASE[0] else 0.3)         # the equivalences of the installation (names of its file in the enzyme file)
        enz, equ = enzyme_text(rnd, seq, with_equ and not installed_equ, installed_equ)
        if has_enz:
            files[pre + 'REBASE/embossre.enz'] = enz
        if not limit_opt and not installed_equ:
            files[pre + 'REBASE/embossre.equ'] = equ
        if limit_opt:
            args.append('-nolimit')
        r2 = rnd.random()
        if r2 < 0.5:
            e = rnd.choice(['all', 'all', 'all', 'ALL', 'All'])
            args += ['-enzymes', e] if e != 'all' or rnd.random() < 0.3 else []
        elif r2 < 0.85:
            nm = [ln.split('\t')[0] for ln in enz.split('\n') if ln and ln[0] not in '#!' and '\t' in ln]
            pick = rnd.sample(nm, min(len(nm), rnd.randint(1, 4))) if nm else ['Zzz']
            args += ['-enzymes', rnd.choice([',', ', ', ' ']).join(pick + (['Nope1'] if rnd.random() < 0.2 else []))]
        else:
            nm = [ln.split('\t')[0] for ln in enz.split('\n') if ln and ln[0] not in '#!' and '\t' in ln]
            files['enz.txt'] = rnd.choice(['', '# a\n', '! x\n']) + '\n'.join(rnd.sample(nm, min(len(nm), 3)) if nm else ['Zz']) + rnd.choice(['\n', ''])
            args += ['-enzymes', rnd.choice(['@enz.txt', '@enz.txt', '@nofile.txt', '@'])]
        if rnd.random() < 0.3:
            args += ['-mincuts', num_val(rnd, [1, 2, 3, 5, 0, 1000, 1001])]
        if rnd.random() < 0.3:
            args += ['-maxcuts', num_val(rnd, [1, 2, 3, 5, 10, 2000000000, 0, 100])]
        if rnd.random() < 0.3:
            args += ['-sitelen', num_val(rnd, [4, 5, 6, 3, 2, 20, 1, 21, 8])]
        for o, p in [('-single', 0.15), ('-noblunt', 0.15), ('-nosticky', 0.15), ('-noambiguity', 0.2), ('-plasmid', 0.25), ('-nocommercial', 0.25)]:
            if rnd.random() < p:
                args.append(o)
        if rnd.random() < (0.7 if REBASE[0] else 0.25):
            args.append('-methylation')
            mname = rnd.choice([None] if REBASE[0] else ['meth.dat', 'meth.dat', 'meth.dat', None])
            if not mname and not edata and rnd.random() < (0.9 if REBASE[0] else 0.5):
                mname = ''                                                    # the file of the installation: -mfile Emethylsites.dat (the default) without a file of the run
            if mname == '':
                if rnd.random() < 0.5:
                    args += ['-mfile', 'Emethylsites.dat']
            elif mname:
                args += ['-mfile', mname]
                files[mname] = methyl_text(rnd, seq)
            else:
                args += ['-mfile', 'Emethylsites.dat']
                files[pre + 'Emethylsites.dat'] = methyl_text(rnd, seq)
            if rnd.random() < 0.05 and '-mfile' in args:
                args[args.index('-mfile') + 1] = 'nofile'
        elif rnd.random() < 0.04:
            args += ['-mfile', 'nofile']
        if edata:
            EDATA[0] = True
    r = rnd.random()
    if r < 0.45:
        args += ['-outfile', 'stdout']
    elif r < 0.75:
        args += ['-outfile', 'out.txt']
    elif r < 0.88:
        pass
    else:
        args += ['-outfile', rnd.choice(['sub/o.txt', 'nodir/o.txt', ''])] + (['-odirectory', rnd.choice(['sub', 'nodir'])] if rnd.random() < 0.3 else [])
    args, files, extra = finish(args, files)
    if EDATA[0]:
        extra = dict(extra, edata=True)
    return args, files, extra


def mutate(rnd, s, rate):
    out = []
    for c in s:
        if rnd.random() < rate:
            r = rnd.random()
            if r < 0.7:
                out.append(rnd.choice([b for b in 'ACGT' if b != c.upper()]))
            elif r < 0.85:
                pass
            else:
                out.append(c + rnd.choice('ACGT'))
        else:
            out.append(c)
    return ''.join(out)


def vec_piece(rnd):
    n = rnd.choice([4, 6, 8, 10, 12, 15, 18, 20, 25, 30, 33, 40, 50])
    return ''.join(rnd.choice('ACGT') for _ in range(n))


def vec_pattern(rnd, piece):
    """a pattern for a piece of a vector: plain, with the notations of the pattern library, or damaged"""
    r = rnd.random()
    if r < 0.6:
        return rnd.choice([piece, piece, piece.lower()])
    if r < 0.8:
        i = rnd.randrange(len(piece))
        return piece[:i] + rnd.choice(['N', 'R', 'Y', 'W', 'S', 'K', 'M', '?', '[AC]', '[GT]', '{A}', '{CG}', 'B', 'D']) + piece[i + 1:]
    if r < 0.88:
        i = rnd.randrange(len(piece))
        return piece[:i + 1] + rnd.choice(['(2)', '(1,3)', '(2,4)']) + piece[i + 1:]
    if r < 0.93:
        return rnd.choice(['<', '>']) + piece if rnd.random() < 0.5 else piece + rnd.choice(['<', '>'])
    return rnd.choice(['AC1GT', 'A-C', 'AC*', '[AC', 'A(3', 'AC}', '{AC', 'ACN[]', '[]', '(2)', 'A(x)', 'A(2,1)', 'A[N]', 'A{N}', '[A[C]]', '<<AC', 'AC>>', 'ACGTX', 'U', 'ACGU'])


def vector_text(rnd, n_vec=None):
    """the vectors file and the vectors (five, three) it holds"""
    vecs = []
    lines = []
    for k in range(n_vec if n_vec is not None else rnd.choice([1, 1, 2, 2, 3, 5])):
        five, three = vec_piece(rnd), vec_piece(rnd)
        name = rnd.choice(['vec%d' % k, 'pUC%d' % k, 'M13mp%d' % k, 'v_%d' % k, 'x'])
        vecs.append((name, five, three))
        r = rnd.random()
        sep = lambda: rnd.choice([' ', ' ', '\t', '  ', ' \t '])
        if r < 0.7:
            line = name + sep() + vec_pattern(rnd, five) + sep() + vec_pattern(rnd, three)
        elif r < 0.78:
            line = name + sep() + vec_pattern(rnd, five)
        elif r < 0.84:
            line = name + sep() + '-' + sep() + vec_pattern(rnd, three) if rnd.random() < 0.3 else name + sep() + vec_pattern(rnd, five) + sep() + vec_pattern(rnd, three) + sep() + 'extra tokens'
        elif r < 0.9:
            line = name
        elif r < 0.95:
            line = sep().strip(' ') + ' ' + name + sep() + vec_pattern(rnd, five) + sep() + vec_pattern(rnd, three)
        else:
            line = name + sep() + vec_pattern(rnd, five) + sep() + vec_pattern(rnd, three) + rnd.choice(['..', ' ..', '  more..'])
        lines.append(line)
        q = rnd.random()
        if q < 0.12:
            lines.append('# comment ' + name)
        elif q < 0.2:
            lines.append(rnd.choice(['', '   ', '\t', '#', '..', 'only ..']))
    if rnd.random() < 0.3:
        lines.insert(0, rnd.choice(['# vector file', '#name 5prime 3prime', '', 'ID header..']))
    text = '\n'.join(lines) + rnd.choice(['\n', '\n', '', '\n\n'])
    if rnd.random() < 0.1:
        text = text.replace('\n', '\r\n')
    return text, vecs


def gen_vectorstrip(rnd, i, d):
    nseq = rnd.choice([1, 1, 1, 2, 3])
    files = {}
    r = rnd.random()
    use_file = r < 0.85
    if use_file:
        vtext, vecs = vector_text(rnd, 0 if rnd.random() < 0.04 else None)
        if rnd.random() < 0.04:
            vtext = ''
        files['vec.txt'] = vtext
    else:
        vecs = [('no_name', vec_piece(rnd), vec_piece(rnd))]
    items = []
    for k in range(nseq):
        body = ''.join(rnd.choice('ACGT') for _ in range(rnd.choice([0, 1, 5, 20, 60, 150, 300])))
        if vecs and rnd.random() < 0.85:
            name, five, three = rnd.choice(vecs)
            rate = rnd.choice([0, 0, 0.05, 0.1, 0.2, 0.4])
            if rnd.random() < 0.8:
                body = mutate(rnd, five, rate) + body
            if rnd.random() < 0.6:
                body = body + mutate(rnd, three, rate)
            if rnd.random() < 0.2:
                body = ''.join(rnd.choice('ACGT') for _ in range(rnd.randint(0, 12))) + body
        body = rnd.choice([body, body, body.lower()]) if body else body
        items.append(('seq%d' % (k + 1), rnd.choice(['', 'a demo sequence', 'clone %d' % k]), body))
    text, fmt = G.seq_file(rnd, d, items)
    files['in.dat'] = text
    args = ['-sequence', 'in.dat'] + G.seq_quals(rnd, fmt, '', 0.12)
    if use_file:
        r = rnd.random()
        if r < 0.9:
            args += ['-vectorsfile', 'vec.txt']
        elif r < 0.95:
            args += ['-vectorsfile', 'novec.txt']
        # else: no vectors file although one is read
        if rnd.random() < 0.08:
            args += ['-readfile']
    else:
        args += ['-noreadfile']
        if rnd.random() < 0.9:
            args += ['-alinker', rnd.choice([vecs[0][1], vecs[0][1].lower(), vec_pattern(rnd, vecs[0][1]), ''])]
        if rnd.random() < 0.9:
            args += ['-blinker', rnd.choice([vecs[0][2], vecs[0][2].lower(), vec_pattern(rnd, vecs[0][2]), ''])]
        if rnd.random() < 0.1:
            files['vec.txt'] = vector_text(rnd)[0]
            args += ['-vectorsfile', 'vec.txt']
    if rnd.random() < 0.7:
        args += ['-mismatch', num_val(rnd, [0, 5, 10, 10, 15, 20, 25, 30, 40, 50, 75, 100, 150, 200, 1, 2, 3, -5, -100], 0.04)]
    if rnd.random() < 0.25:
        args += ['-nobesthits']
    if rnd.random() < 0.25:
        args += ['-allsequences']
    r = rnd.random()
    if r < 0.5:
        args += ['-outfile', 'stdout']
    elif r < 0.8:
        args += ['-outfile', 'out.txt']
    elif r < 0.9:
        pass
    else:
        args += ['-outfile', rnd.choice(['sub/o.txt', 'nodir/o.txt', ''])] + (['-odirectory', rnd.choice(['sub', 'nodir'])] if rnd.random() < 0.3 else [])
    r = rnd.random()
    if r < 0.5:
        args += ['-outseq', 'stdout']
    elif r < 0.8:
        args += ['-outseq', 'vs.out']
    elif r < 0.85:
        args += ['-outseq', 'sub/vs.out']
    if rnd.random() < 0.2:
        args += G.out_quals(rnd, 0.6) + (['-ossingle'] if rnd.random() < 0.1 else [])
    return finish(args, files)


TF_NAMES = ['GATA1', 'AP1', 'SP1', 'TFIID', 'NF-kB', 'CREB', 'Oct-1', 'MyoD', 'p53', 'USF', 'HNF4', 'CTF', 'Pho4', 'GCN4', 'Abf1']
TF_CLASSES = ['tffungi', 'tfinsect', 'tfother', 'tfplant', 'tfvertebrate']


def tf_pattern(rnd):
    n = rnd.choice([3, 4, 4, 5, 6, 6, 7, 8, 9, 10, 12, 15])
    core = ''.join(rnd.choice('ACGT') for _ in range(n))
    r = rnd.random()
    if r < 0.4:
        return core, core
    if r < 0.6:
        i = rnd.randrange(n)
        return core, core[:i] + rnd.choice('RYKMSWNBDHV') + core[i + 1:]
    if r < 0.7:
        i = rnd.randrange(n)
        return core, core[:i] + rnd.choice(['[AC]', '[GT]', '[ACG]', '{A}', '{CG}']) + core[i + 1:]
    if r < 0.76:
        i = rnd.randrange(n)
        return core, core[:i] + '?' + core[i + 1:]
    if r < 0.82:
        i = rnd.randrange(1, n)
        return core, core[:i] + rnd.choice(['N(2)', 'N(1,3)', 'N(2,4)', 'x(2)', 'A(2)']) + core[i:]
    if r < 0.86:
        return core, rnd.choice(['<', '>']) + core if rnd.random() < 0.5 else core + rnd.choice(['<', '>'])
    if r < 0.9:
        long = ''.join(rnd.choice('ACGT') for _ in range(rnd.randint(33, 50)))
        return long, long
    if r < 0.93:
        return core, core.lower()
    return core, rnd.choice(['AC1GT', 'A-C', '[AC', 'A(3', 'ACGU', 'N(x)', '[]', '(2)', '<<AC', 'A(2,1)'])


def tf_text(rnd, sites):
    """the data file of a class of transcription factors: name pattern accession factor"""
    lines = []
    for k in range(rnd.choice([1, 2, 3, 4, 6, 8])):
        core, pat = tf_pattern(rnd)
        sites.append(core)
        name = rnd.choice(TF_NAMES) + rnd.choice(['', '_%02d' % k, '$%d' % k])
        acc = rnd.choice(['R%05d' % rnd.randint(1, 99999), 'S%05d' % rnd.randint(1, 9999), 'ACC%d' % k, 'T0%d' % k])
        factor = rnd.choice(['transcription factor %d' % k, 'GATA binding factor', 'AP-1 like protein', 'x', 'long name ' * 4, ''])
        sep = rnd.choice([' ', ' ', ' ', '  ', ' ', '\t'])
        r = rnd.random()
        if r < 0.82:
            line = sep.join([name, pat, acc]) + (sep + factor if factor else '')
        elif r < 0.88:
            line = ' '.join([name, pat])
        elif r < 0.92:
            line = name
        elif r < 0.95:
            line = '  ' + ' '.join([name, pat, acc, factor])
        elif r < 0.97:
            line = ' '.join([name, pat, acc]) + '   '
        else:
            line = '   '
        lines.append(line)
        q = rnd.random()
        if q < 0.1:
            lines.append('# comment ' + name)
        elif q < 0.17:
            lines.append(rnd.choice(['', '!', '! x', '#']))
    text = '\n'.join(lines) + rnd.choice(['\n', '\n', '', '\n\n'])
    if rnd.random() < 0.08:
        text = text.replace('\n', '\r\n')
    return text


def gen_tfscan(rnd, i, d):
    sites = []
    nseq = rnd.choice([1, 1, 1, 2, 3])
    files = {}
    edata = rnd.random() < 0.15
    pre = 'edata/' if edata else ''
    r = rnd.random()
    menu = rnd.choice(['F', 'I', 'P', 'V', 'O', 'fungi', 'Plant', 'vertebrate', 'C', 'c', 'Custom'] + ['V'] * 4)
    custom_used = menu.lower() in ('c', 'custom')
    args = ['-sequence', 'in.dat']
    items_text = tf_text(rnd, sites)
    cls = {'f': 'tffungi', 'i': 'tfinsect', 'p': 'tfplant', 'v': 'tfvertebrate', 'o': 'tfother'}.get(menu[0].lower())
    if custom_used:
        r2 = rnd.random()
        if r2 < 0.8:
            files['tf.dat'] = items_text
            args += ['-menu', menu, '-custom', 'tf.dat']
        elif r2 < 0.9:
            files['tfscan.dat'] = items_text
            args += ['-menu', menu]
        else:
            args += ['-menu', menu] + (['-custom', 'nodata.dat'] if rnd.random() < 0.5 else [])
    else:
        if rnd.random() < 0.93:
            files[pre + cls] = items_text
        if rnd.random() < 0.5 or menu != 'V':
            args += ['-menu', menu]
        if rnd.random() < 0.05:
            files['tf.dat'] = items_text
            args += ['-custom', rnd.choice(['tf.dat', 'nodata.dat'])]
    items = []
    for k in range(nseq):
        body = ''.join(rnd.choice('ACGT') for _ in range(rnd.choice([0, 3, 20, 60, 150, 300])))
        for _ in range(rnd.choice([0, 1, 2, 4])):
            if sites and body:
                site = rnd.choice(sites)
                site = ''.join(c if rnd.random() > rnd.choice([0, 0, 0.1, 0.3]) else rnd.choice('ACGT') for c in site)
                site = ''.join(rnd.choice('ACGT') if c not in 'ACGT' else c for c in site)
                pos = rnd.randrange(len(body) + 1)
                body = body[:pos] + site + body[pos:]
        body = rnd.choice([body, body, body.lower()]) if body else body
        items.append(('seq%d' % (k + 1), rnd.choice(['', 'a demo sequence', 'promoter %d' % k]), body))
    text, fmt = G.seq_file(rnd, d, items)
    files['in.dat'] = text
    args += G.seq_quals(rnd, fmt, '', 0.1)
    if rnd.random() < 0.55:
        args += ['-mismatch', num_val(rnd, [0, 0, 1, 1, 2, 3, 4, 10], 0.05)]
    if rnd.random() < 0.4:
        args += ['-minlength', num_val(rnd, [1, 2, 3, 4, 5, 6, 8, 10, 20, 0, -1], 0.05)]
    args += W.report_quals(rnd, 0.25, formats=[f for f in W.REPORT_FORMATS if f not in ('listfile', 'debug')])
    args += W.report_file(rnd, 'tfscan')
    args, files, extra = finish(args, files)
    if edata:
        extra = dict(extra, edata=True)
    return args, files, extra


def gen_showseq_rebase(rnd, i, d):
    REBASE[0] = True
    try:
        return gen_showseq(rnd, i, d)
    finally:
        REBASE[0] = False


GENS = {'showseq.rebase': ('showseq', gen_showseq_rebase, 300), 'sixpack': ('sixpack', gen_sixpack, 320), 'showseq': ('showseq', gen_showseq, 420), 'vectorstrip': ('vectorstrip', gen_vectorstrip, 420), 'tfscan': ('tfscan', gen_tfscan, 420)}

if __name__ == '__main__':
    name = sys.argv.pop(1)
    binary, gen, n = GENS[name]
    L.main(name.split('.')[0], gen, n, binary=binary)
