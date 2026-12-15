#!/usr/bin/env python3
"""B09 WP111 (F439 -) oracle of the EMBOSS 6.6.0 profile and plot programs:
    prophecy profit prophet prettyplot
    <program> -auto ARGS ...      every row: arguments, input files, standard output, error stream, exit status, written files (see emboss_prog_oracle_lib.py)
The clock of the run is fixed (time() = the epoch of the row), every row is run twice and a row whose two runs differ is dropped; a row whose run reads or writes invalid memory (valgrind) or dies by a signal
is stored with the status -11 (the port refuses it). The profiles that profit and prophet scan are written by the installed prophecy on a random alignment of the row (the Gribskov, Henikoff and
frequency formats) and then, in part of the rows, damaged (a short line, a changed keyword, a missing line, another length, a comment ...).
Usage: python3 scripts/alignment/generate_emboss_prog_wp111_oracle.py PROGRAM OUT.jsonl.gz [n=320] [seed]      (needs EMBOSS 6.6.0)"""
import os, re, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_seqret_oracle as S  # noqa: E402
import generate_emboss_prog_seq_oracle as G  # noqa: E402
import generate_emboss_prog_wp109_oracle as W9  # noqa: E402
import generate_emboss_prog_wp110c_oracle as C  # noqa: E402
import generate_emboss_prog_wp63_oracle as W  # noqa: E402

PROTEIN = 'ACDEFGHIKLMNPQRSTVWY'
MATRICES_P = ['EBLOSUM62', 'EBLOSUM30', 'EBLOSUM90', 'EPAM250', 'EPAM10', 'EBLOSUM62-12', 'EBLOSUMN', 'Epprofile']
MATRICES_N = ['EDNAFULL', 'EDNAMAT', 'EDNASIMPLE', 'ENUC.4.4']


def float_matrix(rnd, alphabet, kind):
    """the text of a matrix file with real values (the matrix files of prophecy -datafile are float matrices): the symbols in a random order, an optional comment, scores of one decimal / integers"""
    letters = list(alphabet)
    if rnd.random() < 0.4:
        rnd.shuffle(letters)
    if kind == 'bad' and rnd.random() < 0.5:
        letters = letters[:rnd.randint(1, max(1, len(letters) - 1))]                       # a matrix that lacks symbols
    scale = rnd.choice([1, 1, 2, 0.5])
    rows = []
    for a in letters:
        rows.append([round((rnd.randint(-4, 6) if a != b else rnd.randint(3, 11)) * scale, rnd.choice([0, 1, 2])) for b in letters])
    sym = [[rows[i][j] if j >= i else None for j in range(len(letters))] for i in range(len(letters))]
    for i in range(len(letters)):
        for j in range(i):
            rows[i][j] = rows[j][i]                                                          # symmetric
    out = []
    if rnd.random() < 0.6:
        out.append('# matrix of the row\n#\n')
    out.append('   ' + '   '.join(letters) + '\n')
    for a, r in zip(letters, rows):
        fmt = rnd.choice(['%g', '%.1f', '%d'])
        out.append(a + ' ' + ' '.join((fmt % (int(v) if fmt == '%d' else v)).rjust(4) for v in r) + '\n')
    return ''.join(out)


def aln_input(rnd, d, kind=None, nseq=None):
    text, fmt, kind = W9.alignment(rnd, d, kind=kind, nseq=nseq or rnd.choice([2, 2, 3, 3, 4, 5, 6, 8]), lens=rnd.choice([(1, 12), (6, 40), (20, 90), (30, 70)]), ragged=0.08)
    return text, fmt, kind


def finish(args, files, vg=True):
    if 'sub' in ' '.join(args):
        files['sub/keep'] = 'x'
    return args, files, ({'vg': True} if vg and not os.environ.get('NOVG') else {})


def num_val(rnd, good, bad_p=0.06):
    if rnd.random() < bad_p:
        return rnd.choice(['x', '', '1.5', '-3', '0', '99999999999', ' 7', '1e2', '0x10', '+4', '1e400', 'nan', 'inf', '.5', '5.', '-0'])
    return str(rnd.choice(good))


def out_opts(rnd, default='outfile'):
    r = rnd.random()
    if r < 0.5:
        return ['-' + default, 'stdout']
    if r < 0.75:
        return ['-' + default, 'out.txt']
    if r < 0.88:
        return []
    return ['-' + default, rnd.choice(['sub/o.txt', 'nodir/o.txt', ''])] + (['-odirectory', rnd.choice(['sub', 'nodir'])] if rnd.random() < 0.3 else [])


# ------------------------------------------------------------------------------------------------------------------------------------------------ prophecy
def gen_prophecy(rnd, i, d):
    text, fmt, kind = aln_input(rnd, d)
    files = {'in.dat': text}
    args = ['-sequence', 'in.dat'] + G.seq_quals(rnd, fmt, '', 0.08)
    typ = rnd.choice(['F', 'G', 'H', 'G', 'H', 'F'])
    if rnd.random() < 0.9:
        args += ['-type', typ if rnd.random() < 0.9 else rnd.choice(['f', 'g', 'h', 'Frequency', 'Gribskov', 'Hen', 'X', '', 'FG', 'GH', '1', ' G'])]
    if rnd.random() < 0.4:
        r = rnd.random()
        if r < 0.45:
            args += ['-datafile', rnd.choice(MATRICES_P if kind == 'p' else MATRICES_N + ['EBLOSUM62', 'Epprofile'])]
        elif r < 0.8:
            files['mat.txt'] = float_matrix(rnd, PROTEIN if kind == 'p' else 'ACGT', rnd.choice(['good', 'good', 'bad']))
            args += ['-datafile', 'mat.txt']
        else:
            args += ['-datafile', rnd.choice(['nonexist', '', 'EBLOSUM62x', 'eblosum62', 'Epprofile', 'sub/m'])]
    if rnd.random() < 0.6:
        args += ['-name', rnd.choice(['mymatrix', 'prof1', 'a b', 'x', '', 'a very long name of the profile 123456789', 'tab\tname', 'Q'])]
    if rnd.random() < 0.5:
        args += ['-threshold', num_val(rnd, [1, 10, 50, 75, 90, 99, 100, 101, 0, -1])]
    if rnd.random() < 0.5:
        args += ['-open', num_val(rnd, [0, 0.5, 1, 3, 3.0, 5.5, 10, 100, -2, 0.12345678912])]
    if rnd.random() < 0.5:
        args += ['-extension', num_val(rnd, [0, 0.1, 0.3, 0.5, 1, 2, 10, -1, 0.123456789])]
    args += out_opts(rnd)
    if rnd.random() < 0.15:
        files['Epprofile'] = rnd.choice([float_matrix(rnd, PROTEIN, 'good'), '', '# only a comment\n'])               # a file of the work directory is found before the data directory
    return finish(args, files)


# ------------------------------------------------------------------------------------------------------------------------------------------------ the profiles of profit and prophet
def run_prophecy(rnd, d, typ, aln, kind, mutate=False):
    """the text the installed prophecy writes for the alignment (None when it fails)"""
    with tempfile.TemporaryDirectory() as w:
        open(os.path.join(w, 'in.dat'), 'w', newline='\n', encoding='latin-1').write(aln)
        args = ['prophecy', '-auto', '-sequence', 'in.dat', '-type', typ, '-outfile', 'stdout', '-name', rnd.choice(['mymatrix', 'p1', 'prof_x', 'AB'])]
        if rnd.random() < 0.3:
            args += ['-threshold', str(rnd.choice([1, 20, 50, 75, 90, 100]))]
        if rnd.random() < 0.3:
            args += ['-open', str(rnd.choice([0.5, 1, 3, 10])), '-extension', str(rnd.choice([0.1, 0.3, 1, 2]))]
        if typ == 'H' and rnd.random() < 0.3:
            args += ['-datafile', rnd.choice(['EBLOSUM62', 'EBLOSUM30', 'EPAM250', 'EBLOSUM90'])]
        r = subprocess.run(args, cwd=w, capture_output=True, timeout=20)
    return r.stdout.decode('latin-1') if r.returncode == 0 and r.stdout else None


def damage_profile(rnd, text):
    """a profile file that the programs read in a way the writer never produced"""
    lines = text.split('\n')
    k = rnd.choice(['short', 'short', 'keyword', 'dropline', 'length', 'comment', 'blank', 'tokens', 'extra', 'tab', 'crlf', 'trunc', 'sci', 'dropmatrix', 'first', 'name'])
    body = [j for j, ln in enumerate(lines) if ln and not ln.startswith('#') and ln[:1] in '-0123456789']
    head = [j for j, ln in enumerate(lines) if ln and not ln.startswith('#') and ln[:1].isalpha()]
    if k == 'short' and body:
        j = rnd.choice(body)
        lines[j] = ' '.join(lines[j].split()[:rnd.randint(1, 27)])
    elif k == 'keyword' and head:
        j = rnd.choice(head)
        lines[j] = rnd.choice(['', 'X', lines[j].lower(), lines[j].replace('_', ''), 'Nam ' + lines[j]])
    elif k == 'dropline' and head:
        del lines[rnd.choice(head)]
    elif k == 'length' and head:
        for j in head:
            if lines[j].startswith('Length'):
                lines[j] = 'Length\t\t' + rnd.choice(['0', '-3', '1', '3', '1000', 'x', '2.5', str(len(body) + 2), str(max(1, len(body) - 1)), '99999999999', ''])
    elif k == 'comment':
        lines.insert(rnd.randint(0, 3), rnd.choice(['# a comment', '! bang', '', '   ', '#']))
    elif k == 'blank':
        lines.insert(rnd.randint(0, len(lines)), '')
    elif k == 'tokens' and body:
        j = rnd.choice(body)
        lines[j] = lines[j].replace(' ', '  ', 3)
    elif k == 'extra' and body:
        j = rnd.choice(body)
        lines[j] += ' 1.5 2.5'
    elif k == 'tab' and body:
        j = rnd.choice(body)
        lines[j] = lines[j].replace(' ', '\t')
    elif k == 'crlf':
        return '\r\n'.join(lines)
    elif k == 'trunc':
        return text[:rnd.randint(0, len(text))]
    elif k == 'sci' and body:
        j = rnd.choice(body)
        lines[j] = lines[j].replace('0.00', '1e-3', 2)
    elif k == 'dropmatrix' and body:
        lines = lines[:body[0]]
    elif k == 'first':
        lines = rnd.choice([['Simple'], ['Gribskov'], [''], ['Henikoffx'] + lines[1:]])
    elif k == 'name' and head:
        for j in head:
            if lines[j].startswith('Name'):
                lines[j] = rnd.choice(['Name', 'Name\t\t', 'Name x y z', 'Name\t\ta' * 20])
    return '\n'.join(lines)


def profile_file(rnd, d, kinds=('F', 'G', 'H'), kind=None, damaged=0.3):
    for _ in range(6):
        aln, fmt, k = aln_input(rnd, d, kind=kind or rnd.choice(['p', 'p', 'p', 'n']), nseq=rnd.choice([2, 3, 4, 6, 8]))
        typ = rnd.choice(kinds)
        text = run_prophecy(rnd, d, typ, aln, k)
        if text:
            if rnd.random() < damaged:
                text = damage_profile(rnd, text)
            return text, typ, aln, k
    return None, None, None, None


def consensus_of(profile_text):
    for ln in profile_text.split('\n'):
        if ln.startswith('Consensus'):
            return ln.split()[-1] if len(ln.split()) > 1 else ''
    return ''


def query_seqs(rnd, cons, kind, n=None):
    """sequences that contain (mutated) copies of the consensus so that the scans find something"""
    items = []
    alphabet = PROTEIN if kind == 'p' else 'ACGT'
    for k in range(n or rnd.choice([1, 1, 2, 2, 3, 4])):
        parts = []
        for _ in range(rnd.choice([1, 1, 2])):
            parts.append(''.join(rnd.choice(alphabet) for _ in range(rnd.choice([0, 0, 1, 3, 8, 20]))))
            mut = rnd.choice([0, 0.05, 0.15, 0.3])
            c = ''.join(rnd.choice(alphabet) if rnd.random() < mut else x for x in cons)
            if rnd.random() < 0.3 and len(c) > 3:
                p = rnd.randrange(len(c))
                c = c[:p] + c[p + rnd.randint(1, 3):]                                       # a deletion
            if rnd.random() < 0.3 and len(c) > 3:
                p = rnd.randrange(len(c))
                c = c[:p] + ''.join(rnd.choice(alphabet) for _ in range(rnd.randint(1, 3))) + c[p:]   # an insertion
            parts.append(c)
        parts.append(''.join(rnd.choice(alphabet) for _ in range(rnd.choice([0, 0, 2, 10, 40]))))
        s = ''.join(parts)
        if rnd.random() < 0.15:
            s = s.lower()
        if rnd.random() < 0.06:
            s = s[:rnd.randint(0, len(s))]
        if rnd.random() < 0.03:
            s = s[:rnd.randrange(len(s) + 1)] + rnd.choice(['*', 'X', 'B', 'Z', 'U', '-', '1']) + s[rnd.randrange(len(s) + 1):]
        items.append((S.rand_name(rnd).split()[0] + ('' if k == 0 else str(k)), S.rand_desc(rnd), s))
    return items


def scan_input(rnd, d, ptext, kind, files):
    cons = consensus_of(ptext) or 'ACDEFG'
    items = query_seqs(rnd, cons, kind)
    text, fmt = G.seq_file(rnd, d, items, fmt=rnd.choice(['fasta'] * 6 + ['embl', 'genbank', 'gcg', 'nbrf', 'raw', 'ig', 'staden', 'fastq', 'swiss']))
    files['seq.dat'] = text
    return ['-sequence', 'seq.dat'] + G.seq_quals(rnd, fmt, '', 0.12)


def gen_profit(rnd, i, d):
    ptext, typ, aln, kind = profile_file(rnd, d)
    if ptext is None:
        ptext, kind = 'Simple\n', 'p'
    files = {'prof.dat': ptext}
    args = scan_input(rnd, d, ptext, kind, files)
    args += ['-infile', 'prof.dat'] if rnd.random() < 0.95 else ['-infile', rnd.choice(['nonexist', '', 'seq.dat', 'sub/p'])]
    args += out_opts(rnd)
    return finish(args, files)


def gen_prophet(rnd, i, d):
    ptext, typ, aln, kind = profile_file(rnd, d, kinds=('G', 'H', 'G', 'H', 'G', 'H', 'G', 'H', 'F'), damaged=0.15)
    if ptext is None:
        ptext, kind = 'Gribskov\n', 'p'
    files = {'prof.dat': ptext}
    args = scan_input(rnd, d, ptext, kind, files)
    args += ['-infile', 'prof.dat'] if rnd.random() < 0.95 else ['-infile', rnd.choice(['nonexist', '', 'seq.dat', 'sub/p'])]
    if rnd.random() < 0.6:
        args += ['-gapopen', num_val(rnd, [0, 0.1, 0.5, 1, 1.0, 2, 3, 5, 10, 50, 100, 101, -1])]
    if rnd.random() < 0.6:
        args += ['-gapextend', num_val(rnd, [0, 0.1, 0.5, 1, 1.0, 2, 3, 5, 10, 50, 100, 101, -1])]
    args += W9.align_out(rnd, 0.5, ['simple'] * 3 + ['pair', 'fasta', 'a2m', 'msf', 'clustal', 'markx0', 'markx1', 'markx2', 'markx3', 'markx10', 'match', 'multiple', 'score', 'srs', 'srspair', 'tcoffee', 'sam', 'foo', 'phylip', 'selex', 'mega', 'nexus', 'treecon'])
    args += W9.out_file(rnd, 'prophet')
    return finish(args, files)


# ------------------------------------------------------------------------------------------------------------------------------------------------ prettyplot
COLOURS = ['BLACK', 'RED', 'YELLOW', 'GREEN', 'AQUAMARINE', 'PINK', 'WHEAT', 'GREY', 'BROWN', 'BLUE', 'BLUEVIOLET', 'CYAN', 'TURQUOISE', 'MAGENTA', 'SALMON', 'WHITE']


def colour_val(rnd):
    c = rnd.choice(COLOURS + ['red', 'Green', 'nonesuch', 'ORANGE', '', 'BLA'])
    return c


def pretty_msa(rnd, d, files):
    kind = rnd.choice(['p', 'p', 'p', 'n'])
    nseq = rnd.choice([1, 2, 2, 3, 3, 4, 5, 6, 8, 12, 25])
    lens = rnd.choice([(1, 10), (5, 40), (20, 120), (30, 130), (50, 300)])
    items = G.seqs_for(rnd, 'x', kind, nseq, lens, gaps=True, endpad=rnd.random() < 0.3)
    if rnd.random() < 0.85:
        width = max(len(s) for _, _, s in items)
        items = [(n, de, s + '-' * (width - len(s))) for n, de, s in items]
    if rnd.random() < 0.5 and len(items) > 1:                                 # related rows: similar residues in the columns, so that consensus, boxes and colours see variety
        base = items[0][2]
        pool = PROTEIN if kind == 'p' else 'ACGT'
        out = [items[0]]
        for n_, de, s in items[1:]:
            rate = rnd.choice([0.05, 0.2, 0.5])
            t = ''.join(c if (rnd.random() > rate or c == '-') else rnd.choice(pool) for c in base[:len(s) or len(base)])
            out.append((n_, de, t + s[len(t):]))
        items = out
    text, fmt = G.seq_file(rnd, d, items)
    files['in.dat'] = text
    return ['-sequences', 'in.dat'] + G.seq_quals(rnd, fmt, '', 0.1), kind


def gen_prettyplot(rnd, i, d):
    files = {}
    args, kind = pretty_msa(rnd, d, files)
    bad = rnd.random() < 0.3                                                    # most rows hold valid values only; one row in three may hold invalid ones

    def pick(good, wrong=()):
        return rnd.choice(list(good) + (list(wrong) if bad and rnd.random() < 0.5 else []))

    if rnd.random() < 0.55:
        args += ['-residuesperline', str(pick([50, 50, 10, 20, 5, 7, 12, 30, 100, 1, 2, 0, -3], ['x']))]
    if rnd.random() < 0.35:
        args += ['-blocksperline', str(rnd.choice([1, 2, 3, 5, 10, 50, 0, -1, 100]))]
    if rnd.random() < 0.3:
        args += [rnd.choice(['-ccolours', '-noccolours'])]
    for q in ('cidentity', 'csimilarity', 'cother'):
        if rnd.random() < 0.15:
            args += ['-' + q, colour_val(rnd)]
    if rnd.random() < 0.25:
        args += [rnd.choice(['-docolour', '-nodocolour'])]
    if rnd.random() < 0.2:
        args += ['-shade', pick(['BPLW', 'WLPB', 'BBBB', 'LPWB', 'PBWL', ''], ['bplw', 'BPL', 'BPLWX', 'XXXX'])]
    if rnd.random() < 0.25:
        args += ['-pair', pick(['1.5,1.0,0.5', '2,1,0', '3 2 1', '-1,0,1', '0.1,0.2,0.3', '+1;2;3'], ['1.5,1.0', '1,2,3,4', 'x', '1.5,,0.5', ''])]
    if rnd.random() < 0.25:
        args += ['-identity', str(rnd.choice([0, 1, 2, 3, 5, 10, -1, 100]))]
    if rnd.random() < 0.3:
        args += [rnd.choice(['-doboxes', '-nodoboxes'])]
    if rnd.random() < 0.25:
        args += [rnd.choice(['-boxcol', '-noboxcol'])]
    if rnd.random() < 0.15:
        args += ['-boxuse', colour_val(rnd)]
    if rnd.random() < 0.25:
        args += [rnd.choice(['-name', '-noname'])]
    if rnd.random() < 0.25:
        args += ['-maxnamelen', str(rnd.choice([10, 3, 5, 20, 1, 0, -2, 30]))]
    if rnd.random() < 0.25:
        args += [rnd.choice(['-number', '-nonumber'])]
    if rnd.random() < 0.3:
        args += [rnd.choice(['-listoptions', '-nolistoptions'])]
    if rnd.random() < 0.3:
        args += ['-ratio', pick(['0.5', '0', '1', '0.1', '0.9', '0.75', '1.5', '-1', '0.33'], ['x'])]
    if rnd.random() < 0.4:
        args += [rnd.choice(['-consensus', '-noconsensus'])]
    if rnd.random() < 0.3:
        args += [rnd.choice(['-collision', '-nocollision'])]
    if rnd.random() < 0.4:
        args += ['-alternative', pick(['0', '1', '2', '3', '3', '2', '1'], ['4', 'x', ''])]
    if rnd.random() < 0.1:
        args += ['-showscore', str(rnd.choice([-1, 0, 3]))]
    if rnd.random() < 0.15:
        args += [rnd.choice(['-portrait', '-noportrait'])]
    if rnd.random() < 0.15:
        args += ['-matrixfile', rnd.choice(MATRICES_P if kind == 'p' else MATRICES_N)]
    elif bad and rnd.random() < 0.1:
        args += ['-matrixfile', rnd.choice(['nonexist', '', 'EDNAFULL', 'EBLOSUM62'])]
    args += ['-graph', pick(['data'] * 12 + ['none', 'null', 'text', 'DATA', 'da'], ['n', 'bog', 'x', 'p'])]
    args += W.graph_quals(rnd, p_dev=0.0)
    if 'sub' in ' '.join(args):
        files['sub/keep'] = 'x'
    return finish(args, files)


GENS = {'prophecy': ('prophecy', gen_prophecy, 320), 'profit': ('profit', gen_profit, 320), 'prophet': ('prophet', gen_prophet, 320), 'prettyplot': ('prettyplot', gen_prettyplot, 320)}

if __name__ == '__main__':
    name = sys.argv.pop(1)
    binary, gen, n = GENS[name]
    L.main(name, gen, n, binary=binary)
