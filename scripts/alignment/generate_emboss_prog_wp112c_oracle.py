#!/usr/bin/env python3
"""B09 WP112c oracle of the plplot output devices of the EMBOSS 6.6.0 graph programs:
    tcode plotorf prettyplot dottup dotpath polydot dotmatcher plotcon        -graph / -xygraph / -plot  DEVICE
for every device the installed library lists: ps (postscript) cps (colourps) hpgl hp7470 hp7580 meta x11 (xwindows) tek (tek4107t) tekt (tektronics) xterm png gif pdf svg.
    <program> -auto ARGS ...      every row: arguments, input files, standard input, standard output, error stream, exit status, written files (binary files stored as latin-1 text), see emboss_prog_oracle_lib.py
The rows of a program are grouped by device (ROWS_PER_DEVICE rows per device; the spelling of the device is an alias in some rows). The clock of the run is fixed (the epoch of the row: the files print the date), every row is run twice
and a row whose two runs differ is dropped, a run is valgrind-classified (an invalid memory access is stored as status -11 and refused by the port).
The tek devices (tek, tekt, xterm) read the keys of the page prompt from the standard input: the rows give 'stdin' (a line per page; 'Q'; a line with another character; the locate mode); a run that has to read beyond the end of the standard input never
ends in the reference (a loop without an end at the end of the input): such a row is stored with status -25 and refused by the port.
The x11 device needs a display: half of its rows run without one (DISPLAY removed: "Can't open display"), half on a virtual X display (Xvfb, started and stopped by this script) with the helper xpress.py that presses Return in the windows ('display': true).
Usage: python3 scripts/alignment/generate_emboss_prog_wp112c_oracle.py PROGRAM OUT.jsonl.gz [n] [seed]      (needs EMBOSS 6.6.0, gcc, valgrind, Xvfb)"""
import os, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_seqret_oracle as S  # noqa: E402
import generate_emboss_prog_seq_oracle as G  # noqa: E402
import generate_emboss_prog_wp63_oracle as W  # noqa: E402
import generate_emboss_prog_wp110c_oracle as H  # noqa: E402
import generate_emboss_prog_wp111_oracle as P  # noqa: E402

# canonical device -> the spellings the rows use (the first one is the canonical one)
DEVICES = [('ps', ['ps', 'postscript', 'PS']), ('cps', ['cps', 'colourps', 'CPS']), ('hpgl', ['hpgl', 'HPGL']), ('hp7470', ['hp7470', 'HP7470']), ('hp7580', ['hp7580', 'HP7580']), ('meta', ['meta', 'META']),
           ('x11', ['x11', 'xwindows', 'X11']), ('tek', ['tek', 'tek4107t', 'TEK']), ('tekt', ['tekt', 'tektronics', 'TEKT']), ('xterm', ['xterm', 'XTERM']), ('png', ['png', 'PNG']), ('gif', ['gif', 'GIF']),
           ('pdf', ['pdf', 'PDF']), ('svg', ['svg', 'SVG'])]
ROWS_PER_DEVICE = 8
TEK = ('tek', 'tekt', 'xterm')


def slot(i):
    dev, names = DEVICES[(i // ROWS_PER_DEVICE) % len(DEVICES)]
    k = i % ROWS_PER_DEVICE
    name = names[1 + (k // 2) % (len(names) - 1)] if k in (3, 6) and len(names) > 1 else dev
    return dev, name, k


def stdin_for(dev, k):
    """the standard input of a tek run: the keys of the page prompts (a line per page) and the locate mode"""
    if dev not in TEK:
        return None
    if k == 4:
        return 'Q\n'                                       # the operator quits: "Program aborted", status 1
    if k == 5:
        return 'x\nyy\n' + '\n' * 20                      # another character: the page is accepted
    if k == 7:
        # xterm: the end of the input (a loop without an end in the reference); tek: the line feed behind the 'L' is an empty report (an uninitialised buffer: refused); tekt: the locate mode with two reports
        return '' if dev == 'xterm' else 'L\naO_LE\n\033\n' + '\n' * 20 if dev == 'tek' else 'LaO_LE\nbO_LE\n\033\n' + '\n' * 20
    if k == 6 and dev == 'tek':
        return 'LaO_LE\n\033\n' + '\n' * 20                    # the locate mode: one report of the position, Escape ends it, the line feed ends the page
    return '\n' * 30


def device_args(rnd, flag, dev, name, k, files):
    """the device and the graph qualifiers of the row (titles, output file name, directory, description)"""
    a = [flag, name]
    if k == 1:
        a += ['-gtitle', rnd.choice(['my title', 'A longer title']), '-gsubtitle', 'sub', '-gxtitle', 'X axis', '-gytitle', 'Y axis']
    elif k == 2:
        a += ['-goutfile', rnd.choice(['gg', 'out', 'a.b'])]
        if rnd.random() < 0.5:
            a += ['-gdirectory', 'sub']
            files['sub/keep'] = 'x'
    elif k == 3:
        a += ['-gdesc', 'A description', '-gtitle', 't']
    elif k >= 6 and k != 7 or (k == 7 and rnd.random() < 0.5):
        a += W.graph_quals(rnd, 0.0)
    if 'sub' in ' '.join(a):
        files['sub/keep'] = 'x'
    return a


def extra_for(dev, k, vg=True):
    ex = {}
    sin = stdin_for(dev, k)
    if sin is not None:
        ex['stdin'] = sin
    if dev == 'x11':
        ex['display'] = k % 2 == 1
    if vg and not (dev == 'x11' and k % 2 == 1) and not (dev == 'xterm' and k == 7):
        ex['vg'] = True
    return ex


def clean_fasta(rnd, items):
    return L.fasta(rnd, items)


def gen_tcode(rnd, i, d):
    dev, name, k = slot(i)
    files = {}
    first = rnd.choice([230, 250, 300, 400, 600, 900, 1200])
    items = []
    for j in range(rnd.choice([1, 2, 2, 3])):               # every sequence at least as long as the window (a shorter one kills the reference)
        n = first if j == 0 else first + rnd.randint(0, 300)
        items.append((S.rand_name(rnd).split()[0] + ('' if j == 0 else str(j)), S.rand_desc(rnd), L.dna(rnd, n, orfs=True, iupac=rnd.choice([0, 0, 0.02]), case=rnd.choice(['upper', 'upper', 'lower']))))
    files['in.dat'] = clean_fasta(rnd, items)
    args = ['-sequence', 'in.dat', '-plot'] + device_args(rnd, '-graph', dev, name, k, files)
    if rnd.random() < 0.4:
        window = rnd.choice([w for w in (200, 200, 210, 220, 230, 250) if w <= first - 30])      # the step is at most the length of the first sequence less the window (a value above it is reset to 0 and the reference reads before an array)
        args += ['-window', str(window), '-step', str(rnd.choice([1, 3, 3, 10, 30]))]
    r = rnd.random()                                       # the report: none, on the standard output (shared with the terminal devices) or in a file (kept when a device stops the program)
    if r < 0.6:
        args += ['-outfile', 'stdout' if r < 0.35 else 'out.txt']
    return args, files, extra_for(dev, k)


def gen_plotorf(rnd, i, d):
    dev, name, k = slot(i)
    files = {}
    lens = rnd.choice([(30, 300), (100, 900), (200, 2000)])
    items = G.seqs_for(rnd, 'x', 'n', rnd.choice([1, 1, 1, 2]), lens)
    items = [(nme + ('' if j == 0 else str(j)), de, sq) for j, (nme, de, sq) in enumerate(items)]
    files['in.dat'] = clean_fasta(rnd, items)
    args = ['-sequence', 'in.dat'] + device_args(rnd, '-graph', dev, name, k, files)
    if rnd.random() < 0.35:
        args += ['-start', rnd.choice(['ATG', 'ATG,GTG', 'GTG, TTG', 'ATG,CTG,TTG,GTG'])]
    if rnd.random() < 0.3:
        args += ['-stop', rnd.choice(['TAA,TAG,TGA', 'TAA', 'TAG, TGA'])]
    return args, files, extra_for(dev, k)


def pair_files(rnd, d, wordsizes, protein=None):
    """two sequences that share words (clean FASTA)"""
    protein = rnd.random() < 0.12 if protein is None else protein
    n1 = rnd.choice([rnd.randint(20, 120), rnd.randint(60, 300), rnd.randint(150, 450)])
    a = H.dot_seq(rnd, n1, protein)
    b = H.related(rnd, a, protein)
    if rnd.random() < 0.12:
        b = b * rnd.randint(2, 4)
    files = {'a.dat': clean_fasta(rnd, [(S.rand_name(rnd).split()[0] + 'A', S.rand_desc(rnd), a)]), 'b.dat': clean_fasta(rnd, [(S.rand_name(rnd).split()[0] + 'B', S.rand_desc(rnd), b)])}
    ws = wordsizes[:4] if protein else wordsizes
    return ['-asequence', 'a.dat', '-bsequence', 'b.dat'], files, str(rnd.choice(ws)), protein


def gen_dottup(rnd, i, d):
    dev, name, k = slot(i)
    base, files, ws, _ = pair_files(rnd, d, [3, 4, 4, 5, 6, 7, 8, 10])
    stretch = k in (5, 6)                               # the xygraph variant of the program
    args = base + ['-wordsize', ws] + (['-stretch'] if stretch else []) + device_args(rnd, '-xygraph' if stretch else '-graph', dev, name, k, files)
    if rnd.random() < 0.2:
        args.append('-noboxit')
    return args, files, extra_for(dev, k)


def gen_dotpath(rnd, i, d):
    dev, name, k = slot(i)
    base, files, ws, _ = pair_files(rnd, d, [3, 4, 4, 5, 6, 7, 8, 10])
    args = base + ['-wordsize', ws] + device_args(rnd, '-graph', dev, name, k, files)
    if rnd.random() < 0.45:
        args.append('-overlaps')
    if rnd.random() < 0.2:
        args.append('-noboxit')
    return args, files, extra_for(dev, k)


def gen_polydot(rnd, i, d):
    dev, name, k = slot(i)
    files = {}
    protein = rnd.random() < 0.1
    base = H.dot_seq(rnd, rnd.choice([rnd.randint(30, 100), rnd.randint(60, 200)]), protein)
    items = [(S.rand_name(rnd).split()[0] + str(j), S.rand_desc(rnd), base if j == 0 else H.related(rnd, base, protein)) for j in range(rnd.choice([2, 2, 3, 3, 4, 5]))]
    files['in.dat'] = clean_fasta(rnd, items)
    args = ['-sequences', 'in.dat', '-wordsize', str(rnd.choice([3, 4, 5, 6] if protein else [4, 5, 6, 7, 8]))] + device_args(rnd, '-graph', dev, name, k, files)
    if rnd.random() < 0.4:
        args += ['-gap', str(rnd.choice([1, 5, 10, 20]))]
    if rnd.random() < 0.2:
        args.append('-noboxit')
    return args, files, extra_for(dev, k)


def gen_dotmatcher(rnd, i, d):
    dev, name, k = slot(i)
    protein = rnd.random() < 0.4
    alpha = 'ACDEFGHIKLMNPQRSTVWY' if protein else 'ACGT'
    base = ''.join(rnd.choice(alpha) for _ in range(rnd.randint(30, 260)))
    a = H.mutate(rnd, base, rnd.choice([0.05, 0.15, 0.3])) if not protein else ''.join(c if rnd.random() > 0.15 else rnd.choice(alpha) for c in base)
    b = ''.join(c if rnd.random() > 0.2 else rnd.choice(alpha) for c in base[rnd.randint(0, 10):])
    a = ''.join(c for c in a if c in alpha) or base
    files = {'a.dat': clean_fasta(rnd, [('seqa', 'first', a)]), 'b.dat': clean_fasta(rnd, [('seqb', 'second', b)])}
    w = rnd.randint(3, 12)
    args = ['-asequence', 'a.dat', '-bsequence', 'b.dat', '-windowsize', str(w), '-threshold', str(rnd.randint(w * 2, w * 5)), '-matrixfile', rnd.choice(['EBLOSUM62', 'EPAM250'] if protein else ['EDNAFULL', 'EDNASIMPLE'])]
    stretch = rnd.random() < 0.3                         # the xygraph variant of the program
    args += device_args(rnd, '-xygraph' if stretch else '-graph', dev, name, k, files) + (['-stretch'] if stretch else [])
    return args, files, extra_for(dev, k)


def readable(d, text):
    """whether the installed seqret reads the sequence file (the alignment of a row that the reader refuses draws nothing)"""
    path = os.path.join(d, 'chk.dat')
    open(path, 'w', newline='\n', encoding='latin-1').write(text)
    r = subprocess.run(['seqret', '-auto', '-sequence', 'chk.dat', '-osformat', 'fasta', '-outseq', 'stdout'], cwd=d, capture_output=True, timeout=20)
    return r.returncode == 0 and bool(r.stdout)


def gen_prettyplot(rnd, i, d):
    dev, name, k = slot(i)
    for _ in range(20):                                  # an alignment that the reader accepts (the generators of the earlier sets damage 5 % of the files on purpose)
        files = {}
        args, kind = P.pretty_msa(rnd, d, files)
        if not G.LAST_DAMAGED and readable(d, files['in.dat']):
            break
    if rnd.random() < 0.4:
        args += ['-residuesperline', str(rnd.choice([50, 10, 20, 30]))]
    for flag in (['-docolour'], ['-doboxes'], ['-portrait'], ['-noconsensus'], ['-nonumber'], ['-noboxcol']):
        if rnd.random() < 0.2:
            args += flag
    if rnd.random() < 0.15:
        args += ['-shade', rnd.choice(['BPLW', 'WLPB', 'LPWB'])]
    if rnd.random() < 0.15:
        args += ['-ratio', rnd.choice(['0.5', '0.75', '0.33'])]
    args += device_args(rnd, '-graph', dev, name, k, files)
    return args, files, extra_for(dev, k)


def gen_plotcon(rnd, i, d):
    dev, name, k = slot(i)
    kind = rnd.choice(['p', 'p', 'n'])
    items = G.seqs_for(rnd, 'x', kind, rnd.choice([2, 3, 4, 6]), rnd.choice([(20, 120), (50, 300)]), gaps=True, endpad=False)
    width = max(len(s) for _, _, s in items)
    items = [(n, de, s + '-' * (width - len(s))) for n, de, s in items]
    files = {'in.dat': clean_fasta(rnd, items)}
    args = ['-sequences', 'in.dat'] + device_args(rnd, '-graph', dev, name, k, files)
    if rnd.random() < 0.6:
        args += ['-winsize', str(rnd.choice([1, 2, 4, 4, 5, 7, 10]))]
    return args, files, extra_for(dev, k)


GENS = {'tcode': gen_tcode, 'plotorf': gen_plotorf, 'dottup': gen_dottup, 'dotpath': gen_dotpath, 'polydot': gen_polydot, 'dotmatcher': gen_dotmatcher, 'prettyplot': gen_prettyplot, 'plotcon': gen_plotcon}


def start_xvfb():
    """a virtual X display of this run (Xvfb with -displayfd): returns (process, ':N')"""
    r, w = os.pipe()
    proc = subprocess.Popen(['Xvfb', '-screen', '0', '1280x1024x24', '-displayfd', str(w), '-nolisten', 'tcp'], pass_fds=(w,), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    os.close(w)
    num = b''
    while not num.endswith(b'\n'):
        c = os.read(r, 16)
        if not c:
            raise SystemExit('Xvfb did not start')
        num += c
    os.close(r)
    return proc, ':' + num.decode().strip()


if __name__ == '__main__':
    name = sys.argv.pop(1)
    L.enable_unbounded()
    xvfb, display = start_xvfb()
    os.environ['XPRESS_DISPLAY'] = display
    try:
        L.main(name, GENS[name], ROWS_PER_DEVICE * len(DEVICES), default_seed=20261212)
    finally:
        xvfb.terminate()
        xvfb.wait()
