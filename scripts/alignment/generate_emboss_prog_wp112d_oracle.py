#!/usr/bin/env python3
"""B09 WP112d (F451 -) oracle of the codon usage file formats of EMBOSS 6.6.0 `makenucseq -codonfile` and of the feature option of skipseq / maskambignuc / maskambigprot / splitter:
    makenucseq.codonformats skipseq.features maskambignuc.features maskambigprot.features splitter.features
    <program> -auto ARGS ...      every row: arguments, input files, standard output, error stream, exit status, written files (see emboss_prog_oracle_lib.py)
The clock of the run is fixed (time() = the epoch of the row), every row is run twice and a row whose two runs differ is dropped; a row whose run reads or writes invalid memory (valgrind) or dies by a signal
is stored with the status -11 (the port refuses it).
The codon usage files of the rows are written by the installed `codcopy` (from tables of random counts) in each of the formats emboss cut gcg cutg cutgaa spsum cherry transterm codehop staden numstaden,
then damaged in some rows; they are our own generated inputs.
Usage: python3 scripts/alignment/generate_emboss_prog_wp112d_oracle.py SET OUT.jsonl.gz [n] [seed]      (needs EMBOSS 6.6.0)"""
import os, re, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_emboss_prog_seq_oracle as G  # noqa: E402
import generate_emboss_prog_random_oracle as R  # noqa: E402
import generate_seqret_oracle as S  # noqa: E402

FORMATS = ['emboss', 'cut', 'gcg', 'cutg', 'cutgaa', 'spsum', 'cherry', 'transterm', 'codehop', 'staden', 'numstaden']
CODONS = [a + b + c for a in 'ACGT' for b in 'ACGT' for c in 'ACGT']
CODE = 'KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF'

_cache = {}


def table(rnd, scale):
    """the text of a codon usage file in the format of cusp: random counts of the 64 codons"""
    cnt = {c: rnd.choice([0, 0, 1, 3, 5, 20, 100, 400]) * scale for c in CODONS}
    if rnd.random() < 0.1:
        cnt = {c: 0 for c in CODONS}
    tot = max(1, sum(cnt.values()))
    out = '#CdsCount: %d\n#Species: Test species\n\n#Codon AA Fraction Frequency Number\n' % rnd.randint(1, 300)
    aa_tot = {}
    for c, aa in zip(CODONS, CODE):
        aa_tot[aa] = aa_tot.get(aa, 0) + cnt[c]
    for c, aa in zip(CODONS, CODE):
        n = cnt[c]
        out += '%s %s %.3f %.3f %d\n' % (c, aa, n / max(1, aa_tot[aa]), 1000.0 * n / tot, n)
    return out


def convert(text, fmt, d):
    """the table in the format fmt, by the installed codcopy (a header that holds the date of the run is made constant)"""
    key = (text, fmt)
    if key not in _cache:
        open(os.path.join(d, 'src.cut'), 'w').write(text)
        r = subprocess.run(['codcopy', '-auto', '-infile', 'src.cut', '-outfile', 'o.out', '-oformat2', fmt], cwd=d, capture_output=True, timeout=10)
        out = open(os.path.join(d, 'o.out'), encoding='latin-1').read() if r.returncode == 0 and os.path.exists(os.path.join(d, 'o.out')) else text
        for f in ('o.out', 'src.cut'):
            if os.path.exists(os.path.join(d, f)):
                os.remove(os.path.join(d, f))
        _cache[key] = re.sub(r'run at \d\d-[A-Za-z]{3}-\d{4} at +\d\d:\d\d:\d\d', 'run at 01-Jan-2020 at  00:00:00', out)
    return _cache[key]


POOL = ['0', '1', '-1', '+3', '1e3', '0x10', '2.5', '.5', '5.', 'nan', 'inf', 'x', '', '99999999999', '2147483647', '-2147483648', '4294967296', 'AAA', 'aaa', 'UUU', 'ZZZ', 'AA', 'AAAA', '*', 'Stop', 'Ter', 'Ala', 'ala', 'ALA', 'XXX', '(', ')', '(12', '12)', '(12)', '--', '[', ']', '[ 5]', '..', '=', '====', '1000.0', '0.000', '1000', '3.0e1']
CHARS = '()[]:-=.*, \t0x'


def token_damage(rnd, text):
    """token level damage: a token of a line replaced / deleted / duplicated / a token inserted; a character replaced"""
    lines = text.split('\n')
    for _ in range(rnd.choice([1, 1, 2, 3])):
        i = rnd.randrange(len(lines))
        k = rnd.choice(['rep', 'del', 'ins', 'chr', 'chrdel', 'join'])
        toks = lines[i].split(' ')
        if k == 'chr' and lines[i]:
            j = rnd.randrange(len(lines[i]))
            lines[i] = lines[i][:j] + rnd.choice(CHARS) + lines[i][j + 1:]
        elif k == 'chrdel' and lines[i]:
            j = rnd.randrange(len(lines[i]))
            lines[i] = lines[i][:j] + lines[i][j + 1:]
        elif k == 'join' and i + 1 < len(lines):
            lines[i] = lines[i] + rnd.choice(['', ' ']) + lines.pop(i + 1)
        elif k == 'rep' and toks:
            toks[rnd.randrange(len(toks))] = rnd.choice(POOL)
            lines[i] = ' '.join(toks)
        elif k == 'del' and toks:
            del toks[rnd.randrange(len(toks))]
            lines[i] = ' '.join(toks)
        elif k == 'ins':
            toks.insert(rnd.randint(0, len(toks)), rnd.choice(POOL))
            lines[i] = ' '.join(toks)
    return '\n'.join(lines)


def damage(rnd, text):
    """a damaged copy of a codon usage file"""
    if rnd.random() < 0.6:
        return token_damage(rnd, text)
    lines = text.split('\n')
    k = rnd.choice(['drop', 'dup', 'x', 'trunc', 'blank', 'crlf', 'noheader', 'garbage', 'swap', 'num', 'case', 'tab', 'empty', 'u', 'neg', 'float'])
    if k == 'empty':
        return ''
    if k == 'crlf':
        return text.replace('\n', '\r\n')
    if k == 'trunc':
        return text[:rnd.randint(0, max(0, len(text) - 1))]
    if k == 'tab':
        return text.replace(' ', '\t')
    if k == 'case':
        return text.lower() if rnd.random() < 0.5 else text.upper()
    if k == 'u':
        return text.replace('T', 'U') if rnd.random() < 0.5 else text.replace('U', 'T')
    i = rnd.randrange(len(lines))
    if k == 'drop':
        del lines[i]
    elif k == 'dup':
        lines.insert(i, lines[i])
    elif k == 'blank':
        lines.insert(i, rnd.choice(['', ' ', '\t', '#', '=====']))
    elif k == 'noheader':
        lines = lines[rnd.randint(1, min(8, len(lines))):]
    elif k == 'garbage':
        lines.insert(i, rnd.choice(['AAA K x y z', 'hello world', '1 2 3', 'AAA', 'ZZZ Z 1 1 1', '(', ')', '12(', '- - -']))
    elif k == 'swap' and len(lines) > 1:
        j = rnd.randrange(len(lines))
        lines[i], lines[j] = lines[j], lines[i]
    elif k == 'x':
        lines[i] = re.sub(r'\d+', 'x', lines[i], count=1)
    elif k == 'num':
        lines[i] = re.sub(r'\d+', lambda m: str(int(m.group()) * rnd.choice([0, 10, 1000, 100000])), lines[i], count=1)
    elif k == 'neg':
        lines[i] = re.sub(r'(\d+)', r'-\1', lines[i], count=1)
    elif k == 'float':
        lines[i] = re.sub(r'(\d+)', r'\1.5', lines[i], count=1)
    return '\n'.join(lines)


REAL = sorted(os.listdir('/usr/share/EMBOSS/data/CODONS'))
INSTALLED = ['Ehum.cut', 'CODONS/Ehum.cut', '/usr/share/EMBOSS/data/CODONS/Ehum.cut', 'Ecoli.cut', 'Ebsub.cut', 'CODONS/Cut.index', 'Cut.index', 'CODONS/', 'CODONS', 'nothere.cut', 'CODONS/nothere', 'Eyeast_cai.cut', 'Edrosophila.cut', 'CODONS/Emus.cut', '/usr/share/EMBOSS/data/CODONS/Cut.index', '/usr/share/EMBOSS/data/CODONS/', './Ehum.cut', '../Ehum.cut']
WRONG = ['', 'x', 'EMBOSS', 'Cut', 'GCG', 'cutgaa ', ' gcg', 'numstaden2', 'cutg:', '1', 'codehop\n']


def gen_codonformats(rnd, i, d):
    args, files = R.make_common(rnd, True)
    fmt = FORMATS[i % len(FORMATS)] if rnd.random() < 0.8 else rnd.choice(FORMATS)
    scale = rnd.choice([1, 1, 1, 2, 5, 5, 20]) if fmt not in ('spsum', 'codehop') else rnd.choice([1, 1, 2])
    text = convert(table(rnd, scale), fmt, d)
    if rnd.random() < 0.35:
        text = damage(rnd, text)
    name = rnd.choice(['usage.dat', 'usage.cut', 'codons', 'sub/usage.txt', '.hidden', 'my usage'])
    files[name] = text
    extra = R.clock(rnd)
    r = rnd.random()
    if r < 0.07:
        name = rnd.choice(INSTALLED)
    elif r < 0.12:
        name = rnd.choice(REAL) if rnd.random() < 0.8 else 'CODONS/' + rnd.choice(REAL)
    elif r < 0.16:
        name = rnd.choice(FORMATS + WRONG) + '::' + rnd.choice([name, 'Ehum.cut', ''])
    if r > 0.97:
        name = ''
    if rnd.random() < 0.05 and 'edata' not in extra:
        files = {'edata/CODONS/' + rnd.choice(['my.cut', 'usage.dat']): text, **files}
        name = rnd.choice(['my.cut', 'CODONS/usage.dat', 'usage.dat'])
        extra = dict(extra, edata=True)
    args += ['-codonfile', name]
    q = rnd.random()
    if q < 0.55:
        args += ['-format', fmt if rnd.random() < 0.85 else rnd.choice(FORMATS + WRONG)]
    elif q < 0.6:
        args += ['-format', rnd.choice(FORMATS)]
    # the amount and length of the sequences stay small
    for j, a in enumerate(args):
        if a == '-length' and j + 1 < len(args) and args[j + 1] == '1000':
            args[j + 1] = '300'
    return args + G.out_quals(rnd) + ['-outseq', 'stdout'], files, dict(extra, vg=True)


# ---------------------------------------------------------------------------------------------------------------- -feature of skipseq / maskambignuc / maskambigprot / splitter

NUC_FEATURE_FORMATS = ['embl', 'embl', 'genbank', 'genbank', 'gff3', 'gff2', 'gff', 'nbrf', 'pir', 'codata', 'gcg', 'refseq', 'ddbj', 'em', 'gb']
PROT_FEATURE_FORMATS = ['swiss', 'swiss', 'genpept', 'refseqp', 'nbrf', 'pir', 'codata', 'gcg', 'sw', 'uniprot']
OSF_FEATURE = ['fasta'] * 8 + ['embl', 'genbank', 'gff3', 'gff2', 'gff', 'swiss', 'nbrf', 'pir', 'codata', 'refseqp', 'refseq', 'genpept', 'gcg', 'ig', 'msf', 'clustal', 'phylip', 'fastq', 'debug', 'raw', 'text', 'em', 'gb', 'ddbj', 'sw', 'selex', 'mase', 'staden', 'strider', 'experiment', 'sam', 'unknown']
OFFORMATS = ['gff3', 'gff', 'gff2', 'embl', 'genbank', 'swiss', 'pir', 'tagseq', 'bed', 'dasgff', 'debug', 'unknown', 'zzz', 'GFF3', 'em', 'gb', 'nbrf', 'sw', 'refseq', 'EMBL', 'protein']
UFOS = ['gff3::x.out', 'embl::', 'x.out', '::y', 'gff::sub/z', 'a:b', 'genbank:q.gb', 'gff2::sub/f', 'zzz::w', 'gff3', ':', 'tagseq::t.out', '::', 'swiss::s.sw', 'sub/u.gff']
OUTSEQS = ['stdout'] * 5 + ['o.fa', 'out.seq', 'sub/o.fa', 'embl::o.out', 'fasta::q', 'gff3::r.gff', 'o.x.y', 'plain', 'sub/', 'nosuch/o.fa', 'EMBL::o2', 'fasta::stdout']


def feature_text(rnd, d, kinds, nseq):
    """the entries with features of nseq sequences (the reader oracle of seqret: embl, genbank, swiss, ... entries made and converted by the installed seqret)"""
    fmt = rnd.choice(kinds)
    parts = []
    for _ in range(nseq):
        t, _how = S.make_input(rnd, d, fmt)
        parts.append(t if t.endswith('\n') or not t else t + '\n')
    text = ''.join(parts)
    if fmt in ('gff3', 'gff2', 'gff') and nseq > 1:
        text = parts[0]
    return text, fmt


def feature_args(rnd, fmt, files, d):
    """the input and output feature qualifiers of a row (the sequence qualifiers of the common generator, the feature output qualifiers of the program)"""
    args = ['-sequence', 'in.dat']
    args += G.seq_quals(rnd, fmt, p=0.15)
    if rnd.random() < 0.92:
        args.append('-feature')
    if rnd.random() < 0.06:
        args += ['-ufo1', rnd.choice(['gff3::feat.gff', 'feat.gff', 'embl::in.dat', 'x'])]
        if rnd.random() < 0.5:
            files['feat.gff'] = S.make_input(rnd, d, 'gff3')[0]
    if rnd.random() < 0.04:
        args += ['-fformat1', rnd.choice(['gff3', 'embl', 'zzz'])]
    if rnd.random() < 0.03:
        args += ['-fopenfile1', rnd.choice(['feat.gff', 'in.dat', 'nothere'])]
    return args


def out_feature_args(rnd, files):
    args = []
    r = rnd.random()
    if r < 0.4:
        args += ['-osformat', rnd.choice(OSF_FEATURE)]
    if rnd.random() < 0.45:
        args += ['-offormat', rnd.choice(OFFORMATS)]
    if rnd.random() < 0.25:
        args += ['-ofname', rnd.choice(['f.out', 'sub/f.out', 'f.gff', 'EMBOSS', 'a b', 'x:y'])]
    if rnd.random() < 0.15:
        args += ['-ofdirectory', rnd.choice(['sub', 'sub/', 'nosuch', '.', 'sub/sub'])]
    if rnd.random() < 0.1:
        args += ['-oufo', rnd.choice(UFOS)]
    if rnd.random() < 0.04:
        args += ['-ossingle']
    if rnd.random() < 0.04:
        args += ['-osdirectory', rnd.choice(['sub', 'nosuch'])]
    out = rnd.choice(OUTSEQS)
    return args + ['-outseq', out]


def gen_features(prog, kinds, extra_args=None, nseq=(1, 4), lens=None):
    def g(rnd, i, d):
        fm = kinds if isinstance(kinds, list) else kinds(rnd)
        text, fmt = feature_text(rnd, d, fm, rnd.randint(*nseq))
        if rnd.random() < 0.06:
            text = S.damaged(rnd, text)
        files = {'in.dat': text, 'sub/keep': 'x'}
        args = feature_args(rnd, fmt, files, d)
        if extra_args:
            args = extra_args(rnd, args)
        args += out_feature_args(rnd, files)
        return args, files, dict(R.clock(rnd), vg=True)
    return g


def skip_args(rnd, args):
    return args + ['-skip', str(rnd.choice([0, 0, 1, 1, 2, 3, -1, 5]))]


def splitter_args(rnd, args):
    args = args + ['-size', str(rnd.choice([1, 2, 5, 8, 10, 15, 30, 50, 100, 200]))]
    if rnd.random() < 0.5:
        args += ['-overlap', str(rnd.choice([0, 1, 2, 3, 5, 9, 20]))]
    if rnd.random() < 0.4:
        args.append('-addoverlap')
    return args


def either(rnd):
    return NUC_FEATURE_FORMATS if rnd.random() < 0.65 else PROT_FEATURE_FORMATS


GENS = {
    'makenucseq.codonformats': ('makenucseq', gen_codonformats, 480, None),
    'skipseq.features': ('skipseq', gen_features('skipseq', either, skip_args), 400, None),
    'maskambignuc.features': ('maskambignuc', gen_features('maskambignuc', NUC_FEATURE_FORMATS), 360, None),
    'maskambigprot.features': ('maskambigprot', gen_features('maskambigprot', PROT_FEATURE_FORMATS), 360, None),
    'splitter.features': ('splitter', gen_features('splitter', either, splitter_args, nseq=(1, 3)), 440, None),
}

if __name__ == '__main__':
    name = sys.argv.pop(1)
    prog, gen, n, binary = GENS[name]
    L.main(prog, gen, n, binary=binary)
