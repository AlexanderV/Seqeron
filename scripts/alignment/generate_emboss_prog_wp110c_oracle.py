#!/usr/bin/env python3
"""B09 WP110c (F425 - F429) oracle of the EMBOSS 6.6.0 repeat and dot-plot programs:
    palindrome einverted dottup dotpath polydot
    <program> -auto ARGS ...      every row: arguments, input files, standard output, error stream, exit status, written files (see emboss_prog_oracle_lib.py)
The clock of the run is fixed (time() = the epoch of the row; the graph files print the date as their subtitle), every row is run twice and a row whose two runs differ is dropped; a row whose run reads or
writes invalid memory (valgrind) or dies by a signal is stored with the status -11 (the port refuses it).
Usage: python3 scripts/alignment/generate_emboss_prog_wp110c_oracle.py PROGRAM OUT.jsonl.gz [n=320] [seed]      (needs EMBOSS 6.6.0)"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_seqret_oracle as S  # noqa: E402
import generate_emboss_prog_seq_oracle as G  # noqa: E402

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'a': 't', 'c': 'g', 'g': 'c', 't': 'a'}
IN_FORMATS = ['fasta'] * 8 + ['embl', 'genbank', 'gcg', 'nbrf', 'raw', 'ig', 'ncbi', 'staden', 'codata', 'fastq']
OUT_FORMATS = ['fasta'] * 6 + ['embl', 'genbank', 'gcg', 'nbrf', 'raw', 'msf', 'clustal', 'phylip', 'ig', 'swiss', 'fastq', 'ncbi', 'text', 'staden', 'pir', 'codata', 'strider', 'mega', 'nexus', 'gff3', 'sam', 'fitch', 'selex',
               'hennig86', 'listfile', 'foo', 'acedb', 'das', 'asn1', 'debug', 'treecon', 'jackknifer', 'mase']


def rc(s):
    return ''.join(COMP.get(c, c) for c in reversed(s))


def rnd_dna(rnd, n, bias=None):
    if bias:
        return ''.join(rnd.choice(bias) for _ in range(n))
    return ''.join(rnd.choice('ACGT') for _ in range(n))


def mutate(rnd, s, rate, indel=0.0):
    out = []
    for c in s:
        r = rnd.random()
        if r < rate:
            out.append(rnd.choice('ACGT'))
        elif r < rate + indel / 2:
            continue
        elif r < rate + indel:
            out.append(c)
            out.append(rnd.choice('ACGT'))
        else:
            out.append(c)
    return ''.join(out)


def ir_seq(rnd, n, plants=None, mut=None, arms=(3, 22), loops=(0, 40), indel=None, iupac=None, case=None, pure=False):
    """a DNA sequence with planted inverted repeats (arms with mismatches / gaps, loops), runs of N, ambiguity codes, lower case; pure: only A, C, G, T in upper case"""
    s = rnd_dna(rnd, n, rnd.choice([None, None, None, 'AT', 'GC', 'AAAC']))
    plants = rnd.choice([0, 1, 1, 2, 3, 5]) if plants is None else plants
    mut = rnd.choice([0, 0, 0.05, 0.15, 0.3]) if mut is None else mut
    indel = rnd.choice([0, 0, 0.04, 0.1]) if indel is None else indel
    for _ in range(plants):
        arm = rnd_dna(rnd, rnd.randint(*arms))
        loop = rnd_dna(rnd, rnd.randint(*loops))
        p = rnd.randrange(len(s) + 1)
        s = s[:p] + arm + loop + mutate(rnd, rc(arm), mut, indel) + s[p:]
    if pure:
        return s
    if rnd.random() < 0.12:
        k = rnd.randrange(len(s) + 1)
        s = s[:k] + 'N' * rnd.randint(1, 30) + s[k:]
    iupac = rnd.choice([0, 0, 0, 0, 0.03, 0.1]) if iupac is None else iupac
    if iupac:
        s = ''.join(rnd.choice('RYKMSWBDHVNX') if rnd.random() < iupac else c for c in s)
    if rnd.random() < 0.08:
        s = s.replace('T', 'U')
    case = rnd.choice(['upper', 'upper', 'upper', 'lower', 'mixed']) if case is None else case
    if case == 'lower':
        s = s.lower()
    elif case == 'mixed':
        s = ''.join(c.lower() if rnd.random() < 0.3 else c for c in s)
    return s


def seq_input(rnd, d, items, suffix=''):
    text = L.fasta(rnd, items)
    fmt = rnd.choice(IN_FORMATS)
    text = L.convert(text, fmt, d)
    if rnd.random() < 0.04:
        text = S.damaged(rnd, text)
    return text, fmt


def int_val(rnd, good, bad_p=0.07):
    if rnd.random() < bad_p:
        return rnd.choice(['x', '', '1.5', '-3', '0', '99999999999', ' 7', '1e2', '0x10', '+4'])
    return str(rnd.choice(good))


def outfile_args(rnd, ext, p_default=0.12):
    r = rnd.random()
    if r < 0.55:
        return ['-outfile', 'stdout']
    if r < 0.78:
        return ['-outfile', 'out.txt']
    if r < 0.78 + p_default:
        return []
    return ['-outfile', rnd.choice(['sub/o.txt', 'nodir/o.txt', ''])]


def finish(args, files):
    if 'sub' in ' '.join(args):
        files['sub/keep'] = 'x'
    return args, files, {'vg': True}


# ------------------------------------------------------------------------------------------------------------------------------------------------ palindrome
def gen_palindrome(rnd, i, d):
    nseq = rnd.choice([1, 1, 1, 2, 2, 3, 4])
    items = []
    for k in range(nseq):
        n = rnd.choice([rnd.randint(0, 60), rnd.randint(20, 160), rnd.randint(60, 320), rnd.randint(1, 12)])
        items.append((S.rand_name(rnd) + ('' if k == 0 else str(k)), S.rand_desc(rnd), ir_seq(rnd, n)))
    text, fmt = seq_input(rnd, d, items)
    files = {'in.dat': text}
    args = ['-sequence', 'in.dat'] + G.seq_quals(rnd, fmt, '', 0.15)
    if rnd.random() < 0.75:
        args += ['-minpallen', int_val(rnd, [1, 2, 3, 4, 5, 6, 8, 10, 12, 15])]
    if rnd.random() < 0.7:
        args += ['-maxpallen', int_val(rnd, [2, 4, 6, 8, 10, 12, 20, 30, 50, 100, 150])]
    if rnd.random() < 0.7:
        args += ['-gaplimit', int_val(rnd, [0, 0, 1, 2, 5, 10, 20, 50, 100, 200, 400])]
    if rnd.random() < 0.7:
        args += ['-nummismatches', int_val(rnd, [0, 0, 1, 2, 3, 5, 10])]
    r = rnd.random()
    if r < 0.4:
        args.append('-nooverlap')
    elif r < 0.55:
        args.append('-overlap')
    elif r < 0.6:
        args += ['-overlap', rnd.choice(['Y', 'N', 'yes', 'no', 'x', 'true', '1', ''])]
    args += outfile_args(rnd, 'pal')
    return finish(args, files)


# ------------------------------------------------------------------------------------------------------------------------------------------------ einverted
def gen_einverted(rnd, i, d):
    nseq = rnd.choice([1, 1, 1, 2, 2, 3, 4])
    items = []
    for k in range(nseq):
        n = rnd.choice([rnd.randint(0, 60), rnd.randint(20, 160), rnd.randint(60, 320), rnd.randint(1, 12), rnd.randint(150, 500)])
        items.append((S.rand_name(rnd) + ('' if k == 0 else str(k)), S.rand_desc(rnd), ir_seq(rnd, n, arms=(5, 40), loops=(0, 60))))
    text, fmt = seq_input(rnd, d, items)
    files = {'in.dat': text}
    args = ['-sequence', 'in.dat'] + G.seq_quals(rnd, fmt, '', 0.15)
    if rnd.random() < 0.6:
        args += ['-gap', int_val(rnd, [0, 1, 4, 8, 12, 12, 16, 20, 30])]
    if rnd.random() < 0.6:
        args += ['-threshold', int_val(rnd, [0, 10, 20, 30, 50, 50, 60, 80, 120])]
    if rnd.random() < 0.5:
        args += ['-match', int_val(rnd, [0, 1, 2, 3, 3, 5, 10])]
    if rnd.random() < 0.5:
        args += ['-mismatch', int_val(rnd, [0, -1, -2, -4, -4, -6, -10, 3])]
    if rnd.random() < 0.55:
        args += ['-maxrepeat', int_val(rnd, [0, 1, 2, 3, 10, 30, 60, 100, 200, 500, 1000, 2000])]
    args += outfile_args(rnd, 'inv')
    r = rnd.random()
    if r < 0.55:
        args += ['-outseq', rnd.choice(['stdout', 'stdout', 's.out', 'embl::s.out', 'fasta::stdout', 'msf::stdout', 'raw::q.seq', 'genbank::stdout'])]
    elif r < 0.62:
        args += ['-outseq', rnd.choice(['sub/s.out', 'foo::s.out', 'nodir/x.out'])]
    if '-outseq' in args and rnd.random() < 0.3:
        args += ['-osformat', rnd.choice(OUT_FORMATS)]
    if '-outseq' in args and rnd.random() < 0.05:
        args += ['-ossingle']
    return finish(args, files)


# the parity oracle of GenomicAnalyzer.FindPalindromes / RepeatFinder.FindInvertedRepeats: palindrome on A/C/G/T sequences in FASTA, the options of the exact-stem model (-minpallen -maxpallen -gaplimit -nummismatches,
# -overlap, a range -sbegin / -send), valid values only
def gen_palindrome_acgt(rnd, i, d):
    nseq = rnd.choice([1, 1, 2, 3])
    items = []
    for k in range(nseq):
        n = rnd.choice([rnd.randint(8, 60), rnd.randint(20, 160), rnd.randint(60, 300)])
        items.append((S.rand_name(rnd).split()[0] + str(k), '', ir_seq(rnd, n, pure=True, plants=rnd.choice([0, 1, 2, 3, 5]), mut=rnd.choice([0, 0, 0.1, 0.25]), indel=0)))
    files = {'in.dat': L.fasta(rnd, items)}
    args = ['-sequence', 'in.dat']
    if rnd.random() < 0.25:
        args += ['-sbegin', str(rnd.randint(1, 30))]
    if rnd.random() < 0.25:
        args += ['-send', str(rnd.randint(20, 200))]
    args += ['-minpallen', str(rnd.choice([2, 3, 4, 5, 6, 8, 10])), '-maxpallen', str(rnd.choice([6, 8, 10, 12, 20, 30, 100])),
             '-gaplimit', str(rnd.choice([0, 0, 1, 3, 8, 20, 50, 100])), '-nummismatches', str(rnd.choice([0, 0, 0, 1, 2, 3]))]
    if rnd.random() < 0.3:
        args.append('-overlap')
    args += ['-outfile', 'stdout']
    return args, files, {'vg': False}


GENS = {'palindrome': ('palindrome', gen_palindrome, 320), 'einverted': ('einverted', gen_einverted, 320), 'palindrome_acgt': ('palindrome', gen_palindrome_acgt, 360)}

if __name__ == '__main__':
    name = sys.argv.pop(1)
    binary, gen, n = GENS[name]
    L.main(name, gen, n, binary=binary)
