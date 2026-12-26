#!/usr/bin/env python3
"""B09 WP110b (R15-9a, F418) oracle of `-aformat debug` (the alignWriteTrace trace of the internal data of an alignment, ajalign.c) of the alignment programs of EMBOSS 6.6.0:
    needle water stretcher matcher supermatcher needleall wordfinder wordmatch seqmatchall merger
    <program> -auto ARGS -aformat debug ...      every row: arguments, input files, standard output, error stream, exit status, written files (see emboss_prog_oracle_lib.py)
The clock is fixed (faketime.c), every row is run twice and a row whose two runs differ is dropped.
B09 WP110d (R15-9d, F430): `merger`, `wordmatch`, `seqmatchall` have their own generators (`gen_merger` ...: -aformat debug in 85 % of the rows, the other formats, the -a* qualifiers, the sequence qualifiers, the feature outputs and the
refusals in the rest) and every row is also run under valgrind (a row on which the program reads or writes invalid memory is stored with status -11 and refused by the port).
B09 WP110e (R15-9e, F435): `wordmatch_formats` = the rows of `wordmatch` with the input formats of the multi-format reader (n = 400 by default; the oracle file emboss_prog_wordmatch.formats_oracle.jsonl.gz).
B09 WP111 (R15-9f, F438): `<program>_names` = the rows of the program with NAMELESS input sequences (`>` alone, raw files) and a sequence-style alignment format, so that the readers number the sequences (EMBOSS_001 ...)
and the alignment writer names its nameless rows with the SAME count (the static of ajSeqSetNameMulti); >= 200 rows, every row also under valgrind (the oracle files emboss_prog_<program>.names_oracle.jsonl.gz).
Usage: python3 scripts/alignment/generate_emboss_aformat_debug_oracle.py PROGRAM OUT.jsonl.gz [n=240] [seed]      (needs EMBOSS 6.6.0)"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402

DNA_MAT = ['EDNAFULL', 'EDNAMAT', 'EDNASIMPLE']
PROT_MAT = ['EBLOSUM62', 'EBLOSUM30', 'EBLOSUM90', 'EPAM250', 'EBLOSUM45']


def mutate(rnd, s, alpha, rate):
    out = []
    for c in s:
        r = rnd.random()
        if r < rate:
            out.append(rnd.choice(alpha))
        elif r < rate * 1.3:
            continue
        elif r < rate * 1.6:
            out.append(c)
            out.append(rnd.choice(alpha))
        else:
            out.append(c)
    return ''.join(out) or s[:1]


def related(rnd, kind, n_b=1, lens=(6, 130), words=False):
    """one sequence and n_b relatives (mutated copies, sometimes trimmed): FASTA texts"""
    alpha = 'ACGT' if kind == 'n' else 'ACDEFGHIKLMNPQRSTVWY'
    ext = alpha + ('RYSWKMBDHVN' if kind == 'n' and rnd.random() < 0.25 else ('BZX' if kind == 'p' and rnd.random() < 0.25 else ''))
    n = rnd.choice([rnd.randint(*lens), rnd.randint(lens[0], 45), rnd.randint(lens[0], 15)])
    base = ''.join(rnd.choice(ext) for _ in range(n))
    a = base if rnd.random() < 0.5 else mutate(rnd, base, alpha, 0.05)
    if rnd.random() < 0.1:
        a = a.lower()
    bs = []
    for _ in range(n_b):
        s = mutate(rnd, base, alpha, rnd.choice([0.02, 0.1, 0.25, 0.4]))
        if rnd.random() < 0.3:
            s = s[rnd.randint(0, 5):]
        if rnd.random() < 0.3:
            s = s[:max(1, len(s) - rnd.randint(0, 5))]
        if rnd.random() < 0.1:
            s = s.lower()
        bs.append(s)
    return a, bs


def fasta(name, s, desc=''):
    return '>' + name + (' ' + desc if desc else '') + '\n' + '\n'.join(s[i:i + 60] for i in range(0, len(s), 60)) + '\n'


def aln_out(rnd, args):
    """-aformat debug and the other alignment qualifiers"""
    args += ['-aformat', 'debug']
    if rnd.random() < 0.2:
        args += ['-awidth', str(rnd.choice([10, 20, 30, 40, 60, 100]))]
    for o in ['-aaccshow', '-adesshow', '-ausashow']:
        if rnd.random() < 0.12:
            args.append(o)
    if rnd.random() < 0.2:
        args.append(rnd.choice(['-aglobal', '-noaglobal']))
    r = rnd.random()
    args += ['-outfile', 'stdout'] if r < 0.6 else (['-outfile', 'out.aln'] if r < 0.85 else [])


def seq_quals(rnd, sfx, p=0.12):
    a = []
    if rnd.random() < p:
        a += ['-sbegin' + sfx, str(rnd.randint(-15, 30))]
    if rnd.random() < p:
        a += ['-send' + sfx, str(rnd.randint(-30, 100))]
    if rnd.random() < p / 2:
        a += ['-sreverse' + sfx]
    return a


def matrix_opt(rnd, kind, args, p=0.3):
    if rnd.random() < p:
        args += ['-datafile', rnd.choice(DNA_MAT if kind == 'n' else PROT_MAT)]


def gap_opts(rnd, args, integer=False, p=0.35):
    if rnd.random() < p:
        args += ['-gapopen', str(rnd.choice([1, 6, 8, 10, 12, 16, 20]) if integer else rnd.choice([1, 6, 8, 10, 12.5, 15, 20, 50]))]
    if rnd.random() < p:
        args += ['-gapextend', str(rnd.choice([0, 1, 2, 3, 4]) if integer else rnd.choice([0, 0.25, 0.5, 1, 1.5, 3]))]


def endgap_opts(rnd, args):
    if rnd.random() < 0.3:
        args.append('-endweight')
        if rnd.random() < 0.5:
            args += ['-endopen', str(rnd.choice([1, 5, 10, 20]))]
        if rnd.random() < 0.5:
            args += ['-endextend', str(rnd.choice([0, 0.5, 1, 2]))]
    if rnd.random() < 0.35:
        args.append('-nobrief')


def pair_files(rnd, kind, n_b=1, n_a=1):
    a, bs = related(rnd, kind, n_b)
    fa = fasta('qa', a, 'first sequence')
    for i in range(1, n_a):
        fa += fasta('qa%d' % i, mutate(rnd, a, 'ACGT' if kind == 'n' else 'ACDEFGHIKLMNPQRSTVWY', 0.1))
    return fa, ''.join(fasta('tb%d' % i, b) for i, b in enumerate(bs))


def gen_needle(rnd, i, d):
    kind = rnd.choice('nnpp')
    fa, fb = pair_files(rnd, kind, rnd.choice([1, 1, 1, 2, 3]))
    args = ['-asequence', 'a.fa', '-bsequence', 'b.fa'] + seq_quals(rnd, '1') + seq_quals(rnd, '2')
    matrix_opt(rnd, kind, args)
    gap_opts(rnd, args)
    endgap_opts(rnd, args)
    aln_out(rnd, args)
    return args, {'a.fa': fa, 'b.fa': fb}


def gen_water(rnd, i, d):
    kind = rnd.choice('nnpp')
    fa, fb = pair_files(rnd, kind, rnd.choice([1, 1, 1, 2, 3]))
    args = ['-asequence', 'a.fa', '-bsequence', 'b.fa'] + seq_quals(rnd, '1') + seq_quals(rnd, '2')
    matrix_opt(rnd, kind, args)
    gap_opts(rnd, args)
    if rnd.random() < 0.35:
        args.append('-nobrief')
    aln_out(rnd, args)
    return args, {'a.fa': fa, 'b.fa': fb}


def gen_stretcher(rnd, i, d):
    kind = rnd.choice('nnpp')
    fa, fb = pair_files(rnd, kind)
    args = ['-asequence', 'a.fa', '-bsequence', 'b.fa'] + seq_quals(rnd, '1') + seq_quals(rnd, '2')
    matrix_opt(rnd, kind, args)
    gap_opts(rnd, args, integer=True)
    aln_out(rnd, args)
    return args, {'a.fa': fa, 'b.fa': fb}


def gen_matcher(rnd, i, d):
    kind = rnd.choice('nnpp')
    fa, fb = pair_files(rnd, kind)
    args = ['-asequence', 'a.fa', '-bsequence', 'b.fa'] + seq_quals(rnd, '1') + seq_quals(rnd, '2')
    matrix_opt(rnd, kind, args)
    gap_opts(rnd, args, integer=True)
    if rnd.random() < 0.5:
        args += ['-alternatives', str(rnd.choice([1, 2, 3, 5]))]
    aln_out(rnd, args)
    return args, {'a.fa': fa, 'b.fa': fb}


def gen_supermatcher(rnd, i, d):
    kind = rnd.choice('nnpp')
    fa, fb = pair_files(rnd, kind, rnd.choice([1, 1, 2, 3]), rnd.choice([1, 1, 2, 3]))
    args = ['-asequence', 'a.fa', '-bsequence', 'b.fa'] + seq_quals(rnd, '1', 0.06) + seq_quals(rnd, '2', 0.06)
    matrix_opt(rnd, kind, args)
    gap_opts(rnd, args)
    if rnd.random() < 0.5:
        args += ['-wordlen', str(rnd.choice([3, 4, 5, 6, 8]))]
    if rnd.random() < 0.4:
        args += ['-width', str(rnd.choice([1, 8, 16, 32, 60]))]
    if rnd.random() < 0.3:
        args += ['-minscore', str(rnd.choice([0, 5, 20, 60, 120]))]
    aln_out(rnd, args)
    return args, {'a.fa': fa, 'b.fa': fb}


def gen_needleall(rnd, i, d):
    kind = rnd.choice('nnpp')
    fa, fb = pair_files(rnd, kind, rnd.choice([1, 2, 3]), rnd.choice([1, 2, 3]))
    args = ['-asequence', 'a.fa', '-bsequence', 'b.fa'] + seq_quals(rnd, '1', 0.06) + seq_quals(rnd, '2', 0.06)
    matrix_opt(rnd, kind, args)
    gap_opts(rnd, args)
    endgap_opts(rnd, args)
    if rnd.random() < 0.25:
        args += ['-minscore', str(rnd.choice([0, 10, 40, 100]))]
    aln_out(rnd, args)
    return args, {'a.fa': fa, 'b.fa': fb}


def gen_wordfinder(rnd, i, d):
    kind = rnd.choice('nnpp')
    fa, fb = pair_files(rnd, kind, rnd.choice([1, 1, 2, 3]), rnd.choice([1, 1, 2]))
    args = ['-asequence', 'a.fa', '-bsequence', 'b.fa'] + seq_quals(rnd, '1', 0.06) + seq_quals(rnd, '2', 0.06)
    matrix_opt(rnd, kind, args)
    gap_opts(rnd, args)
    if rnd.random() < 0.5:
        args += ['-wordlen', str(rnd.choice([3, 4, 5, 6, 8]))]
    if rnd.random() < 0.3:
        args += ['-width', str(rnd.choice([8, 16, 32, 60]))]
    if rnd.random() < 0.3:
        args += [rnd.choice(['-limitmatch', '-limitalign', '-lowmatch', '-lowalign']), str(rnd.choice([1, 2, 5, 20, 100]))]
    args += ['-errfile', rnd.choice(['stdout', 'err.txt'])] if rnd.random() < 0.3 else []
    aln_out(rnd, args)
    return args, {'a.fa': fa, 'b.fa': fb}


OTHER_FORMATS = ['pair', 'simple', 'fasta', 'srspair', 'markx0', 'markx1', 'markx2', 'markx3', 'markx10', 'score', 'srs', 'match', 'sam', 'tcoffee', 'clustal', 'msf', 'a2m', 'phylip', 'mega', 'nexus', 'selex', 'treecon', 'multiple', 'unknown']


def aln_out3(rnd, args, outname, debug_p=None, extra_p=1.0):
    """the alignment qualifiers of wordmatch / seqmatchall / merger: -aformat debug in debug_p of the rows (default 0.85, the environment variable EMBOSS_ALIGN_DEBUG_P changes it), another format (or none) otherwise"""
    if debug_p is None:
        debug_p = float(os.environ.get('EMBOSS_ALIGN_DEBUG_P', '0.85'))
    usa_forced = False
    if rnd.random() < debug_p:
        args += ['-aformat', 'debug']
    elif rnd.random() < 0.85:
        fmt = rnd.choice(OTHER_FORMATS)
        args += ['-aformat', fmt]
        # the formats that print the USA / the names of both sequences of the pair in one statement (sam, tcoffee, pair, markx*): -ausashow shows what each program holds as the USA of its sequences
        usa_forced = fmt in ('sam', 'tcoffee', 'pair', 'srspair', 'markx0', 'markx2', 'markx10', 'simple', 'fasta') and rnd.random() < 0.5
        if usa_forced:
            args.append('-ausashow')
    if rnd.random() < 0.2 * extra_p:
        args += ['-awidth', str(rnd.choice([3, 9, 10, 20, 30, 40, 60, 100]))]
    for o in ['-aaccshow', '-adesshow', '-ausashow']:
        if o == '-ausashow' and usa_forced:
            continue
        if rnd.random() < 0.12 * extra_p:
            args.append(o)
    if rnd.random() < 0.2 * extra_p:
        args.append(rnd.choice(['-aglobal', '-noaglobal']))
    if rnd.random() < 0.04:
        args += ['-aname', 'nm']
    if rnd.random() < 0.04:
        args += ['-aextension', 'xt']
    r = rnd.random()
    args += [outname, 'stdout'] if r < 0.55 else ([outname, 'out.aln'] if r < 0.85 else ([outname, 'sub/out.aln'] if r < 0.87 else []))


def feat_opts(rnd, args):
    if rnd.random() < 0.1:
        args += ['-aoutfeat', rnd.choice(['fa.gff', 'embl::fa.embl', 'genbank::fa.gb', 'fa.x'])]
    if rnd.random() < 0.1:
        args += ['-boutfeat', rnd.choice(['fb.gff', 'gff3::fb.gff3', 'swiss::fb.sw', 'fb.x'])]
    if rnd.random() < 0.08:
        args += [rnd.choice(['-offormat4', '-offormat5']), rnd.choice(['gff', 'embl', 'genbank', 'pir', 'swiss', 'bogus', 'bed', 'refseq', 'dasgff', 'debug'])]


def wordmatch_options(rnd, args):
    """the options after the sequences of wordmatch (-sbegin1 ..., -logfile, -nodumpalign, -nodumpfeat, the feature outputs, the alignment qualifiers)"""
    args += seq_quals(rnd, '1', 0.1)
    if rnd.random() < 0.08:
        args += ['-sbegin2', str(rnd.randint(-5, 10))]
    args += ['-logfile', rnd.choice(['stdout', 'log.txt'])] if rnd.random() < 0.3 else []
    if rnd.random() < 0.06:
        args.append('-nodumpalign')
    if rnd.random() < 0.08:
        args.append('-nodumpfeat')
    feat_opts(rnd, args)
    aln_out3(rnd, args, '-outfile')


def gen_wordmatch(rnd, i, d):
    kind = rnd.choice('nnpp')
    fa, fb = pair_files(rnd, kind, rnd.choice([1, 1, 2, 3]), rnd.choice([1, 1, 2]))
    args = ['-asequence', 'a.fa', '-bsequence', 'b.fa', '-wordsize', str(rnd.choice([1, 2, 2, 3, 3, 4, 5, 6, 8] if rnd.random() < 0.97 else [0, 1]))]
    wordmatch_options(rnd, args)
    return args, {'a.fa': fa, 'b.fa': fb}, {'vg': True}


# B09 WP110e (R15-9e, F435): the input formats of `wordmatch` (the pattern set -asequence and the scanned sequences -bsequence are read by the multi-format reader: every format of seqret's reader,
# written by the installed seqret from the FASTA records of `related`, or hand-made: stockholm, pdb, ace, experiment ...), named by `-sformat1 / -sformat2`, by the `format::file` form of the USA or not at all (the program detects it);
# a part of the inputs is damaged (a line deleted / duplicated / cut ...) so that the recovery paths of the readers are compared too.
import generate_seqret_oracle as S  # noqa: E402
import subprocess, tempfile  # noqa: E402,F401


def write_format(rnd, fasta_text, fmt, d):
    """the FASTA text in the format `fmt` by the installed seqret (None when seqret cannot write it) or a hand-made text of a format seqret cannot write"""
    writer = S.WRITER.get(fmt)
    if writer is None:
        return S.hand_made(rnd, fmt)
    if writer == 'fasta' and fmt in ('fasta', 'pearson', 'gifasta', 'dbid'):
        return fasta_text
    p = os.path.join(d, 'conv.fa')
    open(p, 'w', newline='\n', encoding='latin-1').write(fasta_text)
    r = subprocess.run(['seqret', '-auto', '-sequence', 'conv.fa', '-osformat', writer, '-outseq', 'stdout'], cwd=d, capture_output=True, timeout=10)
    return r.stdout.decode('latin-1') if r.returncode == 0 and r.stdout else None


def formatted_input(rnd, kind, fasta_text, d):
    """(text, format name given to the program or '', how it is named): the usable formats of the kind, the format of the text chosen at random"""
    for _ in range(12):
        fmt = rnd.choice([f for f, k in S.FORMATS.items() if k in ('b', kind) and f != 'unknown'] + ['fasta'] * 10)
        text = write_format(rnd, fasta_text, fmt, d)
        if text:
            break
    else:
        fmt, text = 'fasta', fasta_text
    if rnd.random() < 0.06:
        text = S.damaged(rnd, text)
    how = rnd.choice(['sformat', 'sformat', 'usa', 'none', 'none'])
    return text, fmt, how


def gen_wordmatch_formats(rnd, i, d):
    kind = rnd.choice('nnpp')
    fa, fb = pair_files(rnd, kind, rnd.choice([1, 1, 2, 3]), rnd.choice([1, 1, 2]))
    ta, fmt_a, how_a = formatted_input(rnd, kind, fa, d)
    tb, fmt_b, how_b = formatted_input(rnd, kind, fb, d)
    args, files = [], {'a.dat': ta, 'b.dat': tb}
    args += ['-asequence', ('%s::a.dat' % fmt_a) if how_a == 'usa' else 'a.dat', '-bsequence', ('%s::b.dat' % fmt_b) if how_b == 'usa' else 'b.dat']
    args += ['-wordsize', str(rnd.choice([1, 2, 2, 3, 3, 4, 5, 6, 8] if rnd.random() < 0.97 else [0, 1]))]
    if how_a == 'sformat':
        args += ['-sformat1', fmt_a]
    if how_b == 'sformat':
        args += ['-sformat2', fmt_b]
    wordmatch_options(rnd, args)
    return args, files, {'vg': True}


def gen_seqmatchall(rnd, i, d):
    kind = rnd.choice('nnpp')
    a, bs = related(rnd, kind, rnd.choice([1, 2, 3]))
    fa = fasta('s0', a) + ''.join(fasta('s%d' % (k + 1), b) for k, b in enumerate(bs))
    args = ['-sequence', 'a.fa', '-wordsize', str(rnd.choice([1, 2, 2, 3, 3, 4, 5, 6, 8] if rnd.random() < 0.97 else [0, 1]))] + seq_quals(rnd, '', 0.1)
    aln_out3(rnd, args, '-outfile')
    return args, {'a.fa': fa}, {'vg': True}


def overlap_files(rnd, kind):
    """two reads of one sequence that overlap (merger): unaligned heads and tails on either side, sometimes equal, sometimes none"""
    alpha = 'ACGT' if kind == 'n' else 'ACDEFGHIKLMNPQRSTVWY'
    ext = alpha + ('RYSWKMBDHVN' if kind == 'n' and rnd.random() < 0.3 else ('BZX' if kind == 'p' and rnd.random() < 0.3 else ''))
    n = rnd.randint(14, 60)
    base = ''.join(rnd.choice(ext) for _ in range(n))
    h1, h2 = rnd.choice([0, 0, rnd.randint(0, 8), rnd.randint(0, 8)]), rnd.choice([0, rnd.randint(0, 8), rnd.randint(0, 8)])
    t1, t2 = rnd.choice([0, rnd.randint(0, 8), rnd.randint(0, 8)]), rnd.choice([0, rnd.randint(0, 8)])
    if rnd.random() < 0.15:
        h2 = h1 + 0
        t2 = t1 + 0
    a = base[h1:n - t1] or base[:3]
    b = mutate(rnd, base[h2:n - t2] or base[:3], alpha, rnd.choice([0.0, 0.03, 0.1]))
    if rnd.random() < 0.15:
        a, b = b, a
    if rnd.random() < 0.1:
        a = a.lower()
    return fasta('qa', a, 'first sequence'), fasta('tb0', b)


def gen_merger(rnd, i, d):
    kind = rnd.choice('nnnp')
    fa, fb = overlap_files(rnd, kind) if rnd.random() < 0.7 else pair_files(rnd, kind)
    args = ['-asequence', 'a.fa', '-bsequence', 'b.fa'] + seq_quals(rnd, '1') + seq_quals(rnd, '2')
    matrix_opt(rnd, kind, args)
    if rnd.random() < 0.35:
        args += ['-gapopen', str(rnd.choice([10, 25, 50, 60, 0, 100]))]
    if rnd.random() < 0.35:
        args += ['-gapextend', str(rnd.choice([1, 2.5, 5, 7, 0, 10]))]
    args += ['-outseq', rnd.choice(['m.fa', 'stdout', '/dev/null', 'm.fa'])]
    if rnd.random() < 0.1:
        args += ['-osformat', rnd.choice(['genbank', 'embl', 'fastq', 'pir', 'swiss', 'gff'])]
    aln_out3(rnd, args, '-outfile')
    return args, {'a.fa': fa, 'b.fa': fb}, {'vg': True}


# B09 WP111 (R15-9f, F438): the nameless inputs. The rows of the ordinary generator of the program, with the header lines of the FASTA inputs cut to `>` (the reader gives the sequence the next EMBOSS_00N), a part of the one-sequence
# inputs turned into raw files (`raw::a.fa`), and -aformat one of the formats that write the names of the rows (fasta, msf, clustal, ... and debug).
SEQ_STYLE_FORMATS = ['fasta', 'msf', 'clustal', 'a2m', 'phylip', 'mega', 'nexus', 'selex', 'treecon', 'multiple', 'tcoffee', 'srs', 'simple', 'pair', 'srspair', 'markx0', 'markx3', 'markx10', 'score', 'match', 'sam', 'debug', 'unknown']


def nameless_variant(gen):
    def g(rnd, i, d):
        got = gen(rnd, i, d)
        args, files, extra = list(got[0]), dict(got[1]), (got[2] if len(got) > 2 else {})
        p_none = rnd.choice([0.3, 0.6, 0.9, 1.0])
        for k in list(files):
            text = files[k]
            heads = [ln for ln in text.split('\n') if ln.startswith('>')]
            if len(heads) == 1 and rnd.random() < 0.15:
                body = ''.join(ln for ln in text.split('\n') if not ln.startswith('>'))
                files[k] = body + '\n'
                args = [('raw::' + a if a == k else a) for a in args]
                continue
            files[k] = '\n'.join(('>' if ln.startswith('>') and rnd.random() < p_none else ln) for ln in text.split('\n'))
        fmt = rnd.choice(SEQ_STYLE_FORMATS)
        if '-aformat' in args:
            args[args.index('-aformat') + 1] = fmt
        else:
            args += ['-aformat', fmt]
        extra = dict(extra, vg=True)
        return args, files, extra
    return g


GENS = {p: globals()['gen_' + p] for p in ['needle', 'water', 'stretcher', 'matcher', 'supermatcher', 'needleall', 'wordfinder', 'wordmatch', 'wordmatch_formats', 'seqmatchall', 'merger']}

for _p in ['needle', 'water', 'stretcher', 'matcher', 'supermatcher', 'needleall', 'wordfinder', 'wordmatch', 'seqmatchall', 'merger']:
    GENS[_p + '_names'] = nameless_variant(GENS[_p])

if __name__ == '__main__':
    prog = sys.argv.pop(1)
    L.main(prog.split('_')[0], GENS[prog], 400 if prog == 'wordmatch_formats' else (300 if prog.endswith('_names') else 240))
