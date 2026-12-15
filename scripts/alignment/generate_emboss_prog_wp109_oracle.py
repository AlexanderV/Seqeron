#!/usr/bin/env python3
"""B09 WP109 (F409) oracle of the EMBOSS 6.6.0 alignment input / output programs:
    aligncopy aligncopypair extractalign infoalign cons consambig tranalign emma
    <program> -auto ARGS ...      every row: arguments, input files, standard output, error stream, exit status, written files (see emboss_prog_oracle_lib.py)
The clock of the run is fixed (time() = the epoch of the row) and so is the process id (emma names its temporary files by it: FAKE_PID, scripts/alignment/faketime.c), every row is run twice and
a row whose two runs differ is dropped.
Usage: python3 scripts/alignment/generate_emboss_prog_wp109_oracle.py PROGRAM OUT.jsonl.gz [n=300] [seed]      (needs EMBOSS 6.6.0 and clustalw 2.1)"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_seqret_oracle as S  # noqa: E402
import generate_emboss_prog_seq_oracle as G  # noqa: E402

IN_FORMATS = ['fasta'] * 6 + ['clustal', 'msf', 'phylip', 'phylipnon', 'selex', 'nexus', 'nexusnon', 'mega', 'meganon', 'treecon', 'embl', 'genbank', 'gcg', 'nbrf', 'swiss', 'a2m']
AFORMATS = ['simple'] * 3 + ['pair', 'fasta', 'a2m', 'msf', 'clustal', 'mega', 'meganon', 'nexus', 'nexusnon', 'paup', 'phylip', 'phylipnon', 'selex', 'treecon', 'markx0', 'markx1', 'markx2', 'markx3', 'markx10', 'match', 'multiple',
            'score', 'srs', 'srspair', 'tcoffee', 'unknown', 'sam', 'foo', 'SIMPLE', 'Clustal', 'mar', 'sim', 'bam', '']
MATRICES_P = ['EBLOSUM62', 'EBLOSUM30', 'EBLOSUM90', 'EPAM250', 'EPAM10', 'EBLOSUM62-12', 'EBLOSUMN']
MATRICES_N = ['EDNAFULL', 'EDNAMAT', 'EDNASIMPLE', 'ENUC.4.4']
OUT_FORMATS = ['fasta'] * 6 + ['embl', 'genbank', 'gcg', 'nbrf', 'raw', 'msf', 'clustal', 'phylip', 'phylipnon', 'ig', 'swiss', 'fastq', 'ncbi', 'text', 'staden', 'pir', 'codata', 'strider', 'mega', 'meganon', 'nexus', 'nexusnon', 'gff3', 'sam',
               'fitch', 'selex', 'hennig86', 'treecon', 'a2m', 'mase', 'jackknifer', 'debug', 'listfile', 'foo', 'acedb', 'das', 'asn1']


def alignment(rnd, d, kind=None, nseq=None, lens=None, ragged=0.12, fmt=None, endpad=None, accs=False):
    """an alignment as a file text and its format: gaps inside, leading / trailing gap runs, equal length (mostly: the others are padded by the reader)"""
    kind = kind or rnd.choice(['n', 'n', 'p', 'p', 'p'])
    nseq = nseq or rnd.choice([2, 2, 3, 3, 4, 5, 6, 8])
    lens = lens or rnd.choice([(1, 12), (6, 40), (20, 90), (40, 200)])
    items = G.seqs_for(rnd, 'x', kind, nseq, lens, gaps=True, endpad=rnd.random() < 0.15 if endpad is None else endpad)
    if rnd.random() > ragged:
        width = max(len(s) for _, _, s in items)
        items = [(n, de, s + '-' * (width - len(s))) for n, de, s in items]
    if accs:
        items = [(n, (rnd.choice(['', 'AB123456 ', 'P12345 ', 'U12345.2 ']) + de).strip(), s) for n, de, s in items]
    fmt = fmt or rnd.choice(IN_FORMATS)
    fa = L.fasta(rnd, items, width=rnd.choice([60, 60, 80, 1000, 10]))
    text = L.convert(fa, fmt, d)
    if fmt.startswith('nexus'):
        m = re.search(r'ntax=(\d+)', text)
        block = re.search(r'\bmatrix\s*\n(.*?);', text, re.S | re.I)
        rows_in_block = {ln.split()[0] for ln in block.group(1).split('\n') if ln.strip() and not ln.lstrip().startswith('[')} if block else set()
        if m is None or int(m.group(1)) != len(items) or len(rows_in_block) != len(items):
            # seqret leaves a taxon out of the matrix but counts it: the reference then reads taxa labels it does not have (heap garbage), which has no defined value
            fmt, text = 'fasta', fa
    if rnd.random() < 0.04:
        text = S.damaged(rnd, text)
    return text, fmt, kind


def align_out(rnd, p=0.5, formats=None, width_p=0.12):
    """-aformat -awidth -aaccshow -adesshow -ausashow -aglobal"""
    a = []
    if rnd.random() < p:
        a += ['-aformat', rnd.choice(formats or AFORMATS)]
    if rnd.random() < width_p:
        a += ['-awidth', str(rnd.choice([10, 20, 30, 50, 60, 5, 1, 0, -3, 100, 'x']))]
    for o in ['-aaccshow', '-adesshow', '-ausashow', '-aglobal']:
        if rnd.random() < 0.12:
            a.append(o)
    if rnd.random() < 0.03:
        a += [rnd.choice(['-aaccshow', '-adesshow', '-ausashow', '-aglobal', '-awidth', '-aformat']).replace('-a', '-noa') if False else rnd.choice(['-noaaccshow', '-noadesshow', '-noausashow', '-noaglobal'])]
    return a


def out_file(rnd, ext, default_p=0.12):
    """-outfile and the name qualifiers of an alignment / report output"""
    r = rnd.random()
    if r < 0.55:
        return ['-outfile', 'stdout']
    if r < 0.8:
        return ['-outfile', 'out.txt']
    if r < 0.8 + default_p:
        return []
    a = []
    if rnd.random() < 0.5:
        a += ['-aname', rnd.choice(['aln', 'my name', 'a:b', 'x.y', ''])]
    if rnd.random() < 0.5:
        a += ['-aextension', rnd.choice(['txt', 'aln', '', '.x'])]
    if rnd.random() < 0.3:
        a += ['-adirectory', rnd.choice(['nodir', 'sub', '', 'sub/'])]
    if rnd.random() < 0.3:
        a += ['-outfile', rnd.choice(['sub/o.aln', 'nodir/o.aln', 'o.aln', ''])]
    return a


def header_opts(rnd):
    a = []
    if rnd.random() < 0.4:
        a += ['-name', rnd.choice(['myalign', 'a b', 'x', 'name with spaces', 'x\ny', '', 'A very long name that goes on and on and on'])]
    if rnd.random() < 0.4:
        a += ['-comment', rnd.choice(['a comment', 'two\nlines', 'x', 'long comment ' * 5, '', 'line\n', '\nlead'])]
    if rnd.random() < 0.3:
        a.append('-append')
    return a


def finish(args, files):
    if 'sub' in ' '.join(args):
        files['sub/keep'] = 'x'
    return args, files, {'vg': True}                                      # an invalid memory access of the reference (valgrind) makes the row a refusal


def gen_aligncopy(rnd, i, d):
    text, fmt, kind = alignment(rnd, d, nseq=rnd.choice([1, 2, 2, 2, 3, 3, 4, 5, 7]), accs=rnd.random() < 0.3)
    files = {'in.dat': text}
    args = ['-sequences', 'in.dat'] + G.seq_quals(rnd, fmt, '', 0.1)
    args += align_out(rnd) + header_opts(rnd) + out_file(rnd, 'aligncopy')
    return finish(args, files)


def gen_aligncopypair(rnd, i, d):
    text, fmt, kind = alignment(rnd, d, nseq=rnd.choice([1, 2, 2, 3, 3, 4, 5]), accs=rnd.random() < 0.3)
    files = {'in.dat': text}
    args = ['-sequences', 'in.dat'] + G.seq_quals(rnd, fmt, '', 0.1)
    args += align_out(rnd) + header_opts(rnd) + out_file(rnd, 'aligncopypair')
    return finish(args, files)


def region_spec(rnd, n):
    parts = []
    for _ in range(rnd.choice([1, 1, 2, 3, 4])):
        a = rnd.randint(-2, n + 3)
        b = rnd.randint(a, n + 6) if rnd.random() < 0.8 else rnd.randint(-2, n + 3)
        sep = rnd.choice(['-', '-', ':', '..', '=', ';', '..'])
        parts.append('%d%s%d' % (a, sep, b))
    spec = rnd.choice([',', ',', ' , ', ';', ', ']).join(parts)
    r = rnd.random()
    if r < 0.05:
        spec = rnd.choice(['', 'x', '1', '3-', '-5', '1,5,8,10', '5-2', '0-0', '2-3-4', 'a-b', '1-5,x'])
    return spec


def seqout_opts(rnd, p_format=0.3):
    a = []
    r = rnd.random()
    if r < 0.7:
        a += ['-outseq', rnd.choice(['stdout', 'stdout', 'stdout', 's.out', 'embl::s.out', 'fasta::stdout', 'msf::stdout', 'raw::q.seq', 'clustal::stdout', 'genbank::stdout'])]
    elif r < 0.9:
        pass
    else:
        a += ['-outseq', rnd.choice(['sub/s.out', 'foo::s.out', 'nodir/x.out'])]
    if rnd.random() < p_format:
        a += ['-osformat', rnd.choice(OUT_FORMATS)]
    if rnd.random() < 0.05:
        a += ['-ossingle']
    if rnd.random() < 0.03:
        a += [rnd.choice(['-osname', '-osextension']), rnd.choice(['xx', 'y'])]
    if rnd.random() < 0.04:
        a += ['-osdirectory', rnd.choice(['sub', 'nodir'])]
    return a


def gen_extractalign(rnd, i, d):
    text, fmt, kind = alignment(rnd, d, nseq=rnd.choice([1, 2, 3, 3, 4, 5, 8]), accs=rnd.random() < 0.2)
    files = {'in.dat': text}
    n = rnd.choice([5, 10, 30, 80])
    args = ['-sequence', 'in.dat'] + G.seq_quals(rnd, fmt, '', 0.1)
    if rnd.random() < 0.85:
        args += ['-regions', region_spec(rnd, n)]
    args += seqout_opts(rnd)
    return finish(args, files)


def gen_infoalign(rnd, i, d):
    text, fmt, kind = alignment(rnd, d, nseq=rnd.choice([1, 2, 3, 3, 4, 5, 8]), accs=rnd.random() < 0.3)
    files = {'in.dat': text}
    args = ['-sequence', 'in.dat'] + G.seq_quals(rnd, fmt, '', 0.1)
    if rnd.random() < 0.2:
        args += ['-matrix', rnd.choice(MATRICES_P if kind == 'p' else MATRICES_N + ['EBLOSUM62', 'nonexist', ''])]
    r = rnd.random()
    if r < 0.5:
        args += ['-refseq', rnd.choice(['0', '1', '2', '3', 'a', 'seq', '-1', '9', 'x', '', '2.5', '0x1', ' 1'])]
    elif r < 0.62:
        names = [ln[1:].split()[0] for ln in text.split('\n') if ln.startswith('>')]
        args += ['-refseq', rnd.choice(names) if names else '1']
    if rnd.random() < 0.3:
        args += ['-plurality', rnd.choice(['0', '25', '50', '75', '100', '100.0', '49.5', '-1', '101', 'x'])]
    if rnd.random() < 0.3:
        args += ['-identity', rnd.choice(['0', '25', '50', '75', '100', '33.3', '-1', '101', 'x'])]
    if rnd.random() < 0.3:
        args.append('-html')
    cols = ['-heading', '-usa', '-name', '-seqlength', '-alignlength', '-gaps', '-gapcount', '-idcount', '-simcount', '-diffcount', '-change', '-weight', '-description']
    if rnd.random() < 0.35:
        args.append('-only')
        for c in cols:
            if rnd.random() < 0.3:
                args.append(c)
    else:
        for c in cols:
            if rnd.random() < 0.12:
                args.append('-no' + c[1:])
    args += rnd.choice([['-outfile', 'stdout']] * 5 + [['-outfile', 'out.txt'], [], ['-outfile', 'sub/o.txt']])
    return finish(args, files)


def gen_cons(rnd, i, d):
    text, fmt, kind = alignment(rnd, d, nseq=rnd.choice([1, 2, 3, 3, 4, 5, 8, 12]), accs=rnd.random() < 0.2)
    files = {'in.dat': text}
    args = ['-sequence', 'in.dat'] + G.seq_quals(rnd, fmt, '', 0.1)
    if rnd.random() < 0.2:
        args += ['-datafile', rnd.choice(MATRICES_P if kind == 'p' else MATRICES_N + ['EBLOSUM62', 'nonexist'])]
    if rnd.random() < 0.4:
        args += ['-plurality', rnd.choice(['0', '1', '1.5', '2', '3', '0.5', '10', '-1', '2.5', 'x'])]
    if rnd.random() < 0.4:
        args += ['-setcase', rnd.choice(['0', '1', '2', '3', '1.5', '10', '-1', 'x'])]
    if rnd.random() < 0.4:
        args += ['-identity', rnd.choice(['0', '1', '2', '3', '4', '10', '-1', 'x'])]
    if rnd.random() < 0.3:
        args += ['-name', rnd.choice(['consensus', 'a b', 'x', '', 'a very long consensus name 1234567890'])]
    args += seqout_opts(rnd, 0.25)
    return finish(args, files)


def gen_consambig(rnd, i, d):
    text, fmt, kind = alignment(rnd, d, nseq=rnd.choice([1, 2, 3, 3, 4, 5, 8, 12]), accs=rnd.random() < 0.2)
    files = {'in.dat': text}
    args = ['-sequence', 'in.dat'] + G.seq_quals(rnd, fmt, '', 0.1)
    if rnd.random() < 0.3:
        args += ['-name', rnd.choice(['consensus', 'a b', 'x', '', 'a very long consensus name 1234567890'])]
    args += seqout_opts(rnd, 0.25)
    return finish(args, files)


CODONS = {'A': ['GCT', 'GCC', 'GCA', 'GCG'], 'C': ['TGT', 'TGC'], 'D': ['GAT', 'GAC'], 'E': ['GAA', 'GAG'], 'F': ['TTT', 'TTC'], 'G': ['GGT', 'GGC', 'GGA', 'GGG'], 'H': ['CAT', 'CAC'], 'I': ['ATT', 'ATC', 'ATA'],
          'K': ['AAA', 'AAG'], 'L': ['TTA', 'TTG', 'CTT', 'CTC', 'CTA', 'CTG'], 'M': ['ATG'], 'N': ['AAT', 'AAC'], 'P': ['CCT', 'CCC', 'CCA', 'CCG'], 'Q': ['CAA', 'CAG'], 'R': ['CGT', 'CGC', 'CGA', 'CGG', 'AGA', 'AGG'],
          'S': ['TCT', 'TCC', 'TCA', 'TCG', 'AGT', 'AGC'], 'T': ['ACT', 'ACC', 'ACA', 'ACG'], 'V': ['GTT', 'GTC', 'GTA', 'GTG'], 'W': ['TGG'], 'Y': ['TAT', 'TAC'], '*': ['TAA', 'TAG', 'TGA']}


def gen_tranalign(rnd, i, d):
    nseq = rnd.choice([1, 2, 2, 3, 3, 4, 5])
    plen = rnd.choice([(3, 12), (8, 40), (20, 90)])
    prots = []
    base = G.seqs_for(rnd, 'x', 'p', 1, plen)[0][2].replace('*', 'A').replace('B', 'D').replace('Z', 'E').replace('X', 'G')
    nuc, prot_rows = [], []
    for k in range(nseq):
        p = ''.join(c if rnd.random() > 0.15 else rnd.choice('ACDEFGHIKLMNPQRSTVWY') for c in base) if rnd.random() < 0.8 else G.seqs_for(rnd, 'x', 'p', 1, plen)[0][2].replace('*', 'A').replace('B', 'D').replace('Z', 'E').replace('X', 'G')
        if rnd.random() < 0.3 and len(p) > 2:
            p = p[:rnd.randint(1, len(p) - 1)] if rnd.random() < 0.5 else p[rnd.randint(1, len(p) - 1):]
        if rnd.random() < 0.25:
            p = 'M' + p
        cod = ''.join(rnd.choice(CODONS[c]) for c in p)
        pre = ''.join(rnd.choice('ACGT') for _ in range(rnd.choice([0, 0, 1, 2, 3, 5, 10])))
        post = ''.join(rnd.choice('ACGT') for _ in range(rnd.choice([0, 0, 1, 2, 4, 9])))
        if rnd.random() < 0.15 and cod:
            cod = cod[:rnd.randrange(len(cod))] + rnd.choice('ACGT') + cod[rnd.randrange(len(cod)):]       # a frame shift or a substitution
        if rnd.random() < 0.15 and p.startswith('M'):
            cod = rnd.choice(['CTG', 'TTG', 'GTG', 'ATT', 'ATA']) + cod[3:]
        nuc.append((G.S.rand_name(rnd) + ('' if k == 0 else str(k)), G.S.rand_desc(rnd), pre + cod + post))
        # the guide protein: the protein with gaps inserted; sometimes lower case, sometimes a prefix removed or a mutated residue
        row = list(p)
        for _ in range(rnd.choice([0, 0, 1, 3])):
            row.insert(rnd.randrange(len(row) + 1), '-')
        prot_rows.append(''.join(row))
    if rnd.random() < 0.15:
        prot_rows = prot_rows[:max(1, len(prot_rows) - 1)]                    # fewer guide proteins than nucleic sequences
    width = max(len(r) for r in prot_rows)
    if rnd.random() < 0.85:
        prot_rows = [r + '-' * (width - len(r)) for r in prot_rows]
    if rnd.random() < 0.1:
        prot_rows = [r.lower() for r in prot_rows]
    pitems = [(G.S.rand_name(rnd) + str(k), G.S.rand_desc(rnd), r) for k, r in enumerate(prot_rows)]
    ptext = L.convert(L.fasta(rnd, pitems, width=rnd.choice([60, 1000])), rnd.choice(['fasta'] * 5 + ['clustal', 'msf', 'phylip', 'selex', 'nexus', 'mega']), d)
    ntext = L.convert(L.fasta(rnd, nuc), rnd.choice(['fasta'] * 6 + ['embl', 'genbank', 'gcg']), d)
    if rnd.random() < 0.03:
        ntext = S.damaged(rnd, ntext)
    files = {'a.dat': ntext, 'b.dat': ptext}
    args = ['-asequence', 'a.dat', '-bsequence', 'b.dat']
    if rnd.random() < 0.35:
        args += ['-table', rnd.choice(['0', '1', '2', '3', '4', '5', '6', '9', '10', '11', '12', '13', '14', '15', '16', '21', '22', '23', '7', '8', 'x', '', '24'])]
    if rnd.random() < 0.1:
        args += ['-sbegin1', str(rnd.randint(-5, 10))]
    if rnd.random() < 0.08:
        args += ['-send1', str(rnd.randint(-5, 40))]
    if rnd.random() < 0.05:
        args += ['-sreverse1']
    if rnd.random() < 0.05:
        args += ['-sbegin2', str(rnd.randint(1, 5))]
    args += seqout_opts(rnd, 0.5)
    return finish(args, files)


def tree_text(rnd, names):
    """a guide tree (a ClustalW .dnd file) over the names, some of them wrong"""
    names = list(names)
    rnd.shuffle(names)
    if rnd.random() < 0.15:
        names[rnd.randrange(len(names))] = 'zzz'
    def node(ns):
        if len(ns) == 1:
            return '%s:%.5f' % (ns[0], rnd.random() * 0.3)
        k = rnd.randint(1, len(ns) - 1)
        return '(%s,%s):%.5f' % (node(ns[:k]), node(ns[k:]), rnd.random() * 0.2)
    if len(names) == 1:
        return '(%s);\n' % node(names)
    inner = node(names)
    return inner[:inner.rfind(':')] + ';\n'


def gen_emma(rnd, i, d):
    kind = rnd.choice(['n', 'n', 'p', 'p', 'p'])
    nseq = rnd.choice([1, 2, 2, 3, 3, 4, 5, 6])
    lens = rnd.choice([(5, 30), (20, 80), (40, 150)])
    items = G.seqs_for(rnd, 'x', kind, nseq, lens)
    items = [(n, de, s.replace('*', 'A')) for n, de, s in items]
    if rnd.random() < 0.7:                                               # related sequences: mutations of the first
        base = items[0][2]
        alpha = 'ACGT' if kind == 'n' else 'ACDEFGHIKLMNPQRSTVWY'
        items = [items[0]] + [(n, de, ''.join(c if rnd.random() > 0.12 else rnd.choice(alpha) for c in base[:rnd.randint(max(1, len(base) - 6), len(base))])) for n, de, _ in items[1:]]
    if rnd.random() < 0.08:
        items = [(n, de, s.lower()) for n, de, s in items]
    names = [n for n, _, _ in items]
    text, fmt = G.seq_file(rnd, d, items, rnd.choice(['fasta'] * 6 + ['embl', 'genbank', 'gcg', 'nbrf', 'clustal']))
    files = {'in.dat': text}
    args = ['-sequence', 'in.dat'] + G.seq_quals(rnd, fmt, '', 0.06)
    only_dend = rnd.random() < 0.15
    reuse = (not only_dend) and rnd.random() < 0.15
    if only_dend:
        args += ['-onlydend']
    if reuse:
        args += ['-dendreuse']
        if rnd.random() < 0.85:
            files['tree.dnd'] = tree_text(rnd, names)
            args += ['-dendfile', rnd.choice(['tree.dnd', 'tree.dnd', 'nonexist.dnd'])]
    slow = rnd.random() < 0.55
    if not slow:
        args += ['-noslowalign'] if rnd.random() < 0.8 else ['-slowalign', 'N']
    if rnd.random() < 0.25:
        args += ['-pwmatrix', rnd.choice(['b', 'p', 'g', 'i', 'o', 'blosum', 'x'])]
    if rnd.random() < 0.2:
        args += ['-pwdnamatrix', rnd.choice(['i', 'c', 'o', 'iub', 'x'])]
    if rnd.random() < 0.12:
        files['pw.mat'] = open('/usr/share/EMBOSS/data/EBLOSUM62').read() if kind == 'p' else 'x'
        args += ['-pairwisedatafile', 'pw.mat']
    if rnd.random() < 0.3:
        args += ['-pwgapopen', rnd.choice(['10', '5', '12.5', '0', '20.25', '-1', 'x'])]
    if rnd.random() < 0.3:
        args += ['-pwgapextend', rnd.choice(['0.1', '0.5', '0', '1', '-1', 'x'])]
    if rnd.random() < 0.25:
        args += ['-matrix', rnd.choice(['b', 'p', 'g', 'i', 'o', 'x'])]
    if rnd.random() < 0.2:
        args += ['-dnamatrix', rnd.choice(['i', 'c', 'o', 'x'])]
    if rnd.random() < 0.08:
        files['ma.mat'] = open('/usr/share/EMBOSS/data/EBLOSUM62').read()
        args += ['-mamatrixfile', 'ma.mat']
    if rnd.random() < 0.3:
        args += ['-gapopen', rnd.choice(['10', '5', '15.5', '0', '25', '-2', 'x'])]
    if rnd.random() < 0.3:
        args += ['-gapextend', rnd.choice(['5', '1', '0.5', '0', '2.25', '-2', 'x'])]
    if rnd.random() < 0.15:
        args.append('-noendgaps')
    if rnd.random() < 0.15:
        args.append('-norgap')
    if rnd.random() < 0.15:
        args.append('-nohgap')
    if rnd.random() < 0.2:
        args += ['-gapdist', rnd.choice(['8', '4', '0', '16', '-1', 'x'])]
    if rnd.random() < 0.15:
        args += ['-hgapres', rnd.choice(['GPSNDQEKR', 'AC', '', 'X', 'gpsn'])]
    if rnd.random() < 0.2:
        args += ['-maxdiv', rnd.choice(['30', '0', '50', '100', '101', '-1', 'x'])]
    for o, vals in [('-ktup', ['1', '2', '3', '4', '5', '0', '-1', 'x']), ('-gapw', ['3', '5', '1', '10', '0', '-1', 'x']), ('-topdiags', ['5', '4', '1', '10', '0', '-3']), ('-window', ['5', '4', '2', '10', '0', '-3'])]:
        if rnd.random() < 0.15:
            args += [o, rnd.choice(vals)]
    if rnd.random() < 0.1:
        args.append('-nopercent')
    args += seqout_opts(rnd, 0.3)
    r = rnd.random()
    args += ['-dendoutfile', 'stdout'] if r < 0.5 else (['-dendoutfile', 'tree.out'] if r < 0.85 else ([] if r < 0.93 else ['-dendoutfile', 'sub/t.out']))
    extra = {'pid': rnd.randint(1, 99999999)}
    if rnd.random() < 0.08:
        extra['without'] = 'clustalw'                                      # clustalw is not in the PATH
    extra['vg'] = True
    return finish(args, files)[:2] + (extra,)


BINARIES = {'cons': 'em_cons'}                                            # Debian installs cons as em_cons (the name of a shell builtin elsewhere)
GENS = {'aligncopy': gen_aligncopy, 'aligncopypair': gen_aligncopypair, 'extractalign': gen_extractalign, 'infoalign': gen_infoalign, 'cons': gen_cons, 'consambig': gen_consambig, 'tranalign': gen_tranalign, 'emma': gen_emma}

if __name__ == '__main__':
    prog = sys.argv.pop(1)
    L.main(prog, GENS[prog], 300, binary=BINARIES.get(prog))
