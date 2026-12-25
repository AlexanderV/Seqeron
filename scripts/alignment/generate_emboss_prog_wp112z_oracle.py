#!/usr/bin/env python3
"""B09 WP112z (R15-12t3): the oracle rows of the group acdvalues_all.z - what a $(...) reference of an ACD file gives.

Every row holds a SYNTHETIC ACD file of its own (invented names and prose; nothing of the installed ACD files) for one of a few programs: items of many types (inputs, sequences on and off the command line, feature
tables, phylogeny data, simple values, lists, outputs, graphs) with variables, relations and sections between them, and a last prompted string whose prompt refers to the entries in front of it: $(item), $(item.attribute),
numbered and abbreviated names (also ambiguous ones), the associated and the general qualifiers, the variables, relations and the application, calculated attributes, $(item.default) and @(value:name). The program is run
without -auto; the standard input is empty at the last prompt, so the run prints the resolved prompt and dies there (rows that stop earlier are rows too).

    python3 -I generate_emboss_prog_wp112z_oracle.py <out.jsonl.gz> [rows] [seed]
    python3 -I generate_emboss_prog_wp112z_oracle.py <out.jsonl.gz> dir          (the rows of a directory as the value of a data input: WP112y2 L2)
    python3 -I generate_emboss_prog_wp112z_oracle.py <out.jsonl.gz> readback     (the group acdback_all.z: a program that reads back its own output, WP112y2 L1)

The readback rows name one file as the input of the sequences and as an alignment, report, text, feature, log or error output, with an input and an output longer than the buffer of a stream (4096 bytes): the reference
reads what it has written by then (and stops where nothing more is written). The entries that write much stand in front of, behind or between the entries that write little, so that the reader catches up with the
writer in some runs. The set also holds FASTA headers whose identifier starts with bars (the NCBI parser refuses them; a program that reads its own output meets them).
"""
import collections
import gzip
import json
import multiprocessing
import os
import random
import re
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import emboss_acd_synth as A  # noqa: E402
import generate_emboss_prog_wp112y2_oracle as Y  # noqa: E402

PROGRAMS = ['seqret', 'revseq', 'makenucseq', 'needle', 'fuzznuc', 'palindrome', 'dreg']

# B09 WP112z2 (R15-12t4): set by generate_emboss_prog_wp112z2_oracle.py (mode regexp): regexp items in the ACD files of every program, with values and files that the reader of the library refuses
EVERY_REGEXP = False

WORDS = ['aseq', 'asequence', 'bseq', 'bsequence', 'gap', 'gapopen', 'gapextend', 'count', 'counter', 'out', 'outer', 'min', 'minimum', 'mx', 'xray', 'data', 'datum', 'tree', 'lst', 'list', 'opt', 'optional',
         'value', 'val', 'ident', 'thr', 'threshold', 'kay', 'zed', 'zeta']

GENERAL = ['auto', 'stdout', 'filter', 'options', 'debug', 'verbose', 'help', 'warning', 'error', 'fatal', 'die', 'version']

ASSOC = {
    'sequence': ['sbegin', 'send', 'sreverse', 'sask', 'sformat', 'snucleotide', 'sprotein', 'slower', 'supper', 'scircular', 'squick', 'sdbname', 'sid', 'ufo', 'fformat', 'fopenfile'],
    'seqall': ['sbegin', 'send', 'sreverse', 'sformat', 'slower', 'sid', 'ufo', 'fformat'],
    'seqset': ['sbegin', 'send', 'sreverse', 'sformat', 'slower', 'sid', 'ufo'],
    'seqsetall': ['sbegin', 'send', 'sformat', 'sid'],
    'features': ['fformat', 'iquery', 'fbegin', 'fend', 'freverse', 'fask', 'fopenfile'],
    'seqout': ['osformat', 'osextension', 'osname', 'osdirectory', 'osdbname', 'ossingle', 'oufo', 'offormat', 'ofname', 'ofdirectory'],
    'seqoutall': ['osformat', 'osextension', 'osname', 'ossingle'],
    'seqoutset': ['osformat', 'osname'],
    'featout': ['offormat', 'ofopenfile', 'ofextension', 'ofdirectory', 'ofname', 'ofsingle'],
    'align': ['aformat', 'aextension', 'adirectory', 'awidth', 'aaccshow', 'adesshow', 'ausashow', 'aglobal'],
    'report': ['rformat', 'rname', 'rextension', 'rdirectory', 'raccshow', 'rdesshow', 'rscoreshow', 'rstrandshow', 'rusashow', 'rmaxall', 'rmaxseq'],
    'outfile': ['odirectory'],
}
# qualifiers a row may give on the command line, with values that are right for them
GIVE = {'sbegin': ['2', '3', '1', '-5'], 'send': ['9', '12', '-2', '0'], 'sreverse': ['Y', 'N'], 'sformat': ['fasta'], 'slower': ['Y'], 'supper': ['Y'], 'sprotein': ['N'], 'snucleotide': ['Y'], 'sid': ['myid'],
        'fbegin': ['2', '4', '-9', 'default'], 'fend': ['8', '30', '-3', '0'], 'freverse': ['Y', 'N'], 'osformat': ['fasta', 'embl'], 'osextension': ['zz'], 'osname': ['nm'], 'ossingle': ['Y'],
        'aformat': ['fasta', 'pair'], 'aextension': ['ali'], 'awidth': ['40', '77'], 'rformat': ['gff', 'table'], 'rextension': ['rep'], 'rmaxall': ['5'], 'offormat': ['gff'], 'odirectory': ['.'], 'sask': ['Y'], 'fask': ['Y']}

COMMON_ATTRS = ['default', 'information', 'prompt', 'help', 'standard', 'additional', 'parameter', 'missing', 'valid', 'expected', 'needed', 'knowntype', 'code', 'relations', 'outputmodifier', 'style', 'qualifier',
                'template', 'comment', 'isdefined', 'nosuch', 'd', 'def', 'par', 'in', 'Default', 'IsDefined']
LIMITS = ['minimum', 'maximum', 'increment', 'warnrange', 'failrange', 'rangemessage', 'trueminimum', 'large', 'min', 'max']
SEQ_CALC = ['begin', 'end', 'length', 'protein', 'nucleic', 'name', 'usa']
TYPE_ATTRS = {
    'integer': LIMITS, 'float': LIMITS + ['precision', 'precision', 'prec'],
    'string': ['minlength', 'maxlength', 'pattern', 'upper', 'lower', 'word', 'length', 'length', 'len'],
    'list': ['minimum', 'maximum', 'button', 'casesensitive', 'header', 'delimiter', 'codedelimiter', 'values'],
    'selection': ['minimum', 'maximum', 'button', 'casesensitive', 'header', 'delimiter', 'values'],
    'array': ['minimum', 'maximum', 'size', 'sum', 'sumtest', 'precision', 'tolerance'],
    'range': ['minimum', 'maximum', 'trim', 'size'],
    'matrix': ['pname', 'nname', 'protein'], 'matrixf': ['pname', 'nname', 'protein'],
    'codon': ['name', 'nullok'], 'datafile': ['name', 'extension', 'directory', 'nullok'],
    'directory': ['fullpath', 'nulldefault', 'nullok', 'extension'], 'dirlist': ['fullpath', 'nullok', 'extension'], 'filelist': ['nullok', 'binary'], 'outdir': ['fullpath', 'nulldefault', 'nullok', 'extension', 'create', 'binary'],
    'infile': ['nullok', 'trydefault'], 'outfile': ['name', 'extension', 'append', 'nullok', 'nulldefault'],
    'seqout': ['name', 'extension', 'features', 'type', 'nullok', 'nulldefault'], 'seqoutall': ['name', 'extension', 'features', 'type'], 'seqoutset': ['name', 'extension', 'type', 'aligned'],
    'featout': ['name', 'extension', 'multiple', 'type', 'nullok'], 'align': ['type', 'taglist', 'minseqs', 'maxseqs', 'multiple', 'nullok'], 'report': ['type', 'taglist', 'multiple', 'precision', 'nullok'],
    'sequence': SEQ_CALC + SEQ_CALC + ['type', 'features', 'entry', 'nullok', 'b', 'e', 'n', 'pro'],
    'seqall': SEQ_CALC + SEQ_CALC + ['type', 'features', 'entry', 'minseqs', 'maxseqs'],
    'seqset': SEQ_CALC + ['totweight', 'count', 'totweight', 'count', 'weight', 'type', 'features', 'aligned', 'nulldefault'],
    'seqsetall': SEQ_CALC + ['totweight', 'count', 'multicount', 'multicount', 'type', 'aligned', 'minsets'],
    'features': ['fbegin', 'fend', 'flength', 'fprotein', 'fnucleic', 'fname', 'fsize', 'fsize', 'fbegin', 'fend', 'f', 'fs', 'type', 'nullok'],
    'tree': Y.CALC['tree'] + ['size', 'nullok'], 'distances': Y.CALC['distances'] + ['size', 'missval'], 'frequencies': Y.CALC['frequencies'] + ['continuous', 'genedata'],
    'discretestates': Y.CALC['discretestates'] + ['characters', 'length', 'size'], 'properties': Y.CALC['properties'] + ['characters', 'length', 'size'],
    'pattern': ['minlength', 'maxlength', 'maxsize', 'upper', 'lower', 'type', 'length', 'length'], 'regexp': ['minlength', 'maxlength', 'upper', 'lower', 'type', 'length', 'length'],
    'graph': ['sequence', 'nullok', 'gtitle', 'gsubtitle', 'gxtitle', 'gytitle', 'goutfile', 'gdirectory'], 'xygraph': ['sequence', 'multiple', 'nullok', 'gtitle', 'gsubtitle', 'gxtitle', 'gdirectory'],
    'boolean': [], 'toggle': [],
}
KINDS = ['boolean', 'toggle', 'integer', 'integer', 'float', 'float', 'string', 'string', 'list', 'selection', 'array', 'range', 'matrix', 'matrixf', 'datafile', 'codon', 'directory', 'dirlist', 'filelist', 'outdir',
         'infile', 'outfile', 'seqout', 'seqoutall', 'seqoutset', 'featout', 'align', 'report', 'sequence', 'sequence', 'sequence', 'seqall', 'seqset', 'seqset', 'seqsetall', 'features', 'features', 'features',
         'tree', 'distances', 'frequencies', 'discretestates', 'properties', 'pattern', 'regexp', 'graph', 'xygraph']
PARAMETER_KINDS = {'integer', 'string', 'sequence', 'seqall', 'seqset', 'features', 'outfile', 'seqout', 'seqoutall', 'infile', 'datafile', 'tree'}

DNA = '>sa one\nACGTACGTAGCTAGCTAGCATCGATCGATCGATCGACTAGCTAGC\n>sb two\nATGGCCATTGTAATGGGCCGCTGAAAGG\n'
PROT = '>pa one\nMKTAYIAKQRQISFVKSHFSRQLEERLGL\n>pb two\nMGSSHHHHHHSSGLVPRGSHM\n'
SHORT = '>s1\nACGTAC\n'
COUNTER = re.compile(r'(?<![\w.])-?\d{5,}(?:st|nd|rd|th) ')
SETS = '>x1\nACGT-A\n>x2\nACGTTA\n>x3\nAC--TA\n'
GFF = ('##gff-version 3\n##sequence-region seqf 1 60\n'
       'seqf\tsrc\tgene\t1\t30\t.\t+\t.\tID=g1\n'
       'seqf\tsrc\tCDS\t1\t10\t.\t+\t0\tID=c1;Parent=g1\n'
       'seqf\tsrc\tCDS\t20\t30\t.\t+\t0\tID=c1;Parent=g1\n'
       'seqf\tsrc\texon\t40\t55\t.\t-\t.\tID=e1\n')


def embl_features(rnd):
    length = rnd.choice([30, 45, 60])
    s = ''.join(rnd.choice('acgt') for _ in range(length))
    out = 'ID   EF1; SV 1; linear; genomic DNA; STD; SYN; %d BP.\nFH   Key             Location/Qualifiers\nFH\n' % length
    for _ in range(rnd.randint(0, 4)):
        kind = rnd.choice(['source', 'CDS', 'mRNA', 'gene', 'misc_feature', 'exon'])
        a = rnd.randint(1, 8)
        loc = rnd.choice(['%d..%d' % (a, a + 9), 'join(%d..%d,%d..%d)' % (a, a + 3, a + 8, a + 15), 'complement(%d..%d)' % (a, a + 6),
                          'complement(join(%d..%d,%d..%d,%d..%d))' % (a, a + 2, a + 5, a + 7, a + 10, a + 12), 'order(%d..%d,%d..%d)' % (a, a + 3, a + 8, a + 11), '%d' % a])
        out += 'FT   %-16s%s\n' % (kind, loc)
    out += 'SQ   Sequence %d BP;\n     %s        %d\n//\n' % (length, s, length)
    return out


def quote(v):
    return "'" + v + "'" if '"' in v else '"' + v + '"'


def entry(kind, name, attrs):
    return '%s: %s [ %s ]' % (kind, name, ' '.join('%s: %s' % (k, quote(v)) for k, v in attrs))


class Item:
    def __init__(self, kind, name):
        self.kind, self.name, self.attrs, self.cmd, self.files, self.pnum, self.assoc_given = kind, name, [], [], {}, 0, []


def prose(rnd):
    return ' '.join(rnd.choice(['ab', 'cor', 'dun', 'elt', 'fen', 'gim', 'hal', 'irk', 'jot', 'kel']) + rnd.choice(['', 'a', 'on', 'ix']) for _ in range(rnd.randint(1, 3)))


def make_item(rnd, kind, name, parameter):
    it = Item(kind, name)
    attrs = it.attrs
    give = rnd.random() < 0.55 or parameter          # a parameter is given: a missing one is prompted and the run stops there
    value = None
    standard = parameter
    if parameter:
        attrs.append(('parameter', 'Y'))
    elif rnd.random() < 0.12:
        attrs.append(('standard', 'Y'))
        standard, give = True, rnd.random() < 0.9
    elif rnd.random() < 0.1:
        attrs.append(('additional', 'Y'))
    default = None
    if kind in ('boolean', 'toggle'):
        if rnd.random() < 0.5:
            default = rnd.choice(['Y', 'N', 'yes', 'true'])
        value = rnd.choice(['Y', 'N'])
    elif kind == 'integer':
        if rnd.random() < 0.6:
            default = rnd.choice(['3', '0', '-4', '17', '007', '+5'])
        if rnd.random() < 0.3:
            attrs.append(('minimum', '-5'))
        if rnd.random() < 0.3:
            attrs.append(('maximum', '20'))
        value = rnd.choice(['7', '12', '-2', '0', '100'])
    elif kind == 'float':
        if rnd.random() < 0.6:
            default = rnd.choice(['2.5', '0', '-1.0625', '1e2', '3'])
        if rnd.random() < 0.6:
            attrs.append(('precision', rnd.choice(['0', '1', '2', '5', '6'])))
        value = rnd.choice(['0.125', '7', '-2.5', '1234.56789'])
    elif kind == 'string':
        if rnd.random() < 0.7:
            default = rnd.choice(['abc', 'Mixed Case Words', '', 'x;y,z', 'q'])
        if rnd.random() < 0.15:
            attrs.append(('upper', 'Y'))
        value = rnd.choice(['hello', 'Two words', 'a.b', 'ZZ'])
    elif kind in ('list', 'selection'):
        if kind == 'list':
            attrs.append(('values', 'aa:first one; bb:second one; cc:third one'))
        else:
            attrs.append(('values', 'red; green; blue'))
        if rnd.random() < 0.7:
            attrs.append(('maximum', '3'))
        if rnd.random() < 0.3:
            attrs.append(('minimum', '0'))
        codes = ['aa', 'bb', 'cc'] if kind == 'list' else ['red', 'green', 'blue']
        default = rnd.choice(codes + [codes[0] + ',' + codes[2], codes[1], '2', '*' if rnd.random() < 0.3 else codes[1]])
        value = rnd.choice(codes + [codes[2] + ',' + codes[0], '1,2', codes[1][:2]])
    elif kind == 'array':
        attrs.append(('size', '3'))
        if rnd.random() < 0.4:
            attrs.append(('sumtest', 'N'))
        else:
            attrs.append(('sum', '6'))
        if rnd.random() < 0.3:
            attrs.append(('precision', rnd.choice(['0', '2', '4'])))
        if rnd.random() < 0.3:
            attrs.append(('minimum', '0'))
        default = '1 2 3'
        value = rnd.choice(['3 2 1', '1,1,4', '6 0 0', '1.5 1.5 3'])
    elif kind == 'range':
        if rnd.random() < 0.7:
            default = rnd.choice(['1-5', '1,3,5-9', '4 6'])
        value = rnd.choice(['2-3,6-8', '5', '1-2 4-9'])
    elif kind == 'matrix':
        default = rnd.choice(['EBLOSUM62', 'EPAM250', 'EDNAFULL'])
        value = 'EBLOSUM80'
    elif kind == 'matrixf':
        default = rnd.choice(['EBLOSUM62', 'EDNAFULL'])
        value = 'EPAM100'
    elif kind == 'datafile':
        default = rnd.choice(['Eenergy.dat', ''])
        if default == '':
            attrs.append(('nullok', 'Y'))
        value = 'Eenergy.dat'
    elif kind == 'codon':
        default = 'Ehum.cut'
        value = 'Eecoli.cut'
    elif kind in ('directory', 'dirlist', 'outdir'):
        if rnd.random() < 0.6:
            default = rnd.choice(['.', 'sub', 'sub/', './', ''])
        if default == '':
            attrs.append(('nullok', 'Y'))
        if rnd.random() < 0.3:
            attrs.append(('fullpath', 'Y'))
        value = rnd.choice(['.', 'sub', 'sub/'])
        it.files['sub/in.txt'] = 'x\n'
    elif kind == 'filelist':
        default = 'f1.txt,f2.txt' if rnd.random() < 0.6 else 'f1.txt'
        value = 'f2.txt'
        it.files.update({'f1.txt': 'a\n', 'f2.txt': 'b\n'})
    elif kind == 'infile':
        if rnd.random() < 0.5:
            default = 'f1.txt'
        else:
            attrs.append(('nullok', 'Y'))
        value = 'f1.txt'
        it.files['f1.txt'] = 'a\n'
    elif kind in ('outfile', 'seqout', 'seqoutall', 'seqoutset', 'featout', 'align', 'report'):
        if rnd.random() < 0.25:
            attrs.append(('nullok', 'Y'))
            if rnd.random() < 0.7:
                attrs.append(('nulldefault', 'Y'))
        if rnd.random() < 0.3:
            default = rnd.choice(['res.txt', 'stdout', 'My.Out', ''])
        if kind == 'align':
            attrs.extend([('minseqs', '2'), ('maxseqs', '2')] if rnd.random() < 0.6 else [])
        if kind == 'report' and rnd.random() < 0.92:
            attrs.append(('rformat', rnd.choice(['gff', 'table', 'seqtable', 'listfile', 'diffseq'] if rnd.random() < 0.3 else ['gff', 'table', 'srs'])))
            if rnd.random() < 0.2:
                attrs.append(('taglist', rnd.choice(['str:aa=Aa int:bb', 'str:pat', 'float:x=Y str:q int:r str:s int:t str:u int:v', 'junk'])))
        value = rnd.choice(['o.txt', 'Out.Name', 'stdout', 'sub/o.res'])
        if value == 'sub/o.res':
            it.files['sub/in.txt'] = 'x\n'
    elif kind in ('sequence', 'seqall', 'seqset', 'seqsetall'):
        if rnd.random() < 0.3:
            attrs.append(('type', rnd.choice(['dna', 'any', 'protein', 'gapdna', 'pureprotein', 'nucleotide'])))
        protein = any(k == 'type' and 'prot' in v for k, v in attrs)
        text = PROT if protein else rnd.choice([DNA, DNA, SHORT, SETS])
        fname = 'p%s.fa' % name if protein else 'n%s.fa' % name
        it.files[fname] = text
        value = rnd.choice([fname, fname, fname + ':sb' if text == DNA else fname, 'fasta::' + fname])
        if rnd.random() < 0.3:
            default = fname
        elif not standard and rnd.random() < 0.5:
            attrs.append(('nullok', 'Y'))
    elif kind == 'features':
        fmt = rnd.choice(['gff', 'embl'])
        fname = 'ft%s.%s' % (name, fmt)
        it.files[fname] = GFF if fmt == 'gff' else embl_features(rnd)
        value = '%s::%s' % (fmt, fname)
        if rnd.random() < 0.4:
            default = value
        elif not standard:
            attrs.append(('nullok', 'Y'))
        if rnd.random() < 0.3:
            attrs.append(('type', rnd.choice(['dna', 'any', 'nucleotide', 'any', 'nucleotide', 'protein', 'P'])))
    elif kind in ('tree', 'distances', 'frequencies', 'discretestates', 'properties'):
        if kind == 'tree':
            text = rnd.choice(['((a:1,b:2):1,(c:3,d:4):2);\n', '(a,b,c);\n(d,e);\n', '((x,y),z);\n'])
        elif kind == 'distances':
            text = rnd.choice(['3\nalpha     0 1 2\nbeta      1 0 3\ngamma     2 3 0\n', '2\na         0 1.5\nb         1.5 0\n', '3\nalpha\nbeta      1\ngamma     2 -1\n'])
        elif kind == 'frequencies':
            text = rnd.choice(['2 2\n2 2\na         0.5 0.5\nb         1 0\n', '3 1\na         0.5\nb         -1.25\nc         3.\n'])
        elif kind == 'discretestates':
            text = rnd.choice(['3 4\na         0101\nb         1100\nc         0011\n', '2 5\nx         01?10\ny         11100\n'])
        else:
            text = rnd.choice(['01AB\n', '0101\n1100\n', 'AB01AB\n'])
            if rnd.random() < 0.5:
                attrs.append(('size', '0'))
        it.files['d%s.dat' % name] = text
        value = 'd%s.dat' % name
        if rnd.random() < 0.35:
            default = value
        elif not standard:
            attrs.append(('nullok', 'Y'))
    elif kind in ('pattern', 'regexp'):
        if rnd.random() < 0.7:
            default = rnd.choice(['ACGT', 'A{2}', 'GG[AT]C'] if kind == 'pattern' else ['A+', 'ac.t', '^ga'])
        value = rnd.choice(['CCGG', 'TATA'])
        if rnd.random() < 0.3:
            attrs.append(('upper', 'Y'))
        if EVERY_REGEXP and kind == 'regexp':
            value = rnd.choice(['CCGG', 'TATA', 'a(b', '[x', 'x{3,1}', '(?<=a+)b', 'ab' * 20, '@rx.txt', '@simple.txt', '@nofile', '@rx.t?t', './rx.txt', '@./simple.txt'])
            if default is not None and rnd.random() < 0.3:
                default = rnd.choice(['*a', 'a(?#', '@simple.txt', '@rx.txt'])
            it.files.update({'rx.txt': '>one\nACG\n>two\nA(\n>\nGG[AT]\n', 'simple.txt': 'AA\n*B\n\nc.d\n'})
    elif kind in ('graph', 'xygraph'):
        attrs.append(('nullok', 'Y'))
        if rnd.random() < 0.5:
            default = rnd.choice(['ps', 'png', 'none', 'svg'])
        value = rnd.choice(['ps', 'none', 'cps', 'data'])
    if rnd.random() < 0.5:
        attrs.append(('information', prose(rnd)))
    if rnd.random() < 0.15:
        attrs.append(('help', prose(rnd)))
    if rnd.random() < 0.1:
        key = rnd.choice(['valid', 'expected', 'knowntype', 'valid', 'expected', 'comment'])
        attrs.append((key, 'zzkt' if key == 'knowntype' else prose(rnd)))
    if default is not None:
        attrs.append(('default', default))
    if give and value is not None:
        if kind in ('boolean', 'toggle'):
            it.cmd = rnd.choice([['-' + name], ['-no' + name], ['-%s=%s' % (name, value)]])
        else:
            it.cmd = ['-' + name, value]
    rnd.shuffle(attrs)
    return it


def assoc_args(rnd, it, counts):
    """some associated qualifiers of the item on the command line (-sbegin1, -send, ...)"""
    names = [q for q in ASSOC.get(it.kind, []) if q in GIVE]
    if not names or rnd.random() > 0.45:
        return []
    args = []
    for q in rnd.sample(names, min(len(names), rnd.choice([1, 1, 2, 3]))):
        if q in ('sask', 'fask') and rnd.random() < 0.3:
            continue
        number = str(it.pnum) if it.pnum and (counts.get(q, 0) > 1 or rnd.random() < 0.3) else ''
        if counts.get(q, 0) > 1 and not it.pnum:
            continue                                             # without a number the qualifier is ambiguous on the command line
        it.assoc_given.append(q)
        args += ['-' + q + number, rnd.choice(GIVE[q])]
    return args


def gen(rnd, i, gdir):
    prog = PROGRAMS[i % len(PROGRAMS)]
    for _ in range(50):
        names = rnd.sample(WORDS, rnd.randint(2, 6))
        items = []
        for name in names:
            kind = rnd.choice(KINDS)
            if kind == 'regexp' and prog != 'dreg' and not EVERY_REGEXP:     # (the rows of WP112z: the port read regular expressions in the programs that have them only)
                kind = 'pattern'
            if (prog == 'dreg' or EVERY_REGEXP) and rnd.random() < 0.15:
                kind = 'regexp'
            parameter = kind in PARAMETER_KINDS and rnd.random() < 0.35
            items.append(make_item(rnd, kind, name, parameter))
        if len({it.kind for it in items} & {'outfile', 'seqout', 'seqoutall', 'seqoutset'}) <= 2:
            break
    pnum = 0
    for it in items:
        if ('parameter', 'Y') in it.attrs:
            pnum += 1
            it.pnum = pnum
    counts = {}
    for it in items:
        for q in ASSOC.get(it.kind, []):
            counts[q] = counts.get(q, 0) + 1

    files = {}
    args = ['-noauto']
    if rnd.random() < 0.12:
        args.append('-options')
    if rnd.random() < 0.08:
        args.append(rnd.choice(['-verbose', '-stdout', '-nowarning']))
    for it in items:
        files.update(it.files)
        extra = assoc_args(rnd, it, counts)
        args += extra + it.cmd if rnd.random() < 0.5 else it.cmd + extra

    # the entries in front of the prompted one
    entries = []                                                 # (kind, name, text)
    variables, relations = [], []
    env = {}
    order = list(items)
    for it in order:
        if rnd.random() < 0.15:
            name = 'v%s%d' % (rnd.choice(['ar', 'al', 'x']), len(variables))
            r = rnd.random()
            earlier = [e for e in entries if e[0] == 'item']
            if r < 0.35 and earlier:
                src = rnd.choice(earlier)[1]
                text = '%s $(%s) %s' % (prose(rnd), src, prose(rnd))
            elif r < 0.55:
                key = rnd.choice(['zzset', 'zzplain', 'ZZCase'])
                text = '@(value:%s)' % key
                if rnd.random() < 0.8:
                    env[rnd.choice(['EMBOSS_' + key.upper(), key, key.upper()])] = prose(rnd)
            else:
                text = rnd.choice(['fixed text', '', '12', '@(3+4)', 'Y'])
            variables.append(name)
            entries.append(('var', name, 'variable: %s %s' % (name, quote(text))))
        if rnd.random() < 0.02:                                  # a relations: entry: the library cannot read it
            name = 'rel%d' % len(relations)
            relations.append(name)
            entries.append(('rel', name, entry('relations', name, [('relations', 'EDAM:data_%04d %s' % (rnd.randint(0, 9999), prose(rnd)))])))
        entries.append(('item', it.name, entry(it.kind, it.name, it.attrs)))

    refs = []
    for _ in range(rnd.randint(2, 6)):
        r = rnd.random()
        attr = None
        if r < 0.55:
            it = rnd.choice(items)
            base, pool = it.name, TYPE_ATTRS.get(it.kind, [])
            q = rnd.random()
            if q < 0.16:
                base += str(it.pnum if it.pnum and rnd.random() < 0.8 else rnd.choice([0, 1, 2, 3, 10, 8]))
            elif q < 0.30 and len(it.name) > 1:
                base = it.name[:rnd.randint(1, len(it.name) - 1)]
                if rnd.random() < 0.2 and it.pnum:
                    base += str(it.pnum)
            elif q < 0.33:
                base = base.upper() if rnd.random() < 0.5 else base.capitalize()
            attr = rnd.choice(['', '', '', 'default', rnd.choice(COMMON_ATTRS)] + ([rnd.choice(pool)] * 6 if pool else []))
        elif r < 0.75:
            holders = [it for it in items if ASSOC.get(it.kind)]
            if holders:
                it = rnd.choice(holders)
                base = rnd.choice(it.assoc_given) if it.assoc_given and rnd.random() < 0.5 else rnd.choice(ASSOC[it.kind])
                q = rnd.random()
                if q < 0.25 and it.pnum:
                    base += str(it.pnum)
                elif q < 0.30:
                    base += str(rnd.choice([1, 2, 3]))
                elif q < 0.40:
                    base = base[:rnd.randint(2, len(base) - 1)]
                attr = rnd.choice(['', '', '', 'default', 'default', 'information', 'isdefined', 'type', 'length', 'help', 'valid', 'prompt', 'minimum'])
            else:
                base = rnd.choice(GENERAL)
                attr = rnd.choice(['', 'default', 'information', 'isdefined'])
        elif r < 0.82:
            base = rnd.choice(GENERAL + ['au', 'st', 'ver', 'd'])
            attr = rnd.choice(['', '', 'default', 'information', 'isdefined', 'valid', 'type'])
        elif r < 0.90 and (variables or relations):
            base = rnd.choice(variables + relations)
            attr = rnd.choice(['', '', '', 'isdefined', 'default', 'information', 'relations', 'type'])
        elif r < 0.94:
            base = rnd.choice(['today', 'acdprotein', 'tod', 'acd', prog, prog[:3]])
            attr = rnd.choice(['', '', '', 'isdefined', 'documentation', 'default', 'groups', 'information'])
        elif r < 0.97:
            key = rnd.choice(['zzset', 'zzplain', 'ZZCase', 'nothing', 'zzrc'])
            if rnd.random() < 0.8 and key != 'nothing':
                env[rnd.choice(['EMBOSS_' + key.upper(), key, key.upper(), 'emboss_' + key])] = prose(rnd)
            refs.append('@(value:%s)' % key)
            continue
        else:
            base = rnd.choice(['input', 'nothere', 'last', 'zz', 'output'])
            attr = ''
        refs.append('$(%s%s)' % (base, '.' + attr if attr else ''))

    where = rnd.choice(['prompt'] * 8 + ['information', 'help'])
    text = ' '.join('%s=<%s>' % (chr(ord('A') + k), r) for k, r in enumerate(refs))
    last = [('standard', 'Y'), ('minlength', '999'), (where, text)]      # no reply is long enough: the program itself never starts
    lines = [entry('application', prog, [('documentation', prose(rnd)), ('groups', 'Synthetic:' + prose(rnd))])]
    sectioned = rnd.random() < 0.3
    if sectioned:
        lines.append(entry('section', 'input', [('information', prose(rnd)), ('type', 'page')]))
    lines += [e[2] for e in entries]
    if sectioned:
        lines.append('endsection: input')
    lines.append(entry('string', 'last', last))
    files['acd/%s.acd' % prog] = '\n'.join(lines) + '\n'
    files['acd/codes.english'] = A.codes_file(rnd)
    files['acd/knowntypes.standard'] = A.knowntypes_file(rnd, ['zzkt'], {})

    extra = {'prog': prog, 'auto': False, 'acdroot': True, 'vg': True}
    stdin = None
    if any(a.startswith(('-sask', '-fask')) for a in args) and rnd.random() < 0.8:       # the questions of the range: begin, end, reverse
        stdin = rnd.choice(['2\n9\n\n', '\n\n\n', '3\n-2\nN\n', '-8\n\nY\n', 'x\n2\n9\nN\n', '4\n4\n'])
    elif rnd.random() < 0.3:
        stdin = ''.join(rnd.choice(['\n', '\n', '\n', '2\n', '9\n', 'Y\n', 'o.txt\n', '-3\n']) for _ in range(rnd.randint(1, 4)))
    if stdin is not None:
        extra['stdin'] = stdin
    if env:
        extra['env'] = env
    if 'fullpath' in files['acd/%s.acd' % prog]:
        extra['rc_home'] = True                                  # the work directory is stored as <WORK>
    if rnd.random() < 0.05:
        files['.embossrc'] = 'SET zzrc "from the file"\nSET emboss_zzset "set in the file"\n'
        extra['rc_home'] = True
    return args, files, extra


def directory_rows():
    """WP112y2 L2: a directory as the value of an input that is read through a query (with and without the associated qualifiers of the input, typed and as a list file). The url reader of the reference overflows its
    stack on a directory (the port refuses the run); the other types end with the message of the read error."""
    fmt = {'assembly': 'sam', 'obo': 'obo', 'refseq': 'emblcon', 'resource': 'drcat', 'taxon': 'ncbi', 'text': 'text', 'url': 'url', 'variation': 'vcf40', 'xml': 'xml'}
    rows = []
    for t in Y.QUERY_TYPES:
        for value, listed in [('sub', None), ('sub/', None), ('sub:x', None), ('su?', None), ('@sub', None), ('@l', 'sub\n'), ('@l', '@sub\n'), ('list::sub', None), ('text::sub', None)]:
            quals = [[], ['-iformat_zzdata', fmt[t]], ['-iformat_zzdata', 'x'], ['-iquery_zzdata', 'id:zz'], ['-ioffset_zzdata', '1']]
            if t == 'url':
                quals += [['-swiss_zzdata'], ['-embl_zzdata'], ['-accession_zzdata', 'x'], ['-identifier_zzdata', 'zzz']]
            if value not in ('sub', 'sub/'):
                quals = quals[:3]
            for q in quals:
                rows.append((t, value, listed, q))
    for t in Y.CALC:                                                     # the data types read by their own readers (no associated qualifiers)
        for value, listed in [('sub', None), ('sub/', None), ('su?', None), ('@sub', None), ('@l', 'sub\n')]:
            rows.append((t, value, listed, []))
    return rows


DIRECTORY_ROWS = directory_rows()


def gen_directory(rnd, i, gdir):
    t, value, listed, qualifiers = DIRECTORY_ROWS[i]
    prog = PROGRAMS[i % 2]
    typed = i % 3 != 0                                                   # else the value is the reply at the prompt
    lines = [entry('application', prog, [('documentation', prose(rnd)), ('groups', 'Synthetic:' + prose(rnd))]),
             entry(t, 'zzdata', [('standard', 'Y'), ('information', prose(rnd))]),
             entry('string', 'last', [('standard', 'Y'), ('minlength', '999'), ('prompt', 'A=<$(zzdata)>')])]
    files = {'acd/%s.acd' % prog: '\n'.join(lines) + '\n', 'acd/codes.english': A.codes_file(rnd), 'acd/knowntypes.standard': A.knowntypes_file(rnd, ['zzkt'], {}), 'sub/keep': 'x\n'}
    if listed is not None:
        files['l'] = listed
    args = ['-noauto'] + (['-zzdata', value] if typed else []) + qualifiers
    extra = {'prog': prog, 'auto': False, 'acdroot': True, 'vg': True}
    if not typed:
        extra['stdin'] = value + '\n'
    return args, files, extra


def drop_counter_addresses(out):
    """The fourth and later standard prompt of one kind prints the address of a counter (%d of a pointer in acdPromptStandard): a run that shows one is not a fixed text and is no row."""
    with gzip.open(out, 'rt', encoding='utf-8') as f:
        lines = f.read().splitlines()
    kept = [line for line in lines if not COUNTER.search(json.loads(line)['err'])]
    with open(out, 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as z:
        z.write(''.join(line + '\n' for line in kept).encode('utf-8'))
    print('%d rows kept, %d with a counter address dropped' % (len(kept), len(lines) - len(kept)))


# ---------------------------------------------------------------- the rows of a program that reads back its own output (WP112y2 L1)
AMINO = 'ACDEFGHIKLMNPQRSTVWY'
PROTEIN_PROGRAMS = ('fuzzpro', 'preg', 'patmatdb', 'checktrans')
READBACK = ['dreg', 'fuzznuc', 'fuzzpro', 'fuzztran', 'preg', 'marscan', 'tcode', 'tfscan', 'patmatdb', 'twofeat', 'needle', 'water', 'needleall', 'supermatcher', 'wordfinder', 'wordmatch', 'infoseq', 'showfeat',
            'showseq', 'seqxref', 'checktrans', 'coderet', 'einverted', 'palindrome', 'est2genome', 'vectorstrip', 'entret', 'profit', 'checktrans:outfeat', 'wordmatch:aoutfeat', 'wordmatch:boutfeat',
            'wordmatch:logfile', 'needleall:errfile', 'wordfinder:errfile', 'seqret:feature', 'needle', 'showseq', 'twofeat']


def residues(rnd, n, alphabet):
    return ''.join(rnd.choice(alphabet) for _ in range(n))


def fasta_entry(name, s, description):
    return '>%s %s\n%s' % (name, description, ''.join(s[k:k + 60] + '\n' for k in range(0, len(s), 60)))


def embl_entry(name, s, features, reference):
    out = 'ID   %s; SV 1; linear; genomic DNA; STD; SYN; %d BP.\nXX\nAC   %s;\nXX\nDE   made up entry %s\nXX\n' % (name, len(s), name, name)
    if reference:
        out += 'DR   MADEUP; X%s; y.\n' % name
    out += 'FH   Key             Location/Qualifiers\nFH\nFT   source          1..%d\nFT                   /organism="synthetic"\nFT                   /mol_type="genomic DNA"\n' % len(s)
    for key, a, b in features:
        out += 'FT   %-16s%d..%d\nFT                   /note="n%d"\n' % (key, a, b, a)
        if key == 'CDS':
            out += 'FT                   /translation="MK"\n'
    out += 'SQ   Sequence %d BP;\n' % len(s)
    for k in range(0, len(s), 60):
        chunk = s[k:k + 60]
        out += '     ' + ' '.join(chunk[i:i + 10] for i in range(0, len(chunk), 10)).ljust(65) + '%10d\n' % (k + len(chunk))
    return out + '//\n'


def entry_residues(rnd, prog, rich, length, reference):
    """the residues of an entry that makes the program write much (rich) or little"""
    if prog == 'checktrans':
        return ((('M' + residues(rnd, 40, AMINO) + '*') * (length // 42 + 1)) if rich else residues(rnd, length, AMINO.replace('M', '')))[:length]
    if prog in PROTEIN_PROGRAMS:
        return ('AC' * length)[:length] if rich else residues(rnd, length, 'DEFGHIKL')
    if prog in ('dreg', 'fuzznuc', 'fuzztran', 'tfscan', 'profit'):
        return ('ACGTACGTAAAA' * length)[:length] if rich else residues(rnd, length, 'CT')
    if prog == 'marscan':
        return ('AATAAAAAAGCGCGCAATAATAACCGATACGTTATTGGCCAAAA' * length)[:length] if rich else residues(rnd, length, 'GC')
    if prog == 'einverted':
        if not rich:
            return residues(rnd, length, 'AC')
        half = residues(rnd, 30, 'ACGT')
        return ((half + residues(rnd, 6, 'ACGT') + half[::-1].translate(str.maketrans('ACGT', 'TGCA'))) * (length // 60 + 1))[:length]
    if prog == 'palindrome':
        return ('GAATTC' * length)[:length] if rich else 'A' * length
    if prog == 'vectorstrip':
        return ('GGGACGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTGCAAA' * length)[:length] if rich else 'A' * length
    if prog in ('supermatcher', 'wordfinder', 'wordmatch', 'est2genome'):
        return (reference * (length // 120 + 1))[:length] if rich else residues(rnd, length, 'AG')
    return residues(rnd, length, 'ACGT')


def readback_entries(rnd, prog, embl):
    """the input: a few rich and many poor entries, the rich ones in front of, behind or between the others"""
    rich_count, poor_count = rnd.randint(1, 6), rnd.randint(8, 50)
    rich_length, poor_length = rnd.choice([(60, 90), (300, 60), (600, 100), (100, 300), (60, 500), (900, 80), (1200, 200)])
    order = rnd.choice(['rich first', 'rich first', 'rich first', 'mixed', 'poor first'])
    reference = residues(rnd, 120, 'ACGT')
    entries = [True] * rich_count + [False] * poor_count
    if order == 'mixed':
        rnd.shuffle(entries)
    elif order == 'poor first':
        entries.reverse()
    out = ''
    for i, rich in enumerate(entries):
        length = max(1, (rich_length if rich else poor_length) + rnd.randint(-10, 10))
        if rnd.random() < 0.03 and prog != 'tcode':
            length = rnd.randint(1, 3)
        s = entry_residues(rnd, prog, rich, length, reference)
        if embl:
            features = [('misc_feature', 1 + j % max(1, length - 1), length) for j in range(rnd.randint(5, 30) if rich else 0)]
            if prog == 'coderet' and rich:
                features = [('CDS', 1 + 3 * j, 3 * j + 30) for j in range(rnd.randint(2, 15)) if 3 * j + 30 <= length]
            out += embl_entry('s%d' % i, s, features, rich)
        else:
            out += fasta_entry('s%d' % i, s, 'd' * rnd.randint(0, 30))
        if len(out) > 9000:
            break
    return out, reference


def readback_row(rnd, kind):
    """a run whose output named `kind` is the file the sequences come from"""
    prog, _, output = kind.partition(':')
    big = 'big.seq'
    embl = prog not in PROTEIN_PROGRAMS and rnd.random() < 0.4 or prog in ('twofeat', 'showfeat', 'coderet', 'seqret')
    text, reference = readback_entries(rnd, prog, embl)
    files = {big: text}
    query = {'b.fa': fasta_entry('q', reference, 'query')}
    one = ['-sequence', big]
    out = ['-outfile', big]
    format_of = '-sformat'
    if prog in ('dreg', 'fuzznuc'):
        args = one + ['-pattern', 'ACGT'] + out
    elif prog in ('fuzzpro', 'preg'):
        args = one + ['-pattern', 'AC'] + out
    elif prog == 'fuzztran':
        args = one + ['-pattern', 'TY'] + out
    elif prog in ('marscan', 'infoseq', 'showfeat', 'showseq', 'seqxref', 'entret'):
        args = one + out
    elif prog == 'tcode':
        args = one + out + ['-window', '200', '-step', rnd.choice(['3', '30'])]
        files[big] = text = ''.join(fasta_entry('s%d' % i, residues(rnd, rnd.randint(600, 900) if i < 2 else rnd.randint(202, 240), 'ACGT'), 'x') for i in range(rnd.randint(18, 30)))
        embl = False
    elif prog == 'tfscan':                                 # (no TRANSFAC data is installed: a site table of its own)
        files['tf.dat'] = 'T1 ACGTACGT R00001 made up factor one\nT2 GTACGT R00002 two\n'
        args = one + ['-menu', 'C', '-custom', 'tf.dat'] + out + ['-minlength', '4']
    elif prog == 'patmatdb':
        args = one + ['-motif', 'AC'] + out
    elif prog == 'twofeat':
        args = one + ['-atype', 'misc_feature', '-btype', 'misc_feature', '-maxrange', '1'] + out
    elif prog in ('needle', 'water', 'needleall', 'supermatcher', 'wordfinder'):
        files.update(query)
        format_of = '-sformat2'
        args = ['-asequence', 'b.fa', '-bsequence', big]
        if output == '':
            args += out
        else:
            args += ['-outfile', 'o.al', '-' + output, big]
        if prog != 'wordfinder':
            args += ['-gapopen', '10', '-gapextend', '1']
        if output == 'errfile' and prog == 'needleall':
            args += ['-minscore', '1000000']
    elif prog == 'wordmatch':
        files.update(query)
        format_of = '-sformat2'
        args = ['-asequence', 'b.fa', '-bsequence', big, '-wordsize', '12']
        args += ['-outfile', big] if output == '' else ['-outfile', 'o.al', '-' + output, big]
    elif prog == 'checktrans':
        args = one + (out if output == '' else ['-outfile', 'o.txt', '-' + output, big]) + ['-outseq', 'p.out', '-outfeat', 'f.out', '-orfml', '10' if output == '' else '2']
        if output == 'outfeat':
            del args[args.index('f.out') - 1:args.index('f.out') + 1]
    elif prog == 'coderet':
        args = ['-seqall', big] + out + ['-cdsoutseq', 'c', '-mrnaoutseq', 'm', '-translationoutseq', 't', '-restoutseq', 'r']
    elif prog == 'einverted':
        args = one + out + ['-outseq', 'q.out', '-gap', '12', '-threshold', '50', '-match', '3', '-mismatch', '-4']
    elif prog == 'palindrome':
        args = one + ['-minpallen', '6', '-maxpallen', '8', '-gaplimit', '0'] + out
    elif prog == 'est2genome':
        files.update(query)
        format_of = '-sformat1'
        args = ['-estsequence', big, '-genomesequence', 'b.fa'] + out
    elif prog == 'vectorstrip':
        files['v.txt'] = 'v1 ACG TGC\n'
        args = one + ['-vectorsfile', 'v.txt'] + out + ['-outseq', 'o.seq']
    elif prog == 'profit':
        files['m.dat'] = '# Simple matrix\nSimple\nName\t\tx\nLength\t4\nMaximum score\t4\nThresh\t\t1\nConsensus\tACGT\n' + ''.join(' '.join('1' if k == column else '0' for k in range(27)) + '\n' for column in (0, 2, 6, 19))      # (27 values a position: AZ of profit.c)
        args = ['-infile', 'm.dat', '-sequence', big] + out
    elif prog == 'seqret':
        files[big] = text = ''.join(embl_entry('s%d' % i, residues(rnd, rnd.randint(60, 400), 'ACGT'), [('misc_feature', 1, 50)] * rnd.choice([0, 1, 3, 8]), False) for i in range(rnd.randint(8, 30)))[:20000]
        files[big] = text = text[:text.rfind('//\n') + 3]
        embl = True
        args = one + ['-feature', '-outseq', 'o.fa']
        args += rnd.choice([['-oufo2', big], ['-oufo2', big, '-osformat2', 'gff'], ['-ofname2', 'big', '-offormat2', 'seq'], ['-oufo2', big, '-offormat2', 'embl']])
    if rnd.random() < 0.85:
        args += [format_of, 'embl' if embl else 'fasta']
    return prog, args, files


# identifiers that start with bars or hold few of them: ajSeqParseNcbi refuses "|", "|x", "||" (the entry and everything behind it is not read), takes the others
HEADERS = ['>|', '>| x', '>|x d', '>||', '>|||', '>|;y', '>ab|;', '> |x y', '>gnl|BL_ORD_ID|3 |x y', '>gnl|BL_ORD_ID|3 |', '>gi|5|x', '>gi| z', '>sp| d', '>lcl| d', '>gnl| d', '>pat|| d', '>pir| d', '>pdb| d', '>gb| d',
           '>zz| d', '>bbs|7 d', '>gnl|BL_ORD_ID| z']


def header_rows():
    rows = []
    for head in HEADERS:
        for position in (0, 1):
            body = ('>a\nACGT\n' if position else '') + head + '\nACGTAC\n>c d\nGGGG\n'
            for fmt in (None, 'fasta', 'ncbi', 'pearson', 'gifasta'):
                if fmt == 'gifasta' and 'gi' not in head:
                    continue
                rows.append(('seqret', ['-sequence', 't.fa', '-outseq', 'stdout'] + (['-sformat', fmt] if fmt else []), {'t.fa': body}))
    return rows


LIMIT_OF_A_ROW = 45000          # characters of the input and the recorded output of a row


def readback_run(job):
    index, seed, prog, args, files = job
    with tempfile.TemporaryDirectory() as d:
        work = os.path.join(d, 'w')
        os.mkdir(work)
        shim = L.clock_shim(d)
        epoch = random.Random(seed * 1000003 + index).randint(978307200, 2051222400)
        env = dict(os.environ, LD_PRELOAD=shim, FAKE_EPOCH=str(epoch), TZ='UTC')
        runs = [L.run(prog, args, files, work, env=env, auto=True) for _ in range(2)]
        if runs[0] != runs[1]:
            return None
        rc, o, e, outfiles, hang = runs[0]
        if hang or 'Memory allocation failed' in e:           # (tcode on a sequence shorter than its window: whether the huge allocation fails depends on the memory of the machine)
            return None
        if len(o) + len(e) + sum(map(len, outfiles.values())) + sum(map(len, files.values())) > LIMIT_OF_A_ROW:
            return None
        try:
            if rc >= 0 and L.valgrind_bad(prog, args, files, work, env=env, auto=True):
                rc = -11
        except TimeoutError:
            return None
        if rc < 0:
            o, e, outfiles = '', '', {}
        return {'prog': prog, 'args': args, 'files': files, 'rc': rc, 'out': o, 'err': e, 'outfiles': outfiles, 'hang': hang, 'epoch': epoch}


def run_readback(out, per_kind=10, seed=20261225):
    jobs = []
    for k, kind in enumerate(READBACK):
        rnd = random.Random('%d %d %s' % (seed, k, kind))
        for _ in range(per_kind):
            prog, args, files = readback_row(rnd, kind)
            jobs.append((len(jobs), seed, prog, args, files))
    jobs += [(len(jobs) + i, seed, prog, args, files) for i, (prog, args, files) in enumerate(header_rows())]
    with multiprocessing.Pool(os.cpu_count() or 1) as pool:
        rows = [r for r in pool.map(readback_run, jobs, chunksize=1) if r]
    with open(out, 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as z:
        for i, row in enumerate(rows):
            z.write((json.dumps(dict(id=i, **row), ensure_ascii=True) + '\n').encode('utf-8'))
    print('%d rows of %d runs; rc %s' % (len(rows), len(jobs), sorted(collections.Counter(r['rc'] for r in rows).items())))

if __name__ == '__main__':
    out = sys.argv[1]
    if os.path.isabs(out) or '..' in out.replace('\\', '/').split('/') or out.startswith('~'):
        raise SystemExit('refused: the output path must be relative to the work directory (no absolute path, no .., no ~)')
    if sys.argv[2:3] == ['readback']:
        run_readback(out)
    elif sys.argv[2:3] == ['dir']:
        sys.argv[2:3] = []
        L.main(PROGRAMS[0], gen_directory, len(DIRECTORY_ROWS), 20261224)
    else:
        L.main(PROGRAMS[0], gen, int(sys.argv[2]) if len(sys.argv) > 2 else 600, int(sys.argv[3]) if len(sys.argv) > 3 else 20261223)
        drop_counter_addresses(out)
