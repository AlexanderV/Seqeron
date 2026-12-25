#!/usr/bin/env python3
"""B09 WP112z2 (R15-12u): the oracle rows of the sets .z2 - an input named as a user writes it.

Every row is one run of an installed EMBOSS 6.6.0 program on synthetic files: a sequence, set or data input named by a file-name wildcard that matches one file, by a leading "./", by a subdirectory, by a
directory, in a list file, behind a format prefix, with an entry name or a range; runs that stop in the middle of a stream (a later entry of a list is a directory) with their outputs open, with and without -nofatal;
default output names; ranges of the sets read through lists. A wildcard with more than one match is not recorded: the reference reads the files in the order of the directory (readdir, not sorted), which depends on
the file system.

    python3 -I generate_emboss_prog_wp112z2_oracle.py <out.jsonl.gz> inputs  [rows] [seed]     (group wildin_all.z2: sequence inputs)
    python3 -I generate_emboss_prog_wp112z2_oracle.py <out.jsonl.gz> data    [rows] [seed]     (group datain_all.z2: data inputs, ranges, patterns, features)
    python3 -I generate_emboss_prog_wp112z2_oracle.py <out.jsonl.gz> outputs [rows] [seed]     (group outfail_all.z2: stops with open outputs, default names, ranges of sets)
    python3 -I generate_emboss_prog_wp112z2_oracle.py <out.jsonl.gz> emma    [rows] [seed]     (emboss_prog_emma.z2: emma, with the process id of the row)
    python3 -I generate_emboss_prog_wp112z2_oracle.py <out.jsonl.gz> regexp  [rows] [seed]     (group acdregexp_all.z2: regexp items in the ACD files of every program, R15-12t4;
                                                                                                the rows of emma go to emma-<out.jsonl.gz>: emboss_prog_emma.z2regexp)
    python3 -I generate_emboss_prog_wp112z2_oracle.py <out.jsonl.gz> missing [rows] [seed]     (group acdmissing_all.z2: ACD files that lack an item the program reads or give it another type, R15-12v)
    python3 -I generate_emboss_prog_wp112z2_oracle.py <out.jsonl.gz> missingemma [rows] [seed] (emboss_prog_emma.z2acd: the same for emma)
    python3 -I generate_emboss_prog_wp112z2_oracle.py <out.jsonl.gz> graphin [rows] [seed]     (group graphin_all.z2: a graph output that has the name of an input, R15-12v)
    python3 -I generate_emboss_prog_wp112z2_oracle.py <out.jsonl.gz> parse   [rows] [seed]     (group acdparse_all.z2: ACD files with faults of syntax: the messages of acdParse and the lines they name)

The output path is relative. Every run is done twice with a fixed clock (and process id); a run that reads invalid memory (valgrind) or dies by a signal is recorded as refused.
"""
import collections
import fnmatch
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

AMINO = 'ACDEFGHIKLMNPQRSTVWY'


def seq(rnd, n, alphabet='ACGT'):
    return ''.join(rnd.choice(alphabet) for _ in range(n))


def dna_file(rnd, ids=('sa', 'sb')):
    """two or three DNA entries with an open reading frame, a palindrome and a tandem repeat"""
    out = ''
    for i, name in enumerate(ids):
        body = seq(rnd, rnd.randint(5, 30)) + 'ATG' + ''.join(rnd.choice(['GCT', 'GAA', 'AAA', 'CTG', 'GGT']) for _ in range(rnd.randint(10, 40))) + 'TAA' + 'GAATTC' + 'ACGTAG' * rnd.randint(2, 6) + seq(rnd, rnd.randint(1, 20))
        out += '>%s d%d\n%s\n' % (name, i, body)
    return out


def protein_file(rnd, ids=('pa', 'pb')):
    return ''.join('>%s p\nMKTA%sDEHKR%s\n' % (name, seq(rnd, rnd.randint(10, 60), AMINO), seq(rnd, rnd.randint(1, 30), AMINO)) for name in ids)


def aligned_file(rnd, ids=('x1', 'x2', 'x3'), alphabet='ACGT'):
    base = seq(rnd, rnd.randint(12, 60), alphabet)
    out = ''
    for name in ids:
        s = ''.join('-' if rnd.random() < 0.06 else (rnd.choice(alphabet) if rnd.random() < 0.15 else c) for c in base)
        out += '>%s\n%s\n' % (name, s)
    return out


def embl_file(rnd, ids=('EA1', 'EB2')):
    out = ''
    for name in ids:
        s = ('ATG' + ''.join(rnd.choice(['GCT', 'GAA', 'AAA', 'CTG', 'GGT']) for _ in range(rnd.randint(12, 30))) + 'TAA').lower() + seq(rnd, rnd.randint(5, 40), 'acgt')
        n = len(s)
        out += 'ID   %s; SV 1; linear; genomic DNA; STD; SYN; %d BP.\nFH   Key             Location/Qualifiers\nFH\n' % (name, n)
        out += 'FT   source          1..%d\n' % n
        out += 'FT   CDS             1..36\n'
        out += 'FT   mRNA            join(1..12,20..30)\n'
        a = rnd.randint(1, 8)
        out += 'FT   misc_feature    %d..%d\n' % (a, a + 6)
        out += 'FT   misc_feature    %d..%d\n' % (a + 9, a + 14)
        out += 'SQ   Sequence %d BP;\n     %s%10d\n//\n' % (n, s[:60], min(n, 60))
        for k in range(60, n, 60):
            out = out[:-3] + '     %s%10d\n//\n' % (s[k:k + 60], min(n, k + 60))
    return out


# the text of an input of a kind
KIND = {'dna': dna_file, 'prot': protein_file, 'aln': aligned_file, 'embl': embl_file, 'alnp': lambda rnd, ids=('x1', 'x2', 'x3'): aligned_file(rnd, ids, AMINO)}
IDS = {'dna': ('sa', 'sb'), 'prot': ('pa', 'pb'), 'aln': ('x1', 'x2', 'x3'), 'embl': ('EA1', 'EB2'), 'alnp': ('x1', 'x2', 'x3')}
SUFFIX = {'embl': '.embl'}


def matrix(rnd, alphabet):
    """a symmetric comparison matrix of our own numbers in the format of the EMBOSS matrix files"""
    n = len(alphabet)
    values = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            values[i][j] = values[j][i] = rnd.randint(3, 9) if i == j else rnd.randint(-5, 2)
    return '# matrix of the row\n#\n   ' + '   '.join(alphabet) + '\n' + ''.join('%s %s\n' % (a, ' '.join('%4d' % v for v in values[i])) for i, a in enumerate(alphabet))


def testcode(rnd):
    """a TESTCODE data file (the format of tcode) of our own numbers"""
    lines = ['# data of the row']
    lines += ['%.1f' % (1.9 - 0.1 * i) for i in range(10)] + ['#'] + ['%.2f' % (0.33 - 0.02 * i) for i in range(10)] + ['#']
    for _ in range(2):
        lines += [' '.join('%.2f' % rnd.random() for _ in range(4)) for _ in range(10)] + ['#']
    for _ in range(2):
        lines += ['%.2f' % (rnd.random() / 2) for _ in range(4)] + ['#']
    return '\n'.join(lines) + '\n'


def codon_usage(rnd):
    """a codon usage table (the format of the .cut files) of our own numbers"""
    code = 'KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF'
    codons = [a + b + c for a in 'ACGT' for b in 'ACGT' for c in 'ACGT']
    counts = {c: rnd.randint(1, 200) for c in codons}
    total = sum(counts.values())
    out = '# codon usage of the row\n'
    for c, aa in zip(codons, code):
        same = sum(counts[d] for d, b in zip(codons, code) if b == aa)
        out += '%s    %s     %.3f    %.3f  %d\n' % (c, aa, counts[c] / same, 1000.0 * counts[c] / total, counts[c])
    return out


def S(q):
    """the arguments of a program with one sequence input of the qualifier q"""
    return [q, '{S}']


# program -> (kind of {S}, the arguments, kind of {T} or None, further files)
TF = 'T1 ACGTACGT R00001 factor one\nT2 GAATTC R00002 two\n'
VECTORS = 'v1 ACG TGC\nv2 GAATTC CCGG\n'
MATRIX = '# Simple matrix\nSimple\nName\t\tx\nLength\t4\nMaximum score\t4\nThresh\t\t1\nConsensus\tACGT\n' + ''.join(' '.join('1' if k == c else '0' for k in range(27)) + '\n' for c in (0, 2, 6, 19))
GFF = '##gff-version 3\n##sequence-region sa 1 60\nsa\tsrc\tgene\t1\t30\t.\t+\t.\tID=g1\nsa\tsrc\texon\t5\t15\t.\t-\t.\tID=e1\n'

PROGRAMS = {
    'seqret': ('dna', S('-sequence') + ['-outseq', 'o.fa']),
    'revseq': ('dna', S('-sequence') + ['-outseq', 'o.fa']),
    'transeq': ('dna', S('-sequence') + ['-outseq', 'o.pep']),
    'infoseq': ('dna', S('-sequence') + ['-outfile', 'o.txt']),
    'seqcount': ('dna', S('-sequence') + ['-outfile', 'o.cnt']),
    'wordcount': ('dna', S('-sequence1') + ['-wordsize', '3', '-outfile', 'o.wc']),
    'getorf': ('dna', S('-sequence') + ['-outseq', 'o.orf']),
    'showorf': ('dna', S('-sequence') + ['-outfile', 'o.so']),
    'sixpack': ('dna', S('-sequence') + ['-outfile', 'o.six', '-outseq', 'o.pep']),
    'dreg': ('dna', S('-sequence') + ['-pattern', 'ACGT', '-outfile', 'o.r']),
    'preg': ('prot', S('-sequence') + ['-pattern', 'D.H', '-outfile', 'o.r']),
    'fuzznuc': ('dna', S('-sequence') + ['-pattern', 'ACGTAG', '-outfile', 'o.r']),
    'fuzzpro': ('prot', S('-sequence') + ['-pattern', 'DEHK', '-outfile', 'o.r']),
    'fuzztran': ('dna', S('-sequence') + ['-pattern', 'MA', '-outfile', 'o.r']),
    'marscan': ('dna', S('-sequence') + ['-outfile', 'o.mar']),
    'patmatdb': ('prot', S('-sequence') + ['-motif', 'DEHK', '-outfile', 'o.pm']),
    'vectorstrip': ('dna', S('-sequence') + ['-vectorsfile', 'v.txt', '-outfile', 'o.v', '-outseq', 'o.seq'], None, {'v.txt': VECTORS}),
    'tfscan': ('dna', S('-sequence') + ['-menu', 'C', '-custom', 'tf.dat', '-outfile', 'o.tf'], None, {'tf.dat': TF}),
    'cutseq': ('dna', S('-sequence') + ['-from', '2', '-to', '9', '-outseq', 'o.fa']),
    'degapseq': ('aln', S('-sequence') + ['-outseq', 'o.fa']),
    'trimseq': ('dna', S('-sequence') + ['-outseq', 'o.fa']),
    'skipseq': ('dna', S('-sequence') + ['-skip', '1', '-outseq', 'o.fa']),
    'nthseq': ('dna', S('-sequence') + ['-number', '1', '-outseq', 'o.fa']),
    'notseq': ('dna', S('-sequence') + ['-exclude', 'sa', '-outseq', 'o.fa']),
    'splitter': ('dna', S('-sequence') + ['-size', '40', '-outseq', 'o.fa']),
    'maskseq': ('dna', S('-sequence') + ['-regions', '2-5,9-12', '-outseq', 'o.fa']),
    'maskambignuc': ('dna', S('-sequence') + ['-outseq', 'o.fa']),
    'trimest': ('dna', S('-sequence') + ['-outseq', 'o.fa']),
    'sizeseq': ('dna', S('-sequences') + ['-outseq', 'o.fa']),
    'extractseq': ('dna', S('-sequence') + ['-regions', '2-9,11-20', '-outseq', 'o.fa']),
    'extractalign': ('aln', S('-sequence') + ['-regions', '2-9', '-outseq', 'o.fa']),
    'seqretsplit': ('dna', S('-sequence') + ['-outseq', 'o.fa']),
    'union': ('dna', S('-sequence') + ['-outseq', 'o.fa']),
    'descseq': ('dna', S('-sequence') + ['-name', 'nn', '-outseq', 'o.fa']),
    'entret': ('dna', S('-sequence') + ['-outfile', 'o.ent']),
    'palindrome': ('dna', S('-sequence') + ['-outfile', 'o.pal', '-minpallen', '4', '-maxpallen', '10', '-gaplimit', '3']),
    'einverted': ('dna', S('-sequence') + ['-outfile', 'o.inv', '-outseq', 'o.fa', '-gap', '12', '-threshold', '15', '-match', '3', '-mismatch', '-4']),
    'etandem': ('dna', S('-sequence') + ['-outfile', 'o.et', '-minrepeat', '6', '-maxrepeat', '12']),
    'equicktandem': ('dna', S('-sequence') + ['-outfile', 'o.qt', '-maxrepeat', '30', '-threshold', '5']),
    'msbar': ('dna', S('-sequence') + ['-count', '2', '-point', '1', '-block', '0', '-codon', '0', '-outseq', 'o.fa']),
    'shuffleseq': ('dna', S('-sequence') + ['-outseq', 'o.fa']),
    'prettyseq': ('dna', S('-sequence') + ['-outfile', 'o.ps']),
    'showseq': ('dna', S('-sequence') + ['-outfile', 'o.ss']),
    'checktrans': ('prot', S('-sequence') + ['-outfile', 'o.ct', '-outseq', 'o.pep', '-outfeat', 'o.gff', '-orfml', '3']),
    'coderet': ('embl', S('-seqall') + ['-outfile', 'o.cr', '-cdsoutseq', 'o.cds', '-mrnaoutseq', 'o.mrna', '-translationoutseq', 'o.prt', '-restoutseq', 'o.rest']),
    'extractfeat': ('embl', S('-sequence') + ['-outseq', 'o.fa']),
    'maskfeat': ('embl', S('-sequence') + ['-type', 'misc_feature', '-outseq', 'o.fa']),
    'showfeat': ('embl', S('-sequence') + ['-outfile', 'o.sf']),
    'featreport': ('dna', S('-sequence') + ['-features', 'ff.gff', '-outfile', 'o.rep'], None, {'ff.gff': GFF}),
    'twofeat': ('embl', S('-sequence') + ['-atype', 'misc_feature', '-btype', 'misc_feature', '-maxrange', '5', '-outfile', 'o.tf']),
    'seqxref': ('embl', S('-sequence') + ['-outfile', 'o.x']),
    'nthseqset': ('aln', S('-sequence') + ['-number', '1', '-outseq', 'o.fa']),
    'seqretsetall': ('aln', S('-sequence') + ['-outseq', 'o.fa']),
    'splitsource': ('dna', S('-sequence') + ['-outseq', 'o.fa']),
    'pasteseq': ('dna', ['-asequence', '{S}', '-bsequence', '{T}', '-pos', '2', '-outseq', 'o.fa'], 'dna'),
    'listor': ('dna', ['-firstsequences', '{S}', '-secondsequences', '{T}', '-outlist', 'o.list'], 'dna'),
    'needle': ('dna', ['-asequence', '{T}', '-bsequence', '{S}', '-gapopen', '10', '-gapextend', '0.5', '-outfile', 'o.al'], 'dna'),
    'water': ('dna', ['-asequence', '{S}', '-bsequence', '{T}', '-gapopen', '10', '-gapextend', '0.5', '-outfile', 'o.al'], 'dna'),
    'stretcher': ('dna', ['-asequence', '{T}', '-bsequence', '{S}', '-outfile', 'o.al'], 'dna'),
    'matcher': ('dna', ['-asequence', '{S}', '-bsequence', '{T}', '-outfile', 'o.al'], 'dna'),
    'needleall': ('dna', ['-asequence', '{S}', '-bsequence', '{T}', '-gapopen', '10', '-gapextend', '0.5', '-outfile', 'o.al'], 'dna'),
    'supermatcher': ('dna', ['-asequence', '{T}', '-bsequence', '{S}', '-gapopen', '10', '-gapextend', '0.5', '-outfile', 'o.al'], 'dna'),
    'wordfinder': ('dna', ['-asequence', '{T}', '-bsequence', '{S}', '-outfile', 'o.al', '-errorfile', 'o.err'], 'dna'),
    'megamerger': ('dna', ['-asequence', '{T}', '-bsequence', '{S}', '-wordsize', '6', '-outfile', 'o.mm', '-outseq', 'o.fa'], 'dna'),
    'merger': ('dna', ['-asequence', '{S}', '-bsequence', '{T}', '-outfile', 'o.mm', '-outseq', 'o.fa'], 'dna'),
    'diffseq': ('dna', ['-asequence', '{T}', '-bsequence', '{S}', '-wordsize', '6', '-outfile', 'o.df', '-aoutfeat', 'o.a', '-boutfeat', 'o.b'], 'dna'),
    'est2genome': ('dna', ['-estsequence', '{S}', '-genomesequence', '{T}', '-outfile', 'o.eg'], 'dna'),
    'wordmatch': ('dna', ['-asequence', '{T}', '-bsequence', '{S}', '-wordsize', '4', '-outfile', 'o.wm'], 'dna'),
    'tranalign': ('dna', ['-asequence', '{S}', '-bsequence', '{T}', '-outseq', 'o.fa'], 'alnp'),
    'seqmatchall': ('dna', S('-sequence') + ['-wordsize', '4', '-outfile', 'o.sm']),
    'cons': ('aln', S('-sequence') + ['-outseq', 'o.fa']),
    'consambig': ('aln', S('-sequence') + ['-outseq', 'o.fa']),
    'distmat': ('aln', S('-sequence') + ['-nucmethod', '0', '-outfile', 'o.dm']),
    'infoalign': ('aln', S('-sequence') + ['-outfile', 'o.ia']),
    'aligncopy': ('aln', S('-sequences') + ['-outfile', 'o.al']),
    'prophecy': ('aln', S('-sequence') + ['-type', 'F', '-outfile', 'o.prf']),
    'profit': ('dna', ['-infile', 'pm.dat', '-sequence', '{S}', '-outfile', 'o.pf'], None, {'pm.dat': MATRIX}),
}


def program(name):
    p = PROGRAMS[name]
    return p[0], p[1], p[2] if len(p) > 2 else None, p[3] if len(p) > 3 else {}


def entries(files, directory):
    """the names (files and directories) of a directory of the row ('' = the work directory)"""
    names = set()
    for f in files:
        if f.startswith(directory):
            names.add(f[len(directory):].split('/')[0])
    return names


def one_match(files, pattern):
    """the wildcard of the last component matches at most one name (the order of several is the one of the file system)"""
    if not any(c in pattern for c in '*?'):
        return True
    directory, _, name = pattern.rpartition('/')
    if any(c in directory for c in '*?'):
        return True                                       # (no wildcard in a directory part: nothing is matched)
    directory = '' if directory in ('', '.') else directory.removeprefix('./') + '/'
    return sum(1 for n in entries(files, directory) if fnmatch.fnmatchcase(n, name) and not n.startswith('.')) <= 1


VARIANTS = ['lit', 'q', 'q', 'star', 'star', 'lead', 'dot', 'dotq', 'subq', 'sub', 'dotsub', 'fmt', 'fmtlit', 'entry', 'range', 'entryrange', 'list', 'list', 'listsub', 'none', 'case', 'dir', 'dirslash', 'dotdir',
            'dirwild', 'wildpath', 'wildentry']


def spell(rnd, files, name, kind, variant, listname):
    """the value of the input: the file `name` (and its copy in sub/) as the variant writes it; returns (value, the files to add)"""
    text = files[name]
    stem, dot, ext = name.partition('.')
    q = name[0] + '?' + name[2:]
    star = name[:2] + '*'
    sub = 'sub/r' + name
    add = {sub: text}
    ids = IDS[kind]
    fmt = 'embl' if kind == 'embl' else 'fasta'
    i = rnd.choice(ids)
    a = rnd.randint(1, 6)
    rng = '[%d:%d]' % (a, a + rnd.randint(1, 9))
    value = {
        'lit': name, 'q': q, 'star': star, 'lead': '*' + name[1:], 'dot': './' + name, 'dotq': './' + q, 'subq': 'sub/r?' + name[1:], 'sub': sub, 'dotsub': './' + sub, 'fmt': fmt + '::' + rnd.choice([q, star, './' + q]),
        'fmtlit': fmt + '::' + rnd.choice([name, './' + name, sub]), 'entry': rnd.choice([q, star, name, './' + name]) + ':' + i, 'range': rnd.choice([q, name, './' + q]) + rng,
        'entryrange': rnd.choice([q, name]) + ':' + i + rng, 'none': rnd.choice(['zz*', 'n?.' + ext, './zz' + name, 'zz' + name]), 'case': q.upper(), 'dir': 'sub', 'dirslash': 'sub/', 'dotdir': './sub',
        'dirwild': rnd.choice(['su?', './s*']), 'wildpath': 's?b/r' + name, 'wildentry': q + ':' + rnd.choice(['*', ids[0][:1] + '*', '?' + ids[1][1:]]),
    }.get(variant)
    if variant in ('list', 'listsub'):
        lines = [rnd.choice([q, star, './' + name, name + ':' + i, q + rng, fmt + '::' + q])]
        if variant == 'listsub':
            lines.append(rnd.choice(['sub/r?' + name[1:], './' + sub, sub + ':' + i]))
            rnd.shuffle(lines)
        add[listname] = ''.join(line + '\n' for line in lines)
        value = rnd.choice(['@', '@', 'list::']) + listname
    return value, add


def input_job(rnd, names, index):
    prog = names[index % len(names)]
    kind, args, second, extra = program(prog)
    variant = VARIANTS[(index // len(names) + index) % len(VARIANTS)]
    files = dict(extra)
    first = 'zq%d%s' % (rnd.randint(0, 9), SUFFIX.get(kind, '.fa'))
    files[first] = KIND[kind](rnd)
    slot = {}
    other = None
    if second:
        other = 'kw%d%s' % (rnd.randint(0, 9), SUFFIX.get(second, '.fa'))
        files[other] = KIND[second](rnd)
    # which of the two inputs is spelled by the variant (the other: plain, or by a variant of its own)
    target = '{T}' if second and rnd.random() < 0.3 else '{S}'
    value, add = spell(rnd, files, first if target == '{S}' else other, kind if target == '{S}' else second, variant, 'lst')
    files.update(add)
    slot[target] = value
    if second:
        rest = '{S}' if target == '{T}' else '{T}'
        plain = first if rest == '{S}' else other
        if rnd.random() < 0.3:
            value, add = spell(rnd, files, plain, kind if rest == '{S}' else second, rnd.choice(['q', 'star', 'dotq', 'list']), 'lst2')
            files.update(add)
            slot[rest] = value
        else:
            slot[rest] = plain
    args = [slot.get(a, a) for a in args]
    if rnd.random() < 0.04:
        args = args + ['-nofatal']
    return prog, args, files


def input_jobs(count, seed):
    names = sorted(PROGRAMS)
    jobs = []
    for i in range(count):
        rnd = random.Random('%d %d' % (seed, i))
        jobs.append(input_job(rnd, names, i))
    return jobs


# ---------------------------------------------------------------- data inputs

DATA_VARIANTS = ['lit', 'dot', 'sub', 'dotsub', 'q', 'star', 'dotq', 'subq', 'dir', 'dirslash', 'dotdir', 'dirwild', 'none', 'wildpath', 'case', 'dotnone']


def data_name(rnd, variant, name):
    q = name[0] + '?' + name[2:]
    return {'lit': name, 'dot': './' + name, 'sub': 'sub/r' + name, 'dotsub': './sub/r' + name, 'q': q, 'star': name[:2] + '*', 'dotq': './' + q, 'subq': 'sub/r?' + name[1:], 'dir': 'sub', 'dirslash': 'sub/',
            'dotdir': './sub', 'dirwild': rnd.choice(['su?', './s*']), 'none': rnd.choice(['zz9', 'zz*', 'n?.dat']), 'wildpath': 's?b/r' + name, 'case': q.upper(), 'dotnone': './zz' + name}[variant]


def data_templates(rnd):
    """(name of the template, program, arguments with {D}, the data file, its text, the further files)"""
    d = {'in.fa': dna_file(rnd)}
    p = {'in.fa': protein_file(rnd)}
    a = {'in.fa': aligned_file(rnd)}
    e = {'in.embl': embl_file(rnd)}
    base = ['-sequence', 'in.fa']
    ranges = '2 5 one\n9 14 two\n' if rnd.random() < 0.5 else '# c\n3-8, 12-20\n'
    colour = '2 5 red one\n9 14 green\n'
    patterns = '>one\nACGT\n>two <mismatch=1>\nGAATTC\n'
    ppatterns = '>one\nDEHK\n>two\nMKT\n'
    out = []

    def add(key, prog, args, filename, text, files):
        out.append((key, prog, args, filename, text, files))

    for q in ('fuzznuc', 'dreg'):
        add(q, q, base + ['-pattern', '@{D}', '-outfile', 'o.r'], 'pat.txt', patterns if q == 'fuzznuc' else 'ACGT\nGAAT{1}C\n', d)
    for q in ('fuzzpro', 'preg'):
        add(q, q, base + ['-pattern', '@{D}', '-outfile', 'o.r'], 'pat.txt', ppatterns if q == 'fuzzpro' else 'DE.K\nMKT\n', p)
    add('fuzztran', 'fuzztran', base + ['-pattern', '@{D}', '-outfile', 'o.r'], 'pat.txt', '>one\nMA\n', d)
    add('transeq', 'transeq', base + ['-regions', '@{D}', '-outseq', 'o.pep'], 'rng.txt', ranges, d)
    add('extractseq', 'extractseq', base + ['-regions', '@{D}', '-outseq', 'o.fa'], 'rng.txt', ranges, d)
    add('extractalign', 'extractalign', base + ['-regions', '@{D}', '-outseq', 'o.fa'], 'rng.txt', ranges, a)
    add('maskseq', 'maskseq', base + ['-regions', '@{D}', '-outseq', 'o.fa'], 'rng.txt', ranges, d)
    add('showfeat', 'showfeat', ['-sequence', 'in.embl', '-annotation', '@{D}', '-outfile', 'o.sf'], 'ann.txt', colour, e)
    for q in ('translate', 'revtranslate', 'uppercase', 'highlight', 'annotation'):
        add('showseq-' + q, 'showseq', base + ['-' + q, '@{D}', '-format', '2' if q == 'translate' else '1', '-outfile', 'o.ss'], 'rng.txt', colour, d)
    for q in ('uppercase', 'highlight'):
        add('sixpack-' + q, 'sixpack', base + ['-' + q, '@{D}', '-outfile', 'o.six', '-outseq', 'o.pep'], 'rng.txt', colour, d)
    add('prettyseq', 'prettyseq', base + ['-range', '@{D}', '-outfile', 'o.ps'], 'rng.txt', ranges, d)
    add('mfile', 'showseq', base + ['-mfile', '{D}', '-outfile', 'o.ss'], 'met.dat', 'AatI\t2\t?\n', d)
    add('tfscan', 'tfscan', base + ['-menu', 'C', '-custom', '{D}', '-outfile', 'o.tf'], 'tf.dat', TF, d)
    add('tcode', 'tcode', base + ['-datafile', '{D}', '-window', '30', '-step', '10', '-outfile', 'o.tc'], 'tc.dat', testcode(rnd), {'in.fa': '>s\n' + seq(rnd, 120) + '\n'})
    edna = matrix(rnd, 'ACGT')
    two = ['-asequence', 'in.fa', '-bsequence', 'in2.fa']
    pair = {'in.fa': dna_file(rnd), 'in2.fa': dna_file(rnd)}
    for q in ('needle', 'water', 'needleall', 'supermatcher'):
        add(q, q, two + ['-datafile', '{D}', '-gapopen', '10', '-gapextend', '0.5', '-outfile', 'o.al'], 'mx.dat', edna, pair)
    for q in ('wordfinder', 'matcher', 'stretcher'):
        add(q, q, two + ['-datafile', '{D}', '-outfile', 'o.al'], 'mx.dat', edna, pair)
    add('merger', 'merger', two + ['-datafile', '{D}', '-outfile', 'o.mm', '-outseq', 'o.fa'], 'mx.dat', edna, pair)
    add('cons', 'cons', base + ['-datafile', '{D}', '-outseq', 'o.fa'], 'mx.dat', edna, a)
    add('infoalign', 'infoalign', base + ['-matrix', '{D}', '-outfile', 'o.ia'], 'mx.dat', edna, a)
    add('prophecy', 'prophecy', base + ['-datafile', '{D}', '-type', 'G', '-outfile', 'o.prf'], 'mx.dat', matrix(rnd, AMINO), {'in.fa': aligned_file(rnd, alphabet=AMINO)})
    add('vectorstrip', 'vectorstrip', base + ['-vectorsfile', '{D}', '-outfile', 'o.v', '-outseq', 'o.seq'], 'vec.txt', VECTORS, d)
    add('profit', 'profit', ['-infile', '{D}', '-sequence', 'in.fa', '-outfile', 'o.pf'], 'pm.dat', MATRIX, d)
    for q in ('trimspace', 'nospace', 'notab', 'noreturn'):
        add(q, q, ['-infile', '{D}', '-outfile', 'o.txt'], 'txt.dat', 'a  b\tc \n\n d\r\n', {})
        add(q + '-name', q, ['-infile', '{D}'], rnd.choice(['In.TXT', 'A b.c.d', 'Txt.Dat']), 'a  b\tc \n', {})
    add('makenucseq', 'makenucseq', ['-codonfile', '{D}', '-amount', '2', '-length', '30', '-outseq', 'o.fa'], 'cod.cut', codon_usage(rnd), {})
    add('featreport', 'featreport', base + ['-features', '{D}', '-outfile', 'o.rep'], 'ff.gff', GFF, d)
    add('notseq', 'notseq', base + ['-exclude', '@{D}', '-outseq', 'o.fa', '-junkoutseq', 'o.junk'], 'names.txt', 'sa\n', d)
    add('seqret-ufo', 'seqret', base + ['-ufo', '{D}', '-feature', '-outseq', 'o.gff', '-osformat2', 'gff'], 'ff.gff', GFF, d)
    add('union-feature', 'union', base + ['-ufo', '{D}', '-feature', '-outseq', 'o.fa'], 'ff.gff', GFF, d)
    add('diffseq', 'diffseq', two + ['-afeature', '-bfeature', '-ufo1', '{D}', '-wordsize', '6', '-outfile', 'o.df', '-aoutfeat', 'o.a', '-boutfeat', 'o.b'], 'ff.gff', GFF, pair)
    return out


def data_jobs(count, seed):
    jobs = []
    for i in range(count):
        rnd = random.Random('%d %d' % (seed, i))
        templates = data_templates(rnd)
        key, prog, args, filename, text, files = templates[i % len(templates)]
        variant = DATA_VARIANTS[(i // len(templates) + i) % len(DATA_VARIANTS)]
        value = data_name(rnd, variant, filename)
        files = dict(files)
        files[filename] = text
        files['sub/r' + filename] = text
        jobs.append((prog, [a.replace('{D}', value) for a in args], files))
    return jobs


# ---------------------------------------------------------------- outputs: stops with open outputs, default names, ranges of sets

# programs that read their entries one after the other, their outputs open: (kind, arguments with {S}); auto: the output names are left to the program
STREAM = ['seqret', 'revseq', 'transeq', 'infoseq', 'seqcount', 'wordcount', 'getorf', 'showorf', 'sixpack', 'dreg', 'fuzznuc', 'fuzzpro', 'preg', 'marscan', 'patmatdb', 'tfscan', 'cutseq', 'degapseq', 'trimseq', 'skipseq',
          'splitter', 'maskseq', 'trimest', 'extractseq', 'seqretsplit', 'descseq', 'entret', 'palindrome', 'einverted', 'etandem', 'equicktandem', 'vectorstrip', 'showseq', 'checktrans', 'coderet', 'extractfeat',
          'maskfeat', 'showfeat', 'twofeat', 'seqxref', 'needleall', 'supermatcher', 'wordfinder', 'needle', 'water', 'msbar', 'shuffleseq', 'sizeseq', 'notseq', 'nthseq', 'union', 'splitsource', 'seqretsetall']
SETS = ['cons', 'consambig', 'distmat', 'infoalign', 'aligncopy', 'prophecy', 'seqmatchall', 'extractalign', 'nthseqset']
MIXED = ['Ab', 'Mixed.Name', 'x_1.Y', 'UP|r', 'q:v', 'n2']
OUTPUTS = ('-outseq', '-outfile', '-outlist', '-cdsoutseq', '-mrnaoutseq', '-translationoutseq', '-restoutseq', '-outfeat', '-errorfile', '-aoutfeat', '-boutfeat')


def without_outputs(rnd, args, keep=0.0):
    """the arguments without (some of) the names of the outputs: the program makes them"""
    out, i = [], 0
    while i < len(args):
        if args[i] in OUTPUTS and rnd.random() >= keep:
            i += 2
            continue
        out.append(args[i])
        i += 1
    return out


def stop_job(rnd, index):
    """a list whose later entry is a directory: the program stops in the middle of the stream, its outputs open"""
    prog = STREAM[index % len(STREAM)]
    kind, args, second, extra = program(prog)
    files = dict(extra)
    good = 'zq%s' % SUFFIX.get(kind, '.fa')
    files[good] = KIND[kind](rnd)
    files['gd%s' % SUFFIX.get(kind, '.fa')] = KIND[kind](rnd, tuple(i + 'g' for i in IDS[kind]))
    files['sub/k'] = 'x\n'
    fatal = rnd.choice(['sub', './sub', 'sub/', 's?b', 'fasta::sub', 'sub', 'sub', 'zz9', 'zz*'])
    lines = rnd.choice([[good, fatal], [good, fatal, 'gd' + SUFFIX.get(kind, '.fa')], [fatal, good], [good, 'gd' + SUFFIX.get(kind, '.fa'), fatal], [good, fatal]])
    files['lst'] = ''.join(line + '\n' for line in lines)
    slot = {'{S}': '@lst'}
    if second:
        files['kw.fa'] = KIND[second](rnd)
        slot['{T}'] = 'kw.fa'
    args = [slot.get(a, a) for a in args]
    if rnd.random() < 0.25:
        args += [rnd.choice(['-nofatal', '-nofatal', '-noerror', '-nowarning', '-nodie'])]
    if rnd.random() < 0.15:
        args = without_outputs(rnd, args, 0.3)
    return prog, args, files


def name_job(rnd, index):
    """the names of the outputs are left to the program: inputs through lists, mixed case, several words"""
    pool = STREAM + SETS
    prog = pool[index % len(pool)]
    kind, args, second, extra = program(prog)
    files = dict(extra)
    name = rnd.choice(['Zq.Fa', 'Zq A.fa', 'zq.v1.FA', 'ZQ', 'Zq-1.seq', 'q.r.s.t'])
    if kind == 'embl':
        files[name] = KIND[kind](rnd, tuple(rnd.sample(['EA1', 'Eb2', 'X9', 'AbC'], 2)))
    else:
        ids = rnd.sample(MIXED, 3) if kind in ('aln', 'alnp') else rnd.sample(MIXED, 2)
        files[name] = KIND[kind](rnd, tuple(ids))
    how = rnd.choice(['plain', 'list', 'listfmt', 'format', 'dot', 'wild'])
    value = name
    if how in ('list', 'listfmt'):
        files['Lst.In'] = (('fasta::' if how == 'listfmt' and kind != 'embl' else '') + name) + '\n'
        value = '@Lst.In'
    elif how == 'format':
        value = ('embl::' if kind == 'embl' else 'fasta::') + name
    elif how == 'dot':
        value = './' + name
    elif how == 'wild':
        value = name[:-1] + '?'
    slot = {'{S}': value}
    if second:
        files['kw.fa'] = KIND[second](rnd)
        slot['{T}'] = 'kw.fa'
    args = without_outputs(rnd, [slot.get(a, a) for a in args])
    return prog, args, files


def range_job(rnd, index):
    """ranges of a set (or a stream) that is read through a list file or with range qualifiers"""
    pool = SETS + ['needle', 'water', 'seqret', 'seqretsetall', 'sizeseq', 'union', 'skipseq', 'listor', 'aligncopy', 'cons', 'infoalign', 'distmat']
    prog = pool[index % len(pool)]
    kind, args, second, extra = program(prog)
    files = dict(extra)
    good, more = 'zq%s' % SUFFIX.get(kind, '.fa'), 'gd%s' % SUFFIX.get(kind, '.fa')
    files[good] = KIND[kind](rnd)
    files[more] = KIND[kind](rnd, tuple(i + 'g' for i in IDS[kind]))

    def rng():
        a = rnd.randint(1, 8)
        return rnd.choice(['[%d:%d]' % (a, a + rnd.randint(2, 20)), '[%d:]' % a, '[:%d]' % (a + 6), '[-%d:]' % (a + 3), '[%d:%d:r]' % (a, a + 9), ''])
    lines = [good + rng()]
    if rnd.random() < 0.4:
        lines.append(more + rng())
    files['lst'] = ''.join(line + '\n' for line in lines)
    value = rnd.choice(['@lst', '@lst', '@lst', good + rng(), 'list::lst'])
    slot = {'{S}': value}
    if second:
        files['kw.fa'] = KIND[second](rnd)
        slot['{T}'] = 'kw.fa'
    args = [slot.get(a, a) for a in args]
    qualifier = '' if not second else str(args.index(value) // 2 + 1)
    if rnd.random() < 0.6:
        args += rnd.choice([['-sbegin' + qualifier, str(rnd.randint(1, 9))], ['-send' + qualifier, str(rnd.randint(10, 30))], ['-sbegin' + qualifier, '3', '-send' + qualifier, '-4'], ['-sreverse' + qualifier]])
    if rnd.random() < 0.5:
        args = without_outputs(rnd, args, 0.5)
    return prog, args, files


def deep_job(rnd, index):
    """A prompted run (a synthetic ACD file of the program) whose reply names a list that holds itself: "USA List too deep" ends the program, also at a prompt, also in the middle of a stream."""
    import emboss_acd_synth as A
    programs = sorted(p for p, t in PROGRAMS.items() if t[0] == 'dna' and '{S}' in t[1] and p in reads())
    prog = programs[index % len(programs)]
    files = {'lst': '@lst\n', 'two': '@two2\n', 'two2': '@two\n', 'a.fa': dna_file(rnd), 'mix': 'a.fa\n@lst\n'}
    files.update(A.synth(rnd, prog)[0])
    stdin = rnd.choice(['@lst\n', '@two\n', 'nofile\n@lst\n', '@mix\n', 'a.fa\n@mix\n', 'a.fa\n@lst\n', 'a.fa\na.fa\n@lst\n', 'list::lst\n', '@lst[2:4]\n', 'list::two\n', '@@lst\n', '\n@lst\n']) + '\n' * 6
    args = rnd.choice([[], [], [], ['-sequence', '@lst'], ['-options'], ['-sequence', '@mix']])
    return prog, args, files, stdin


def output_jobs(count, seed):
    jobs = []
    makers = [stop_job, name_job, range_job]
    for i in range(count):
        rnd = random.Random('%d %d' % (seed, i))
        jobs.append(makers[i % 3](rnd, i // 3))
    return jobs + [deep_job(random.Random('%d deep %d' % (seed, i)), i) for i in range(count // 10)]


# ---------------------------------------------------------------- emma

def emma_jobs(count, seed):
    jobs = []
    variants = [v for v in dict.fromkeys(VARIANTS)]
    for i in range(count):
        rnd = random.Random('%d %d' % (seed, i))
        name = 'zq%d.fa' % rnd.randint(0, 9)
        ids = ('Pa', 'pb', 'pc') if rnd.random() < 0.7 else ('a1', 'b2', 'c3', 'd4')
        dna = rnd.random() < 0.3
        files = {name: aligned_file(rnd, ids, 'ACGT' if dna else AMINO).replace('-', '')}
        out = ['-outseq', 'o.aln', '-dendoutfile', 'o.dnd']
        how = i % 4
        if how in (0, 1):
            value, add = spell(rnd, files, name, 'aln', variants[(i // 4 * 2 + how) % len(variants)], 'lst')
            files.update(add)
            args = ['-sequence', value] + (out if rnd.random() < 0.7 else [])
        elif how == 2:
            qualifier, more, filename, text = rnd.choice([
                ('-dendfile', ['-dendreuse'], 'tr.dnd', '(\n%s);\n' % ',\n'.join('%s:0.0%d' % (n, k + 2) for k, n in enumerate(ids))),
                ('-mamatrixfile', ['-matrix', 'o'], 'ma.mat', matrix(rnd, AMINO)),
                ('-pairwisedatafile', ['-pwmatrix', 'o'], 'pw.mat', matrix(rnd, AMINO))])
            variant = DATA_VARIANTS[(i // 4) % len(DATA_VARIANTS)]
            files[filename] = text
            files['sub/r' + filename] = text
            args = ['-sequence', name] + more + [qualifier, data_name(rnd, variant, filename)] + out
        else:
            files['Lst.In'] = name + '\n'
            value = rnd.choice(['@Lst.In', './' + name, name[:-1] + '?', 'fasta::' + name, name + '[2:9]', name])
            args = ['-sequence', value] + rnd.choice([[], ['-onlydend'], ['-outseq', 'o.aln'], ['-dendoutfile', 'o.dnd']])
        if rnd.random() < 0.05:
            args += ['-nofatal']
        jobs.append(('emma', args, files))
    return jobs


# ---------------------------------------------------------------- an ACD file that lacks an item the program reads, or gives it another type (R15-12v)

# the programs without a template above (their ACD files are replaced by the synthetic ones)
EXTRA = {
    'aligncopypair': ('aln', S('-sequences') + ['-outfile', 'o.al']),
    'dbtell': (None, ['-database', 'mydb', '-outfile', 'o.db']),
    'dotmatcher': ('dna', ['-asequence', '{S}', '-bsequence', '{T}', '-graph', 'data'], 'dna'),
    'dotpath': ('dna', ['-asequence', '{S}', '-bsequence', '{T}', '-wordsize', '4', '-graph', 'data'], 'dna'),
    'dottup': ('dna', ['-asequence', '{S}', '-bsequence', '{T}', '-wordsize', '4', '-graph', 'data'], 'dna'),
    'drfinddata': (None, ['-query', 'EDAM', '-outfile', 'o.dr']),
    'emma': ('dna', S('-sequence') + ['-outseq', 'o.aln', '-dendoutfile', 'o.dnd']),
    'makenucseq': (None, ['-codonfile', 'my.cut', '-length', '30', '-amount', '2', '-outseq', 'o.fa'], None, {'my.cut': codon_usage}),
    'makeprotseq': (None, ['-length', '30', '-amount', '2', '-outseq', 'o.fa']),
    'maskambigprot': ('prot', S('-sequence') + ['-outseq', 'o.fa']),
    'newseq': (None, ['-name', 'nn', '-description', 'd', '-sequence', 'ACGTAC', '-type', 'n', '-outseq', 'o.fa']),
    'noreturn': ('dna', ['-infile', '{S}', '-outfile', 'o.t']),
    'nospace': ('dna', ['-infile', '{S}', '-outfile', 'o.t']),
    'notab': ('dna', ['-infile', '{S}', '-outfile', 'o.t']),
    'trimspace': ('dna', ['-infile', '{S}', '-outfile', 'o.t']),
    'patmatmotifs': ('prot', S('-sequence') + ['-outfile', 'o.pm']),
    'plotcon': ('aln', S('-sequences') + ['-graph', 'data', '-winsize', '4']),
    'plotorf': ('dna', S('-sequence') + ['-graph', 'data']),
    'polydot': ('aln', S('-sequences') + ['-wordsize', '4', '-graph', 'data']),
    'prettyplot': ('aln', S('-sequences') + ['-graph', 'data']),
    'prophet': ('dna', ['-sequence', '{S}', '-infile', 'pm.dat', '-gapopen', '10', '-gapextend', '0.5', '-outfile', 'o.al'], None, {'pm.dat': MATRIX}),
    'prosextract': (None, ['-prositedir', 'pro'], None, {'pro/prosite.dat': 'CC   none\n'}),
    'showdb': (None, ['-outfile', 'o.sd']),
    'tcode': ('dna', S('-sequence') + ['-outfile', 'o.tc', '-datafile', 'tc.dat'], None, {'tc.dat': testcode}),
    'yank': ('dna', S('-sequence') + ['-outfile', 'o.yk']),
}

READS_TABLE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'src', 'Seqeron', 'Algorithms', 'Seqeron.Genomics.Emboss.SequenceFormats', 'EmbossProgramReads.g.cs')

# the type a changed item gets
OTHER_TYPE = {'boolean': ['toggle', 'string', 'integer'], 'toggle': ['boolean', 'string'], 'integer': ['float', 'string'], 'float': ['integer', 'string'], 'string': ['integer', 'float'], 'matrixf': ['matrix'],
              'matrix': ['matrixf'], 'sequence': ['seqall', 'seqset'], 'seqall': ['sequence', 'seqsetall'], 'seqset': ['seqsetall', 'seqall'], 'seqsetall': ['seqset'], 'infile': ['datafile', 'string'],
              'datafile': ['infile'], 'outfile': ['report', 'align'], 'report': ['outfile'], 'align': ['outfile'], 'list': ['select', 'string'], 'seqoutall': ['seqout', 'seqoutset'], 'seqout': ['seqoutall'],
              'seqoutset': ['seqoutall'], 'graph': ['xygraph'], 'xygraph': ['graph'], 'featout': ['outfile'], 'range': ['string'], 'pattern': ['string', 'regexp'], 'regexp': ['pattern'], 'array': ['string'],
              'codon': ['datafile'], 'features': ['infile']}


def reads():
    """program -> [(name of the item, type)] of the table of the port (made from the program sources by generate_emboss_program_reads.py)"""
    with open(READS_TABLE, encoding='utf-8') as fh:
        table = re.findall(r'\["(\w+)"\] = "([^"]*)"', fh.read())
    return {p: [tuple(r.split(':')[:2]) for r in v.split()] for p, v in table}


def missing_args(args, name):
    """the arguments without the qualifier of the item (else the command line already refuses it)"""
    out, i = [], 0
    token = name.rstrip('0123456789')
    while i < len(args):
        if args[i] in ('-' + name, '-' + token):
            i += 2
        else:
            out.append(args[i])
            i += 1
    return out


def missing_jobs(count, seed, emma):
    import emboss_acd_synth as A
    table = reads()
    templates = dict(PROGRAMS)
    templates.update(EXTRA)
    programs = ['emma'] if emma else sorted(p for p in table if p != 'emma')
    jobs = []
    for i in range(count):
        rnd = random.Random(seed * 100000 + i)
        prog = programs[i % len(programs)]
        p = templates[prog]
        kind, args, other, extra = p[0], p[1], p[2] if len(p) > 2 else None, p[3] if len(p) > 3 else {}
        files = {}
        first = second = ''
        if kind:
            first = 'in' + SUFFIX.get(kind, '.fa')
            files[first] = KIND[kind](rnd)
        if other:
            second = 'b' + SUFFIX.get(other, '.fa')
            files[second] = KIND[other](rnd, ('qa', 'qb', 'qc')[:len(IDS[other])])
        for name, text in extra.items():
            files[name] = text(rnd) if callable(text) else text
        args = [first if a == '{S}' else second if a == '{T}' else a for a in args]
        items = [r for r in table[prog] if r[0] != 'sequence' or rnd.random() < 0.6]          # (the sequence inputs are a small part)
        what = rnd.choice(['miss'] * 12 + ['two'] + ['type'] * 4 + ['variable', 'other', 'other'])
        name, type_ = rnd.choice(items or table[prog])
        token = name.rstrip('0123456789')
        second_name = rnd.choice(table[prog])[0].rstrip('0123456789')

        def mutate(r, entries, what=what, token=token, type_=type_, second_name=second_name):
            item = lambda e: e['kind'] not in ('application', 'section', 'endsection', 'variable', 'relations')
            if what == 'other':
                others = [e['name'] for e in entries if item(e) and e['name'] not in {n.rstrip('0123456789') for n, _ in table[prog]}]
                if not others:
                    return entries
                gone = r.choice(others)
                return [e for e in entries if not (item(e) and e['name'] == gone)]
            if what in ('miss', 'two'):
                gone = {token} if what == 'miss' else {token, second_name}
                return [e for e in entries if not (item(e) and e['name'] in gone)]
            if what == 'variable':
                return [({'kind': 'variable', 'name': e['name'], 'attrs': [], 'value': '3'} if item(e) and e['name'] == token else e) for e in entries]
            new = r.choice(OTHER_TYPE.get(type_, ['string']))
            return [(dict(e, kind=new) if item(e) and e['name'] == token else e) for e in entries]

        acd = A.synth(rnd, prog, mutate=mutate)[0]
        files.update(acd)
        if what in ('miss', 'two', 'variable') and rnd.random() < 0.85:
            args = missing_args(args, name)
        if rnd.random() < 0.06:
            args = args + [rnd.choice(['-nodie', '-nowarning', '-noerror', '-nofatal', '-options', '-filter'])]
        jobs.append((prog, args, files))
    return jobs


# ---------------------------------------------------------------- an ACD file that the library cannot read (the messages of acdParse and the lines they name)


def spoil(r, text):
    """The text of an ACD file with one or two faults of syntax at a random place."""
    for _ in range(r.choice([1, 1, 1, 2])):
        lines = text.split('\n')
        first = next((i for i, line in enumerate(lines) if line.startswith('application')), None)
        starts = [] if first is None else [i for i, line in enumerate(lines) if re.match(r'[a-z]+:', line) and i > first]
        if not starts:                                            # (the first fault left no statement to spoil)
            break
        at = r.choice(starts)
        what = r.choice(['colon', 'colon', 'bracket', 'bracket', 'attribute', 'attribute', 'endsection', 'noend', 'again', 'type', 'relation', 'quote', 'word', 'rename', 'double', 'application', 'front', 'cut', 'variable',
                         'name', 'nosection'])
        if what == 'colon':
            places = [m.start() for m in re.finditer(r':', text) if m.start() > text.index('application')]
            i = r.choice(places)
            text = text[:i] + r.choice(['', ' ', ' :', '::']) + text[i + 1:]
            continue
        if what == 'bracket':
            places = [m.start() for m in re.finditer(r'[\[\]]', text)]
            if not places:
                continue
            i = r.choice(places)
            text = text[:i] + r.choice(['', '', text[i] + text[i], ']' if text[i] == '[' else '[']) + text[i + 1:]
            continue
        if what == 'attribute':
            places = [m.start() for m in re.finditer(r'\]', text)]
            if not places:
                continue
            i = r.choice(places)
            text = text[:i] + r.choice([' nosuchattr: "1"', ' \n default: "1"\n default: "2" ', ' information "x" ', ' : "x" ', ' "x" ', ' def: "1" ', ' p: "Y" ', ' nullok: ', ' o: "1" ']) + text[i:]
            continue
        if what == 'endsection':
            lines.insert(at, r.choice(['endsection: nothing', 'endsection: input', 'endsection: output', 'endsection', 'endsection:']))
        elif what == 'noend':
            ends = [i for i, line in enumerate(lines) if line.startswith('endsection')]
            if ends:
                del lines[r.choice(ends)]
        elif what == 'again':
            block = next((i for i in range(at + 1, len(lines)) if lines[i] == '' or re.match(r'[a-z]+:', lines[i])), len(lines))
            lines[at:at] = lines[at:block]
        elif what == 'type':
            lines[at] = re.sub(r'^[a-z]+', lambda m: r.choice(['nosuchtype', m.group(0)[:2], m.group(0)[:4], 's', 'se', m.group(0).upper()]), lines[at])
        elif what == 'relation':
            lines.insert(at, r.choice(['relations: x [ ]', 'relation: x [ ]', 'rel: x "1"']))
        elif what == 'quote':
            places = [m.start() for m in re.finditer('"', text)]
            if not places:
                continue
            i = r.choice(places)
            text = text[:i] + r.choice(['', "'", '""']) + text[i + 1:]
            continue
        elif what == 'word':
            lines.insert(at, r.choice(['foo', 'foo bar', ':x: 1', 'x:y', 'integer', 'string:', '[', ']', 'variable: v']))
        elif what == 'rename':
            ends = [i for i, line in enumerate(lines) if line.startswith('endsection')]
            if ends:
                i = r.choice(ends)
                lines[i] = 'endsection: ' + r.choice(['nothing', 'input', 'advanced', 'output', 'required'])
        elif what == 'double':
            names = re.findall(r'^[a-z]+: ([a-z0-9]+)', text, re.M)
            lines.insert(at, r.choice(['string: %s [ default: "1" ]', 'integer:\n %s [\n ]', 'variable: %s "1"', 'section:\n %s [ ]']) % r.choice(names))
        elif what == 'application':
            lines.insert(at, r.choice(['application: seqret [ ]', 'application:\n x [ ]']))
        elif what == 'front':
            lines.insert(first, r.choice(['string: a [ ]', 'x', 'endsection: a', 'variable: v "1"', 'section: a [ ]', '\n\nfoo', 'application', 'application :']))
        elif what == 'cut':
            text = text[:r.randrange(text.index('application') + 1, len(text))]
            continue
        elif what == 'variable':
            lines.insert(r.choice([at, len(lines)]), r.choice(['variable: v', 'variable: v "1', 'variable:\n', 'variable: v "$(nothing)"', 'variable: acdprotein "1"']))
        elif what == 'name':
            lines[at] = re.sub(r'^([a-z]+: )[a-z0-9]+', lambda m: m.group(1) + r.choice(['a-b', 'a_b', '1a', 'a.b', '', '"a"', 'auto', 'help', 'sbegin', 'sequence_1', 'bseq']), lines[at])
        else:
            lines[at] = re.sub(r'^section', r.choice(['sec', 'sect', 'Section']), lines[at])
        text = '\n'.join(lines)
    return text


def parse_jobs(count, seed):
    import emboss_acd_synth as A
    table = reads()
    templates = dict(PROGRAMS)
    templates.update(EXTRA)
    programs = sorted(p for p in table if p != 'emma')
    jobs = []
    for i in range(count):
        rnd = random.Random(seed * 100000 + i)
        prog = programs[i % len(programs)]
        acd = A.synth(rnd, prog)[0]
        name = 'acd/%s.acd' % prog
        acd[name] = spoil(rnd, acd[name])
        jobs.append((prog, [], acd))
    return jobs


# ---------------------------------------------------------------- a graph output that has the name of an input

GRAPH_PROGRAMS = {
    'dotmatcher': ('dna', ['-asequence', '{S}', '-bsequence', '{T}']),
    'dottup': ('dna', ['-asequence', '{S}', '-bsequence', '{T}', '-wordsize', '4']),
    'dotpath': ('dna', ['-asequence', '{S}', '-bsequence', '{T}', '-wordsize', '4']),
    'polydot': ('aln', ['-sequences', '{S}', '-wordsize', '4']),
    'plotcon': ('aln', ['-sequences', '{S}']),
    'prettyplot': ('aln', ['-sequences', '{S}']),
    'plotorf': ('dna', ['-sequence', '{S}']),
}
# device -> the names of the file it writes for the base name of -goutfile
DEVICES = {'data': ['{}1.dat', '{}.dat', '{}2.dat'], 'cps': ['{}.ps'], 'ps': ['{}.ps'], 'svg': ['{}.svg'], 'png': ['{}.1.png', '{}.png', '{}.2.png'], 'meta': ['{}.meta'], 'hpgl': ['{}.hpgl'], 'xfig': ['{}.fig']}


def graph_jobs(count, seed):
    jobs = []
    for i in range(count):
        rnd = random.Random(seed * 100000 + i)
        prog = sorted(GRAPH_PROGRAMS)[i % len(GRAPH_PROGRAMS)]
        kind, args = GRAPH_PROGRAMS[prog]
        device = rnd.choice(sorted(DEVICES))
        base = rnd.choice(['a', 'out', prog, 'dotplot', 'x', 'sub/g'])
        name = rnd.choice(DEVICES[device]).format(base)
        files = {name: KIND[kind](rnd), 'b.fa': KIND[kind](rnd)}
        if base.startswith('sub/'):
            files['sub/keep.txt'] = 'x\n'
        target = rnd.choice(['{S}', '{S}', '{T}'] if '{T}' in args else ['{S}'])
        args = [(name if a == target else 'b.fa' if a in ('{S}', '{T}') else a) for a in args]
        args += ['-graph', device, '-goutfile', base]
        if rnd.random() < 0.1:
            args += rnd.choice([['-sformat1', 'fasta'], ['-nofatal'], ['-gtitle', 't']])
        jobs.append((prog, args, files))
    return jobs


# ---------------------------------------------------------------- running

# the programs that read the PROSITE files of the data directory of the installation (prosextract writes there)
DATA_WRITERS = ('patmatmotifs', 'prosextract')
# showorf reads the byte in front of a heap block (the size field of the chunk header, always 0): the read ends its loop as a NUL does and is tolerated, as the generators of the report programs do
BYTE_IN_FRONT = ('showorf',)

def run_job(job):
    index, seed, prog, args, files, *reply = job                  # (reply: a prompted run, the standard input holds the replies)
    stdin = reply[0] if reply else None
    for a in args:
        value = a.split('::', 1)[-1].lstrip('@').split('[')[0].split(':')[0]
        if not one_match(files, value):
            return None
    for text in files.values():
        if len(text) < 200 and not text.startswith('>') and not all(one_match(files, line.split('::', 1)[-1].split('[')[0].split(':')[0]) for line in text.split('\n')):
            return None
    with tempfile.TemporaryDirectory() as d:
        work = os.path.join(d, 'w')
        os.mkdir(work)
        shim = L.clock_shim(d)
        r = random.Random(seed * 1000003 + index)
        epoch, pid = r.randint(978307200, 2051222400), r.randint(1000, 4000000)
        env = dict(os.environ, LD_PRELOAD=shim, FAKE_EPOCH=str(epoch), FAKE_USEC='0', TZ='UTC')
        if prog == 'emma':
            env['FAKE_PID'] = str(pid)
        if any(f.startswith('acd/') for f in files):
            env['EMBOSS_ACDROOT'] = 'acd/'
        installed = {'cons': 'em_cons'}.get(prog, prog)           # (the Debian package renames cons)
        edata = prog in DATA_WRITERS                              # a data directory of the row: nothing of the installation is read or written
        if edata:
            os.makedirs(os.path.join(d, 'vgdata', 'PROSITE'))
            env['EMBOSS_DATA'] = os.path.join(d, 'vgdata') + '/'
        runs = [L.run(installed, args, files, work, env=env, auto=stdin is None, edata=edata, stdin_text=stdin) for _ in range(2)]
        if runs[0] != runs[1]:
            return None
        rc, o, e, outfiles, hang = runs[0]
        if len(o) + len(e) + sum(map(len, outfiles.values())) > 60000:
            return None
        if rc >= 0 and not hang and L.valgrind_bad(installed, args, files, work, env=env, auto=stdin is None, tolerate_underflow=prog in BYTE_IN_FRONT, stdin_text=stdin):
            rc = -11
        if hang:
            return None
        if rc < 0:
            o, e, outfiles = '', '', {}
        row = {'prog': prog, 'args': args, 'files': files, 'rc': rc, 'out': o, 'err': e, 'outfiles': outfiles, 'hang': hang, 'epoch': epoch, 'usec': 0}
        if prog == 'emma':
            row['pid'] = pid
        if edata:
            row['edata'] = True
        if stdin is not None:
            row['auto'], row['stdin'] = False, stdin
        return row


MODES = {'inputs': (input_jobs, 900, 20261225), 'data': (data_jobs, 800, 20261226), 'outputs': (output_jobs, 700, 20261227), 'emma': (emma_jobs, 260, 20261228),
         'missing': (lambda count, seed: missing_jobs(count, seed, False), 510, 20261230), 'missingemma': (lambda count, seed: missing_jobs(count, seed, True), 230, 20261231), 'graphin': (graph_jobs, 230, 20261232), 'parse': (parse_jobs, 320, 20261233)}


# ---------------------------------------------------------------- regexp items in the ACD files of every program (R15-12t4)

# the programs of the port (their ACD files are replaced by the synthetic ones; the run stops at the last prompt)
EVERY_PROGRAM = sorted(set(PROGRAMS) | {'aligncopypair', 'biosed', 'drfinddata', 'dbtell', 'showdb', 'newseq', 'makenucseq', 'makeprotseq', 'trimspace', 'nospace', 'notab', 'noreturn', 'emma', 'plotcon', 'prettyplot',
                                        'prophet', 'dotmatcher', 'dottup', 'dotpath', 'polydot', 'patmatmotifs', 'prosextract', 'plotorf', 'wordfinder'} - {'biosed'})


def run_regexp(out, count, seed):
    import generate_emboss_prog_wp112z_oracle as Z
    Z.EVERY_REGEXP = True

    def gen(rnd, i, gdir):
        prog = EVERY_PROGRAM[i % len(EVERY_PROGRAM)]
        saved = Z.PROGRAMS
        Z.PROGRAMS = [prog]
        try:
            while True:
                args, files, extra = Z.gen(rnd, i, gdir)
                if any(line.startswith('regexp:') for line in files['acd/%s.acd' % prog].split('\n')):
                    return args, files, extra
        finally:
            Z.PROGRAMS = saved

    sys.argv = [sys.argv[0], out, str(count), str(seed)]
    L.main(EVERY_PROGRAM[0], gen, count, seed)
    Z.drop_counter_addresses(out)
    split_emma(out)


def split_emma(out):
    """The rows of emma (the program of the progressive alignment assembly, run by the tests of that assembly) are moved from the set to emma-<out>."""
    with gzip.open(out, 'rt', encoding='utf-8') as z:
        lines = z.readlines()
    directory, name = os.path.split(out)
    for path, emma in ((out, False), (os.path.join(directory, 'emma-' + name), True)):
        with open(path, 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as z:
            z.write(''.join(line for line in lines if (json.loads(line)['prog'] == 'emma') == emma).encode('utf-8'))


def main():
    out = sys.argv[1]
    if os.path.isabs(out) or '..' in out.replace('\\', '/').split('/') or out.startswith('~'):
        raise SystemExit('refused: the output path must be relative to the work directory (no absolute path, no .., no ~)')
    if sys.argv[2] == 'regexp':
        run_regexp(out, int(sys.argv[3]) if len(sys.argv) > 3 else 420, int(sys.argv[4]) if len(sys.argv) > 4 else 20261229)
        return
    make, count, seed = MODES[sys.argv[2]]
    count = int(sys.argv[3]) if len(sys.argv) > 3 else count
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else seed
    jobs = [(i, seed, *job) for i, job in enumerate(make(count, seed))]
    with multiprocessing.Pool(os.cpu_count() or 1) as pool:
        rows = [r for r in pool.map(run_job, jobs, chunksize=1) if r]
    with open(out, 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as z:
        for i, row in enumerate(rows):
            z.write((json.dumps(dict(id=i, **row), ensure_ascii=True) + '\n').encode('utf-8'))
    print('%d rows of %d runs; rc %s' % (len(rows), len(jobs), sorted(collections.Counter(r['rc'] for r in rows).items())))
    print(sorted(collections.Counter(r['prog'] for r in rows).items()))


if __name__ == '__main__':
    main()
