#!/usr/bin/env python3
"""B09 WP112y2: the oracle rows of the data inputs of an edited ACD file (the ACD types that no ported program declares), the groups acddata_<family>.y2
(tree, distances, frequencies, discretestates, properties: read by acdSet... itself) and acdquery_<family>.y2 (assembly, obo, refseq, resource, taxon,
text, url, variation, xml: read through a query - a file, a list file, a database of the configuration file of the run or of the installation);
of the attributes of an edited ACD file (acdquals_<family>.y2: attributes the library does not know or cannot tell apart, the attributes and the
qualifiers of the application) and of runs that name one file twice (acdfiles_all.y2: two outputs, or an input and an output).

A row runs a ported program with a SYNTHETIC ACD file of its own (emboss_acd_synth.py: invented prose; no third-party ACD text is committed) into which the generator puts an input of data in front of the first sequence
input (its value names the outputs: acdInFileSave), a string item whose default shows the value and the calculated attributes of the data ($(zzdata), $(zzdata.treecount) ...) and, sometimes, an item that ends the run
while the items are set. The files of the data are invented here: valid ones, broken ones, empty ones.

    python3 -I generate_emboss_prog_wp112y2_oracle.py acddata|acdquery|acdquals <family> <out.jsonl.gz> [rows] [seed]
    python3 -I generate_emboss_prog_wp112y2_oracle.py acdfiles all <out.jsonl.gz> [rows of a program and way] [seed]

The rows of acdfiles are made from the committed rows of the programs (their inputs and options) with the output qualifiers changed, and from long invented
inputs and outputs (longer than the 4096 bytes of a stdio buffer). Left out: -help and -noauto (the text of the installed ACD file, owner decision O-15),
runs that differ between two calls (random programs, emma's temporary names) and a program that reads back its own report, alignment or text (B09 WP112y2,
Leftover).

Needs the installed programs of EMBOSS 6.6.0 (dbxobo, dbxresource, dbxtax build the indexes of the invented databases) and valgrind.
"""
import glob
import gzip
import json
import os
import random
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import zlib

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import emboss_acd_synth as A  # noqa: E402
import generate_emboss_prog_wp112u_oracle as U  # noqa: E402
import generate_emboss_prog_wp112y_oracle as Y  # noqa: E402

# the address of the heap that acdDelPhyloFreq prints differs between runs: the port writes this text
ADDRESS = re.compile(r"acdDelPhyloFreq '[1-9a-f][0-9a-f]*'")


def mask(text):
    return ADDRESS.sub("acdDelPhyloFreq 'ffffffff'", text)


def eol(rnd, text):
    """a file as a user may write it: CR LF, no last newline, blank lines"""
    r = rnd.random()
    if r < 0.08:
        text = text.replace('\n', '\r\n')
    elif r < 0.14:
        text = text.rstrip('\n')
    elif r < 0.2:
        text = '\n' + text
    elif r < 0.26:
        text = text + '\n\n'
    return text


def name10(rnd):
    n = rnd.choice(['Alpha', 'Beta', 'gamma_1', 'D', 'Epsilon99X', 'A very long name', 'Zed two', 'o.t', 'k9'])
    return n


def newick(rnd, depth=0):
    if depth > 2 or rnd.random() < 0.3:
        leaf = rnd.choice(['a', 'b', 'c', 'Human', 'x_1', ''])
        return leaf + (':%s' % rnd.choice(['1', '0.5', '12.', 'x']) if rnd.random() < 0.2 else '')
    return '(' + ','.join(newick(rnd, depth + 1) for _ in range(rnd.choice([2, 2, 2, 3, 4]))) + ')'


def tree_file(rnd):
    n = rnd.choice([1, 1, 1, 2, 3, 0])
    trees = []
    for _ in range(n):
        t = '(' + newick(rnd, 1) + ',' + newick(rnd, 1) + ')' + rnd.choice([';', ';', ';', ';', ''])
        if rnd.random() < 0.3:
            k = rnd.randrange(len(t))
            t = t[:k] + rnd.choice(['\n', ' ', ' \n  ']) + t[k:]
        trees.append(t)
    text = ''.join(t + '\n' for t in trees)
    if rnd.random() < 0.3:
        text = rnd.choice([str(n), str(n + 1), str(max(0, n - 1)), ' %d' % n, '-2', '0', '+1']) + '\n' + text
    if rnd.random() < 0.05:
        text = rnd.choice(['', '\n', 'no tree here\n', ';\n', 'a;b;\n', '3\n'])
    return eol(rnd, text)


def number(rnd, missing):
    return rnd.choice(['0.5', '1', '2.25', '0', '10.', '3'] + (['-1', '-0.5', '-0'] if rnd.random() < (0.3 if missing else 0.05) else []))


def distance_matrix(rnd, count, kind, missing):
    out = ' %d\n' % count if rnd.random() < 0.9 else rnd.choice(['%d\n' % count, '  %d  \n' % count, 'x %d\n' % count, '%d %d\n' % (count, count), '%dx\n' % count])
    for i in range(count):
        width = {'square': count, 'lower': i, 'upper': count - i - 1}[kind]
        if rnd.random() < 0.08:
            width = max(0, width + rnd.choice([-1, 1, 2]))
        values = []
        for _ in range(width):
            v = number(rnd, missing)
            if rnd.random() < 0.12:
                v += ' ' + rnd.choice(['1', '2', '7', '0' if rnd.random() < 0.4 else '3'])
            values.append(v)
        line = '%-10s' % name10(rnd)[:10]
        if rnd.random() < 0.08:
            line = name10(rnd) + ' '
        per = rnd.choice([100, 100, 100, 2, 3])
        parts = ['  '.join(values[j:j + per]) for j in range(0, max(1, len(values)), per)]
        out += line + parts[0] + '\n' + ''.join('          ' + p + '\n' for p in parts[1:])
    return out


def distances_file(rnd):
    count = rnd.choice([2, 3, 3, 4, 5, 1])
    kind = rnd.choice(['square', 'lower', 'upper'])
    missing = rnd.random() < 0.3
    text = distance_matrix(rnd, count, kind, missing)
    if rnd.random() < 0.2:
        text += distance_matrix(rnd, count if rnd.random() < 0.8 else count + 1, kind, missing)
    r = rnd.random()
    if r < 0.05:
        text = rnd.choice(['-1\n', 'abc\n', '-7\nA 1\n', '2\n'])
    elif r < 0.12:
        lines = text.split('\n')
        text = '\n'.join(lines[:rnd.randrange(1, len(lines))]) + '\n'
    return eol(rnd, text)


def frequencies_file(rnd):
    count = rnd.choice([2, 2, 3, 1, 4])
    loci = rnd.choice([1, 2, 2, 3])
    head = ' %d %d\n' % (count, loci) if rnd.random() < 0.92 else rnd.choice(['%d\n' % count, '0 %d\n' % loci, 'x y\n', '%d %d extra\n' % (count, loci), '%d %d' % (count, loci), ''])
    r = rnd.random()
    out = head
    if r < 0.45:
        alleles = [rnd.choice([2, 2, 3, 1]) for _ in range(loci)]
        row = list(alleles)
        if rnd.random() < 0.08:
            row = row[:-1] if rnd.random() < 0.5 else row + [2]
        out += ' '.join(map(str, row)) + '\n'
        total = sum(alleles)
        full = rnd.random() < 0.6
        width = total if full else total - loci
        for _ in range(count if rnd.random() < 0.9 else count + rnd.choice([-1, 1])):
            w = width if rnd.random() < 0.9 else max(0, width + rnd.choice([-1, 1]))
            out += '%-10s%s\n' % (name10(rnd)[:10], ' '.join(rnd.choice(['0.5', '0.25', '1', '0']) for _ in range(w)))
    elif r < 0.75:
        for _ in range(count if rnd.random() < 0.9 else count + rnd.choice([-1, 1])):
            w = loci if rnd.random() < 0.9 else max(0, loci + rnd.choice([-1, 1]))
            out += '%-10s%s\n' % (name10(rnd)[:10], ' '.join(rnd.choice(['0.5', '-1.25', '12', '3.']) for _ in range(w)))
    else:
        for _ in range(count if rnd.random() < 0.9 else count + 1):
            individuals = rnd.choice([1, 2, 3]) if loci == 1 else 1
            out += '%-10s %d\n' % (name10(rnd)[:10], individuals)
            for _ in range(individuals):
                w = loci if rnd.random() < 0.92 else max(0, loci + rnd.choice([-1, 1]))
                out += ' '.join(rnd.choice(['0.5', '-1.25', '12', '3.']) for _ in range(w)) + '\n'
    return eol(rnd, out)


def states_file(rnd, chars):
    species = rnd.choice([1, 2, 2, 3, 4])
    length = rnd.choice([1, 5, 5, 12, 20])
    head = '  %d %d%s\n' % (species, length, rnd.choice(['', '', '', '  1', ' 3'])) if rnd.random() < 0.92 else rnd.choice(['%d %d\n' % (species, length), ' %d\n' % species, ' x %d\n' % length, ' 0 4\n'])
    alphabet = chars.replace('[', '').replace(']', '') if chars and '-' not in chars else '01?'
    out = head
    for _ in range(species if rnd.random() < 0.9 else species + rnd.choice([-1, 1])):
        n = length if rnd.random() < 0.9 else max(0, length + rnd.choice([-1, 1, 3]))
        s = ''.join(rnd.choice(alphabet) if rnd.random() > 0.04 else rnd.choice('xz!2') for _ in range(n))
        if rnd.random() < 0.3 and n > 3:
            s = s[:2] + ' ' + s[2:]
        per = rnd.choice([100, 100, 7])
        parts = [s[j:j + per] for j in range(0, max(1, len(s)), per)]
        first = '%-10s' % name10(rnd)[:10] + (' ' if rnd.random() < 0.3 else '')
        if rnd.random() < 0.05:
            first = 'ab '
        out += first + parts[0] + '\n' + ''.join(p + '\n' for p in parts[1:])
    return eol(rnd, out)


def properties_file(rnd, length, size, chars):
    alphabet = chars if chars and '-' not in chars and '[' not in chars else '01AB'
    sets = size if size > 0 else rnd.choice([1, 2, 0])
    out = ''
    for _ in range(sets if rnd.random() < 0.85 else max(0, sets + rnd.choice([-1, 1]))):
        n = length if rnd.random() < 0.85 else max(0, length + rnd.choice([-1, 2]))
        s = ''.join(rnd.choice(alphabet) for _ in range(n))
        if rnd.random() < 0.4 and n > 1:
            k = rnd.randrange(1, n)
            s = s[:k] + rnd.choice([' ', '\n']) + s[k:]
        out += (s.lower() if rnd.random() < 0.2 else s) + '\n'
    return eol(rnd, out)


CALC = {'tree': ['treecount', 'speciescount', 'haslengths'], 'distances': ['distancecount', 'distancesize', 'replicates', 'hasmissing'],
        'frequencies': ['freqlength', 'freqsize', 'freqloci', 'freqgenedata', 'freqcontinuous', 'freqwithin'],
        'discretestates': ['discretelength', 'discretesize', 'discretecount'], 'properties': ['propertylength', 'propertysize']}
MISSING = {'tree': 'Input file', 'distances': 'Distances file'}


def data_item(rnd, t):
    """the attributes of the data input and the text of its file (None: the value is no file name)"""
    attrs = [('standard' if rnd.random() < 0.85 else 'additional', 'Y')]
    if rnd.random() < 0.3:
        attrs.append(('nullok', 'Y'))
    value, text = None, None
    if t == 'tree':
        if rnd.random() < 0.3:
            attrs.append(('size', rnd.choice(['1', '2', '3'])))
        text = tree_file(rnd)
    elif t == 'distances':
        if rnd.random() < 0.25:
            attrs.append(('size', rnd.choice(['2', '3', '4'])))
        if rnd.random() < 0.3:
            attrs.append(('missval', rnd.choice(['Y', 'N'])))
        text = distances_file(rnd)
    elif t == 'frequencies':
        if rnd.random() < 0.15:
            attrs.append(('continuous', 'Y'))
        if rnd.random() < 0.15:
            attrs.append(('genedata', 'Y'))
        if rnd.random() < 0.15:
            attrs.append(('within', rnd.choice(['Y', 'N'])))
        text = frequencies_file(rnd)
    elif t == 'discretestates':
        chars = rnd.choice(['', '', '01', '01?P B', 'ACGT', '0-9', '01[]'])
        if chars:
            attrs.append(('characters', chars))
        if rnd.random() < 0.2:
            attrs.append(('length', rnd.choice(['1', '5'])))
        text = states_file(rnd, chars)
    else:
        length = rnd.choice([0, 3, 5, 8])
        size = rnd.choice([1, 1, 1, 2, 0])
        chars = rnd.choice(['', '', '01', 'AB01', '0-9A-Z'])
        if length:
            attrs.append(('length', str(length)))
        if size != 1:
            attrs.append(('size', str(size)))
        if chars:
            attrs.append(('characters', chars))
        if rnd.random() < 0.3:
            value = ''.join(rnd.choice('01AB') for _ in range(length if rnd.random() < 0.7 else length + 1)) or 'x'
            if rnd.random() < 0.1:
                value = rnd.choice(['ab!', '0,1', 'no such', 'AB'])
        else:
            text = properties_file(rnd, length, size, chars)
    return attrs, value, text


def base_name(rnd):
    return rnd.choice(['d.dat', 'My.Data.txt', 'Upper_Case', 'sub/In.Two.phy', 'noext', 'a.b.c', 'Data-1.tre', '.hidden'])


PROGRAMS = {'sequenceformats': ['seqret', 'seqret', 'infoseq', 'revseq'], 'pairwise': ['needle', 'water'], 'motifs': ['fuzznuc']}


# ---- the data types that are read through a query -----------------------------------------------------------------------------------------------

QUERY_TYPES = ['assembly', 'obo', 'refseq', 'resource', 'taxon', 'text', 'url', 'variation', 'xml']
FIELDS = ['id', 'acc', 'nam', 'des', 'isa', 'ns', 'key', 'sv', 'org', 'tax', 'zz']


def word(rnd):
    return rnd.choice(['alpha', 'beta', 'gamma', 'delta', 'Alpha', 'x1', 'two words', 'a_b', 'q', 'Zed', 'mu;nu'])


def obo_file(rnd):
    ids = ['AB:%04d' % rnd.randrange(1, 9) for _ in range(rnd.choice([0, 1, 1, 2, 3]))]
    lines = []
    if rnd.random() < 0.7:
        lines += rnd.choice([['format-version: 1.2'], ['format-version: 1.2', 'date: 01:01:2020 10:00', 'remark: a ! b'], ['junk']])
    for i in ids:
        lines += [''] if rnd.random() < 0.8 else []
        lines.append(rnd.choice(['[Term]'] * 9 + ['[Typedef]']))
        tags = ['id: %s' % i, 'name: %s' % word(rnd)]
        for _ in range(rnd.randrange(0, 5)):
            tags.append(rnd.choice(['def: "%s." [x:%s]' % (word(rnd), word(rnd)), 'comment: %s' % word(rnd), 'alt_id: AB:%04d' % rnd.randrange(9), 'namespace: ns%d' % rnd.randrange(3),
                                    'is_a: AB:0001 ! alpha', 'synonym: "%s" EXACT []' % word(rnd), 'is_obsolete: true', 'xref: a:b {c="d"}', 'subset: s', 'relationship: part_of AB:0002',
                                    'name: %s {x="y"} ! note' % word(rnd), 'def: "%s' % word(rnd), 'def: none', 'name: a\\', 'comment: x \\! y ! z', 'id:  %s z ' % i, 'name:', 'tag', 'unknown: 1']))
        rnd.shuffle(tags) if rnd.random() < 0.3 else None
        lines += tags
    if rnd.random() < 0.05:
        lines = rnd.choice([[], [''], ['[Term]'], ['[Term]', 'id: AB:0001'], ['[Term]', '', 'x']])
    return eol(rnd, ''.join(x + '\n' for x in lines)), ids or ['AB:0001']


def drcat_file(rnd):
    ids = ['db%d' % rnd.randrange(1, 9) for _ in range(rnd.choice([0, 1, 1, 2, 3]))]
    out = rnd.choice(['', '', '# head\n', 'junk\n\n'])
    for i in ids:
        out += rnd.choice(['ID      %s\n' % i] * 8 + ['ID      %s more\n' % i, 'ID %s\n' % i])
        for tag in rnd.sample(['IDalt   alt1', 'Acc     DB-%04d' % rnd.randrange(9), 'Name    %s' % word(rnd), 'Desc    %s' % word(rnd), 'URL     http://x.invalid/', 'Cat     c',
                               'Taxon   1 | all', 'EDAMtpc 0003 | x', 'Xref    SP_explicit | x', 'Query   Data {id} | HTML | 2331 | http://x.invalid/?q=%s1', 'ID      again', 'Bad'], rnd.randrange(0, 6)):
            out += tag + '\n'
        out += rnd.choice(['\n', '\n', '\n', ''])
    return eol(rnd, out), ids or ['db1']


def taxon_file(rnd):
    ids = [str(rnd.choice([1, 2, 9606, 7])) for _ in range(rnd.choice([1, 1, 2]))]
    out = ''
    for i in ids:
        for _ in range(rnd.choice([1, 1, 2, 3])):
            out += rnd.choice(['%s\t|\t%s\t|\t\t|\tscientific name\t|\n' % (i, word(rnd)), '%s\t|\t1\t|\tspecies\t|\t\t|\t8\t|\t0\t|\t1\t|\t0\t|\t0\t|\t0\t|\t0\t|\t0\t|\t\t|\n' % i,
                               ' %s |x\n' % i, '%s\n' % i])
    if rnd.random() < 0.1:
        out = rnd.choice(['', '\n', '|\n', 'x\n', '\n\n%s|a|\n' % ids[0]])
    return eol(rnd, out), ids


def text_file(rnd):
    out = rnd.choice(['hello\nworld\n', 'ID   X1;\nAC   X1;\n//\n', 'LOCUS     X1 10 bp\nORIGIN\n//\n', 'HEADER    X\nATOM\nEND\n', '[Term]\nid: AB:0001\n\n', 'ID   X1;\nno end\n', '\n\n', '', 'a,b\n1,2\n',
                      '<a/>\n', 'junk\nID   X2;\nx\n//\ny\n'])
    return eol(rnd, out), ['X1']


def xml_file(rnd):
    head = rnd.choice(['', '', '<?xml version="1.0"?>\n', '<?xml version="1.0" encoding="UTF-8"?>\n', '<!DOCTYPE a [<!ENTITY e "v">]>\n'])
    body = rnd.choice(['<a/>', '<a b="1"><c/>t</a>', '<a>&lt;&amp;</a>', '<a>&e;</a>', '<a><b></a></b>', '<a>', '<a x=1/>', '<a/><b/>', 'text', '<a><![CDATA[x]]></a>', '<a><!-- c --></a>',
                       '<r>\n <i id="1">x</i>\n</r>', '<a b="1" b="2"/>', '<a>&q;</a>', '<?pi?><a/>', '<a\n></a >', ''])
    return eol(rnd, head + body + rnd.choice(['\n', '\n', '', '\n\n', 'x\n'])), ['a']


def emblcon_file(rnd):
    ids = ['X%d' % rnd.randrange(1, 4) for _ in range(rnd.choice([1, 1, 2]))]
    out = rnd.choice(['', '', 'WP x\n', '\n', 'junk\n'])
    for i in ids:
        out += rnd.choice(['ID   %s; SV 1; linear; genomic DNA; STD; PRO; 10 BP.\n' % i] * 6 + ['ID   %s Reviewed; 2 PRT; \n' % i, 'ID   %s\n' % i])
        out += rnd.choice(['AC   %s;\n' % i, '']) + rnd.choice(['KW   .\n', 'KW   a.\n', 'KW   a.\n', 'KW   \n', '']) + rnd.choice(['XX\n', ''])
        join = rnd.choice(['join(AB1.1:1..5,gap(3),CD2.1:1..2)', 'join(gap(unk100),complement(AB1.1:1..5),CD2.1:x..2,gap(3))', 'join(AB1.1:2..4)', 'join(gap(2))', 'join(ZZ9.1:1..3,AB1.1:1..20)',
                           'join(complement(CD2.1:2..3))', 'AB1.1:1..3', 'join(AB1.1:5..1)', 'join(AB1:1..3,x)'])
        out += rnd.choice(['CO   %s\n' % join] * 8 + ['CO   %s\nCO   %s\n' % (join[:9], join[9:]), 'EN %s\n' % join, ''])
        out += rnd.choice(['//\n', '//\n', '//\n', 'XX\n', ''])
    return eol(rnd, out), ids


CONTIGS = '>AB1 AB1.1 first\nACGTACGTAC\n>CD2 CD2.1 second\nGGGGCC\n'
VCF_HEAD = '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n'


def vcf_file(rnd):
    version = rnd.choice(['4.1', '4.0', '3.3', '4.1', '4.0', '4.2'])
    out = rnd.choice(['##fileformat=VCFv%s\n' % version] * 9 + [''])
    for _ in range(rnd.randrange(0, 3)):
        out += rnd.choice(['##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n', '##SAMPLE=<ID=S1,Genomes=a,Mixture=1,Description="x;y">\n', '##SAMPLE=<ID=S2,Genomes=a;b,Mixture=1;2,Description=q>\n',
                           '##SAMPLE=S3,Genomes=a,Mixture=1\n', '##contig=<ID=c1>\n', '##x\n'])
    out += rnd.choice([VCF_HEAD] * 8 + ['', '#CHROM\tPOS\n'])
    for k in range(rnd.choice([0, 1, 2, 2])):
        out += '1\t%d\t%s\tA\tG\t50\tPASS\tDP=3\tGT\t0/1\n' % (100 * (k + 1), rnd.choice(['rs1', '.', 'rs2']))
    if rnd.random() < 0.1:
        out += rnd.choice(['#again\n', '\n', 'x\n'])
    if rnd.random() < 0.08:
        out = rnd.choice(['', '\n', 'junk\n', 'a' * 20 + '\n', 'text\n' * 30])
    return eol(rnd, out), ['rs1']


def bgzf(data):
    c = zlib.compressobj(6, zlib.DEFLATED, -15)
    comp = c.compress(data) + c.flush()
    return b'\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00' + struct.pack('<H', len(comp) + 25) + comp + struct.pack('<II', zlib.crc32(data), len(data))


BGZF_END = bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000')


def bam_file(rnd):
    text = rnd.choice([b'@SQ\tSN:c1\tLN:10\n', b'@HD\tVN:1.0\n@SQ\tSN:c1\tLN:10\n', b'@ZZ\tAA:1\n', b'@HD\tSO:x\n@SQ\tSN:c1\n', b''])
    refs = rnd.choice([[(b'c1', 10)], [(b'c1', 10), (b'c2', 5)], []])
    d = rnd.choice([b'BAM\x01'] * 9 + [b'BAN\x01']) + struct.pack('<i', len(text)) + text + struct.pack('<i', len(refs))
    for n, ln in refs:
        d += struct.pack('<i', len(n) + 1) + n + b'\0' + struct.pack('<i', ln)
    out = bgzf(d) + (BGZF_END if rnd.random() < 0.8 else b'')
    r = rnd.random()
    if r < 0.06:
        out = out[:rnd.choice([10, 40])]
    elif r < 0.12:
        out = rnd.choice([BGZF_END, BGZF_END * 2, b'\x1f\x8b' + b'x' * 40, b'y' * 100, b'y' * 30])
    return out.decode('latin-1'), ['c1']


def sam_file(rnd):
    head = ''.join(rnd.sample(['@HD\tVN:1.0\tSO:coordinate\n', '@SQ\tSN:chr1\tLN:100\n', '@RG\tID:r1\n', '@CO\tfree text\twith tab\n', '@PG\n', '@ZZ\tAA:1\tAA:2\n', '@SQ\tLN:1\n', '@RG\tXX:1\n', '@HDX\tVN:1\n', '@HD\t\tVN:1\n'], rnd.randrange(0, 4)))
    body = ''
    for _ in range(rnd.choice([0, 1, 2])):
        body += rnd.choice(['q1\t0\tchr1\t1\t30\t4M\t*\t0\t0\tACGT\tIIII\n'] * 6 + ['q2\t4\t*\t0\t0\t*\t*\t0\t0\tAC\t*\n', 'q1\t0\tchr9\t1\t30\t4M\t*\t0\t0\tACGT\tIIII\n', 'q1\t0\tchr1\tx\t30\t4M\t*\t0\t0\tACGT\tIIII\n',
                           'q1\t0\tchr1\t1\t30\t4M\t*\ty\t0\tACGT\tIIII\n', 'q1\t0\tchr1\t1\t30\t4M\t*\t0\t0\tACGT\tIII\n', 'short line\n'])
    return eol(rnd, head + body), ['chr1']


def maf_file(rnd):
    out = 'CO c1\nNR 1\nLC 4\nCS ACGT\nCQ IIII\n\\\\\nRD r1\nRS ACGT\nRQ IIII\nAT 1 4 1 4\n//\n'
    r = rnd.random()
    if r < 0.5:
        out = rnd.choice(['ZZ top\n' + out, out.replace('CO c1\n', ''), 'RD r\n', '\\\\\nRD r1\n', '\\\\\nRS x\n', 'hello\n', '', '\n', 'CO c1\n', 'CO c1\nXX 1\n\\\\\nYY 2\n', out + 'RD r2\nXX y\nAT 1 4 1 4\n//\n'])
    return eol(rnd, out), ['c1']


def url_file(rnd):
    return eol(rnd, rnd.choice(['ID      DB1\n', 'ID      DB1\nName    A\nQuery   Data {data_id} | HTML | 2331 | http://x.invalid/?q=%s1\n', 'x\n'])), ['DB1']


MAKERS = {'obo': [('obo', obo_file)], 'resource': [('drcat', drcat_file)], 'taxon': [('ncbi', taxon_file), ('taxonomy', taxon_file)], 'text': [('text', text_file), ('xml', xml_file), ('obo', obo_file)],
          'xml': [('xml', xml_file)], 'refseq': [('emblcon', emblcon_file)], 'variation': [('vcf', vcf_file), ('vcf40', vcf_file), ('vcf41', vcf_file), ('vcf3', vcf_file)],
          'assembly': [('sam', sam_file), ('bam', bam_file), ('maf', maf_file)], 'url': [('html', url_file)]}

# the invented databases: the source files, the configuration of the run and the indexes that dbxobo, dbxresource and dbxtax of the installation write for them
DB_SOURCES = {
    'mini.obo': 'format-version: 1.2\n\n[Term]\nid: AB:0001\nname: alpha term\nalt_id: AB:0009\ndef: "The first one." [x:y]\n\n[Term]\nid: AB:0002\nname: beta term\nis_obsolete: true\n\n[Term]\nid: AB:0003\nname: gamma\n\n',
    'mini.dat': 'ID      db1\nIDalt   alt1\nAcc     DB-0001\nName    First db\nDesc    words here\nCat     x\nTaxon   1 | all\n\nID      db2\nAcc     DB-0002\nName    Second\nDesc    other\n\n',
    'nodes.dmp': '1\t|\t1\t|\tno rank\t|\t\t|\t8\t|\t0\t|\t1\t|\t0\t|\t0\t|\t0\t|\t0\t|\t0\t|\t\t|\n2\t|\t1\t|\tsuperkingdom\t|\t\t|\t0\t|\t0\t|\t11\t|\t0\t|\t0\t|\t0\t|\t0\t|\t0\t|\t\t|\n'
                 '9606\t|\t2\t|\tspecies\t|\tHS\t|\t5\t|\t1\t|\t1\t|\t1\t|\t2\t|\t1\t|\t1\t|\t0\t|\t\t|\n',
    'names.dmp': '1\t|\troot\t|\t\t|\tscientific name\t|\n2\t|\tBacteria\t|\t\t|\tscientific name\t|\n9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|\n9606\t|\thuman\t|\t\t|\tgenbank common name\t|\n',
    'merged.dmp': '7\t|\t9606\t|\n', 'delnodes.dmp': '8\t|\n', 'citations.dmp': '', 'division.dmp': '', 'gencode.dmp': '',
}
DB_RC = ('RESOURCE obor [ type: "Index" idlen: "30" acclen: "30" namlen: "30" deslen: "30" ]\n'
         'DBNAME myobo [ type: "obo" format: "obo" method: "emboss" dbalias: "myobo" directory: "." filename: "mini.obo" fields: "id acc nam des" ]\n'
         'DBNAME myres [ type: "resource" format: "drcat" method: "emboss" dbalias: "myres" directory: "." filename: "mini.dat" fields: "id acc nam des" ]\n'
         'DBNAME mytax [ type: "taxonomy" format: "ncbi" method: "embosstax" dbalias: "mytax" directory: "." ]\n'
         'DBNAME myurl [ type: "url" format: "html" method: "urlonly" url: "http://x.invalid/?q=%s" ]\n')
REF_RC = ('DBNAME myseq [ type: "N" format: "fasta" method: "direct" directory: "." filename: "seqs.dat" fields: "id acc sv" ]\n'
          'DBNAME myref [ type: "refseq" format: "emblcon" method: "direct" directory: "." filename: "x.emblcon" special: "ConDatabase=myseq" %s]\n')
DATABASES = {}


def build_databases(work):
    """the indexes of the invented databases, built once by the programs of the installation"""
    os.makedirs(work)
    for name, text in DB_SOURCES.items():
        open(os.path.join(work, name), 'w', newline='\n', encoding='latin-1').write(text)
    open(os.path.join(work, '.embossrc'), 'w', newline='\n').write(DB_RC)
    env = dict(os.environ, HOME=work, TZ='UTC')
    for cmd in (['dbxobo', '-dbname=myobo', '-dbresource=obor', '-filenames=mini.obo', '-fields=id,acc,nam,des'],
                ['dbxresource', '-dbname=myres', '-dbresource=obor', '-filenames=mini.dat', '-fields=id,acc,nam,des'],
                ['dbxtax', '-dbname=mytax', '-dbresource=taxresource', '-fields=id,acc,tax']):
        subprocess.run(cmd + ['-auto'], cwd=work, env=env, check=True, capture_output=True, stdin=subprocess.DEVNULL)
    for prefix, source in (('myobo', ['mini.obo']), ('myres', ['mini.dat']), ('mytax', ['nodes.dmp', 'names.dmp', 'merged.dmp', 'delnodes.dmp'])):
        files = {n: open(os.path.join(work, n), encoding='latin-1', newline='').read() for n in os.listdir(work) if n.startswith(prefix + '.')}
        files.update({n: DB_SOURCES[n] for n in source})
        DATABASES[prefix] = files


DB_IDS = {'myobo': ['0001', 'AB:0002', '0009', '0003', '000*', 'nam:alpha', 'nam:beta*', 'des:first', 'acc:0001', 'zz', '!0001', '0001,0002', '{0001|0002}', 'id:0001|0002'],
          'myres': ['db1', 'DB-0002', 'db*', 'id:db?', 'acc:DB-000*', 'nam:First', 'des:other', 'nam:Sec*', 'zz', 'des:words&db1', 'db1,db2', 'taxid:1'],
          'mytax': ['9606', '1', '2', 'acc:7', 'tax:Homo*', 'tax:human', 'zz', '999', '9606,2', '{9606,2}', '!1', 'rnk:x'],
          'myurl': ['x', 'DB1', 'a;b', ''],
          'edam': ['0004', 'data_0004', '0006', 'nam:Operation', 'ns:data', 'acc:data_0001', '0004,0006', 'des:matrix', 'zz', 'sbs:x'],
          'drcat': ['Pfam', 'PDB', 'acc:DB-0001', 'nam:Protein*', 'id:P*', 'taxid:9606', '*ot', 'edat:0006', 'UniProt,Pfam', 'cat:x', 'zz']}
TYPE_DBS = {'obo': ['myobo', 'myobo', 'edam', 'myres'], 'resource': ['myres', 'myres', 'drcat'], 'taxon': ['mytax', 'mytax', 'edam'], 'text': ['myobo', 'myres', 'edam', 'drcat'],
            'url': ['myurl', 'drcat', 'drcat', 'mytax'], 'xml': ['myres', 'edam'], 'variation': ['myobo'], 'assembly': ['mytax'], 'refseq': ['myref', 'myref', 'myres']}


def database_query(rnd, t, files):
    """a query of a database of the run or of the installation; the files of the database are put into the files of the run"""
    db = rnd.choice(TYPE_DBS[t])
    if db == 'myref':
        files['.embossrc'] = REF_RC % rnd.choice(['', '', 'special: "ConField=acc" ', 'special: "ConField=id" '])
        files['seqs.dat'] = CONTIGS
        files['x.emblcon'] = emblcon_file(rnd)[0]
        return 'myref' + rnd.choice([':X1', ':X1', ':X2', '', ':*', ':id:X1', ':Y9'])
    if db.startswith('my'):
        files['.embossrc'] = DB_RC
        files.update(DATABASES.get(db, {}))
    ident = rnd.choice(DB_IDS[db])
    shape = rnd.random()
    if shape < 0.07:
        return db
    if shape < 0.1:
        return db + '-' + (ident if ':' in ident else 'id:' + ident).replace(':', ':', 1)
    if shape < 0.13:
        return db + '{' + (ident if ':' in ident else 'id:' + ident) + '}'
    return db + ':' + ident


def query_item(rnd, t, name):
    """the attributes of the input, the value, the files of the run and the associated qualifiers"""
    attrs = [('standard' if rnd.random() < 0.85 else 'additional', 'Y')]
    if rnd.random() < 0.2:
        attrs.append(('nullok', 'Y'))
    if rnd.random() < 0.06:
        attrs.append(('maxreads', rnd.choice(['0', '1', '2'])))
    files, extra = {}, []
    fmt, maker = rnd.choice(MAKERS[t])
    text, ids = maker(rnd)
    if t in TYPE_DBS and rnd.random() < (0.45 if t in ('obo', 'resource', 'taxon', 'url', 'refseq') else 0.12):
        value = database_query(rnd, t, files)
    else:
        files[name] = text
        rid = rnd.choice(ids + ['zz'])
        r = rnd.random()
        if r < 0.45:
            value = name
        elif r < 0.6:
            value = fmt + '::' + name
        elif r < 0.63:
            value = rnd.choice(['bad', 'text', 'x']) + '::' + name
        elif r < 0.72:
            value = name + ':' + rid
        elif r < 0.8:
            value = name + ':' + rnd.choice(FIELDS) + ':' + rid
        elif r < 0.83:
            value = name + rnd.choice(['{id:%s}', '-id:%s', ':%s|zz', ':{%s|x}', '[1:2]%.0s', ':%s*', '%%%.0s0', ':!%s']) % rid
        elif r < 0.9:
            files['list'] = rnd.choice(['%s\n', 'nosuch\n%s\n', '# c\n\n%s\n', '%s\n%s\n', '@list2\n%s\n']).replace('%s', name)
            files['list2'] = name + '\n'
            value = rnd.choice(['@list', 'list::list', '@list', '@nolist'])
        elif r < 0.94:
            value = 'stdin'
        else:
            value = rnd.choice(['nosuch', 'nosuch:x', '*.zz', name + '*', 'sub', 'sub/', '', 'asis::ACGT', 'a:b|'])
    if rnd.random() < 0.12:
        extra = rnd.choice([['-iformat_zzdata', rnd.choice([fmt, 'x', 'text', ''])], ['-iquery_zzdata', rnd.choice(['id:zz', 'nam:alpha', 'x', '{id:AB:0001|nam:two}'])], ['-ioffset_zzdata', rnd.choice(['1', '10', '20', 'x', '999'])]])
    if t == 'url' and rnd.random() < 0.3:
        extra += rnd.choice([['-swiss_zzdata'], ['-embl_zzdata'], ['-identifier_zzdata', rnd.choice(['zzz', '1234'])], ['-accession_zzdata', 'x']])
    if extra and value in ('sub', 'sub/'):
        value = name                        # a directory read with qualifiers of the input: the reference can read invalid memory on its way to the message
    return attrs, value, files, extra


def make(rnd, family, types, query=None):
    prog = rnd.choice(PROGRAMS[family])
    t = rnd.choice(types)
    name = base_name(rnd)
    files = dict(U.SUPPLY_FILES)
    files['sub/keep'] = 'x\n'
    qualifiers = []
    if t in CALC:
        attrs, value, text = data_item(rnd, t)
        if text is not None:
            value = name
            files[name] = text
        r = rnd.random()
        if r < 0.05:
            value = rnd.choice(['nosuch', 'nosuch.x', 'sub', 'sub/', 'no*such', 'd.d?t', ''])
        elif r < 0.09 and text is not None:
            value = name.replace('.', '?', 1) if '.' in name else name + '*'
        stdin_data = text is not None and rnd.random() < 0.1
    else:
        attrs, value, data, qualifiers = (query or query_item)(rnd, t, name)
        files.update(data)
        text = data.get(name)
        stdin_data = value == 'stdin'
    prompted = rnd.random() < 0.45
    if stdin_data:
        value = 'stdin'
        files.pop(name, None)
    if t in CALC:
        refs = ':'.join('$(zzdata.%s)' % c for c in CALC[t]) + ':$(zzdata):$(zzdata.isdefined)'
        if rnd.random() < 0.15:
            refs = '$(zzdata.%s):$(zzdata.%s)' % (CALC[t][0][:rnd.randint(3, len(CALC[t][0]))], rnd.choice(['prop', 'size', 'length', 'nullok', 'default', 'nosuch', 'characters', CALC[t][-1][:4]]))
    else:
        refs = '$(zzdata):$(zzdata.isdefined)'
        if rnd.random() < 0.12:
            refs += ':$(zzdata.%s)' % rnd.choice(['nullok', 'default', 'maxreads', 'nosuch', 'length', 'def'])
    show = rnd.random() < 0.75
    die = rnd.random() < (0.55 if t in ('distances', 'discretestates') else 0.15)

    def mutate(rnd2, entries):
        at = next(i for i, e in enumerate(entries) if e['kind'] in U.INPUT_SEQ)
        new = [{'kind': t, 'name': 'zzdata', 'attrs': attrs, 'value': None}]
        if show:
            new.append({'kind': 'string', 'name': 'zzshow', 'attrs': [('standard', 'Y'), ('default', refs)], 'value': None})
        if die:
            new.append({'kind': 'integer', 'name': 'zzfail', 'attrs': [('standard', 'Y')], 'value': None})
        entries[at:at] = new
        return entries

    synth, entries = A.synth(rnd, prog, p_flip=0.0, p_code=0.06, p_prompt=0.3, mutate=mutate)
    files.update(synth)
    items = [e for e in Y.items_of(entries) if e['name'] not in ('zzdata', 'zzshow', 'zzfail')]
    options = any(a[0] == 'additional' for a in attrs) and rnd.random() < 0.9
    given_outputs = rnd.random() < 0.1
    skip = () if given_outputs else {e['name'] for e in items if e['kind'] in Y.OUTPUTS and e['kind'] not in ('graph', 'xygraph')}
    args = ['-options'] if options else []
    if not prompted:
        args.append('-auto')
    args += Y.complete_args(rnd, items, options, skip=skip)
    replies = []
    if not prompted:
        if value != '' or rnd.random() < 0.5:
            args += ['-zzdata', value]
    else:
        replies.append(value)
        if rnd.random() < 0.15:
            replies.append(rnd.choice([value, '', 'nosuch']))
    if die:
        args += ['-zzfail', 'x']
    if show and not prompted and die:
        args.remove('-auto')
    args += qualifiers
    Y.quiet_graphs(items, args)
    extra = {'prog': prog, 'auto': False, 'acdroot': True, 'type': t}
    if not ('-auto' in args):
        stdin = ''.join(x + '\n' for x in replies + [''] * 6)
        if stdin_data:
            stdin = (stdin if prompted else '') + text
        extra['stdin'] = stdin
    elif stdin_data:
        extra['stdin'] = text
    return args, files, extra


# ---- unknown and ambiguous attributes, the attributes and qualifiers of the application -------------------------------------------------------------------

QUALS_PROGRAMS = {'sequenceformats': ['seqret', 'infoseq', 'revseq', 'descseq'], 'pairwise': ['needle', 'water', 'stretcher'], 'motifs': ['fuzznuc', 'fuzzpro']}
ATTRIBUTES = ['zz', 'bogus', 'de', 'd', 'def', 'inf', 'in', 'p', 'pro', 'st', 'sta', 'stan', 'max', 'm', 'min', 'mi', 'nul', 'valu', 'v', 'h', 'he', 'c', 'co', 'o', 'out', 's', 'se', 't', 'typ', 'ad', 'add', 'k',
              'kn', 'f', 'fea', 'l', 'le', 'n', 'na', 'name', 'a', 'e', 'ex', 'r', 'corr', 'sel', 'deli', 'code', 'value', 'header', 'trimfirst', 'word', 'upper', 'lower', 'ne', 'pt', 'minl', 'maxl']
ATTRIBUTE_VALUES = ['x', 'Y', 'N', '1', '', 'abc', '1.5', '-2', '$(zzundefined)', 'two words', '@(1+1)']
APPLICATION = ['obsolete: "do not use"', 'obsolete: "Use another one. It does very many more things than this one, for example abcdefghijklmnopqrstuvwxyzabcdefghijklmnopqrstuvwxyz."', 'obsolete: "$(today)"',
               'obsolete: ""', 'warning: "N"', 'warning: "Y"', 'external: "nosuchtool_zz a tool"', 'external: "sh"', 'zz: "1"', 'de: "x"', 'do: "x"', 'e: "x"', 'ob: "old"', 'auto: "Y"', 'auto: "N"', 'stdout: "Y"',
               'filter: "Y"', 'options: "Y"', 'verbose: "Y"', 'help: "Y"', 'error: "N"', 'die: "N"', 'fatal: "N"', 'message: "x"', 'batch: "Y"', 'gui: "N"', 'embassy: "zz"', 'supplier: "x"', 'version: "1"',
               'external: "nosuchtool_zz|sh"', 'relations: "x"', 'keywords: "x"', 'groups: "x"', 'warning: "x"', 'stdout: "x"']
STANDARD_QUALIFIERS = ['-warning', '-nowarning', '-error', '-noerror', '-die', '-nodie', '-verbose', '-nofatal', '-fatal', '-options']


def make_quals(rnd, family):
    prog = rnd.choice(QUALS_PROGRAMS[family])
    files = dict(U.SUPPLY_FILES)
    on_items = rnd.random() < 0.75

    def mutate(rnd2, entries):
        if on_items:
            items = [e for e in entries if e['kind'] not in ('application', 'variable', 'endsection')]
            for e in rnd2.sample(items, min(len(items), rnd2.choice([1, 1, 2, 3]))):
                e['attrs'].insert(rnd2.randrange(len(e['attrs']) + 1), (rnd2.choice(ATTRIBUTES), rnd2.choice(ATTRIBUTE_VALUES)))
        return entries

    synth, entries = A.synth(rnd, prog, p_flip=0.0, p_code=0.06, p_prompt=0.3, mutate=mutate)
    if not on_items or rnd.random() < 0.3:
        head = 'application: %s [' % prog
        text = synth['acd/%s.acd' % prog]
        assert head in text
        added = ''.join(' %s ' % a for a in rnd.sample(APPLICATION, rnd.choice([1, 1, 2, 3])))
        synth['acd/%s.acd' % prog] = text.replace(head, head + added, 1)
    files.update(synth)
    items = Y.items_of(entries)
    prompted = rnd.random() < 0.4
    args = [] if prompted else ['-auto']
    args += Y.complete_args(rnd, items, False, skip=() if rnd.random() < 0.1 else {e['name'] for e in items if e['kind'] in Y.OUTPUTS and e['kind'] not in ('graph', 'xygraph')})
    if rnd.random() < 0.3:
        args += rnd.sample(STANDARD_QUALIFIERS, rnd.choice([1, 1, 2]))
    Y.quiet_graphs(items, args)
    extra = {'prog': prog, 'auto': False, 'acdroot': True}
    if 'nosuchtool_zz' in synth['acd/%s.acd' % prog]:
        extra['missing'] = ['nosuchtool_zz']            # the PATH of the run does not have it
    if '-auto' not in args:
        extra['stdin'] = ''.join(x + '\n' for x in [''] * 8)
    return args, files, extra


# ---- one file named twice -------------------------------------------------------------------------------------------------------------------------------------

OUTPUT_TYPES = {'outfile', 'seqout', 'seqoutall', 'seqoutset', 'report', 'align', 'featout', 'outdata', 'outcodon', 'outmatrix', 'outmatrixf', 'outtree', 'outfreq', 'outdistance', 'outdiscrete', 'outproperties',
                'outcpdb', 'outscop'}
EMBOSS_BINARIES = {'cons': 'em_cons', 'pscan': 'em_pscan'}


def committed_rows(root):
    """the rows of the ordinary successful runs of the committed sets, by program (the generator's own sets are left out)"""
    rows = {}
    for f in sorted(glob.glob(os.path.join(root, 'tests', 'Seqeron', '*', 'TestData', 'Alignment', '*.jsonl.gz'))):
        n = os.path.basename(f)
        if '.y2_' in n:
            continue
        with gzip.open(f, 'rt') as g:
            for line in g:
                r = json.loads(line)
                if not all(k in r for k in ('args', 'files', 'outfiles', 'rc')):
                    break
                if any(k.startswith(('acd/', '.')) or k.endswith('.fnt') for k in r['files']) or any(a.startswith(('-graph', '-plot')) for a in r['args']) or r['rc'] != 0 or r.get('hang') or 'stdin' in r:
                    continue
                prog = r.get('prog') or n.split('_oracle')[0].replace('emboss_prog_', '')
                if os.path.exists(os.path.join(A.ACD_DIR, prog + '.acd')) and sum(len(v) for v in r['files'].values()) <= 3000:
                    rows.setdefault(prog, []).append(r)
    return rows


def without(args, qualifier):
    out, i = [], 0
    while i < len(args):
        a = args[i]
        if a in ('-' + qualifier, '--' + qualifier):
            i += 2
            continue
        if not a.startswith('-' + qualifier + '='):
            out.append(a)
        i += 1
    return out


def named_inputs(args, files):
    return [name for name in files if any(re.search(r'(^|[:=@])' + re.escape(name) + r'($|[:\[])', a) for a in args)]


def short_scenarios(rnd, per_program):
    """committed runs with an output renamed to an input (io), or two outputs given one name: a file (oo), 'stdout' (ss), '/dev/stdout' (ds)"""
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    rows = committed_rows(root)
    for way, k in (('io', per_program), ('oo', per_program), ('ss', max(1, per_program // 3)), ('ds', max(1, per_program // 3))):
        for prog in sorted(rows):
            acd = open(os.path.join(A.ACD_DIR, prog + '.acd'), errors='replace').read()
            outputs = [n for t, n in re.findall(r'^\s*(\w+):\s*(\w+)\s*\[', acd, re.M) if t in OUTPUT_TYPES]
            if not outputs or (way != 'io' and len(outputs) < 2):
                continue
            candidates = rows[prog][:]
            rnd.shuffle(candidates)
            made = 0
            for r in candidates:
                if made >= k:
                    break
                if way == 'io':
                    ins = named_inputs(r['args'], r['files'])
                    if not ins:
                        continue
                    q = rnd.choice(outputs)
                    args = without(r['args'], q) + ['-' + q, rnd.choice(ins)]
                else:
                    q1, q2 = rnd.sample(outputs, 2)
                    target = {'oo': 'z.out', 'ss': 'stdout', 'ds': '/dev/stdout'}[way]
                    args = without(without(r['args'], q1), q2) + ['-' + q1, target, '-' + q2, target]
                if any(a.lstrip('-') in ('help', 'noauto') for a in args):
                    continue
                made += 1
                yield prog, args, r['files'], {k2: r[k2] for k2 in ('epoch', 'usec', 'edata', 'timetoday') if k2 in r}


def sequence(rnd, n, alphabet='ACGT'):
    return ''.join(rnd.choice(alphabet) for _ in range(n))


def fasta(rnd, n, lo, hi, alphabet='ACGT', prefix='s'):
    return ''.join('>%s%d some description %d\n%s\n' % (prefix, i, i, '\n'.join(s[j:j + 60] for j in range(0, len(s), 60)))
                   for i, s in enumerate(sequence(rnd, rnd.randint(lo, hi), alphabet) for _ in range(n)))


def embl(rnd, n, lo, hi, features=False):
    out = []
    for i in range(n):
        s = sequence(rnd, rnd.randint(lo, hi)).lower()
        e = 'ID   E%d; SV 1; linear; genomic DNA; STD; UNC; %d BP.\nXX\nAC   E%d;\nXX\nDE   entry number %d\nXX\n' % (i, len(s), i, i)
        if features:
            e += 'FH   Key             Location/Qualifiers\nFH\nFT   source          1..%d\nFT   CDS             1..%d\nFT                   /translation="MKV"\nFT   mRNA            2..%d\n' % (len(s), len(s) // 3 * 3, len(s) - 1)
        e += 'SQ   Sequence %d BP; 0 A; 0 C; 0 G; 0 T; 0 other;\n' % len(s)
        for j in range(0, len(s), 60):
            chunk = s[j:j + 60]
            e += '     %-66s%9d\n' % (' '.join(chunk[k:k + 10] for k in range(0, len(chunk), 10)), j + len(chunk))
        out.append(e + '//\n')
    return ''.join(out)


def long_input(rnd):
    """an output that names an input longer than the stdio buffer"""
    fmt = rnd.choice(['fasta', 'fasta', 'embl', 'embl'])
    if rnd.random() < 0.1:
        text = fasta(rnd, 2, 5000, 6000) if fmt == 'fasta' else embl(rnd, 2, 5000, 6000)
    else:
        text = fasta(rnd, rnd.randint(8, 25), 100, 500) if fmt == 'fasta' else embl(rnd, rnd.randint(6, 15), 100, 500, rnd.random() < 0.3)
    prog = rnd.choice(['seqret', 'seqret', 'seqret', 'revseq', 'maskambignuc', 'descseq', 'seqretsplit', 'union', 'notseq', 'splitsource', 'transeq', 'trimseq', 'extractseq', 'skipseq', 'nthseq', 'infoseq', 'fuzznuc',
                       'sizeseq', 'sixpack', 'checktrans', 'merger', 'etandem', 'showfeat', 'showseq', 'extractfeat', 'maskfeat', 'coderet', 'pasteseq', 'vectorstrip', 'trimest', 'water', 'needle', 'diffseq'])
    first = {'sizeseq': '-sequences', 'merger': '-asequence', 'coderet': '-seqall'}.get(prog, '-sequence')
    out = {'infoseq': '-outfile', 'fuzznuc': '-outfile', 'sixpack': '-outfile', 'checktrans': '-outfile', 'merger': '-outfile', 'etandem': '-outfile', 'showfeat': '-outfile', 'showseq': '-outfile'}.get(prog, '-outseq')
    args = [first, 'big.seq', out, 'big.seq']
    files = {'big.seq': text}
    if prog == 'fuzznuc':
        args += ['-pattern', 'ACGT']
    elif prog == 'descseq':
        args += ['-name', 'x']
    elif prog == 'notseq':
        args += ['-exclude', 's1,E1', '-junkoutseq', 'junk.out']
    elif prog == 'skipseq':
        args += ['-skip', '1']
    elif prog == 'nthseq':
        args += ['-number', '2']
    elif prog == 'extractseq':
        args += ['-regions', '1-30']
    elif prog == 'merger':
        args += ['-bsequence', 'b.fa', '-outseq', 'm.out']
        files['b.fa'] = fasta(rnd, 1, 100, 200)
    elif prog == 'sixpack':
        args += ['-outseq', 'p.out']
    elif prog == 'checktrans':
        args += ['-outseq', 'p.out', '-outfeat', 'f.out']
    elif prog == 'coderet':
        args = ['-seqall', 'big.seq', rnd.choice(['-outfile', '-cdsoutseq']), 'big.seq']
    elif prog == 'pasteseq':
        args = ['-asequence', 'big.seq', '-bsequence', 'b.fa', '-pos', '5', '-outseq', 'big.seq']
        files['b.fa'] = fasta(rnd, 1, 100, 200)
    elif prog in ('water', 'needle', 'diffseq'):
        files['b.fa'] = fasta(rnd, 1, 100, 200)
        args = ['-asequence', 'b.fa', '-bsequence', 'big.seq', '-outfile', 'big.seq']
        if prog == 'diffseq':
            args = ['-asequence', 'big.seq', '-bsequence', 'b.fa', '-outfile', 'big.seq']
        else:
            args += ['-gapopen', '10', '-gapextend', '1']
    elif prog == 'vectorstrip':
        args = ['-sequence', 'big.seq', '-vectorsfile', 'v.txt', '-outfile', 'o.txt', '-outseq', 'big.seq']
        files['v.txt'] = 'v1 ACG TGC\nv2 GAT CCA\n'
    sequences = '-outseq' in args and args[args.index('-outseq') + 1] == 'big.seq'
    if sequences and rnd.random() < 0.4:
        args += ['-osformat', rnd.choice(['embl', 'genbank', 'debug', 'gcg', 'raw'])]
    # with the format given the reference reads on into what it has written; only a stream of sequences is modelled that way (B09 WP112y2, Leftover)
    if sequences and rnd.random() < 0.3:
        args += ['-sformat', fmt]
    return prog, args, files, {}


def long_outputs(rnd):
    """two or more outputs of one name that write more than the stdio buffer holds"""
    prog = rnd.choice(['etandem', 'equicktandem', 'needleall', 'supermatcher', 'wordfinder', 'wordmatch', 'einverted', 'sixpack', 'checktrans', 'notseq', 'union', 'vectorstrip', 'coderet', 'diffseq', 'megamerger', 'merger'])
    t = rnd.choice(['z.out', 'z.out', 'z.out', 'stdout', '/dev/stdout'])
    unit = sequence(rnd, rnd.randint(3, 8))
    rep = ''.join(sequence(rnd, rnd.randint(20, 60)) + unit * rnd.randint(4, 20) for _ in range(rnd.randint(15, 30)))
    files = {'a.fa': '>a1 first\n%s\n' % rep}
    if prog in ('etandem', 'equicktandem'):
        args = ['-sequence', 'a.fa', '-outfile', t, '-origfile', t]
        args += ['-minrepeat', str(len(unit)), '-maxrepeat', str(len(unit) + rnd.randint(0, 2))] if prog == 'etandem' else ['-maxrepeat', '20', '-threshold', '5']
    elif prog == 'einverted':
        pair = lambda h: h + sequence(rnd, 8) + h[::-1].translate(str.maketrans('ACGT', 'TGCA'))
        files = {'a.fa': '>a1 first\n%s\n' % ''.join(sequence(rnd, 30) + pair(sequence(rnd, 30)) for _ in range(rnd.randint(15, 30)))}
        args = ['-sequence', 'a.fa', '-gap', '12', '-threshold', '25', '-match', '3', '-mismatch', '-4', '-outfile', t, '-outseq', t]
    elif prog in ('needleall', 'supermatcher', 'wordfinder'):
        files = {'a.fa': fasta(rnd, rnd.randint(2, 4), 40, 150, prefix='q'), 'b.fa': fasta(rnd, rnd.randint(5, 15), 40, 150, prefix='t')}
        args = ['-asequence', 'a.fa', '-bsequence', 'b.fa', '-outfile', t, '-errfile', t]
        if prog != 'wordfinder':
            args += ['-gapopen', '10', '-gapextend', '0.5', '-minscore', str(rnd.choice([0, 20]))]
        if rnd.random() < 0.5:
            args += ['-aformat', rnd.choice(['srspair', 'markx0', 'debug'])]
    elif prog == 'wordmatch':
        files = {'a.fa': fasta(rnd, rnd.randint(1, 3), 40, 200, prefix='q'), 'b.fa': fasta(rnd, rnd.randint(3, 10), 40, 200, prefix='t')}
        args = ['-asequence', 'a.fa', '-bsequence', 'b.fa', '-wordsize', '4']
        for q in rnd.sample(['-outfile', '-logfile', '-aoutfeat', '-boutfeat'], rnd.randint(2, 3)):
            args += [q, t]
        if rnd.random() < 0.5:
            args += ['-aformat', rnd.choice(['srspair', 'debug'])]
    elif prog == 'sixpack':
        files = {'a.fa': '>a1 first\n%s\n' % sequence(rnd, rnd.randint(2000, 4000))}
        args = ['-sequence', 'a.fa', '-outfile', t, '-outseq', t, '-orfminsize', str(rnd.choice([1, 20, 60]))]
    elif prog == 'checktrans':
        files = {'a.fa': fasta(rnd, rnd.randint(5, 20), 60, 300, alphabet='ACDEFGHIKLMNPQRSTVWY*')}
        args = ['-sequence', 'a.fa', '-orfml', str(rnd.choice([1, 5, 20]))]
        for q in rnd.sample(['-outfile', '-outseq', '-outfeat'], rnd.randint(2, 3)):
            args += [q, t]
    elif prog == 'notseq':
        files = {'a.fa': fasta(rnd, rnd.randint(30, 60), 40, 200)}
        args = ['-sequence', 'a.fa', '-exclude', 's1*', '-outseq', t, '-junkoutseq', t]
    elif prog == 'union':
        files = {'a.fa': fasta(rnd, rnd.randint(300, 900), 1, 8)}
        args = ['-sequence', 'a.fa', '-findoverlap', '-overlapfile', t, '-outseq', t]
    elif prog == 'vectorstrip':
        files = {'a.fa': fasta(rnd, rnd.randint(30, 60), 80, 200), 'v.txt': 'v1 ACG TGC\nv2 GAT CCA\n'}
        args = ['-sequence', 'a.fa', '-vectorsfile', 'v.txt', '-outfile', t, '-outseq', t]
        if rnd.random() < 0.5:
            args += ['-allsequences']
    elif prog == 'coderet':
        files = {'a.embl': embl(rnd, rnd.randint(5, 20), 50, 300, True)}
        args = ['-seqall', 'a.embl']
        for q in rnd.sample(['-outfile', '-cdsoutseq', '-mrnaoutseq', '-translationoutseq', '-restoutseq'], rnd.randint(2, 4)):
            args += [q, t]
    elif prog == 'diffseq':
        a = sequence(rnd, rnd.randint(2000, 3500))
        b = list(a)
        for _ in range(rnd.randint(10, 80)):
            b[rnd.randrange(len(b))] = rnd.choice('ACGT')
        files = {'a.fa': '>a1\n%s\n' % a, 'b.fa': '>b1\n%s\n' % ''.join(b)}
        args = ['-asequence', 'a.fa', '-bsequence', 'b.fa', '-wordsize', '8']
        for q in rnd.sample(['-outfile', '-aoutfeat', '-boutfeat'], rnd.randint(2, 3)):
            args += [q, t]
    else:
        a = sequence(rnd, rnd.randint(2500, 4000))
        b = list(a[len(a) // 2:] + sequence(rnd, 500))
        for _ in range(rnd.randint(5, 40)):
            b[rnd.randrange(len(b))] = rnd.choice('ACGT')
        files = {'a.fa': '>a1\n%s\n' % a, 'b.fa': '>b1\n%s\n' % ''.join(b)}
        args = ['-asequence', 'a.fa', '-bsequence', 'b.fa', '-outfile', t, '-outseq', t]
        if prog == 'merger':
            args += ['-gapopen', '10', '-gapextend', '1']
    return prog, args, files, {}


def run_files(out, per_program, seed):
    rnd = random.Random(seed)
    kept = []
    with tempfile.TemporaryDirectory() as d:
        work = os.path.join(d, 'w')
        os.mkdir(work)
        shim = L.clock_shim(d)

        def scenarios():
            yield from short_scenarios(rnd, per_program)
            for maker, count, limit in ((long_input, 60, 40000), (long_outputs, 80, 40000)):
                made = 0
                while made < count:
                    prog, args, files, extra = maker(rnd)
                    taken = []
                    yield prog, args, files, dict(extra, limit=limit, taken=taken)
                    made += len(taken)

        for prog, args, files, extra in scenarios():
            limit, taken = extra.pop('limit', None), extra.pop('taken', None)
            env = dict(os.environ, LD_PRELOAD=shim, FAKE_EPOCH=str(extra.setdefault('epoch', 1700000000)), TZ='UTC')
            if extra.get('usec') is not None:
                env['FAKE_USEC'] = str(extra['usec'])
            binary = EMBOSS_BINARIES.get(prog, prog)
            options = dict(env=env, auto=True, edata=bool(extra.get('edata')), timetoday=extra.get('timetoday'))
            try:
                runs = [L.run(binary, args, files, work, **options) for _ in range(2)]
            except SystemExit as x:
                if 'refused: the argument' in str(x):
                    continue
                raise
            if runs[0] != runs[1]:
                continue                                                   # random programs, temporary names with the process id
            rc, o, e, outfiles, hang = runs[0]
            if limit and sum(len(v) for v in outfiles.values()) + len(o) + len(e) > limit:
                if taken is not None and rnd.random() < 0.05:
                    taken.append(None)                                     # (the loop of the long scenarios ends even if all are too long)
                continue
            if rc >= 0 and not extra.get('edata') and extra.get('timetoday') is None and L.valgrind_bad(binary, args, files, work, env=env, auto=True):
                rc = -11
            if rc < 0:
                o, e, outfiles = '', '', {}
            if taken is not None:
                taken.append(True)
            kept.append(dict({'id': len(kept), 'prog': prog, 'args': args, 'files': files, 'rc': rc, 'out': o, 'err': e, 'outfiles': outfiles, 'hang': hang}, **extra))
    write_rows(out, kept)


def write_rows(out, kept):
    with gzip.open(out, 'wt', encoding='utf-8', newline='\n', compresslevel=9) as fh:
        for r in kept:
            fh.write(json.dumps(r, ensure_ascii=True) + '\n')
    from collections import Counter
    print(len(kept), 'rows;', 'rc', sorted(Counter(r['rc'] for r in kept).items()), 'outputs', sum(1 for r in kept if r['outfiles']), 'err', sum(1 for r in kept if r['err']))


def run_group(group, family, out, rows, seed):
    types = list(CALC) if group == 'acddata' else QUERY_TYPES
    rnd = random.Random(seed)
    kept = []
    with tempfile.TemporaryDirectory() as d:
        work = os.path.join(d, 'w')
        os.mkdir(work)
        shim = L.clock_shim(d)
        if group == 'acdquery':
            build_databases(os.path.join(d, 'db'))
        while len(kept) < rows:
            args, files, extra = make_quals(rnd, family) if group == 'acdquals' else make(rnd, family, types)
            prog = extra.pop('prog')
            epoch = random.Random(seed * 1000003 + len(kept)).randint(978307200, 2051222400)
            env = dict(os.environ, LD_PRELOAD=shim, FAKE_EPOCH=str(epoch), TZ='UTC', EMBOSS_ACDROOT='acd/')
            if '.embossrc' in files:
                env['HOME'] = work
            runs = []
            for _ in range(2):
                rc, o, e, outfiles, hang = L.run(prog, args, files, work, env=env, auto=False, stdin_text=extra.get('stdin'), maskwork='.embossrc' in files)
                runs.append((rc, o, mask(e), outfiles, hang))
            if runs[0] != runs[1] or (runs[0][4] and runs[0][0] == -9):
                print('row', len(kept), 'not deterministic: dropped', args, file=sys.stderr)
                continue
            rc, o, e, outfiles, hang = runs[0]
            # a run that reads or writes invalid memory has no defined result (valgrind): the port refuses it
            if rc >= 0 and L.valgrind_bad(prog, args, files, work, env=env, auto=False, stdin_text=extra.get('stdin')):
                rc = -11
            if rc < 0:
                o, e, outfiles = '', '', {}
            kept.append(dict({'id': len(kept), 'prog': prog, 'args': args, 'files': files, 'rc': rc, 'out': o, 'err': e, 'outfiles': outfiles, 'hang': hang, 'epoch': epoch}, **extra))
    write_rows(out, kept)


if __name__ == '__main__':
    group, family, out = sys.argv[1], sys.argv[2], sys.argv[3]
    if group not in ('acddata', 'acdquery', 'acdquals', 'acdfiles'):
        raise SystemExit('the group is acddata, acdquery, acdquals or acdfiles')
    if os.path.isabs(out) or '..' in out.replace('\\', '/').split('/') or out.startswith('~'):
        raise SystemExit('refused: the output path must be relative to the work directory (no absolute path, no .., no ~)')
    seed = int(sys.argv[5]) if len(sys.argv) > 5 else 20263101
    if group == 'acdfiles':
        run_files(out, int(sys.argv[4]) if len(sys.argv) > 4 else 3, seed)
    else:
        run_group(group, family, out, int(sys.argv[4]) if len(sys.argv) > 4 else 300, seed)
