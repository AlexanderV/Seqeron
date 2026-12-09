#!/usr/bin/env python3
"""B09 WP108b (F404, R15-7a item 7, second part) oracle: the INSDC flat-file writers of Bio.SeqIO (embl, gb / genbank, imgt: Bio/SeqIO/InsdcIO.py) behind Bio.AlignIO.write of Biopython 1.88.

Seqeron API: AlignIo.Write(alignments, format) for embl, gb, genbank, imgt (Seqeron.Genomics.Alignment, SeqIoInsdcWriters).
Reference (run here): `Bio.AlignIO.write(alignments, handle, format)` (it hands every alignment to `SeqIO.write`) with generated records: LOCUS / ID line material (names, identifiers, accession / version forms, molecule types, topologies, data divisions of both
styles, valid / invalid dates as text, list, `datetime.date` and `datetime.datetime`), definition / description wrapping, keywords, segment, source / organism / taxonomy, DBLINK / PR cross-references, db_source, comments and structured comments,
Reference objects (locations, every text field), feature tables (every position class, strands, join / order / bond compounds, references to other records, qualifiers of every value type with quote / no-quote and line wrapping rules, long keys / qualifier names,
characters outside the INSDC alphabet), CONTIG annotations of sequences whose letters are not defined (`Seq(None, length=n)`) and ordinary sequences with their 60 / 10 letter groups, annotation values of the wrong Python type (list, int, None, dict, bool).
JSON convention of the record model (the C# side reads exactly this): `annotations` is the JSON of `record.annotations`; the two Python objects that JSON has no form for are objects with a `__type__` key:
  {"__type__": "Reference", "location": [<location JSON of Bio.SeqFeature>, ...], "authors": .., "consrtm": .., "title": .., "journal": .., "medline_id": .., "pubmed_id": .., "comment": ..}   (a `Bio.SeqFeature.Reference`; any other list entry is not one)
  {"__type__": "date", "value": "YYYY-MM-DD"}   (datetime.date)       {"__type__": "datetime", "value": "YYYY-MM-DDTHH:MM:SS"}   (datetime.datetime)
`features` is the list of feature JSON of Seqeron.Genomics.Alignment.SeqFeatureJson ({"type", "id", "qualifiers", "location"}); `undefined_length` (an integer or null) is `Seq(None, length=n)`: the length is known and the letters are not.
Output JSONL.GZ rows: {id, format, group, alignments: [{records: [...]}], result: {kind: text, value} | {kind: error, type, message}, count, warnings: ["BiopythonWarning: ..."]}; group `writer` (every format) and group `undefined` (the same alignments with an
undefined sequence offered to the other writers of AlignIO: where the original raises, and with which message).
Usage: python3 scripts/alignment/generate_seqio_insdc_oracle.py OUT.jsonl.gz [casesPerFormat=330] [seed=20261209]   (needs Biopython 1.88; the output is byte-identical on every run)
"""
import datetime, gzip, io, json, random, sys, warnings

import Bio  # noqa: E402
from Bio import AlignIO  # noqa: E402
from Bio.Align import MultipleSeqAlignment  # noqa: E402
from Bio.Seq import Seq  # noqa: E402
from Bio.SeqFeature import (SeqFeature, SimpleLocation, CompoundLocation, ExactPosition, UncertainPosition, UnknownPosition, WithinPosition,  # noqa: E402
                            BetweenPosition, BeforePosition, AfterPosition, OneOfPosition, Reference)
from Bio.SeqRecord import SeqRecord  # noqa: E402

FORMATS = ['embl', 'gb', 'genbank', 'imgt']
OTHER_FORMATS = ['fasta', 'fasta-2line', 'clustal', 'phylip', 'phylip-sequential', 'phylip-relaxed', 'stockholm', 'nexus', 'maf', 'mauve', 'tab', 'pir', 'fastq', 'qual', 'phd']
ASTRAL = ['\U0001F600', '\U0001D538', '\U00010348']
WORDS = ['alpha', 'beta', 'kinase', 'Homo', 'sapiens', 'protein', 'hypothetical', 'mRNA', 'complete', 'cds', 'chromosome', 'ribosomal', 'subunit', 'putative', 'uncharacterized', 'transcript', 'variant', 'isoform', 'receptor', 'x', 'of', 'the']
LONG_WORDS = ['https://www.ncbi.nlm.nih.gov/nuccore/NC_000001.11?report=genbank&log$=seqview&from=1&to=100000', 'A' * 90, 'Supercalifragilisticexpialidocious' * 3]


def err(e):
    return {'kind': 'error', 'type': type(e).__name__, 'message': str(e)}


# ------------------------------------------------------------------ random pieces ----

def words(rnd, n):
    return ' '.join(rnd.choice(WORDS) for _ in range(n))


def text_piece(rnd):
    r = rnd.random()
    if r < 0.25:
        return words(rnd, rnd.randint(1, 4))
    if r < 0.55:
        return words(rnd, rnd.randint(5, 25))
    if r < 0.7:
        return words(rnd, rnd.randint(25, 80))
    if r < 0.76:
        return words(rnd, rnd.randint(2, 12)) + ' ' + rnd.choice(LONG_WORDS) + ' ' + words(rnd, rnd.randint(1, 8))
    if r < 0.8:
        return rnd.choice(LONG_WORDS)
    if r < 0.85:
        return words(rnd, rnd.randint(3, 20)).replace(' ', rnd.choice(['\n', '\r', '\t', '  ', ' \n ']), rnd.randint(1, 3))
    if r < 0.88:
        return '  ' + words(rnd, 3) + '  '
    if r < 0.9:
        return rnd.choice(['', ' ', '\t', '\n'])
    if r < 0.93:
        return words(rnd, rnd.randint(1, 8)) + rnd.choice(ASTRAL + ['é', '中文', ' ', ' '])
    if r < 0.96:
        return words(rnd, rnd.randint(8, 14))
    return 'x' * rnd.choice([66, 67, 68, 69, 70, 72, 73, 74, 75, 76, 77, 78, 79, 80, 81])


def word_exact(rnd, n):
    """A text of exactly n characters made of words (line-wrapping boundary cases)."""
    out = ''
    while len(out) < n:
        w = rnd.choice(WORDS)
        out = (out + ' ' + w).strip() if out else w
    return out[:n].rstrip() if rnd.random() < 0.5 else out[:n]


def maybe_weird(rnd, value, rate=0.04):
    """Annotation values of the wrong Python type (the writers use them through str(), join(), len() ...)."""
    if rnd.random() >= rate:
        return value
    return rnd.choice([[value], [value, value], [], None, 5, 3.5, True, {'k': value}, [5], [None], [[value]], ''])


def ident(rnd):
    r = rnd.random()
    if r < 0.45:
        return rnd.choice(['AB000001', 'NC_000001', 'X12345', 'U00096', 'MN908947', 'CP002497', 'L12345', 'NM_001301717', 'JU120277']) + '.' + str(rnd.randint(1, 12))
    if r < 0.6:
        return rnd.choice(['seq1', 'x', 'AB000001', 'contig_17', 'chr1', 'P12345', 'ID1', 'S'])
    if r < 0.66:
        return rnd.choice(['id.x', 'a.1.2', 'id.5-10', 'id.', '.5', 'AB1.²', 'AB1.٣٤', 'AB1. 3', 'AB1.+3', 'AB1.3_4', 'AB1.①', 'AB1.00', 'AB.1.1'])
    if r < 0.72:
        return rnd.choice(['name with space', 'a b', 'tab\there', 'semi;colon', 'new\nline', '', '<unknown id>', 'x' * 17, 'x' * 20, 'y' * 28, 'z' * 35, 'LONG_IDENTIFIER_NUMBER_' + str(rnd.randint(1, 99999))])
    return rnd.choice(['AB', 'CD', 'EF', 'GH']) + str(rnd.randint(100000, 999999)) + '.' + str(rnd.randint(1, 3))


def make_seq(rnd, length, mol):
    kind = rnd.choice(['dna', 'dna', 'dna', 'mixed', 'iupac', 'rna', 'protein', 'lower']) if mol is None else mol
    alphabet = {'dna': 'ACGT', 'mixed': 'ACGTNacgtn', 'iupac': 'ACGTRYKMSWBDHVN-', 'rna': 'ACGU', 'protein': 'ACDEFGHIKLMNPQRSTVWY*', 'lower': 'acgt'}[kind]
    s = [rnd.choice(alphabet) for _ in range(length)]
    if length and rnd.random() < 0.04:
        for _ in range(rnd.randint(1, 3)):
            s[rnd.randrange(length)] = rnd.choice(ASTRAL)
    return ''.join(s)


# ------------------------------------------------------------------ locations / features (JSON form of Seqeron.Genomics.Alignment.SeqFeatureJson) ----

def rpos(rnd, base):
    k = rnd.choices(['exact', 'uncertain', 'unknown', 'within', 'between', 'before', 'after', 'oneof'], [14, 2, 1, 2, 1, 3, 3, 1])[0]
    if k == 'exact':
        return base
    if k in ('uncertain', 'before', 'after'):
        return {'kind': k, 'value': base}
    if k == 'unknown':
        return {'kind': 'unknown'}
    if k in ('within', 'between'):
        other = base + rnd.randint(1, 4)
        left, right = (base, other) if rnd.random() < 0.5 else (other, base)
        left, right = min(left, right), max(left, right)
        return {'kind': k, 'value': rnd.choice([left, right]), 'left': left, 'right': right}
    choices = [base, {'kind': rnd.choice(['uncertain', 'before', 'after']), 'value': base + rnd.randint(1, 5)}]
    if rnd.random() < 0.3:
        choices.append({'kind': 'unknown'})
    return {'kind': 'oneof', 'value': base, 'choices': choices}


def rsimple(rnd, length, fuzzy=0.22):
    start = rnd.randint(0, max(0, length - 1)) if length else 0
    r = rnd.random()
    if r < 0.12:
        end = start                      # zero-length: N^N+1 (and N^1 at the end of the record)
    elif r < 0.22:
        end = min(length, start + 1)     # one letter: N
    else:
        end = rnd.randint(start, length)
    if rnd.random() < 0.05:
        end = length
        start = length if rnd.random() < 0.4 else start
    spec = {'start': start, 'end': end, 'strand': rnd.choice([None, 1, -1, 0, 1, -1, -1, None])}
    if rnd.random() < fuzzy:
        spec['start'] = rpos(rnd, start)
    if rnd.random() < fuzzy:
        spec['end'] = rpos(rnd, end)
    if rnd.random() < 0.07:
        spec['ref'] = rnd.choice(['AB000001.1', 'NC_1', 'x y', 'J00194.1'])
        if rnd.random() < 0.12:
            spec['ref_db'] = rnd.choice(['GenBank', 'db'])
    return spec


def rloc(rnd, length):
    if rnd.random() < 0.65:
        return rsimple(rnd, length)
    n = rnd.choice([2, 2, 3, 4, 6, 9, 14, 24, 30, 40])
    strand = rnd.choice([None, 1, -1, -1, 1])
    parts = []
    for _ in range(n):
        p = rsimple(rnd, length, 0.12)
        if rnd.random() < 0.85:
            p['strand'] = strand
        parts.append(p)
    if strand == -1 and rnd.random() < 0.8:
        parts = sorted(parts, key=lambda p: -(p['start'] if isinstance(p['start'], int) else 0))
    return {'operator': rnd.choice(['join', 'join', 'join', 'order', 'bond']), 'parts': parts}


FEATURE_TYPES = ['gene', 'CDS', 'mRNA', 'misc_feature', 'source', 'exon', 'tRNA', 'regulatory', 'rRNA', 'variation', 'long feature type name', 'a_feature_key_longer_than_15', 'bad type!', "ok-key'*", 'x']
QUAL_KEYS = ['gene', 'product', 'note', 'translation', 'db_xref', 'locus_tag', 'protein_id', 'codon_start', 'transl_table', 'organism', 'mol_type', 'pseudo', 'EC_number', 'estimated_length', 'anticodon', 'citation', 'number',
             'rpt_type', 'direction', 'experiment', 'inference', 'standard_name', 'a_really_long_qualifier_key', 'bad key!', 'compare', 'mod_base', 'tag_peptide', 'transl_except', 'rpt_unit_range']


def qual_value(rnd, key):
    r = rnd.random()
    if key in ('codon_start', 'transl_table', 'number', 'estimated_length'):
        return rnd.choice([rnd.randint(1, 11), str(rnd.randint(1, 11)), rnd.randint(1, 11), '1..2'])
    if key == 'pseudo':
        return rnd.choice([None, None, True, ''])
    if key == 'translation':
        return ''.join(rnd.choice('ACDEFGHIKLMNPQRSTVWY') for _ in range(rnd.choice([5, 30, 60, 61, 100, 250])))
    if r < 0.45:
        return words(rnd, rnd.randint(1, 4))
    if r < 0.7:
        return words(rnd, rnd.randint(5, 40))
    if r < 0.76:
        return 'quote "inside" ' + words(rnd, rnd.randint(1, 12))
    if r < 0.82:
        return rnd.choice(LONG_WORDS)
    if r < 0.86:
        return words(rnd, rnd.randint(3, 12)) + ' ' + rnd.choice(LONG_WORDS)
    if r < 0.89:
        return rnd.choice([1.5, 0.25, -3.75, 1e22, 2.0, 12345.678])
    if r < 0.92:
        return rnd.choice([True, False, 0, 7, -2, 10 ** 25])
    if r < 0.95:
        return rnd.choice(['', ' ', 'line\nbreak', 'x' * rnd.choice([57, 58, 59, 60, 61, 62, 100]), 'é中' + rnd.choice(ASTRAL)])
    if r < 0.97:
        return [words(rnd, 2), 3]
    return word_exact(rnd, rnd.choice([56, 57, 58, 59, 60, 61, 62, 77, 78, 79, 80]))


def rfeature(rnd, length):
    qualifiers = {}
    for _ in range(rnd.choice([0, 0, 1, 2, 3, 4, 6])):
        key = rnd.choice(QUAL_KEYS)
        value = qual_value(rnd, key)
        if isinstance(value, (str, int, float)) and not isinstance(value, bool) and rnd.random() < 0.5 and key != 'translation':
            value = [value] + ([qual_value(rnd, key) for _ in range(rnd.choice([0, 1, 2]))] if rnd.random() < 0.5 else [])
        elif rnd.random() < 0.15 and not isinstance(value, list):
            value = [value, qual_value(rnd, key)]
        qualifiers[key] = value
    return {'type': rnd.choice(FEATURE_TYPES) if rnd.random() < 0.985 else '', 'id': rnd.choice(['<unknown id>', 'f1']), 'qualifiers': qualifiers, 'location': rloc(rnd, length) if rnd.random() > 0.01 else None}


def build_pos(p):
    if isinstance(p, int):
        return ExactPosition(p)
    k = p['kind']
    if k == 'uncertain':
        return UncertainPosition(p['value'])
    if k == 'unknown':
        return UnknownPosition()
    if k == 'before':
        return BeforePosition(p['value'])
    if k == 'after':
        return AfterPosition(p['value'])
    if k == 'within':
        return WithinPosition(p['value'], p['left'], p['right'])
    if k == 'between':
        return BetweenPosition(p['value'], p['left'], p['right'])
    return OneOfPosition(p['value'], [build_pos(c) for c in p['choices']])


def build_loc(s):
    if s is None:
        return None
    if 'parts' in s:
        return CompoundLocation([build_loc(p) for p in s['parts']], s['operator'])
    return SimpleLocation(build_pos(s['start']), build_pos(s['end']), s['strand'], s.get('ref'), s.get('ref_db'))


def build_feature(f):
    return SeqFeature(build_loc(f['location']), type=f['type'], id=f['id'], qualifiers=dict(f['qualifiers']))


# ------------------------------------------------------------------ annotations ----

MOL_TYPES = ['DNA', 'DNA', 'DNA', 'RNA', 'mRNA', 'genomic DNA', 'unassigned DNA', 'protein', 'PROTEIN', 'ds-DNA', 'cRNA', 'genomic RNA', 'unassigned RNA', 'ss-RNA', 'tRNA', 'snRNA', 'ds-mRNA', 'xyz', 'DNA ', '', 'dna', 'precursor RNA', 'other DNA', 'transcribed RNA']
GB_DIVISIONS = ['PRI', 'ROD', 'MAM', 'VRT', 'INV', 'PLN', 'BCT', 'VRL', 'PHG', 'SYN', 'UNA', 'EST', 'PAT', 'STS', 'GSS', 'HTG', 'HTC', 'ENV', 'CON', 'TSA', 'UNK']
EMBL_DIVISIONS = ['FUN', 'HUM', 'MUS', 'PRO', 'UNC', 'XXX', 'TGN', 'PHG', 'ENV', 'INV', 'MAM', 'VRT', 'PLN', 'ROD', 'SYN', 'VRL']
MONTHS = ['JAN', 'FEB', 'MAR', 'APR', 'MAY', 'JUN', 'JUL', 'AUG', 'SEP', 'OCT', 'NOV', 'DEC']


def rdate(rnd):
    r = rnd.random()
    if r < 0.45:
        return '%02d-%s-%d' % (rnd.randint(1, 28), rnd.choice(MONTHS), rnd.randint(1980, 2024))
    if r < 0.5:
        return rnd.choice(['31-FEB-2000', '29-FEB-2000', '29-FEB-1900', '30-FEB-2001', '31-APR-2010', '00-JAN-2000', '32-JAN-2000', '31-DEC-9999', '01-JAN-1000', '01-JAN-0999'])
    if r < 0.6:
        return rnd.choice(['1-JAN-2000', '01-jan-2000', '01-JAN-20000', 'xx-JAN-2000', '01-JAN-0000', ' 1-JAN-2000', '+1-JAN-2000', '1_-JAN-2000', '-1-JAN-2000', '01-JAN-+999', '01-JAN-١٩٩٩', '1 -JAN-2000', '01-XXX-2000',
                           '01/JAN/2000', '01-JAN-2000 ', '', 'today', '0١-JAN-2000', '01-JAN-2_00', '01-JAN-²2000', '2000-01-01'])
    if r < 0.72:
        return {'__type__': 'date', 'value': '%04d-%02d-%02d' % (rnd.choice([1980, 2001, 2024, 999, 5, 1000, 9999, 1, 12]), rnd.randint(1, 12), rnd.randint(1, 28))}
    if r < 0.78:
        return {'__type__': 'datetime', 'value': '%04d-%02d-%02dT%02d:%02d:%02d' % (rnd.choice([1980, 2024, 5]), rnd.randint(1, 12), rnd.randint(1, 28), rnd.randint(0, 23), rnd.randint(0, 59), rnd.randint(0, 59))}
    if r < 0.84:
        return [rdate(rnd) if rnd.random() < 0.3 else '%02d-%s-%d' % (rnd.randint(1, 28), rnd.choice(MONTHS), rnd.randint(1980, 2024))]
    if r < 0.88:
        return ['01-JAN-2000', '02-JAN-2000']
    if r < 0.92:
        return rnd.choice([[], 5, None, 20000101, True, 1.5, {'a': 1}, [5], [None], [['01-JAN-2000']]])
    return '%02d-%s-%d' % (rnd.randint(1, 28), rnd.choice(MONTHS), rnd.randint(1980, 2024))


def rtext_field(rnd, empty=0.35, weird=0.03):
    if rnd.random() < empty:
        return rnd.choice(['', '', None, 0])
    if rnd.random() < weird:
        return rnd.choice([5, [1], True, ['a'], {'a': 1}, 2.5])
    return text_piece(rnd)


def rreference(rnd, length):
    if rnd.random() < 0.08:
        return rnd.choice(['a string', 5, None, {'authors': 'x'}, ['nested'], {'__type__': 'other'}, True])
    ref = {'__type__': 'Reference', 'location': [], 'authors': rtext_field(rnd), 'consrtm': rtext_field(rnd, 0.8), 'title': rtext_field(rnd), 'journal': rtext_field(rnd),
           'medline_id': rnd.choice(['', '', '12345', 'x' * 70, None]), 'pubmed_id': rnd.choice(['', '', '8392109', '9999', None, 123]), 'comment': rtext_field(rnd, 0.6)}
    if rnd.random() < 0.55:
        n = rnd.choice([1, 1, 1, 1, 2, 0])
        ref['location'] = [rsimple(rnd, length, 0.2) for _ in range(n)]
        if n == 1 and rnd.random() < 0.05:
            ref['location'] = [rloc(rnd, length)]
        for loc in ref['location']:
            if 'parts' not in loc:
                loc.pop('ref_db', None)
    return ref


def rannotations(rnd, fmt, length, mol):
    ann = {}
    p = rnd.random()
    if p < 0.95:
        ann['molecule_type'] = maybe_weird(rnd, mol if rnd.random() < 0.7 else rnd.choice(MOL_TYPES), 0.04)
    if rnd.random() < 0.7:
        ann['topology'] = maybe_weird(rnd, rnd.choice(['linear', 'circular', 'linear', 'circular', 'Linear', 'toolongtopo', 'circula', '', 'x']), 0.05)
    if rnd.random() < 0.8:
        ann['data_file_division'] = rnd.choice(GB_DIVISIONS + EMBL_DIVISIONS + ['xyz', '', 'pri'] if rnd.random() < 0.97 else [['PRI'], None, 5, {'a': 1}, 1.5, True, ['PRI', 'ROD']])
    if rnd.random() < 0.8:
        ann['date'] = rdate(rnd)
    if rnd.random() < 0.55:
        ann['accession'] = maybe_weird(rnd, rnd.choice(['AB000001', 'X12345', 'NC_000001', 'P12345', 'AB 1', 'AB;1', 'LONG_ACCESSION_NUMBER_123456', 'A1']), 0.07)
    if rnd.random() < 0.3:
        ann['gi'] = maybe_weird(rnd, rnd.choice(['12345', '379775257', '1', 'abc']), 0.05)
    if rnd.random() < 0.45:
        ann['sequence_version'] = rnd.randint(1, 5)
    if rnd.random() < 0.6:
        ann['keywords'] = rnd.choice([['kw one', 'kw two'], ['x'], [], ['a long keyword ' + words(rnd, rnd.randint(8, 16)), 'b'], ['ends with period.'], ['one'], 'single string', ['w1', 'w2', 'w3', 'w4', 'w5', 'w6', 'w7', 'w8', 'w9', 'w10', 'w11', 'w12', 'w13', 'w14', 'w15'],
                                      [1, 'a'], 5, {'k': 1}, None, ['x', None]] if rnd.random() < 0.9 else [word_exact(rnd, rnd.choice([66, 67, 68, 69, 70]))])
    if rnd.random() < 0.1:
        ann['segment'] = maybe_weird(rnd, rnd.choice(['1 of 2', '2 of 3', 'x' * 70]), 0.2)
    if rnd.random() < 0.6:
        ann['source'] = maybe_weird(rnd, text_piece(rnd), 0.04)
    if rnd.random() < 0.7:
        ann['organism'] = maybe_weird(rnd, rnd.choice(['Homo sapiens', 'Escherichia coli K-12', 'Mus musculus', words(rnd, rnd.randint(1, 12)), 'x' * rnd.choice([67, 68, 69, 70, 80]), 'Org ' + words(rnd, 20)]), 0.04)
    if rnd.random() < 0.65:
        ann['taxonomy'] = rnd.choice([['Eukaryota', 'Metazoa', 'Chordata', 'Mammalia', 'Primates', 'Hominidae'], ['Bacteria', 'Proteobacteria'], ['x'], [], ['Eukaryota.'], [words(rnd, 30), 'b'], 'Eukaryota; Metazoa', ['A'] * 25, 5, None, ['a', 3]] if rnd.random() < 0.93
                                      else [word_exact(rnd, rnd.choice([66, 67, 68, 69, 70]))])
    if rnd.random() < 0.15:
        ann['db_source'] = maybe_weird(rnd, rnd.choice(['REFSEQ: accession NM_000001.1', 'accession AB000001.1', 'x' * 70]), 0.2)
    if rnd.random() < 0.5:
        ann['references'] = [rreference(rnd, length) for _ in range(rnd.choice([0, 1, 1, 2, 3]))] if rnd.random() < 0.95 else rnd.choice(['abc', 5, None, {'authors': 'x'}, {}])
    r = rnd.random()
    if r < 0.28:
        ann['comment'] = rnd.choice([text_piece(rnd), text_piece(rnd) + '\n' + text_piece(rnd), [text_piece(rnd), text_piece(rnd)], '', [], ['one'], 5, None, {'a': 1}, 'a\n\nb', '\n'])
    if rnd.random() < 0.1:
        ann['structured_comment'] = rnd.choice([{'Genome-Assembly-Data': {'Assembly Method': 'Velvet v. 1.2', 'Sequencing Technology': 'Illumina', 'x': 5}}, {'A': {}}, {}, {'Sec1': {'k': 'v'}, 'Sec2': {'longer key': 'v2', 'k': ['a']}},
                                                {'A': 5}, 5, [], {'A': {'k': None}}, {'A': [1]}])
    if rnd.random() < 0.012:
        ann[rnd.choice(['contig', 'x_unrelated'])] = rnd.choice(['join(AB000001.1:1..100,gap(50),AB000002.1:1..200)', text_piece(rnd)])
    return ann


def make_record(rnd, fmt, length, undefined, rid, mol):
    mol_kind = rnd.choice(['dna', 'dna', 'dna', 'rna', 'protein', 'mixed', 'lower', 'iupac']) if mol is None else mol
    ann = rannotations(rnd, fmt, length, rnd.choice(['DNA', 'DNA', 'RNA', 'mRNA', 'protein', 'genomic DNA']) if mol_kind != 'protein' or rnd.random() < 0.5 else 'protein')
    if undefined and rnd.random() < 0.8:
        ann['contig'] = rnd.choice(['join(AB000001.1:1..100,gap(50),AB000002.1:1..200)', 'join(' + ','.join('AB%06d.1:%d..%d' % (rnd.randint(1, 999999), rnd.randint(1, 50), rnd.randint(51, 900)) for _ in range(rnd.choice([1, 3, 8, 12]))) + ')',
                                   ['join(AB1:1..2,', 'AB2:3..4)'], 'x' * rnd.choice([10, 67, 68, 69, 80, 100]), 'a,' * 40, 'join(a,b' + ',c' * 33 + ')', '', ['a', 5], 5, 'new\nline, x', ',' * 70, 'z' * 68 + ',' + 'q'])
    name = rnd.choice(['', '<unknown name>', 'LOCUS1', 'A', 'MN908947', 'x' * 16, 'x' * 17, 'y' * 20, 'z' * 25, 'w' * 28, 'v' * 35, 'two words', 'tab\tname', 'é中', 'NC_000001'] if rnd.random() < 0.35 else ['<unknown name>'] * 3 + ['SEQ_' + str(rnd.randint(1, 999))])
    desc = rnd.choice(['<unknown description>', '<unknown description>']) if rnd.random() < 0.2 else text_piece(rnd)
    return {'id': rid, 'name': name, 'description': desc, 'seq': '' if undefined else make_seq(rnd, length, mol_kind), 'annotations': ann, 'letter_annotations': {}, 'dbxrefs': rdbxrefs(rnd),
            'features': [rfeature(rnd, length) for _ in range(rnd.choice([0, 0, 1, 2, 3, 5, 9]))] if rnd.random() < 0.8 else [], 'undefined_length': length if undefined else None}


def rdbxrefs(rnd):
    pool = ['BioProject:PRJNA168', 'BioProject: PRJNA87013', 'Project:28471', 'Project: 123', 'BioSample:SAMN03081426', 'Sequence Read Archive:SRR433859', 'Assembly: GCF_000001405.33', 'Trace Assembly Archive:123456', 'PDB; 1abc A;', 'x:y:z', 'plain', 'Project:9', 'BioProject:', 'bioproject:x', '']
    return rnd.sample(pool, rnd.choice([0, 0, 0, 1, 1, 2, 3, 5]))


def make_spec(rnd, fmt):
    n = rnd.choice([1, 1, 1, 1, 2, 3, 0]) if rnd.random() < 0.97 else 5
    r = rnd.random()
    length = rnd.choice([0, 1, 2, 9, 10, 11, 25, 59, 60, 61, 100, 119, 120, 121, 180, 250]) if r < 0.9 else rnd.choice([300, 600, 1000, 2000])
    undefined = rnd.random() < 0.13
    if undefined:
        length = rnd.choice([0, 1, 5, 100, 1000, 3000000, 99999999999, 100000000000, 123456789012, 10 ** 12])
    records = []
    for i in range(n):
        rid = ident(rnd) if rnd.random() < 0.9 else 'r%d' % i
        records.append(make_record(rnd, fmt, length, undefined, rid, None))
    return {'records': records}


def build_json(v):
    """The Python object of an annotation JSON value (the two tagged objects, lists and dictionaries are rebuilt)."""
    if isinstance(v, dict):
        t = v.get('__type__')
        if t == 'date':
            return datetime.date.fromisoformat(v['value'])
        if t == 'datetime':
            return datetime.datetime.fromisoformat(v['value'])
        if t == 'Reference':
            ref = Reference()
            ref.location = [build_loc(l) for l in v['location']]
            for k in ('authors', 'consrtm', 'title', 'journal', 'medline_id', 'pubmed_id', 'comment'):
                setattr(ref, k, v[k])
            return ref
        return {k: build_json(x) for k, x in v.items()}
    if isinstance(v, list):
        return [build_json(x) for x in v]
    return v


def build(spec):
    recs = []
    for r in spec['records']:
        seq = Seq(None, length=r['undefined_length']) if r['undefined_length'] is not None else Seq(r['seq'])
        ann = {k: build_json(v) for k, v in r['annotations'].items()}
        rec = SeqRecord(seq, id=r['id'], name=r['name'], description=r['description'], annotations=ann, dbxrefs=list(r['dbxrefs']))
        for f in r['features']:
            rec.features.append(build_feature(f))
        recs.append(rec)
    return MultipleSeqAlignment(recs)


def run(alignments, fmt):
    buf = io.StringIO()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        try:
            count = AlignIO.write(alignments, buf, fmt)
            result = {'kind': 'text', 'value': buf.getvalue()}
        except BaseException as e:  # noqa
            count = None
            result = err(e)
    return result, count, [f'{w.category.__name__}: {w.message}' for w in caught]


def main(outfile, per, seed):
    rnd = random.Random(seed)
    rows = []
    for fmt in FORMATS:
        texts = 0
        errors = 0
        while texts < per or errors < per // 5:
            k = rnd.choice([1, 1, 1, 2])
            specs, als = [], []
            for _ in range(k):
                spec = make_spec(rnd, fmt)
                try:
                    al = build(spec)
                except Exception:
                    continue
                specs.append(json.loads(json.dumps(spec)))
                als.append(al)
            result, count, warns = run(als, fmt)
            if result['kind'] == 'text':
                if texts >= per:
                    continue
                texts += 1
            else:
                if errors >= per // 5:
                    continue
                errors += 1
            rows.append({'id': len(rows), 'format': fmt, 'group': 'writer', 'alignments': specs, 'result': result, 'count': count, 'warnings': warns})
    # an undefined sequence (Seq(None, length=n)) offered to the other writers of AlignIO.write (plain records: the first error of such a writer is the one of the letters)
    for fmt in OTHER_FORMATS:
        done = 0
        while done < per // 6:
            n = rnd.choice([1, 1, 1, 2, 3])
            length = rnd.choice([0, 1, 5, 11, 100, 1000])
            records = []
            for i in range(n):
                rid = ident(rnd) if rnd.random() < 0.2 else 'r%d' % i
                records.append({'id': rid, 'name': rnd.choice(['<unknown name>', 'n%d' % i]), 'description': rnd.choice(['<unknown description>', 'a description']), 'seq': '', 'annotations': {'molecule_type': 'DNA'} if rnd.random() < 0.7 else {},
                                'letter_annotations': {}, 'dbxrefs': [], 'features': [], 'undefined_length': length})
            spec = {'records': records}
            try:
                al = build(spec)
            except Exception:
                continue
            result, count, warns = run([al], fmt)
            rows.append({'id': len(rows), 'format': fmt, 'group': 'undefined', 'alignments': [json.loads(json.dumps(spec))], 'result': result, 'count': count, 'warnings': warns})
            done += 1
    with open(outfile, 'wb') as raw, gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0) as f:
        f.write(('\n'.join(json.dumps(r) for r in rows) + '\n').encode())
    print('biopython', Bio.__version__, 'rows', len(rows), file=sys.stderr)


if __name__ == '__main__':
    if Bio.__version__ != '1.88':
        print('WARNING: Biopython', Bio.__version__, 'is not 1.88', file=sys.stderr)
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 330, int(sys.argv[3]) if len(sys.argv) > 3 else 20261209)
