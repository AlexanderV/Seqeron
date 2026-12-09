#!/usr/bin/env python3
"""B09 WP106 (F397, R14-10c) oracle: the Bio.AlignIO writers of the legacy Bio.Align.MultipleSeqAlignment of Biopython 1.88.

Seqeron API: AlignIo.Write(alignments, format) / AlignIo.Format(alignment, format) (Seqeron.Genomics.Alignment).
Reference (run here): `Bio.AlignIO.write(alignments, handle, format)` into a StringIO (the file text) or its exception (type + message);
the formats are the ones the module knows (fasta, fasta-2line, clustal, phylip, phylip-sequential, phylip-relaxed, stockholm, nexus, maf, mauve, tab, pir) and the refusals of the others (emboss / msf / ... "supported, but not writing", the binary formats' StreamModeError, upper-case names, empty name).
Output JSONL.GZ rows: {id, format, alignments: [{records: [{id, name, description, seq, annotations, letter_annotations, dbxrefs}], annotations, column_annotations, private: {_version, _star_info, _annotations}}], result: {kind: text, value} | {kind: error, type, message}, count}
  (count = the return value of AlignIO.write).
Usage: python3 scripts/alignment/generate_alignio_writer_oracle.py OUT.jsonl.gz [casesPerFormat=320] [seed=20261209]   (needs Biopython 1.88; the output is byte-identical on every run)
"""
import gzip, io, json, random, sys, warnings
import Bio
from Bio import AlignIO
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
warnings.simplefilter('ignore')

FORMATS = ['fasta', 'fasta-2line', 'clustal', 'phylip', 'phylip-sequential', 'phylip-relaxed', 'stockholm', 'nexus', 'maf', 'mauve', 'tab', 'pir']
REFUSED = ['emboss', 'msf', 'ig', 'fasta-m10', 'nib', 'sff', 'xdna', 'seqxml', 'unknown-format', 'FASTA', 'Stockholm', '']

IDS = ['seq1', 'seq2', 'sp|P12345|ABC_HUMAN', 'gi|12|ref|NM_1.2|', 'name with space', 'x:y;z', "q'uote", 'A', 'Homo_sapiens_chr1_region_long_identifier', 'a(b)[c],d', 'tab_1', '12345', 'ID.copy', 'seq1', ' lead', 'trail ', 'chr1', 'chr2', '1', '2', '<unknown id>', 'a\tb', '']
FRIENDLY = ['s%d', 'Seq_%d', 'taxon%d', 'row_%d_x']
NAMES = ['', 'n', 'seq1', 'name 2', '7', '12', 'x/1-5', '<unknown name>', 'PF00001']
DESCS = ['', '', 'alpha beta', 'hypothetical protein [Homo sapiens]', 'two\nlines', 'cr\rtext', 'starts with id seq1 more', 'seq1', 'a description with several words', '<unknown description>', '  padded  ']


def rand_id(rnd, i, mode):
    if mode == 'friendly':
        return rnd.choice(FRIENDLY) % i
    if mode == 'unique':
        return 'r%d_%s' % (i, rnd.choice(['', 'x', 'long_identifier_here']))
    return rnd.choice(IDS) if rnd.random() < 0.75 else 'r%d' % i


def rand_seq(rnd, length, mol, gap_rate, dots=False):
    alpha = {'DNA': 'ACGTACGTN', 'RNA': 'ACGUACGUN', 'protein': 'ACDEFGHIKLMNPQRSTVWYX*'}[mol]
    out = []
    while len(out) < length:
        if rnd.random() < gap_rate:
            out.extend(rnd.choice('-.') if dots and rnd.random() < 0.5 else '-' for _ in range(rnd.randint(1, 4)))
        else:
            out.append(rnd.choice(alpha))
    return ''.join(out[:length])


def make_alignment(rnd, fmt, case):
    n = rnd.choice([0, 1, 1, 2, 2, 3, 3, 4, 5, 8]) if rnd.random() < 0.97 else rnd.choice([0, 6])
    length = rnd.choice([0, 1, 4, 11, 25, 49, 50, 51, 70, 71, 79, 80, 81, 100, 140, 160]) if rnd.random() < 0.92 else rnd.choice([1000, 1001, 1100, 2100])
    if fmt in ('phylip', 'phylip-sequential', 'phylip-relaxed', 'clustal', 'nexus') and rnd.random() < 0.8 and length == 0:
        length = rnd.choice([11, 25, 60])
    if n == 0 and rnd.random() < 0.7:
        n = rnd.choice([1, 2, 3])
    mol = rnd.choice(['DNA', 'DNA', 'RNA', 'protein'])
    mode = rnd.choice(['friendly', 'friendly', 'unique', 'wild'])
    gap_rate = rnd.choice([0.0, 0.05, 0.15, 0.3])
    dots = rnd.random() < 0.06
    records = []
    consistent = rnd.random() < (0.9 if fmt == 'nexus' else 0.5)
    for i in range(n):
        seq = rand_seq(rnd, length, mol, gap_rate, dots)
        ann = {}
        if consistent or rnd.random() < 0.5:
            ann['molecule_type'] = rnd.choice([mol, mol, mol, {'DNA': 'genomic DNA', 'RNA': 'mRNA', 'protein': 'protein'}[mol]]) if (consistent or rnd.random() < 0.9) else rnd.choice(['DNA', 'RNA', 'protein'])
        if fmt in ('stockholm', 'maf', 'mauve'):
            if rnd.random() < 0.5: ann['start'] = rnd.randint(0, 5000)
            if rnd.random() < 0.5: ann['end'] = rnd.randint(0, 9000)
            if rnd.random() < 0.5: ann['strand'] = rnd.choice([1, -1, 0, 1])
            if rnd.random() < 0.3: ann['size'] = rnd.randint(0, 3000)
            if rnd.random() < 0.3: ann['srcSize'] = rnd.randint(0, 9999999)
        if fmt == 'stockholm':
            if rnd.random() < 0.4: ann['accession'] = rnd.choice(['P12345', 'seq1', 'AC 1', 'a\nb'])
            if rnd.random() < 0.3: ann['organism'] = rnd.choice(['Homo sapiens', 'Mus musculus', '', 'x\ny'])
            if rnd.random() < 0.2: ann['organism_classification'] = 'Eukaryota; Metazoa'
            if rnd.random() < 0.2: ann['look'] = rnd.choice(['a', 'b c'])
            if rnd.random() < 0.2: ann['other key'] = 'ignored'
        letter = {}
        if fmt == 'stockholm':
            for key in rnd.sample(['secondary_structure', 'surface_accessibility', 'transmembrane', 'posterior_probability', 'ligand_binding', 'active_site', 'intron', 'unknown_key'], rnd.choice([0, 0, 1, 2])):
                letter[key] = ''.join(rnd.choice('HEC.-<>') for _ in range(length)) if rnd.random() < 0.9 else ''.join(rnd.choice('HE') for _ in range(max(0, length - 1)))
        if rnd.random() < 0.12:
            letter['phred_quality'] = [rnd.randint(0, 40) for _ in range(length)]
        name = rnd.choice(NAMES) if rnd.random() < 0.6 else None
        description = rnd.choice(DESCS) if rnd.random() < 0.65 else None
        if rnd.random() < 0.02:
            description = rnd.choice([' ', '\t'])      # white space only: FastaWriter's description.split(None, 1)[0] raises IndexError
        rid = rand_id(rnd, i, mode)
        if fmt == 'stockholm' and rnd.random() < 0.15 and 'accession' in ann:
            ann['accession'] = rid
            name = rnd.choice(['namex', 'PF00001', 'a b'])
        if fmt in ('phylip', 'phylip-sequential') and rnd.random() < 0.15 and records:
            rid = records[0]['id'][:10] + 'zz'
        if fmt == 'mauve' and rnd.random() < 0.3:
            name = str(rnd.randint(1, 5))
        if fmt == 'mauve' and rnd.random() < 0.25 and 'start' in ann and 'end' in ann:
            name = '%s/%s-%s' % (rnd.choice(['x', 'y']), ann['start'], ann['end'])
        records.append({'id': rid, 'name': name, 'description': description, 'seq': seq, 'annotations': ann, 'letter_annotations': letter, 'dbxrefs': rnd.choice([[], [], ['PDB; 1abc A;'], ['PDB; 1abc A;', 'SP; Q9 x;'], ['x\ny']])})
    column = {}
    if n > 0 and length > 0:
        if rnd.random() < 0.5 and fmt in ('clustal', 'stockholm'):
            column['clustal_consensus'] = ''.join(rnd.choice('*:. ') for _ in range(length)) if rnd.random() < 0.9 else '*' * max(0, length - 3)
        if fmt == 'stockholm':
            for key in rnd.sample(['secondary_structure', 'reference_annotation', 'model_mask', 'surface_accessibility', 'transmembrane', 'posterior_probability', 'ligand_binding', 'active_site', 'intron', 'custom'], rnd.choice([0, 0, 1, 2, 3])):
                column[key] = ''.join(rnd.choice('<>.x-') for _ in range(length))
    private = {}
    if fmt == 'clustal' and rnd.random() < 0.3:
        private['_version'] = rnd.choice(['2.0.5', '1.83', '1.81', '', '2.1', '1.7'])
    if fmt == 'clustal' and rnd.random() < 0.15 and length > 0:
        private['_star_info'] = ''.join(rnd.choice('*:. ') for _ in range(length))
    if fmt == 'maf' and rnd.random() < 0.6:
        private['_annotations'] = {k: v for k, v in [('score', rnd.choice([0, 12.5, 1234, -3.25])), ('pass', rnd.choice([1, 2])), ('other', 'x')] if rnd.random() < 0.6}
    return records, column, private


def build(spec):
    recs = []
    for r in spec['records']:
        kw = {}
        if r['id'] is not None: kw['id'] = r['id']
        if r['name'] is not None: kw['name'] = r['name']
        if r['description'] is not None: kw['description'] = r['description']
        rec = SeqRecord(Seq(r['seq']), annotations=dict(r['annotations']), dbxrefs=list(r['dbxrefs']), **kw)
        for k, v in r['letter_annotations'].items():
            try:
                rec.letter_annotations[k] = v
            except Exception:
                pass
        recs.append(rec)
    al = MultipleSeqAlignment(recs, annotations=dict(spec['annotations']))
    if spec['column_annotations']:
        al.column_annotations = dict(spec['column_annotations'])
    for k, v in spec['private'].items():
        setattr(al, k, v)
    return al


def snapshot(al):
    # the spec the C# side builds from: what Python really holds (defaults filled in; letter annotations that failed the length check are absent)
    recs = []
    for r in al:
        recs.append({'id': r.id, 'name': r.name, 'description': r.description, 'seq': str(r.seq), 'annotations': dict(r.annotations),
                     'letter_annotations': {k: (v if isinstance(v, str) else list(v)) for k, v in r.letter_annotations.items()}, 'dbxrefs': list(r.dbxrefs)})
    return recs


def run(alignments, fmt):
    buf = io.StringIO()
    try:
        count = AlignIO.write(alignments, buf, fmt)
        return {'kind': 'text', 'value': buf.getvalue()}, count
    except BaseException as e:  # noqa
        return {'kind': 'error', 'type': type(e).__name__, 'message': str(e)}, None


def main(outfile, per, seed):
    rnd = random.Random(seed)
    rows = []
    for fmt in FORMATS + REFUSED:
        count_cases = 3 * per if fmt in FORMATS else 6
        texts = 0
        for case in range(count_cases):
            if fmt in FORMATS and texts >= per and case >= per * 11 // 10:
                break
            k = rnd.choice([1, 1, 1, 2, 3, 0]) if fmt not in ('nexus', 'tab') else rnd.choice([1] * 12 + [2, 0])
            if fmt in REFUSED: k = 1
            specs, als = [], []
            for _ in range(k):
                records, column, private = make_alignment(rnd, fmt if fmt in FORMATS else 'fasta', case)
                spec = {'records': records, 'annotations': {}, 'column_annotations': column, 'private': private}
                try:
                    al = build(spec)
                except Exception:
                    continue
                specs.append({'records': snapshot(al), 'annotations': dict(al.annotations), 'column_annotations': dict(al.column_annotations), 'private': {k2: getattr(al, k2) for k2 in private if hasattr(al, k2)}})
                als.append(al)
            result, count = run(als, fmt)
            texts += result['kind'] == 'text'
            rows.append(json.dumps({'id': len(rows), 'format': fmt, 'alignments': specs, 'result': result, 'count': count}))
    with open(outfile, 'wb') as raw, gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0) as f:
        f.write(('\n'.join(rows) + '\n').encode())
    print(len(rows), 'rows')


if __name__ == '__main__':
    if Bio.__version__ != '1.88':
        print('WARNING: Biopython', Bio.__version__, 'is not 1.88', file=sys.stderr)
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 320, int(sys.argv[3]) if len(sys.argv) > 3 else 20261209)
