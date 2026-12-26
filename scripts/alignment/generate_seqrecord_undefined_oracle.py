#!/usr/bin/env python3
"""B09 WP108c (F408) oracle: slicing and addition of Bio.SeqRecord.SeqRecord with sequences of undefined or partially defined content (Bio.Seq 1.88: Seq(None, length=n) and Seq({start: letters}, length=n)).

Seqeron API: SeqContent (Defined / Undefined / Partial, Slice, Add, ReverseComplement, At, Repr, Text, DefinedRanges) and SeqRecord.Slice, SeqRecord.Add, SeqRecord.AddLeft (Seqeron.Genomics.Alignment).
Reference (run here): generated records whose sequence is defined (text), undefined (length only) or partially defined (a length and 1 - 4 known segments, some adjacent, some invalid) with features, per-letter
annotations and annotations; per row one operation:
  slice - record[start:stop:step] (None, negative and out-of-range bounds; steps None, 1, 2, 3, 5, -1, -2, -3, -7, 0) and record[i] for three indices of the source record
  add   - record + record, record + str, record + Seq, str + record, Seq + record (the Seq operand is defined, undefined or partially defined)
  extract - feature.extract(parent Seq) of a generated feature (simple / compound locations, strands, references) from a defined, undefined or partially defined parent (SeqFeature.Extract with PythonSeq.Content)
Every sequence is snapshotted as {len, repr, str (or the UndefinedSequenceError), defined, defined_ranges, storage (bytes / undefined / partial), segments (the dict of the partial storage in its insertion order),
reverse_complement (repr or the error)}; a record as {seq, id, name, description, annotations, letter_annotations, dbxrefs, features}.
Output JSONL.GZ rows: {id, op, spec..., result: {kind: ok, value} | {kind: error, type, message}}.
Usage: python3 scripts/alignment/generate_seqrecord_undefined_oracle.py OUT.jsonl.gz [casesPerOp=400] [seed=20261210]   (needs Biopython 1.88; the output is byte-identical on every run)
"""
import gzip, json, random, sys, warnings
import Bio
from Bio.Seq import Seq, _PartiallyDefinedSequenceData, _UndefinedSequenceData
from Bio.SeqRecord import SeqRecord
sys.path.insert(0, __file__.rsplit('/', 1)[0] if '/' in __file__ else '.')
import generate_seqfeature_oracle as base
warnings.simplefilter('ignore')

LENGTHS = [0, 1, 2, 3, 5, 8, 12, 20, 33, 61, 75, 100]
SLICE_STEPS = [None, None, 1, 1, 2, 3, 5, -1, -1, -2, -3, -7]


def rletters(rnd, n):
    return ''.join(rnd.choice('ACGTNacgtRYKMSWBDHV') for _ in range(n))


def rseq_spec(rnd, length=None, kinds=(('defined', 25), ('undefined', 30), ('partial', 45))):
    """The spec of one Seq: {'k': 'defined', 'text'} | {'k': 'undefined', 'length'} | {'k': 'partial', 'length', 'segments': [[start, text], ...]}."""
    n = rnd.choice(LENGTHS) if length is None else length
    k = rnd.choices([a for a, _ in kinds], [w for _, w in kinds])[0]
    if k == 'defined' or (k == 'partial' and n < 2):
        return {'k': 'defined', 'text': rletters(rnd, n)}
    if k == 'undefined':
        return {'k': 'undefined', 'length': n}
    # known segments laid out in order with gaps; some touch each other (they are merged), a few are invalid
    segments = []
    pos = 0
    for _ in range(rnd.choice([1, 1, 2, 2, 3, 4])):
        gap = rnd.choice([0, 0, 1, 2, 3, 5])
        start = pos + gap
        if start >= n:
            break
        size = rnd.randint(1, min(n - start, rnd.choice([3, 8, 70])))
        segments.append([start, rletters(rnd, size)])
        pos = start + size
    if not segments:
        segments = [[0, rletters(rnd, 1)]]
    if rnd.random() < 0.05 and len(segments) > 1:
        segments[1][0] = segments[0][0] + max(0, len(segments[0][1]) - 1)             # overlapping
    if rnd.random() < 0.04:
        segments[-1][1] += rletters(rnd, n)                                             # beyond the length
    rnd.shuffle(segments) if rnd.random() < 0.3 else None                              # the dict order does not matter, the constructor sorts
    return {'k': 'partial', 'length': n, 'segments': segments}


def build_seq(s):
    if s['k'] == 'defined':
        return Seq(s['text'])
    if s['k'] == 'undefined':
        return Seq(None, length=s['length'])
    return Seq({a: b for a, b in s['segments']}, length=s['length'])


def seq_snap(q):
    d = q._data
    storage = 'bytes' if isinstance(d, bytes) else 'undefined' if isinstance(d, _UndefinedSequenceData) else 'partial'
    out = {'len': len(q), 'repr': repr(q), 'str': base.guard(lambda: str(q)), 'defined': q.defined, 'defined_ranges': [list(r) for r in q.defined_ranges], 'storage': storage}
    if storage == 'partial':
        out['segments'] = [[k, v.decode('ascii')] for k, v in d._data.items()]
    out['reverse_complement'] = base.guard(lambda: repr(q.reverse_complement()))
    return out


def rrecord(rnd, seq_spec=None, with_letters=True):
    sq = rseq_spec(rnd) if seq_spec is None else seq_spec
    n = sq['length'] if sq['k'] != 'defined' else len(sq['text'])
    letter = {}
    if with_letters and rnd.random() < 0.4:
        letter['secondary_structure'] = ''.join(rnd.choice('HEC') for _ in range(n))
    if with_letters and rnd.random() < 0.3:
        letter['phred_quality'] = [rnd.randint(0, 40) for _ in range(n)]
    ann = {}
    if rnd.random() < 0.5: ann['molecule_type'] = rnd.choice(['DNA', 'mRNA', 'protein'])
    if rnd.random() < 0.3: ann['organism'] = rnd.choice(['Homo sapiens', 'x'])
    return {'seq': sq, 'id': rnd.choice(['r1', 'r2', 'same']), 'name': rnd.choice(['n1', 'n2', 'same']), 'description': rnd.choice(['d1', 'd2', 'same', '']), 'annotations': ann,
            'letter_annotations': letter, 'dbxrefs': rnd.choice([[], ['db:1'], ['db:1', 'db:2']]), 'features': [base.rfeature(rnd, n) for _ in range(rnd.choice([0, 1, 2, 3, 5]))]}


def build_record(s):
    rec = SeqRecord(build_seq(s['seq']), id=s['id'], name=s['name'], description=s['description'], annotations=dict(s['annotations']), dbxrefs=list(s['dbxrefs']))
    for k, v in s['letter_annotations'].items():
        rec.letter_annotations[k] = v
    for f in s['features']:
        rec.features.append(base.build_feature(f))
    return rec


def record_snap(r):
    return {'seq': seq_snap(r.seq), 'id': r.id, 'name': r.name, 'description': r.description, 'annotations': json.loads(json.dumps(dict(r.annotations))),
            'letter_annotations': {k: (v if isinstance(v, str) else list(v)) for k, v in r.letter_annotations.items()}, 'dbxrefs': list(r.dbxrefs),
            'features': [base.feature_snap(f) for f in r.features]}


def length_of(sq):
    return len(sq['text']) if sq['k'] == 'defined' else sq['length']


def slice_row(rnd, i):
    spec = rrecord(rnd, rseq_spec(rnd, kinds=(('defined', 20), ('undefined', 20), ('partial', 60))))
    n = length_of(spec['seq'])

    def b():
        return rnd.choice([None, None, rnd.randint(-n - 3, n + 3)])
    sl = [b(), b(), rnd.choice(SLICE_STEPS) if rnd.random() > 0.03 else 0]
    probes = [rnd.randint(-n - 2, n + 2) for _ in range(3)]

    def work():
        rec = build_record(spec)
        out = {'slice': record_snap(rec[slice(*sl)])}
        out['index'] = [base.guard(lambda p=p: rec[p]) for p in probes]
        return out
    return {'op': 'slice', 'spec': spec, 'slice': sl, 'probes': probes, 'result': base.guard(work)}


def add_row(rnd, i):
    mode = rnd.choice(['rr', 'rr', 'rr', 'rs', 'rS', 'rS', 'sr', 'Sr', 'Sr'])
    left = rrecord(rnd, with_letters=mode == 'rr')
    right = rrecord(rnd, with_letters=mode == 'rr')
    if rnd.random() < 0.5 and mode == 'rr':
        right['id'], right['name'], right['description'] = left['id'], left['name'], left['description']
        right['annotations'] = dict(left['annotations'])
    if mode == 'rr' and rnd.random() < 0.5:
        for k in list(left['letter_annotations']):          # the same keys on both sides are concatenated
            if rnd.random() < 0.7:
                n = length_of(right['seq'])
                right['letter_annotations'][k] = ''.join(rnd.choice('HEC') for _ in range(n)) if isinstance(left['letter_annotations'][k], str) else [rnd.randint(0, 40) for _ in range(n)]
    text = rletters(rnd, rnd.choice([0, 3, 9]))
    operand = rseq_spec(rnd)

    def work():
        a = build_record(left)
        if mode == 'rr':
            return record_snap(a + build_record(right))
        if mode == 'rs':
            return record_snap(a + text)
        if mode == 'rS':
            return record_snap(a + build_seq(operand))
        if mode == 'sr':
            return record_snap(text + a)
        return record_snap(build_seq(operand) + a)
    return {'op': 'add', 'mode': mode, 'left': left, 'right': right, 'text': text, 'operand': operand, 'result': base.guard(work)}


def extract_row(rnd, i):
    sq = rseq_spec(rnd, kinds=(('defined', 15), ('undefined', 30), ('partial', 55)))
    n = length_of(sq)
    feature = base.rfeature(rnd, max(n, 1))
    feature['location'] = base.rloc(rnd, max(n, 1)) if feature['location'] is not None or rnd.random() < 0.5 else None

    def work():
        out = base.build_feature(feature).extract(build_seq(sq))
        return {'type': type(out).__name__, 'seq': seq_snap(out)}
    return {'op': 'extract', 'seq': sq, 'feature': feature, 'result': base.guard(work)}


def main(outfile, per, seed):
    rnd = random.Random(seed)
    rows = []
    for op, fn in (('slice', slice_row), ('add', add_row), ('extract', extract_row)):
        ok = 0
        i = 0
        while ok < per:
            row = fn(rnd, i)
            i += 1
            res = row['result']
            if res['kind'] == 'error' and res['type'] == 'ValueError' and 'step cannot be zero' not in res['message'] and rnd.random() < 0.85:
                continue            # the constructors' refusals are kept at a low rate
            row['id'] = len(rows)
            rows.append(row)
            ok += row['result']['kind'] == 'ok'
    with open(outfile, 'wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as f:
            for r in rows:
                f.write((json.dumps(r) + '\n').encode())
    print('biopython', Bio.__version__, 'rows', len(rows), file=sys.stderr)


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 400, int(sys.argv[3]) if len(sys.argv) > 3 else 20261210)
