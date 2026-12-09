#!/usr/bin/env python3
"""B09 WP106 (F397, R14-10c) oracle: Bio.SeqFeature locations / features and the feature handling of Bio.SeqRecord.SeqRecord (slicing, addition) of Biopython 1.88.

Seqeron API: Position / SimpleLocation / CompoundLocation / SeqFeature / SeqRecord.Features, SeqRecord.Slice, SeqRecord.Add / AddLeft (Seqeron.Genomics.Alignment).
Reference (run here): generated locations (every position class, strands, references, join / order / bond compounds), features and records; per row one operation:
  location - str, repr, len, int(start), int(end), strand, ref, ref_db, parts, _shift(n), _flip(L), `v in location`, list(location) for a few values
  feature  - str, repr, len, _shift(n), _flip(L)
  slice    - record[start:stop:step] (negative, out of range and None bounds; steps 1, 2, 3, -1, -2, 0)
  add      - record + record, record + str, str + record (the features of the right operand are shifted)
Output JSONL.GZ rows: {id, op, spec..., result: {kind: ok, value} | {kind: error, type, message}}.
Usage: python3 scripts/alignment/generate_seqfeature_oracle.py OUT.jsonl.gz [casesPerOp=320] [seed=20261209]   (needs Biopython 1.88; the output is byte-identical on every run)
"""
import gzip, json, random, sys, warnings
import Bio
from Bio.Seq import Seq
from Bio.SeqFeature import (SeqFeature, SimpleLocation, CompoundLocation, ExactPosition, UncertainPosition, UnknownPosition, WithinPosition,
                            BetweenPosition, BeforePosition, AfterPosition, OneOfPosition)
from Bio.SeqRecord import SeqRecord
warnings.simplefilter('ignore')


def rpos(rnd, base, lo=0):
    """A position spec at about `base`."""
    k = rnd.choices(['exact', 'uncertain', 'unknown', 'within', 'between', 'before', 'after', 'oneof'], [10, 2, 1, 2, 1, 2, 2, 1])[0]
    if k in ('exact', 'uncertain', 'before', 'after'):
        return {'k': k, 'v': base}
    if k == 'unknown':
        return {'k': k}
    if k in ('within', 'between'):
        other = base + rnd.randint(1, 4)
        left, right = (base, other) if rnd.random() < 0.5 else (other, base)
        left, right = min(left, right), max(left, right)
        return {'k': k, 'v': rnd.choice([left, right]) if rnd.random() < 0.92 else right + 1, 'left': left, 'right': right}
    choices = [{'k': 'exact', 'v': base}, {'k': rnd.choice(['exact', 'before', 'after']), 'v': base + rnd.randint(1, 5)}]
    if rnd.random() < 0.5: choices.append({'k': 'exact', 'v': base + rnd.randint(6, 9)})
    return {'k': 'oneof', 'v': base if rnd.random() < 0.9 else base + 100, 'choices': choices}


def build_pos(p):
    k = p['k']
    if k == 'exact': return ExactPosition(p['v'])
    if k == 'uncertain': return UncertainPosition(p['v'])
    if k == 'unknown': return UnknownPosition()
    if k == 'before': return BeforePosition(p['v'])
    if k == 'after': return AfterPosition(p['v'])
    if k == 'within': return WithinPosition(p['v'], p['left'], p['right'])
    if k == 'between': return BetweenPosition(p['v'], p['left'], p['right'])
    return OneOfPosition(p['v'], [build_pos(c) for c in p['choices']])


def rsimple(rnd, length, fuzzy=0.25):
    start = rnd.randint(0, max(0, length - 1))
    end = rnd.randint(start, length)
    if rnd.random() < 0.04: start, end = end + rnd.randint(1, 3), start       # start after end: ValueError
    spec = {'t': 'simple', 'start': {'k': 'exact', 'v': start}, 'end': {'k': 'exact', 'v': end}, 'strand': rnd.choice([None, 1, -1, 0, 1, -1, None]) if rnd.random() < 0.97 else 2}
    if rnd.random() < fuzzy: spec['start'] = rpos(rnd, start)
    if rnd.random() < fuzzy: spec['end'] = rpos(rnd, end)
    if rnd.random() < 0.06:
        spec['ref'] = rnd.choice(['AB000001.1', 'NC_1', 'x y'])
        if rnd.random() < 0.5: spec['ref_db'] = rnd.choice(['GenBank', 'db'])
    return spec


def rloc(rnd, length):
    if rnd.random() < 0.7:
        return rsimple(rnd, length)
    parts = [rsimple(rnd, length, 0.15) for _ in range(rnd.choice([1, 2, 2, 3, 4]))]
    return {'t': 'compound', 'parts': parts, 'op': rnd.choice(['join', 'join', 'order', 'bond'])}


def build_loc(s):
    if s is None:
        return None
    if s['t'] == 'simple':
        return SimpleLocation(build_pos(s['start']), build_pos(s['end']), s['strand'], s.get('ref'), s.get('ref_db'))
    return CompoundLocation([build_loc(p) for p in s['parts']], s['op'])


def rfeature(rnd, length):
    f = {'type': rnd.choice(['gene', 'CDS', 'misc_feature', 'domain', '']), 'id': rnd.choice(['<unknown id>', 'f1', 'rs123']),
         'qualifiers': rnd.choice([{}, {'gene': ['abc']}, {'note': ['one', 'two'], 'x': 'y'}]), 'location': rloc(rnd, length) if rnd.random() > 0.03 else None}
    return f


def build_feature(f):
    return SeqFeature(build_loc(f['location']), type=f['type'], id=f['id'], qualifiers=dict(f['qualifiers']))


def rrecord(rnd, letters_only_str=True):
    length = rnd.choice([0, 1, 5, 12, 25, 40, 60])
    seq = ''.join(rnd.choice('ACGT') for _ in range(length))
    letter = {}
    if rnd.random() < 0.4: letter['secondary_structure'] = ''.join(rnd.choice('HEC') for _ in range(length)) if (rnd.random() < 0.7 or letters_only_str) else [rnd.randint(0, 9) for _ in range(length)]
    if rnd.random() < 0.3: letter['phred_quality'] = [rnd.randint(0, 40) for _ in range(length)]
    ann = {}
    if rnd.random() < 0.5: ann['molecule_type'] = rnd.choice(['DNA', 'mRNA', 'protein'])
    if rnd.random() < 0.3: ann['organism'] = rnd.choice(['Homo sapiens', 'x'])
    return {'seq': seq, 'id': rnd.choice(['r1', 'r2', 'same']), 'name': rnd.choice(['n1', 'n2', 'same']), 'description': rnd.choice(['d1', 'd2', 'same', '']), 'annotations': ann,
            'letter_annotations': letter, 'dbxrefs': rnd.choice([[], ['db:1'], ['db:1', 'db:2']]), 'features': [rfeature(rnd, length) for _ in range(rnd.choice([0, 1, 2, 3, 5]))]}


def build_record(s):
    rec = SeqRecord(Seq(s['seq']), id=s['id'], name=s['name'], description=s['description'], annotations=dict(s['annotations']), dbxrefs=list(s['dbxrefs']))
    for k, v in s['letter_annotations'].items():
        rec.letter_annotations[k] = v
    for f in s['features']:
        rec.features.append(build_feature(f))
    return rec


def pos_snap(p):
    return repr(p)


def guard(fn):
    try:
        return {'kind': 'ok', 'value': fn()}
    except Exception as e:
        return err(e)


def loc_snap(loc):
    if loc is None:
        return None
    return {'str': guard(lambda: str(loc)), 'repr': guard(lambda: repr(loc)), 'strand': loc.strand, 'ref': loc.ref, 'ref_db': loc.ref_db, 'parts': len(loc.parts),
            'start': guard(lambda: repr(loc.start)), 'end': guard(lambda: repr(loc.end)), 'len': guard(lambda: len(loc)),
            'int_start': guard(lambda: int(loc.start)), 'int_end': guard(lambda: int(loc.end))}


def feature_snap(f):
    return {'type': f.type, 'id': f.id, 'qualifiers': json.loads(json.dumps(dict(f.qualifiers))), 'location': loc_snap(f.location), 'str': guard(lambda: str(f)), 'repr': guard(lambda: repr(f))}


def record_snap(r):
    return {'seq': str(r.seq), 'id': r.id, 'name': r.name, 'description': r.description, 'annotations': json.loads(json.dumps(dict(r.annotations))),
            'letter_annotations': {k: (v if isinstance(v, str) else list(v)) for k, v in r.letter_annotations.items()}, 'dbxrefs': list(r.dbxrefs), 'features': [feature_snap(f) for f in r.features]}


def err(e):
    return {'kind': 'error', 'type': type(e).__name__, 'message': str(e)}


def location_row(rnd, i):
    length = rnd.choice([10, 30, 60])
    spec = rloc(rnd, length)
    shift = rnd.choice([-5, -1, 0, 3, 10, 100])
    flip = rnd.choice([0, length, length + 7])
    probes = [rnd.randint(-2, length + 3) for _ in range(4)]

    def work():
        loc = build_loc(spec)
        out = {'loc': loc_snap(loc)}
        out['shift'] = guard(lambda: loc_snap(loc._shift(shift)))
        out['flip'] = guard(lambda: loc_snap(loc._flip(flip)))
        out['contains'] = [guard(lambda v=v: v in loc) for v in probes]
        out['list'] = guard(lambda: list(loc) if len(loc) < 200 else None)
        return out
    return {'op': 'location', 'spec': spec, 'shift': shift, 'flip': flip, 'probes': probes, 'result': guard(work)}


def feature_row(rnd, i):
    length = rnd.choice([10, 30, 60])
    spec = rfeature(rnd, length)
    shift = rnd.choice([-5, 0, 3, 10])
    flip = rnd.choice([0, length, length + 7])

    def work():
        f = build_feature(spec)
        out = {'feature': feature_snap(f)}
        out['len'] = guard(lambda: len(f))
        out['shift'] = guard(lambda: feature_snap(f._shift(shift)))
        out['flip'] = guard(lambda: feature_snap(f._flip(flip)))
        return out
    return {'op': 'feature', 'spec': spec, 'shift': shift, 'flip': flip, 'result': guard(work)}


def slice_row(rnd, i):
    spec = rrecord(rnd)
    n = len(spec['seq'])
    def b():
        return rnd.choice([None, None, rnd.randint(-n - 3, n + 3)])
    sl = [b(), b(), rnd.choice([None, 1, 1, 1, 2, 3, -1, -2, 1, 0 if rnd.random() < 0.05 else 1])]
    return {'op': 'slice', 'spec': spec, 'slice': sl, 'result': guard(lambda: record_snap(build_record(spec)[slice(*sl)]))}


def add_row(rnd, i):
    mode = rnd.choice(['rr', 'rr', 'rs', 'sr'])
    left = rrecord(rnd, letters_only_str=rnd.random() < 0.8)
    right = rrecord(rnd, letters_only_str=rnd.random() < 0.8)
    if rnd.random() < 0.5 and mode == 'rr':
        right['id'], right['name'], right['description'] = left['id'], left['name'], left['description']
        right['annotations'] = dict(left['annotations'])
    text = ''.join(rnd.choice('ACGT') for _ in range(rnd.choice([0, 3, 9])))

    def work():
        a = build_record(left)
        if mode == 'rr':
            return record_snap(a + build_record(right))
        if mode == 'rs':
            return record_snap(a + text)
        return record_snap(text + a)
    return {'op': 'add', 'mode': mode, 'left': left, 'right': right, 'text': text, 'result': guard(work)}


def main(outfile, per, seed):
    rnd = random.Random(seed)
    rows = []
    for op, fn in (('location', location_row), ('feature', feature_row), ('slice', slice_row), ('add', add_row)):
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
    with gzip.GzipFile(filename='', mode='wb', fileobj=open(outfile, 'wb'), mtime=0) as f:
        for r in rows:
            f.write((json.dumps(r) + '\n').encode())
    print('biopython', Bio.__version__, 'rows', len(rows), file=sys.stderr)


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 320, int(sys.argv[3]) if len(sys.argv) > 3 else 20261209)
