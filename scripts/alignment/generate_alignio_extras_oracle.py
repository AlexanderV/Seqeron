#!/usr/bin/env python3
"""B09 WP108 (F401, R15-7a items 5 and 8) oracle: what generate_alignio_writer_oracle.py left out, Bio.AlignIO.write of Biopython 1.88.

Seqeron API: AlignIo.Write(alignments, format) (Seqeron.Genomics.Alignment).
Two groups, both built from the generator of the WP106 oracle (same record model, same row layout):
  accession  stockholm alignments whose records carry an `accession` annotation that is NOT a string (None, bool, int, float, list, dict): the writer calls
             `text.replace(...)` on it, the reference answer is the exact AttributeError text ("'int' object has no attribute 'replace'");
  astral     every format of the WP106 oracle with identifiers, names, descriptions and sequences that hold characters outside the Basic Multilingual Plane
             (Python measures, slices and pads str in code points, .NET strings in UTF-16 units): the file text and the errors must still be equal.
Output JSONL.GZ rows: {id, group, format, alignments: [...], result: {kind: text, value} | {kind: error, type, message}, count}.
Usage: python3 scripts/alignment/generate_alignio_extras_oracle.py OUT.jsonl.gz [casesPerGroupFormat=330] [seed=20261209]   (needs Biopython 1.88; the output is byte-identical on every run)
"""
import gzip, json, os, random, sys, warnings

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import generate_alignio_writer_oracle as base  # noqa: E402
import Bio  # noqa: E402

warnings.simplefilter('ignore')

ASTRAL = ['\U0001F600', '\U0001D538', '\U00010348', '\U00020000', '\U0001F9EC', '\U0001D7D8', '\U0010FFFF', '\U00010000']
BMP_WIDE = ['é', '中', '́', '​', ' ']
BAD_ACCESSIONS = [None, True, False, 0, 7, -3, 12345678901234567890, 1.5, 2.0, [], ['P1'], ['P1', 'P2'], {}, {'a': 1}]


def inject(rnd, text, rate):
    if not text:
        return text
    out = list(text)
    for i in range(len(out)):
        if rnd.random() < rate:
            out[i] = rnd.choice(ASTRAL if rnd.random() < 0.8 else BMP_WIDE)
    return ''.join(out)


def astral_record(rnd, rec):
    rec = dict(rec)
    rec['id'] = inject(rnd, rec['id'], 0.25)
    if rec['name'] is not None:
        rec['name'] = inject(rnd, rec['name'], 0.25)
    if rec['description'] is not None:
        rec['description'] = inject(rnd, rec['description'], 0.15)
    # the sequence keeps its length in code points; gap characters stay (they carry the column structure)
    rec['seq'] = ''.join(rnd.choice(ASTRAL) if (c not in '-.' and rnd.random() < 0.12) else c for c in rec['seq'])
    return rec


def build_group(rnd, fmt, group):
    """One alignment spec (records / annotations / column annotations / private) for the format."""
    records, column, private = base.make_alignment(rnd, fmt, 0)
    if group == 'accession':
        if not records:
            return None
        for rec in records:
            ann = dict(rec['annotations'])
            if rnd.random() < 0.5:
                ann['accession'] = rnd.choice(BAD_ACCESSIONS)
            rec['annotations'] = ann
        if not any('accession' in r['annotations'] and not isinstance(r['annotations']['accession'], str) for r in records):
            records[0]['annotations']['accession'] = rnd.choice(BAD_ACCESSIONS)
    else:
        records = [astral_record(rnd, r) for r in records]
        if rnd.random() < 0.3:
            private = dict(private)
    return {'records': records, 'annotations': {}, 'column_annotations': column, 'private': private}


def main(outfile, per, seed):
    rnd = random.Random(seed)
    rows = []
    for group, formats in (('accession', ['stockholm']), ('astral', base.FORMATS)):
        for fmt in formats:
            texts = errors = tries = 0
            while ((texts < per or errors < per // 10) if group == 'astral' else texts + errors < per) and tries < per * 40:
                tries += 1
                k = rnd.choice([1, 1, 1, 2]) if fmt != 'nexus' else 1
                specs, als = [], []
                for _ in range(k):
                    spec = build_group(rnd, fmt, group)
                    if spec is None:
                        continue
                    try:
                        al = base.build(spec)
                    except Exception:
                        continue
                    specs.append({'records': base.snapshot(al), 'annotations': dict(al.annotations), 'column_annotations': dict(al.column_annotations), 'private': {k2: getattr(al, k2) for k2 in spec['private'] if hasattr(al, k2)}})
                    als.append(al)
                if not als:
                    continue
                result, count = base.run(als, fmt)
                if result['kind'] == 'text':
                    if texts >= per:
                        continue
                    texts += 1
                else:
                    if errors >= max(per // 10, 30) and group == 'astral':
                        continue
                    errors += 1
                rows.append(json.dumps({'id': len(rows), 'group': group, 'format': fmt, 'alignments': specs, 'result': result, 'count': count}))
    with open(outfile, 'wb') as raw, gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0) as f:
        f.write(('\n'.join(rows) + '\n').encode())
    print(len(rows), 'rows')


if __name__ == '__main__':
    if Bio.__version__ != '1.88':
        print('WARNING: Biopython', Bio.__version__, 'is not 1.88', file=sys.stderr)
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 330, int(sys.argv[3]) if len(sys.argv) > 3 else 20261209)
