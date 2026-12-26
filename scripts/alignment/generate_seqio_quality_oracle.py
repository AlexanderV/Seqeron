#!/usr/bin/env python3
"""B09 WP108 (F403, R15-7a item 7, first part) oracle: the quality-score writers of Bio.SeqIO behind Bio.AlignIO.write of Biopython 1.88.

Seqeron API: AlignIo.Write(alignments, format) for fastq, fastq-sanger, fastq-solexa, fastq-illumina, qual, phd (Seqeron.Genomics.Alignment, SeqIoQualityWriters).
Reference (run here): `Bio.AlignIO.write(alignments, handle, format)` (it hands every alignment to `SeqIO.write`) with records that carry `phred_quality` / `solexa_quality` / `peak_location` letter annotations:
integers inside and outside the pre-computed tables, integral and fractional floats, scores above the truncation limits (93 for Sanger, 62 for Solexa / Illumina), below -5, negative, None entries, huge integers, a string as annotation, both annotations or none,
descriptions that start with the identifier / are blank / contain line breaks, empty and astral sequences, PHD comments of every keyword with values of every type (`trim` as the tuple that the PHD parser stores).
Output JSONL.GZ rows: {id, format, group, alignments: [...], result: {kind: text, value} | {kind: error, type, message}, count, warnings: ["BiopythonWarning: ..."]};
group `nonterminating`: a QUAL record whose first score is wider than the 60 columns of the writer (data.rfind returns -1 and the loop of the writer never ends): the reference runs under a wall limit of 0.6 s (SIGALRM) and 3 GiB (RLIMIT_AS), a row is kept
only when THREE runs in a row hit a limit and the same alignment with narrow scores returns.
Usage: python3 scripts/alignment/generate_seqio_quality_oracle.py OUT.jsonl.gz [casesPerFormat=330] [seed=20261209]   (needs Biopython 1.88; the output is byte-identical on every run)
"""
import gzip, io, json, os, random, resource, signal, sys, warnings

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import generate_alignio_writer_oracle as base  # noqa: E402
import Bio  # noqa: E402
from Bio import AlignIO  # noqa: E402
from Bio.Align import MultipleSeqAlignment  # noqa: E402
from Bio.Seq import Seq  # noqa: E402
from Bio.SeqRecord import SeqRecord  # noqa: E402

FORMATS = ['fastq', 'fastq-sanger', 'fastq-solexa', 'fastq-illumina', 'qual', 'phd']
ASTRAL = ['\U0001F600', '\U0001D538', '\U00010348']
IDS = ['read1', 'r2', 'SRR001666.1', 'sp|P1|x', 'with space', 'a:b', 'x', '', 'id\nbreak', 'id\rcr', '<unknown id>', 'é中']
DESCS = [None, None, '', 'desc words', 'read1 length=36', 'r2 and more', ' ', '\t', 'two\nlines', 'cr\rhere', '<unknown description>', 'x y z', 'SRR001666.1 extra']
NONTERMINATION_SECONDS = 0.6


class Timeout(Exception):
    pass


def _alarm(signum, frame):
    raise Timeout()


def rseq(rnd, length):
    alphabet = rnd.choice(['ACGT', 'ACGT', 'ACGTN', 'acgtn', 'ACGTRYKMSWBDHVN-'])
    s = [rnd.choice(alphabet) for _ in range(length)]
    if length and rnd.random() < 0.05:
        for _ in range(rnd.randint(1, 3)):
            s[rnd.randrange(length)] = rnd.choice(ASTRAL)
    return ''.join(s)


def phred_score(rnd, style):
    if style == 'typical':
        return rnd.randint(0, 45)
    if style == 'edge':
        return rnd.choice([0, 1, 5, 40, 61, 62, 63, 64, 90, 92, 93, 94, 95, 100, 126, 200])
    if style == 'float':
        return rnd.choice([rnd.uniform(0, 70), float(rnd.randint(0, 60)), rnd.randint(0, 60) + 0.5, rnd.randint(0, 60) + 0.49, 62.4999, 62.5, 93.4999, 93.5, 0.0, -0.0, 1e-9, 0.25])
    if style == 'neg':
        return rnd.choice([-1, -5, -40, -3.5, -0.5, rnd.randint(-80, 120)])
    if style == 'big':
        return rnd.choice([10 ** 30, 5000, 12345, 10 ** 300, 3200, 3081])
    return True if rnd.random() < 0.5 else False


def solexa_score(rnd, style):
    if style == 'typical':
        return rnd.randint(-5, 40)
    if style == 'edge':
        return rnd.choice([-5, -6, -10, 0, 1, 61, 62, 63, 93, 94, 100, -100])
    if style == 'float':
        return rnd.choice([rnd.uniform(-8, 70), float(rnd.randint(-5, 60)), rnd.randint(-5, 60) + 0.5, -5.0, -5.5, 62.5, 62.4999, 0.0, 1e-9])
    if style == 'neg':
        return rnd.choice([-20, -7, -5.5, -1000, rnd.randint(-80, 120)])
    if style == 'big':
        return rnd.choice([10 ** 30, 5000, 12345, 3200, 3081, -10 ** 30])
    return rnd.choice([True, False])


def scores(rnd, length, kind):
    style = rnd.choices(['typical', 'edge', 'float', 'neg', 'big', 'bool'], [48, 18, 14, 8, 4, 2])[0]
    fn = phred_score if kind == 'phred' else solexa_score
    out = [fn(rnd, style if rnd.random() < 0.8 else 'typical') for _ in range(length)]
    if length and rnd.random() < 0.07:
        out[rnd.randrange(length)] = None
    return out


def peaks(rnd, length):
    out = [rnd.randint(1, 5000) for _ in range(length)]
    r = rnd.random()
    if r < 0.05 and length:
        out[rnd.randrange(length)] = None
    elif r < 0.12:
        out = [rnd.choice([1.5, 7.9, -2.2, 3.0, 100]) for _ in range(length)]
    elif r < 0.15:
        out = ''.join(rnd.choice('abc') for _ in range(length))
    return out


def phd_annotations(rnd):
    ann = {}
    if rnd.random() < 0.6:
        ann['molecule_type'] = 'DNA'
    for key in ['chromat_file', 'abi_thumbprint', 'phred_version', 'call_method', 'quality_levels', 'time', 'trace_array_min_index', 'trace_array_max_index', 'chem', 'dye']:
        if rnd.random() < 0.35:
            ann[key] = rnd.choice(['file.ab1', '0', 'phred version=0.020425.c', 'ABI 3730', 'Mon Jan  1 00:00:00 2007', 0, 1, 50, 648, 0.0, 2.5, False, True, '', None, [], [1, 2], ['a'], {}, {'k': 1}, 'x\ny'])
    if rnd.random() < 0.4:
        ann['trim'] = rnd.choice([[1, 400, 0.05], [0, 10, 0.1], ['1', '2', 3], [1, 2], [1, 2, 3, 4], [], [1, 2, None], [1, 2, 'x'], [1, 2, True], [None, [1], {'a': 1}], 'abc', 5, {'a': 1}, [10 ** 25, -3, 1e-5], [1, 2, [3]]])
    if rnd.random() < 0.35:
        ann['trace_peak_area_ratio'] = rnd.choice([0.1234, 0.5, 1, 0, 0.0, 2, 'x', '0.5', [], [1], None, True, False, 3.14159265, 1e-7, 10 ** 30, {}, {'a': 1}, 123456.789])
    return ann


def make_record(rnd, fmt, length, rid):
    ann = phd_annotations(rnd) if fmt == 'phd' or rnd.random() < 0.05 else ({'molecule_type': 'DNA'} if rnd.random() < 0.3 else {})
    letter = {}
    r = rnd.random()
    has_phred = r < 0.62 or r > 0.93
    has_solexa = (0.4 < r < 0.85) or r > 0.93
    if fmt in ('fastq-solexa',) and rnd.random() < 0.3:
        has_solexa = True
    if has_phred:
        letter['phred_quality'] = scores(rnd, length, 'phred')
    if has_solexa:
        letter['solexa_quality'] = scores(rnd, length, 'solexa')
    if rnd.random() < 0.03 and length:
        letter[rnd.choice(['phred_quality', 'solexa_quality'])] = ''.join(rnd.choice('I5+!') for _ in range(length))   # a string, not scores
    if fmt == 'phd' and rnd.random() < 0.6 and length:
        letter['peak_location'] = peaks(rnd, length)
    return {'id': rid, 'name': rnd.choice([None, 'n1', 'name two']), 'description': rnd.choice(DESCS), 'seq': rseq(rnd, length), 'annotations': ann, 'letter_annotations': letter, 'dbxrefs': []}


def make_spec(rnd, fmt):
    n = rnd.choice([1, 1, 1, 2, 3, 0])
    length = rnd.choice([0, 1, 2, 5, 9, 17, 30, 45, 70]) if rnd.random() < 0.97 else 0
    records = []
    for i in range(n):
        rid = rnd.choice(IDS) if rnd.random() < 0.8 else f'r{i}'
        rec = make_record(rnd, fmt, length, rid)
        if rec['description'] and rid and rnd.random() < 0.25:
            rec['description'] = rid + ' ' + rnd.choice(['x', 'y z'])
        records.append(rec)
    return {'records': records, 'annotations': {}, 'column_annotations': {}, 'private': {}}


def build(spec):
    recs = []
    for r in spec['records']:
        kw = {}
        for k in ('id', 'name', 'description'):
            if r[k] is not None:
                kw[k] = r[k]
        ann = dict(r['annotations'])
        if isinstance(ann.get('trim'), list):
            ann['trim'] = tuple(ann['trim'])           # the PHD parser stores the trim as a tuple
        rec = SeqRecord(Seq(r['seq']), annotations=ann, dbxrefs=list(r['dbxrefs']), **kw)
        for k, v in r['letter_annotations'].items():
            rec.letter_annotations[k] = v
        recs.append(rec)
    return MultipleSeqAlignment(recs)


def run(alignments, fmt):
    """(result, count, warnings), or None when the write does not end (such a case belongs to the group `nonterminating`)."""
    buf = io.StringIO()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        try:
            count = guarded_for(NONTERMINATION_SECONDS, lambda: AlignIO.write(alignments, buf, fmt))
            result = {'kind': 'text', 'value': buf.getvalue()}
        except (Timeout, MemoryError):
            return None
        except BaseException as e:  # noqa
            count = None
            result = {'kind': 'error', 'type': type(e).__name__, 'message': str(e)}
    return result, count, [f'{w.category.__name__}: {w.message}' for w in caught]


def guarded_for(seconds, fn):
    signal.signal(signal.SIGALRM, _alarm)
    signal.setitimer(signal.ITIMER_REAL, seconds)
    try:
        return fn()
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)


def hits_limit(alignments):
    try:
        guarded_for(NONTERMINATION_SECONDS, lambda: AlignIO.write(alignments, io.StringIO(), 'qual'))
    except Timeout:
        return 'time'
    except MemoryError:
        return 'memory'
    except BaseException:  # noqa
        return None
    return None


def make_nonterminating(rnd):
    length = rnd.choice([1, 2, 3, 5])
    wide = [rnd.choice([10 ** 59, 10 ** 60, 10 ** 70, 10 ** 100, 7 * 10 ** 61]) if i == 0 else rnd.randint(0, 40) for i in range(length)]
    if rnd.random() < 0.5:
        wide[0] = float(rnd.choice([10 ** 59, 10 ** 61, 10 ** 70]))
    spec = {'records': [{'id': 'wide', 'name': None, 'description': None, 'seq': ''.join(rnd.choice('ACGT') for _ in range(length)), 'annotations': {}, 'letter_annotations': {'phred_quality': wide}, 'dbxrefs': []}],
            'annotations': {}, 'column_annotations': {}, 'private': {}}
    ok = json.loads(json.dumps(spec))
    ok['records'][0]['letter_annotations']['phred_quality'] = [rnd.randint(0, 40) for _ in range(length)]
    hits = [hits_limit([build(spec)]) for _ in range(3)]
    if None in hits or hits_limit([build(ok)]) is not None:
        return None
    return {'group': 'nonterminating', 'format': 'qual', 'alignments': [spec], 'limit_hits': 3, 'control_alignments': [ok]}


def main(outfile, per, seed):
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024 ** 3, 3 * 1024 ** 3))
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
                spec = json.loads(json.dumps({'records': base.snapshot(al), 'annotations': {}, 'column_annotations': {}, 'private': {}}))
                specs.append(spec)
                als.append(al)
            outcome = run(als, fmt)
            if outcome is None:
                continue
            result, count, warns = outcome
            if result['kind'] == 'text':
                if texts >= per:
                    continue
                texts += 1
            else:
                if errors >= per // 5:
                    continue
                errors += 1
            rows.append({'id': len(rows), 'format': fmt, 'group': 'writer', 'alignments': specs, 'result': result, 'count': count, 'warnings': warns})
    kept = 0
    while kept < per:
        row = make_nonterminating(rnd)
        if row is None:
            continue
        row['id'] = len(rows)
        rows.append(row)
        kept += 1
    with open(outfile, 'wb') as raw, gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0) as f:
        f.write(('\n'.join(json.dumps(r) for r in rows) + '\n').encode())
    print('biopython', Bio.__version__, 'rows', len(rows), file=sys.stderr)


if __name__ == '__main__':
    if Bio.__version__ != '1.88':
        print('WARNING: Biopython', Bio.__version__, 'is not 1.88', file=sys.stderr)
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 330, int(sys.argv[3]) if len(sys.argv) > 3 else 20261209)
