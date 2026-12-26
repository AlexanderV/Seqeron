#!/usr/bin/env python3
"""B09 WP108 (F402, R15-7a items 3 and 4) oracle: Bio.SeqFeature location parsing and extraction of Biopython 1.88, with big-integer positions.

Seqeron API: SeqLocationSyntax.ParsePosition / ParseSimple / Parse, ISeqLocation.Extract / WithStrand, SeqFeature.Extract, Position / SimpleLocation / CompoundLocation with BigInteger positions (Seqeron.Genomics.Alignment).
Reference (run here): generated and mutated INSDC location texts (single, complement, join / order / bond, within, between, one-of, before / after, bond(n), REF:a..b, origin-spanning locations of circular records, unicode digits, white space, trailing garbage,
integers of 2**63 .. 10**4300 digits); per row one operation:
  pos       - Position.fromstring(text, offset): repr, str, int
  loc       - Location.fromstring(text, length, circular, stranded): repr, str, len, repr of start / end, strand, ref, number of parts, the BiopythonParserWarnings
  locops    - the location of `text` (optionally with strand / ref_db set afterwards): _shift(n), _flip(L), `v in loc`, list(loc) (short ones), int(start), int(end)
  extract   - location.extract(parent, references) and SeqFeature(location).extract for parent str / Seq / MutableSeq and a references dictionary
Every observation is {"v": value} or {"e": [exception type, message]}. Output JSONL.GZ rows: {id, op, spec..., result}.
Usage: python3 scripts/alignment/generate_seqfeature_text_oracle.py OUT.jsonl.gz [casesPerOp=340] [seed=20261209]   (needs Biopython 1.88; the output is byte-identical on every run)
"""
import gzip, json, random, sys, warnings
import Bio
from Bio.Seq import Seq, MutableSeq
from Bio.SeqFeature import Location, SimpleLocation, CompoundLocation, Position, SeqFeature, ExactPosition


def obs(f):
    try:
        return {'v': f()}
    except Exception as e:
        return {'e': [type(e).__name__, str(e)]}


def parse(text, length, circular, stranded):
    """(location | exception, warnings)"""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        try:
            loc = Location.fromstring(text, length, circular, stranded)
            err = None
        except Exception as e:
            loc, err = None, e
    return loc, err, [f'{w.category.__name__}: {w.message}' for w in caught]


DIGITS_ALT = ['٣', '３', '𝟘', '१']
BIG = [2 ** 31, 2 ** 63 - 1, 2 ** 63, 2 ** 64, 10 ** 20, 10 ** 30, 10 ** 100]


def num(rnd, base):
    r = rnd.random()
    if r < 0.03:
        return str(rnd.choice(BIG))
    if r < 0.04:
        return '9' * rnd.choice([4299, 4300, 4301, 4302])
    if r < 0.05:
        return rnd.choice(['0', '00', '007', '1_0', '+5', ' 7', '5 ', '-3', ''.join(rnd.choice(DIGITS_ALT[:2]) for _ in range(2))])
    return str(max(0, base + rnd.randint(-3, 3)))


def pos_text(rnd, base):
    r = rnd.random()
    n = num(rnd, base)
    if r < 0.6:
        return n
    if r < 0.7:
        return '<' + n
    if r < 0.8:
        return '>' + n
    if r < 0.88:
        return f'({n}.{num(rnd, base + 3)})'
    return f'one-of({n},{num(rnd, base + 2)}' + (f',{num(rnd, base + 5)})' if rnd.random() < 0.4 else ')')


def simple_text(rnd, length):
    a = rnd.randint(1, max(1, length))
    b = rnd.randint(a, length + 3)
    r = rnd.random()
    if r < 0.55:
        t = f'{pos_text(rnd, a)}..{pos_text(rnd, b)}'
    elif r < 0.65:
        t = pos_text(rnd, a)
    elif r < 0.75:
        t = f'{a}^{a + 1 if rnd.random() < 0.8 else b}'
        if rnd.random() < 0.15:
            t = f'{length}^1'
    elif r < 0.82:
        t = f'bond({a})'
    elif r < 0.9:
        t = f'{rnd.choice(["AB000001.1", "NC_1", "x", "A:B", "ref|z.1"])}:{a}..{b}'
    elif r < 0.95:
        t = f'{b}..{a}'                     # start after end (origin wrapping when `length` fits)
    else:
        t = f'{a}..{b}'
    if rnd.random() < 0.18:
        t = f'complement({t})'
    return t


def loc_text(rnd, length):
    r = rnd.random()
    if r < 0.55:
        return simple_text(rnd, length)
    parts = [simple_text(rnd, length) for _ in range(rnd.choice([1, 2, 2, 3, 4]))]
    op = rnd.choice(['join', 'join', 'order', 'bond'])
    t = f'{op}({",".join(parts)})'
    if rnd.random() < 0.2:
        t = f'complement({t})'
    return t


def mutate(rnd, t):
    for _ in range(rnd.choice([1, 1, 2, 3])):
        k = rnd.random()
        i = rnd.randint(0, len(t))
        if k < 0.25 and t:
            t = t[:i] + t[i + 1:]
        elif k < 0.55:
            t = t[:i] + rnd.choice(list('()<>.,^:+-_ ?*a1\n\t') + DIGITS_ALT) + t[i:]
        elif k < 0.7 and len(t) > 1:
            t = t[:i]
        elif k < 0.85:
            t = t + rnd.choice([')', ',', ' ', '\n', '..5', 'xyz', ',)'])
        else:
            t = t.replace('..', rnd.choice(['.', '...', '..', ' .. ']), 1)
    return t


def rtext(rnd, length):
    t = loc_text(rnd, length)
    if rnd.random() < 0.3:
        t = mutate(rnd, t)
    return t


def rlength(rnd):
    return rnd.choice([None, None, 0, 1, 10, 30, 60, 100, 2 ** 64])


def pos_row(rnd):
    t = pos_text(rnd, rnd.randint(1, 40))
    if rnd.random() < 0.15:
        t = rnd.choice(['?', '?5', '?x', '<', '>', '', '(3.9)', '(3.9)x', 'one-of(6,9)', 'one-of(3)', 'one-of(6,9,)', 'one-of(1,2+3)', '(9.3)', '5.5']) if rnd.random() < 0.7 else mutate(rnd, t)
    offset = rnd.choice([0] * 9 + [-1] * 9 + [1, -2])

    def work():
        p = Position.fromstring(t, offset)
        return {'repr': obs(lambda: repr(p)), 'str': obs(lambda: str(p)), 'int': obs(lambda: str(int(p)))}
    return {'op': 'pos', 'text': t, 'offset': offset, 'result': obs(work)}


def snap(loc):
    return {
        'repr': obs(lambda: repr(loc)), 'str': obs(lambda: str(loc)), 'len': obs(lambda: str(len(loc))),
        'start': obs(lambda: repr(loc.start)), 'end': obs(lambda: repr(loc.end)), 'strand': obs(lambda: repr(loc.strand)),
        'ref': obs(lambda: repr(loc.ref)), 'parts': len(loc.parts),
    }


def loc_row(rnd):
    length = rlength(rnd)
    t = rtext(rnd, length if length else 30)
    circular = rnd.random() < 0.5
    stranded = rnd.random() < 0.8
    loc, err, warns = parse(t, length, circular, stranded)
    res = {'e': [type(err).__name__, str(err)]} if err else {'v': snap(loc)}
    return {'op': 'loc', 'text': t, 'length': length, 'circular': circular, 'stranded': stranded, 'warnings': warns, 'result': res}


def mutate_loc(loc, mut):
    if 'strand' in mut:
        loc.strand = mut['strand']
    if 'ref_db' in mut:
        for p in loc.parts:
            p.ref_db = mut['ref_db']


def locops_row(rnd):
    length = rnd.choice([None, 30, 60, 2 ** 64])
    t = rtext(rnd, 30)
    if rnd.random() < 0.15:
        t = rnd.choice(['1..' + str(2 ** 63), str(2 ** 64) + '..' + str(2 ** 64 + 5), '1..' + str(10 ** 30), '5..' + '9' * 40, '(' + str(2 ** 70) + '.' + str(2 ** 70 + 1) + ')..' + str(2 ** 71)])
    mut = {}
    if rnd.random() < 0.25:
        mut['strand'] = rnd.choice([None, 0, 1, -1, 2, -2])
    if rnd.random() < 0.15:
        mut['ref_db'] = rnd.choice(['GenBank', ''])
    shift = rnd.choice([0, -5, 3, 10, 2 ** 40, 2 ** 64, -2 ** 70])
    flip = rnd.choice([0, 30, 37, 2 ** 64, 10 ** 30])
    probes = [rnd.choice([-1, 0, 5, 9, 10, 29, 30, 2 ** 63, 2 ** 64 + 1]) for _ in range(5)]
    loc, err, warns = parse(t, length, True, True)
    if err:
        return {'op': 'locops', 'text': t, 'length': length, 'mut': mut, 'shift': shift, 'flip': flip, 'probes': probes, 'warnings': warns, 'result': {'e': [type(err).__name__, str(err)]}}

    def work():
        mres = obs(lambda: mutate_loc(loc, mut))
        if 'e' in mres:
            return {'mutation': mres}
        out = {'mutation': mres, 'loc': snap(loc)}
        out['int_start'] = obs(lambda: str(int(loc.start)))
        out['int_end'] = obs(lambda: str(int(loc.end)))
        out['shift'] = obs(lambda: snap(loc._shift(shift)))
        out['flip'] = obs(lambda: snap(loc._flip(flip)))
        out['contains'] = [obs(lambda v=v: v in loc) for v in probes]
        out['list'] = obs(lambda: [str(i) for i in list(loc)] if len(loc) < 60 else None)
        return out
    return {'op': 'locops', 'text': t, 'length': length, 'mut': mut, 'shift': shift, 'flip': flip, 'probes': probes, 'warnings': warns, 'result': obs(work)}


def rseq(rnd, kind):
    alphabet = rnd.choice(['ACGT', 'ACGT', 'acgtu', 'ACGTUNRYKMSWBDHV', 'ACDEFGHIKLMNPQRSTVWY', 'AaCcGgTt-*.'])
    value = ''.join(rnd.choice(alphabet) for _ in range(rnd.choice([0, 5, 20, 40, 80])))
    if kind == 'str' and rnd.random() < 0.06:
        i = rnd.randint(0, len(value))
        value = value[:i] + rnd.choice(['é', 'éé€', '𝟘', 'Ω']) + value[i:]
    return value


def mk(kind, value):
    return {'str': lambda v: v, 'Seq': Seq, 'MutableSeq': MutableSeq}[kind](value)


def snapseq(x):
    return {'type': type(x).__name__, 'value': str(x)}


def extract_row(rnd):
    length = rnd.choice([None, 40, 80])
    t = rtext(rnd, 40)
    if rnd.random() < 0.1:
        t = rnd.choice(['1..' + str(2 ** 63), '5..' + str(10 ** 30), '(3.9)..(20.25)', 'complement(1..' + str(2 ** 64) + ')', 'join(2..4,complement(7..12))', 'join(complement(2..4),7..12)'])
    mut = {}
    if rnd.random() < 0.2:
        mut['strand'] = rnd.choice([None, 0, 1, -1])
    if rnd.random() < 0.15:
        mut['ref_db'] = rnd.choice(['GenBank', ''])
    kind = rnd.choice(['str', 'Seq', 'MutableSeq'])
    parent = {'kind': kind, 'value': rseq(rnd, kind)}
    refs = None
    if rnd.random() < 0.35:
        refs = {}
        for name in rnd.sample(['AB000001.1', 'NC_1', 'x', 'A:B', 'ref|z.1', 'other'], rnd.choice([0, 1, 2, 3])):
            k = rnd.choice(['str', 'Seq', 'MutableSeq'])
            refs[name] = {'kind': k, 'value': rseq(rnd, k)}
    mode = rnd.choice(['loc'] * 8 + ['feature'] * 8 + ['none'])
    loc, err, warns = parse(t, length, True, True)
    base = {'op': 'extract', 'text': t, 'length': length, 'mut': mut, 'parent': parent, 'refs': refs, 'mode': mode, 'warnings': warns}
    if mode == 'none':
        f = SeqFeature(None)
        base['result'] = obs(lambda: snapseq(f.extract(mk(parent['kind'], parent['value']))))
        return base
    if err:
        base['result'] = {'e': [type(err).__name__, str(err)]}
        return base

    def work():
        m = obs(lambda: mutate_loc(loc, mut))
        if 'e' in m:
            raise ValueError(m['e'][1])
        p = mk(parent['kind'], parent['value'])
        r = None if refs is None else {k: mk(v['kind'], v['value']) for k, v in refs.items()}
        target = SeqFeature(loc) if mode == 'feature' else loc
        return snapseq(target.extract(p, references=r))
    base['result'] = obs(work)
    return base


def main(outfile, per, seed):
    rnd = random.Random(seed)
    rows = []
    for fn in (pos_row, loc_row, locops_row, extract_row):
        for _ in range(per):
            row = fn(rnd)
            row['id'] = len(rows)
            rows.append(row)
    with gzip.GzipFile(filename='', mode='wb', fileobj=open(outfile, 'wb'), mtime=0) as f:
        for r in rows:
            f.write((json.dumps(r, ensure_ascii=True) + '\n').encode())
    print('biopython', Bio.__version__, 'rows', len(rows), file=sys.stderr)


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 340, int(sys.argv[3]) if len(sys.argv) > 3 else 20261209)
