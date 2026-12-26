#!/usr/bin/env python3
"""B09 WP106 (F398, R15-7) oracle: the Stockholm reader and writer with alignment.operations, Bio.Align.stockholm of Biopython 1.88.

Seqeron API: AlignmentFormats.Parse / Format(..., AlignmentFileFormat.Stockholm) and BioAlignment.Operations.
Reference (run here): `list(Bio.Align.parse(StringIO(text), "stockholm"))` on generated Stockholm texts (#=GF / #=GS / #=GC / #=GR lines, '-' deletions and '.' insertions, columns that are gaps in every row, several alignments in
one file) and mutated variants of them (the refusals), then `format(alignment, "stockholm")` of every parsed alignment as read and with `alignment.operations` replaced by a generated string of M / D / I (also of the wrong length).
Output JSONL.GZ rows: {id, text, result: {kind: ok, alignments: [{records, annotations, column_annotations, operations, written, written_error, variants: [{operations, written | error}]}]} | {kind: error, type, message}}.
Usage: python3 scripts/alignment/generate_stockholm_operations_oracle.py OUT.jsonl.gz [okCases=330] [seed=20261209]   (needs Biopython 1.88; the output is byte-identical on every run)
"""
import gzip, io, json, random, sys, warnings
import Bio
from Bio import Align
warnings.simplefilter('ignore')

IDS = ['seq1', 'seq2', 'Homo_sapiens/1-50', 'Q9X0/10-99', 'A', 'B', 'sp|P12345|X', 'tRNA.1', 'r5', 'r6', 'LongSequenceIdentifier_0001', 'x/1-2']
GF_ONE = [('ID', ['PF00001', 'my_family']), ('AC', ['PF00001.12', 'RF00010.3']), ('DE', ['7 transmembrane receptor', 'Some family']), ('SE', ['Prosite', 'Pfam-B']), ('SS', ['Published; PDB 1abc', 'Predicted']),
          ('GA', ['25.00 25.00']), ('TC', ['25.10 25.10']), ('NC', ['24.90 24.90']), ('BM', ['hmmbuild HMM.ann SEED.ann']), ('TP', ['Family', 'Domain']), ('PI', ['OLD_ID;']), ('CL', ['CL0192']), ('CB', ['cmcalibrate --mpi'])]
GF_MULTI = [('AU', ['Sonnhammer ELL', 'Griffiths-Jones SR', 'Bateman A']), ('CC', ['A short comment.', 'a second comment line', 'and a third']), ('SM', ['hmmsearch -Z 5000', '-E 1000']), ('WK', ['Some_article', 'Other_a/', 'rticle'])]
GR_KEYS = ['SS', 'PP', 'SA', 'TM', 'LI', 'AS', 'pAS', 'sAS', 'IN', 'CSA', 'XX']
GC_KEYS = ['RF', 'seq_cons', 'scorecons', 'SS_cons', 'PP_cons', 'MM', 'cons', 'PK', 'CORE', 'RNA_elements', 'my_key']
GS_KEYS = ['AC', 'OS', 'OC', 'LO', 'DE', 'DR', 'XY']


def residues(rnd, alpha):
    return rnd.choice(alpha) if rnd.random() > 0.15 else rnd.choice(alpha).lower()


def make_rows(rnd, n, ncols, alpha, mixed):
    rows = [[] for _ in range(n)]
    for _ in range(ncols):
        kind = rnd.choices(['M', 'D', 'I', 'skip', 'skipdot'], [10, 3, 3, 1, 1])[0]
        col = []
        if kind == 'M':
            col = [residues(rnd, alpha) for _ in range(n)]
        elif kind == 'D':
            col = [residues(rnd, alpha) if rnd.random() < 0.6 else '-' for _ in range(n)]
        elif kind == 'I':
            col = [residues(rnd, alpha) if rnd.random() < 0.5 else '.' for _ in range(n)]
        elif kind == 'skip':
            col = ['-'] * n
        else:
            col = ['.'] * n
        if mixed and rnd.random() < 0.1 and n > 1:
            col[0], col[1] = '-', '.'
        for i in range(n):
            rows[i].append(col[i])
    return [''.join(r) for r in rows]


def make_text(rnd, mutate):
    alpha = rnd.choice(['ACGT', 'ACGU', 'ACDEFGHIKLMNPQRSTVWY'])
    count = rnd.choice([1, 1, 1, 2, 3])
    out = []
    for _ in range(count):
        n = rnd.randint(1, 6)
        ncols = rnd.randint(2, 50)
        rows = make_rows(rnd, n, ncols, alpha, mutate and rnd.random() < 0.5)
        ids = rnd.sample(IDS, n)
        out.append('# STOCKHOLM 1.0')
        if rnd.random() < 0.3:
            out.append('# a comment line')
        for key, vals in GF_ONE:
            if rnd.random() < 0.25:
                out.append('#=GF %s   %s' % (key, rnd.choice(vals)))
        for key, vals in GF_MULTI:
            if rnd.random() < 0.2:
                k = rnd.randint(1, len(vals)) if key != 'WK' else len(vals)
                for v in vals[:k]:
                    out.append('#=GF %s   %s' % (key, v))
        if rnd.random() < 0.15:
            out.append('#=GF DR   PDB; 1abc A; 1-100;')
            if rnd.random() < 0.5:
                out.append('#=GF DC   a database comment')
        if rnd.random() < 0.1:
            out.append('#=GF NE   PF00002')
            out.append('#=GF NL   seq1/1-50')
        if rnd.random() < 0.1:
            out.append('#=GF RC   a reference comment')
            out.append('#=GF RN   [1]')
            out.append('#=GF RM   12345678')
            out.append('#=GF RT   A title of a paper')
            out.append('#=GF RA   Doe J, Roe R')
            out.append('#=GF RL   J Mol Biol 1:2-3.')
        if rnd.random() < 0.6:
            out.append('#=GF SQ   %d' % (n if not (mutate and rnd.random() < 0.15) else n + 1))
        for i in range(n):
            for key in GS_KEYS:
                if rnd.random() < 0.12:
                    if key == 'DR':
                        for _ in range(rnd.randint(1, 2)):
                            out.append('#=GS %s DR PDB; 1abc A;' % ids[i])
                    else:
                        out.append('#=GS %s %s %s' % (ids[i], key, rnd.choice(['Homo sapiens', 'P12345', 'text with  spaces', 'x'])))
        w = rnd.choice([1, 3, 5])
        for i in range(n):
            out.append('%s%s%s' % (ids[i], ' ' * (rnd.choice([1, 2, 4, 20])), rows[i]))
            if rnd.random() < 0.35:
                nres = sum(1 for c in rows[i] if c not in '.-')
                key = rnd.choice(GR_KEYS)
                vals = iter(''.join(rnd.choice('HEC-' if key != 'CSA' else 'HEC') for _ in range(nres)))
                text = ''.join(next(vals) if c not in '.-' else ('.' if key != 'CSA' else '-') for c in rows[i])
                out.append('#=GR %s %s %s' % (ids[i], key, text))
        for key in GC_KEYS:
            if rnd.random() < 0.15:
                out.append('#=GC %s %s' % (key, ''.join(rnd.choice('x.<>:_-') for _ in range(ncols))))
        out.append('//')
        if rnd.random() < 0.3:
            out.append('')
    text = '\n'.join(out) + '\n'
    if mutate:
        r = rnd.random()
        lines = text.split('\n')
        if r < 0.15:
            # break the length of a row
            idx = [i for i, l in enumerate(lines) if l and not l.startswith('#') and l != '//']
            if idx:
                i = rnd.choice(idx)
                lines[i] = lines[i][:-1] if rnd.random() < 0.5 else lines[i] + 'A'
        elif r < 0.25:
            idx = [i for i, l in enumerate(lines) if l.startswith('#=GC ')]
            if idx:
                i = rnd.choice(idx)
                lines[i] = lines[i][:-1]
        elif r < 0.33:
            idx = [i for i, l in enumerate(lines) if l.startswith('#=GS ')]
            if idx:
                i = rnd.choice(idx)
                lines[i] = lines[i].replace(' ', ' nope ', 1)
        elif r < 0.4:
            idx = [i for i, l in enumerate(lines) if l.startswith('#=GR ')]
            if idx:
                i = rnd.choice(idx)
                lines[i] = lines[i].replace(lines[i].split()[1], 'zz', 1)
        elif r < 0.5:
            idx = [i for i, l in enumerate(lines) if l and not l.startswith('#') and l != '//']
            if idx:
                lines[rnd.choice(idx)] = 'lonely'
        elif r < 0.55:
            idx = [i for i, l in enumerate(lines) if l.startswith('#=GS ') and ' AC ' in l]
            if idx:
                lines.insert(idx[0], lines[idx[0]])
        elif r < 0.6:
            idx = [i for i, l in enumerate(lines) if l == '//']
            if idx:
                del lines[idx[-1]]
        text = '\n'.join(lines)
    return text


def jv(x):
    return json.loads(json.dumps(x, default=str))


def snap(al):
    recs = []
    for i, r in enumerate(al.sequences):
        recs.append({'id': r.id, 'description': r.description, 'row': al[i], 'annotations': jv(dict(r.annotations)), 'letter': jv(dict(r.letter_annotations)), 'dbxrefs': list(r.dbxrefs)})
    return {'records': recs, 'annotations': jv(dict(al.annotations)), 'column_annotations': jv(dict(getattr(al, 'column_annotations', {}) or {})), 'operations': bytes(al.operations).decode()}


def err(e):
    return {'type': type(e).__name__, 'message': str(e)}


def write(al):
    if not hasattr(al, 'column_annotations'):
        al.column_annotations = {}      # the reader sets the attribute only for a file with #=GC lines and the writer reads it unconditionally (AttributeError): the oracle writes the alignment as it is with none
    try:
        return {'text': format(al, 'stockholm')}
    except Exception as e:
        return err(e)


def main(outfile, ok_cases, seed):
    rnd = random.Random(seed)
    rows = []
    ok = 0
    errors = 0
    n = 0
    while ok < ok_cases or errors < 100:
        want_ok = ok < ok_cases and (errors >= 100 or rnd.random() < 0.7)
        text = make_text(rnd, mutate=not want_ok)
        try:
            als = list(Align.parse(io.StringIO(text), 'stockholm'))
        except Exception as e:
            if not want_ok and errors < 100:
                errors += 1
                n += 1
                rows.append({'id': n, 'text': text, 'result': dict(kind='error', **err(e))})
            continue
        if not als:
            continue
        if ok >= ok_cases:
            continue
        out = []
        for al in als:
            d = snap(al)
            d.update({'written': write(al)})
            variants = []
            cols = al.shape[1]
            for _ in range(rnd.choice([1, 2, 3])):
                length = cols if rnd.random() < 0.85 else max(0, cols + rnd.choice([-1, 1, 2]))
                ops = ''.join(rnd.choice('MMMDI') for _ in range(length))
                al.operations = ops.encode()
                v = write(al)
                v['operations'] = ops
                variants.append(v)
            d['variants'] = variants
            out.append(d)
        n += 1
        ok += 1
        rows.append({'id': n, 'text': text, 'result': {'kind': 'ok', 'alignments': out}})
    with gzip.GzipFile(filename='', mode='wb', fileobj=open(outfile, 'wb'), mtime=0) as f:
        for r in rows:
            f.write((json.dumps(r, ensure_ascii=True) + '\n').encode())
    kinds = sum(1 for r in rows if r['result']['kind'] == 'ok')
    print('biopython', Bio.__version__, 'rows', len(rows), 'ok', kinds, 'error', len(rows) - kinds, file=sys.stderr)


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 330, int(sys.argv[3]) if len(sys.argv) > 3 else 20261209)
