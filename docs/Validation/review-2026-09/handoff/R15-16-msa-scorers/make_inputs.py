#!/usr/bin/env python3
"""Synthetic inputs for the reference scorers of B09 R15-16: bali_score 3.01, bali_score 4.0 (three forms) and FastSP.

make_inputs.py OUT.jsonl writes one case per line: {"id", "program", "args", "files"}. Deterministic (fixed seed): no BAliBASE data is used, the XML only follows the layout of its reference files.
"""
import json
import random
import sys

AA = 'ACDEFGHIKLMNPQRSTVWY'


def names_for(rng, n):
    pool = ['seq%03d' % i for i in range(1, 40)] + ['1aab_', '1j46_A', 'P53_HUMAN', 'a', 'B', 'long_sequence_name_of_32_letters_x', 'q9|xy', 'n.1']
    return rng.sample(pool, n)


def family(rng, n, length, alphabet):
    core = [rng.choice(alphabet) for _ in range(length)]
    out = []
    for _ in range(n):
        out.append(''.join(c if rng.random() > 0.25 else rng.choice(alphabet) for c in core if rng.random() > 0.05) or rng.choice(alphabet))
    return out


def align(rng, seqs, extra):
    """A random gapped alignment of the sequences (all rows of one length)."""
    width = max(map(len, seqs)) + extra
    rows = []
    for s in seqs:
        gaps = set(rng.sample(range(width), width - len(s)))
        it = iter(s)
        rows.append(''.join('-' if c in gaps else next(it) for c in range(width)))
    return rows


def perturb(rng, rows, moves):
    """A copy of an alignment with residues shifted across gaps; the sequences stay the same."""
    rows = [list(r) for r in rows]
    for _ in range(moves):
        r = rng.choice(rows)
        i = rng.randrange(len(r))
        step = rng.choice([-1, 1])
        j = i
        while 0 <= j + step < len(r) and r[j + step] == '-' and rng.random() < 0.8:
            r[j + step], r[j] = r[j], r[j + step]
            j += step
    return [''.join(r) for r in rows]


def msf(names, rows, gap='.', block=50, header='PileUp'):
    width = max(map(len, rows))
    rows = [r + '-' * (width - len(r)) for r in rows]
    text = '%s\n\n MSF: %d  Type: P  Check: 0 ..\n\n' % (header, width)
    for n in names:
        text += ' Name: %s  Len: %d  Check: 0  Weight: 1.00\n' % (n, width)
    text += '\n//\n\n'
    pad = max(map(len, names)) + 2
    for start in range(0, width, block):
        for n, r in zip(names, rows):
            part = r[start:start + block].replace('-', gap)
            text += n.ljust(pad) + ' '.join(part[i:i + 10] for i in range(0, len(part), 10)) + '\n'
        text += '\n'
    return text


def fasta(names, rows, width=60):
    return ''.join('>%s\n%s' % (n, ''.join(r[i:i + width] + '\n' for i in range(0, len(r), width))) for n, r in zip(names, rows))


def xml(names, rows, features, column_scores):
    """A reference in the layout of the BAliBASE XML files (macsim)."""
    out = ['<?xml version="1.0"?>', '<macsim>', '<alignment>', '<aln-name>synthetic</aln-name>', '<aln-score>0.5</aln-score>']
    for name, row, items in zip(names, rows, features):
        out += ['<sequence seq-type="Protein">', '<seq-name>%s</seq-name>' % name, '<seq-info>']
        if items:
            out.append('<ftable>')
            for ftype, start, stop, color, note in items:
                out.append('<fitem><ftype>%s</ftype><fstart>%d</fstart><fstop>%d</fstop><fcolor>%d</fcolor><fscore>0.00</fscore><fnote>%s</fnote></fitem>' % (ftype, start, stop, color, note))
            out.append('</ftable>')
        out += ['<length>%d</length>' % len(row.replace('-', '')), '<weight>100</weight>', '<group>1</group>', '</seq-info>', '<seq-data>%s' % row, '</seq-data></sequence>']
    for name, data in column_scores:
        out += ['<column-score>', '<colsco-name>%s</colsco-name>' % name, '<colsco-type>int</colsco-type>', '<colsco-data>', ' '.join(map(str, data)) + ' ', '</colsco-data>', '</column-score>']
    out += ['</alignment>', '</macsim>']
    return '\n'.join(out) + '\n'


def blocks_for(rng, rows, count):
    """BLOCK features (1-based residue positions) of `count` column ranges, plus LBLOCK, SEQERR and DISORDER items."""
    width = len(rows[0])
    features = [[] for _ in rows]
    for color in range(count):
        a = rng.randrange(width)
        b = min(width - 1, a + rng.randrange(1, 14))
        members = [i for i in range(len(rows)) if rng.random() < 0.9]
        for i in members:
            before = len(rows[i][:a].replace('-', ''))
            inside = len(rows[i][a:b + 1].replace('-', ''))
            if inside:
                features[i].append(('BLOCK', before + 1, before + inside, color + 2 if rng.random() < 0.1 else color, rng.choice(['SBLOCK'] * 6 + ['RBLOCK', 'LBLOCK'])))
    for i, row in enumerate(rows):
        n = len(row.replace('-', ''))
        if rng.random() < 0.15:
            a = rng.randrange(1, n + 1)
            features[i].insert(0, ('SEQERR', a, min(n, a + rng.randrange(8)), 0, 'SEQ_ERROR'))
        if rng.random() < 0.4:
            a = rng.randrange(1, n + 1)
            features[i].append(('DISORDER', a, min(n, a + rng.randrange(20)), 0, 'IUPRED'))
    return features


def shape(rng, k):
    n = rng.choice([2, 2, 3, 4, 5, 8])
    length = 1 if rng.random() < 0.03 else rng.choice([4, 12, 30, 60, 130])
    names = names_for(rng, n)
    seqs = family(rng, n, length, AA)
    ref = align(rng, seqs, rng.choice([0, 1, 3, 8]))
    test = perturb(rng, ref, rng.choice([0, 1, 4, 20])) if rng.random() < 0.6 else align(rng, seqs, rng.randrange(8))
    order = list(range(n))
    if rng.random() < 0.4:
        rng.shuffle(order)
    return n, names, ref, [names[i] for i in order], [test[i] for i in order]


def spoil(rng, names, rows):
    """The ways a test alignment can fail to match the reference."""
    names, rows = list(names), list(rows)
    kind = rng.randrange(5)
    if kind == 0:
        names, rows = names[:-1], rows[:-1]
    elif kind == 1:
        names[0] = 'other'
    elif kind == 2:
        names = [n.swapcase() for n in names]
    elif kind == 3:
        rows[0] = rows[0].replace('-', '')[:-1] or 'A'
    else:
        rows[0] = rows[0].lower()
    return names, rows


def bali301(rng, k):
    n, names, ref, tnames, test = shape(rng, k)
    if rng.random() < 0.15:
        tnames, test = spoil(rng, tnames, test)
    kind = rng.choice(['core', 'core', 'nocore', 'msf', 'msf'])
    if kind == 'msf':
        reference, refname = msf(names, ref, rng.choice(['.', '-', '~'])), 'ref.msf'
    else:
        columns = []
        if rng.random() < 0.3:
            columns.append(('other', [rng.randrange(2) for _ in ref[0]]))
        if kind == 'core':
            columns.append(('coreblock', [int(rng.random() < 0.6) for _ in ref[0]]))
        reference, refname = xml(names, [r if rng.random() < 0.5 else r.lower() for r in ref], [[] for _ in ref], columns), 'ref.xml'
    args = [refname, 'test.msf'] + (['-v'] if rng.random() < 0.25 else [])
    return 'bali_score301', args, {refname: reference, 'test.msf': msf(tnames, test, rng.choice(['.', '-', '~']), rng.choice([10, 50]))}


def bali4(rng, k):
    n, names, ref, tnames, test = shape(rng, k)
    if rng.random() < 0.1:
        tnames, test = spoil(rng, tnames, test)
    reference = xml(names, ref, blocks_for(rng, ref, rng.choice([1, 2, 3, 6, 10])), [])
    if rng.random() < 0.5:
        tfile, text = 'test.msf', msf(tnames, test, rng.choice(['.', '-']), rng.choice([10, 50]))
    else:
        tfile, text = 'test.fa', fasta(tnames, test)
    return None, ['ref.xml', tfile], {'ref.xml': reference, tfile: text}


def fastsp(rng, k):
    n, names, ref, tnames, test = shape(rng, k)

    def style(rows, lower, mark):
        rows = [''.join(c.lower() if rng.random() < lower else c for c in r) for r in rows]
        return [r.replace('-', mark) if rng.random() < 0.2 else r for r in rows]

    lower = rng.choice([0.0, 0.15, 0.5])
    ref, test = style(ref, lower, '?'), style(test, lower, '?')
    if rng.random() < 0.05:
        tnames, test = spoil(rng, tnames, test)
    args = ['-r', 'ref.fasta', '-e', 'est.fasta'] + rng.choice([[], [], ['-ml'], ['-mlr'], ['-ml', '-mlr']])
    return 'fastsp', args, {'ref.fasta': fasta(names, ref), 'est.fasta': fasta(tnames, test)}


def cases():
    rng = random.Random(20261227)
    for k in range(300):
        program, args, files = bali301(rng, k)
        yield {'id': 'S%03d' % k, 'program': program, 'args': args, 'files': files}
    for k in range(200):
        _, args, files = bali4(rng, k)
        for form in ('bali_score4', 'bali_score4_reliable', 'bali_score4_block'):
            yield {'id': 'C%03d-%s' % (k, form[11:] or 'all'), 'program': form, 'args': args, 'files': files}
    for k in range(150):
        program, args, files = fastsp(rng, k)
        yield {'id': 'F%03d' % k, 'program': program, 'args': args, 'files': files}


def main():
    with open(sys.argv[1], 'w', newline='\n') as f:
        for case in cases():
            f.write(json.dumps(case, sort_keys=True) + '\n')


if __name__ == '__main__':
    main()
