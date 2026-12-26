#!/usr/bin/env python3
"""ALIGN-MULTI-001 (audit A2-14g, B09 WP105 / F396) oracle: the input-format readers of ClustalW 2.1, run for real.

Seqeron API: ClustalWInputReader.Read (through ClustalWProgram.Execute: the "Sequence format is X" / "Sequence N: ..." lines, the refusals, the converted file).

Reference (run here): the installed `clustalw` 2.1 (Debian 2.1+lgpl-7).  Every case is run TWICE in two fresh temporary directories; a case whose runs differ is
NOT an oracle row (side file `<OUT>.nondeterministic.txt`).

One group per reader (>= 300 sets each): pearson (FASTA), pir (PIR / NBRF), msf, rsf, embl, clustal, gde, phylip (the program has no PHYLIP reader: its refusal),
nexus (no NEXUS reader either).  Each file is written with random layout variations of the format (line width, blank lines, comment lines, case of the keywords,
spaces / digits inside sequence lines, CR / CRLF line ends, a missing final newline, damaged headers, duplicate names, empty entries) and read by
`-INFILE=f -CONVERT -OUTPUT=FASTA|PIR|GDE|MSF|PHYLIP|NEXUS` (the converted file shows the names and residues the reader produced), `-TREE` (the sequence-type decision and
the tree), `-TREE -QUIET` or `-BOOTSTRAP=3 -SEED=7`.

Output: JSON lines (gzip): {"id","group","mode":"full","args":[...],"files":{name:text},"stdout","stderr","rc","out":{name:text}}.
Usage: python3 scripts/alignment/generate_clustalw_input_formats_oracle.py OUTFILE.jsonl.gz [setsPerGroup=300] [seed=15]      (needs `clustalw` on PATH)
"""
import gzip, json, os, random, sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import generate_clustalw_tree_oracle as T  # noqa: E402  (run_case, make_set, make_names)

FORMATS = ['pearson', 'pir', 'msf', 'rsf', 'embl', 'clustal', 'gde', 'phylip', 'nexus']


def chunks(s, w):
    return [s[i:i + w] for i in range(0, len(s), w)] or ['']


def spaced(rnd, s, block=10):
    return ' '.join(chunks(s, block))


def maybe_case(rnd, s):
    return rnd.choice([s, s, s, s.lower(), s.upper()])


def gappy(rnd, seqs):
    """equal length rows with gaps (for the alignment formats)"""
    L = max(len(s) for s in seqs)
    out = []
    for s in seqs:
        s = s.ljust(L, '-')
        s = ''.join('-' if (rnd.random() < 0.05 and c != '-') else c for c in s)
        out.append(s)
    return out


def blank(rnd, p=0.3):
    return '\n' if rnd.random() < p else ''


# ----------------------------------------------------------------------------------------------------------------------- writers
def w_pearson(rnd, kind, names, seqs):
    out = []
    for n, s in zip(names, seqs):
        out.append('>' + n + rnd.choice(['', '', ' description text', '  \t more', ' ' * 5]))
        if rnd.random() < 0.08:
            out.append(';comment line')
        w = rnd.choice([10, 30, 60, 70, 80, 1000])
        for c in chunks(s, w):
            out.append(maybe_case(rnd, c) if rnd.random() < 0.1 else c)
            if rnd.random() < 0.03:
                out.append('')
    return out


def w_pir(rnd, kind, names, seqs):
    out = []
    for n, s in zip(names, seqs):
        code = rnd.choice(['P1', 'P1', 'N1', 'F1', 'XX', 'D1', 'DL'])
        out.append(f'>{code};{n}')
        out.append(rnd.choice(['description of ' + n, '', n, 'x' * 70, 'N']))
        w = rnd.choice([10, 30, 60, 80, 1000])
        body = chunks(s, w)
        if rnd.random() < 0.3:
            body = [spaced(rnd, c) for c in body]
        if rnd.random() < 0.8:
            body[-1] += '*'
        out.extend(body)
        if rnd.random() < 0.3:
            out.append('')
    return out


def w_msf(rnd, kind, names, seqs):
    rows = gappy(rnd, seqs)
    L = len(rows[0])
    out = []
    style = rnd.choice(['na', 'pileup', 'dotdot', 'aa', 'plain'])
    if style == 'na':
        out.append('!!NA_MULTIPLE_ALIGNMENT 1.0')
    elif style == 'aa':
        out.append('!!AA_MULTIPLE_ALIGNMENT 1.0')
    elif style == 'pileup':
        out.append('PileUp')
    else:
        out.append(rnd.choice(['', 'junk header']))
    out.append('')
    t = 'N' if kind == 'dna' else 'P'
    out.append(f'   MSF: {L}  Type: {t}    Check: {rnd.randint(0, 9999)}   ..')
    out.append('')
    for n, r in zip(names, rows):
        out.append(f' Name: {n} oo  Len: {L}  Check: {rnd.randint(0, 9999)}  Weight:  {rnd.choice(["1.00", "0.50", "2.00"])}')
    out.append('')
    out.append('//')
    out.append('')
    w = rnd.choice([10, 20, 50, 60])
    pos = 0
    first = True
    while pos < L or first:
        first = False
        for n, r in zip(names, rows):
            seg = r[pos:pos + w]
            out.append(n.ljust(rnd.choice([12, 14, 20])) + ' ' + spaced(rnd, seg, rnd.choice([5, 10])))
        out.append('')
        pos += w
    return out


def w_rsf(rnd, kind, names, seqs):
    out = ['!!RICH_SEQUENCE 1.0', '..']
    for n, s in zip(names, seqs):
        out.append('{')
        out.append(f'name  {n}')
        if rnd.random() < 0.7:
            out.append(f'descrip   {rnd.choice(["some text", "", "x"])}')
        out.append(f'type  {"DNA" if kind == "dna" else "PROTEIN"}')
        out.append('longname ' + n)
        if rnd.random() < 0.5:
            out.append('sequence-ID ' + n)
        out.append('checksum  ' + str(rnd.randint(0, 99999)))
        out.append('creator-date  1/1/00')
        w = rnd.choice([20, 40, 60])
        body = chunks(s, w)
        out.append('sequence')
        out.extend(body)
        out.append('}')
    return out


def w_embl(rnd, kind, names, seqs):
    out = []
    for n, s in zip(names, seqs):
        out.append(f'ID   {n}   standard; {"DNA" if kind == "dna" else "PRT"}; UNC; {len(s)} BP.')
        if rnd.random() < 0.7:
            out.append('XX')
            out.append('AC   ' + n + ';')
            out.append('DE   some description')
        out.append('XX')
        out.append(f'SQ   Sequence {len(s)} BP; {s.count("A")} A; {s.count("C")} C; {s.count("G")} G; {s.count("T")} T; 0 other;')
        pos = 0
        w = rnd.choice([60, 30, 10])
        for c in chunks(s, w):
            pos += len(c)
            out.append('     ' + spaced(rnd, c, 10).ljust(66) + str(pos).rjust(5) if rnd.random() < 0.8 else '     ' + c)
        out.append('//')
    return out


def w_clustal(rnd, kind, names, seqs):
    rows = gappy(rnd, seqs)
    L = len(rows[0])
    out = [rnd.choice(['CLUSTAL W (1.83) multiple sequence alignment', 'CLUSTAL multiple sequence alignment', 'CLUSTAL W (1.8)']), '', '']
    w = rnd.choice([30, 50, 60])
    pos = 0
    while pos < L:
        for n, r in zip(names, rows):
            out.append(n.ljust(rnd.choice([16, 20, 14, 30])) + r[pos:pos + w] + (f' {min(pos + w, L)}' if rnd.random() < 0.2 else ''))
        out.append(' ' * 16 + ''.join(rnd.choice('*:. ') for _ in range(min(w, L - pos))))
        out.append('')
        pos += w
    return out


def w_gde(rnd, kind, names, seqs):
    out = []
    pre = '#' if kind == 'dna' else '%'
    if rnd.random() < 0.15:
        pre = rnd.choice(['#', '%', '"'])
    for n, s in zip(names, seqs):
        out.append(pre + n)
        w = rnd.choice([30, 60, 100000])
        out.extend(chunks(s, w))
    return out


def w_phylip(rnd, kind, names, seqs):
    rows = gappy(rnd, seqs)
    L = len(rows[0])
    out = [f'  {len(rows)} {L}']
    for n, r in zip(names, rows):
        out.append(n[:10].ljust(10) + spaced(rnd, r, 10))
    return out


def w_nexus(rnd, kind, names, seqs):
    rows = gappy(rnd, seqs)
    L = len(rows[0])
    out = ['#NEXUS', 'BEGIN DATA;', f'  DIMENSIONS NTAX={len(rows)} NCHAR={L};', f'  FORMAT DATATYPE={"DNA" if kind == "dna" else "PROTEIN"} MISSING=? GAP=-;', '  MATRIX']
    for n, r in zip(names, rows):
        out.append(f'  {n}  {r}')
    out += ['  ;', 'END;']
    return out


WRITERS = {'pearson': w_pearson, 'pir': w_pir, 'msf': w_msf, 'rsf': w_rsf, 'embl': w_embl, 'clustal': w_clustal, 'gde': w_gde, 'phylip': w_phylip, 'nexus': w_nexus}
FILENAMES = {'pearson': ['in.fa', 'x', 'seqs.fasta'], 'pir': ['in.pir', 'x', 'seq.nbrf'], 'msf': ['in.msf', 'a.b.msf', 'x'], 'rsf': ['in.rsf', 'x'], 'embl': ['in.embl', 'x', 'in.txt'],
             'clustal': ['in.aln', 'x'], 'gde': ['in.gde', 'x'], 'phylip': ['in.phy', 'x'], 'nexus': ['in.nxs', 'x']}


# ----------------------------------------------------------------------------------------------------------------------- damage and layout
def damage(rnd, lines):
    kind = rnd.choice(['none'] * 12 + ['drop-first', 'drop-last', 'dup-line', 'blank-first', 'junk-top', 'empty', 'truncate', 'upper-first', 'lower-first', 'tab', 'trailing-space', 'garbage-line'])
    if kind == 'none' or not lines:
        return lines
    if kind == 'drop-first':
        return lines[1:]
    if kind == 'drop-last':
        return lines[:-1]
    if kind == 'dup-line':
        i = rnd.randrange(len(lines))
        return lines[:i] + [lines[i]] + lines[i:]
    if kind == 'blank-first':
        return [''] * rnd.randint(1, 3) + lines
    if kind == 'junk-top':
        return ['   ', '\t'] + lines
    if kind == 'empty':
        return []
    if kind == 'truncate':
        return lines[:rnd.randint(1, len(lines))]
    if kind == 'upper-first':
        return [lines[0].upper()] + lines[1:]
    if kind == 'lower-first':
        return [lines[0].lower()] + lines[1:]
    if kind == 'tab':
        return [l.replace(' ', '\t', 1) for l in lines]
    if kind == 'trailing-space':
        return [l + '  ' for l in lines]
    i = rnd.randrange(len(lines))
    return lines[:i] + ['!@# garbage 123'] + lines[i:]


def join(rnd, lines):
    eol = rnd.choice(['\n'] * 8 + ['\r\n', '\r'])
    text = eol.join(lines)
    if rnd.random() < 0.85:
        text += eol
    return text


def make_case(rnd, fmt, idx):
    n = rnd.choice([2, 2, 3, 3, 4, 5, 6, 8, 10])
    kind, seqs = T.make_set(rnd, n=n, minlen=8, maxlen=90, divergence=rnd.choice([0.05, 0.2, 0.4]))
    names = T.make_names(rnd, len(seqs))
    if rnd.random() < 0.05:
        names[-1] = names[0]  # duplicate names
    if rnd.random() < 0.05:
        seqs[rnd.randrange(len(seqs))] = ''
    lines = damage(rnd, WRITERS[fmt](rnd, kind, names, seqs))
    fname = rnd.choice(FILENAMES[fmt])
    files = {fname: join(rnd, lines)}
    mode = rnd.random()
    if mode < 0.5:
        extra = ['-CONVERT', '-OUTPUT=' + rnd.choice(['FASTA', 'FASTA', 'FASTA', 'PIR', 'GDE', 'MSF', 'PHYLIP', 'NEXUS', 'GCG'])]
    elif mode < 0.8:
        extra = ['-TREE']
    elif mode < 0.9:
        extra = ['-TREE', '-QUIET']
    else:
        extra = ['-BOOTSTRAP=3', '-SEED=7']
    if rnd.random() < 0.1:
        extra.append(rnd.choice(['-TYPE=DNA', '-TYPE=PROTEIN']))
    args = [f'-INFILE={fname}'] + extra
    return {'id': f'{fmt}-{idx:04d}', 'group': fmt, 'mode': 'full', 'args': args, 'files': files}


def main():
    out = sys.argv[1]
    per = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    seed = sys.argv[3] if len(sys.argv) > 3 else '15'
    cases = []
    for fmt in FORMATS:
        rnd = random.Random(f'{seed}/{fmt}')
        cases += [make_case(rnd, fmt, i + 1) for i in range(int(per * 1.06) + 4)]
    results = {f: [] for f in FORMATS}
    bad = []
    with ThreadPoolExecutor(max_workers=os.cpu_count() or 4) as ex:
        for case, problem in ex.map(T.run_case, cases):
            if problem:
                bad.append((case['id'], problem, case['args']))
            else:
                results[case['group']].append(case)
    with open(out, 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as gz:   # no file name in the header: the same bytes whatever the path
        for f in FORMATS:
            rows = results[f][:per]
            if len(rows) < per:
                print(f'WARNING group {f}: only {len(rows)} deterministic cases', file=sys.stderr)
            for row in rows:
                gz.write((json.dumps(row, ensure_ascii=True, separators=(',', ':')) + '\n').encode('ascii'))
            print(f'{f}: {len(rows)} oracle rows', file=sys.stderr)
    with open(out + '.nondeterministic.txt', 'w') as fh:
        for b in bad:
            fh.write(f'{b[0]}\t{b[1]}\t{" ".join(b[2])}\n')
    print(f'non-deterministic or hanging cases (not oracle rows): {len(bad)}', file=sys.stderr)


if __name__ == '__main__':
    main()
