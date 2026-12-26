#!/usr/bin/env python3
"""B09 WP91 (F382): oracle of `f2cl -d` (mafft --originalseqonly) from the INSTALLED mafft 7.505-1 (Debian, /usr/lib/mafft/lib/mafft/f2cl = f2cl.c of the source): CLUSTAL / PHYLIP / FASTA output after the templates (>DASH|...) are dropped and
the columns that only gaps remain in are removed (commongappick). The writers loop up to the OLD width, so a shortened row prints the bytes that stand behind its new end (the "stale" bytes; deterministic: the original characters of the row).
Deterministic (seeded) alignments of protein / nucleotide letters, widths from 5 to 200 (crossing the 60-column CLUSTAL and the 50-column PHYLIP blocks), 1 - 4 original rows, 1 - 3 templates, option sets -N / -E x (clustal, phylip, fasta) x -n.
Valgrind (installed): no invalid or uninitialised access; 5 repeated runs byte-equal (checked while writing this script).
Output: tests/Seqeron/Seqeron.Genomics.Tests/TestData/Alignment/f2cl_dash_oracle.jsonl.gz     Usage: python3 -I scripts/alignment/gen_f2cl_dash_oracle.py"""
import gzip, io, json, os, random, subprocess, sys, tempfile

F2CL = '/usr/lib/mafft/lib/mafft/f2cl'
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tests', 'Seqeron', 'Seqeron.Genomics.Tests', 'TestData', 'Alignment', 'f2cl_dash_oracle.jsonl.gz')


def make(rng, nuc):
    width = rng.choice([5, 12, 40, 59, 60, 61, 87, 100, 119, 120, 121, 130, 200])
    alphabet = 'ACGT' if nuc else 'ACDEFGHIKLMNPQRSTVWYXBZ'
    if not nuc and rng.random() < 0.3:
        alphabet += 'acdefghik'
    nor = rng.randint(1, 4)
    ntp = rng.randint(1, 3)
    gapcols = set(rng.sample(range(width), rng.randint(0, width // 2)))
    rows = []
    for i in range(nor):
        r = ''
        for c in range(width):
            if c in gapcols or rng.random() < 0.08:
                r += '-'
            else:
                r += rng.choice(alphabet) if rng.random() < 0.5 else alphabet[(c + i * (rng.random() < 0.3)) % len(alphabet)]
        rows.append(r)
    tps = [''.join(rng.choice(alphabet) if rng.random() < 0.9 else '-' for _ in range(width)) for _ in range(ntp)]
    recs = []
    order = list(range(nor + ntp))
    rng.shuffle(order)
    for k in order:
        if k < nor:
            recs.append(('seq%d' % k if rng.random() < 0.8 else 'seq%d some description' % k, rows[k]))
        else:
            recs.append(('DASH|%s_A||1||%d||%d' % ('1ABC', width, k) if rng.random() < 0.85 else '_numo_e_DASH|2XYZ_B||1||%d||%d' % (width, k), tps[k - nor]))
    return ''.join('>%s\n%s\n' % (n, s) for n, s in recs)


def main():
    rng = random.Random(9172)
    cases = []
    for i in range(72):
        nuc = i % 3 == 0
        text = make(rng, nuc)
        for flags in (['-N', '-d'], ['-N', '-d', '-y'], ['-N', '-d', '-f'], ['-E', '-d'], ['-E', '-d', '-y']) if i % 2 == 0 else (['-N', '-d', '-n', '30'], ['-N', '-d', '-y', '-n', '4'], ['-E', '-d', '-n', '9']):
            # f2cl rewinds its input: it must be a file (the script gives `< $TMPFILE/pre`), a pipe reads nothing the second time
            with tempfile.TemporaryFile() as fin:
                fin.write(text.encode())
                fin.seek(0)
                p = subprocess.run([F2CL, '-n', '-1'] + flags if '-n' not in flags else [F2CL] + flags, stdin=fin, capture_output=True)
            assert p.returncode == 0, p.stderr
            cases.append({'id': 'f2cl-%03d-%s' % (i, ''.join(flags).replace('-', '')), 'flags': flags if '-n' in flags else ['-n', '-1'] + flags, 'input': text, 'out': p.stdout.decode('latin-1')})
    with gzip.GzipFile(OUT, 'wb', 9, mtime=0) as gz:
        w = io.TextIOWrapper(gz, encoding='utf-8', newline='\n')
        for c in cases:
            w.write(json.dumps(c, ensure_ascii=False, separators=(',', ':')) + '\n')
        w.flush()
    stale = sum(1 for c in cases if '\0' in c['out'])
    print('cases', len(cases), file=sys.stderr)


if __name__ == '__main__':
    main()
