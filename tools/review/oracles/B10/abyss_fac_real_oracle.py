#!/usr/bin/env python3
"""Real-binary oracle for ABySS 2.3.7 `abyss-fac` (R16-WP7, A23-4): apt `abyss` 2.3.7 (`/usr/lib/abyss/abyss-fac`).

A record is a list of [unit, repeat] segments (the sequence is the concatenation of unit*repeat, so million-base contigs stay tiny in the corpus)
plus an optional FASTA comment.  Cases cover: ties around exactly half of the total (ascending vs descending N50), sums above 2^24 (single
precision ceil), N / IUPAC / lower-case residues, masked ends (--trim-masked), Illumina chastity comments (1:Y / 2:Y / 1:N), -s, -G, --count-ambig.
Usage: python3 -I abyss_fac_real_oracle.py OUT.jsonl [N_CASES]   (needs /usr/lib/abyss/abyss-fac)."""
import json, os, random, subprocess, sys, tempfile

FAC = '/usr/lib/abyss/abyss-fac'


def expand(rec):
    return ''.join(u * r for u, r in rec['segs'])


def make_record(rng, length, style):
    segs = []
    if style == 'plain':
        segs = [['ACGT', length // 4], ['A', length % 4]]
    elif style == 'ambig':
        a = length // 5
        segs = [['ACGT', (length - a) // 4], ['N', a], ['ACGT'[:rng.randint(1, 4)], 1]]
    elif style == 'masked':
        lo, hi = rng.randint(0, length // 4), rng.randint(0, length // 4)
        segs = [['acgtn', lo // 5 + 1], ['ACGTR', max(1, (length - lo - hi) // 5)], ['n', rng.randint(0, 3)], ['acgt', hi // 4]]
    elif style == 'mixed':
        segs = [['ACgtNnRY', max(1, length // 8)]]
    segs = [s for s in segs if s[1] > 0]
    if not segs: segs = [['A', 1]]
    comment = rng.choice([None, None, None, '1:N:0:ACGT', '1:Y:0:ACGT', '2:Y:0', '2:N:0', 'len=5', 'Y:Y', '11:Y:0', '1:y:0'])
    return {'segs': segs, 'comment': comment}


def main():
    out = sys.argv[1]
    ncases = int(sys.argv[2]) if len(sys.argv) > 2 else 60
    ver = subprocess.run([FAC, '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    rows = []
    with tempfile.TemporaryDirectory() as td:
        for ci in range(ncases):
            rng = random.Random(23401 + ci)
            kind = ci % 6
            n = rng.randint(1, 30)
            if kind == 0:
                lens = [rng.choice((3, 5, 5, 10, 10, 10, 20)) for _ in range(n)]            # ties
            elif kind == 1:
                lens = [rng.randint(100, 4000) for _ in range(n)]
            elif kind == 2:
                lens = [rng.randint(200000, 3000000) for _ in range(rng.randint(3, 12))]    # sum > 2^24
            elif kind == 3:
                lens = [rng.choice((500, 1000, 2000, 2000, 4000)) for _ in range(n)]
            elif kind == 4:
                lens = [rng.randint(1, 80) for _ in range(n)]
            else:
                a = rng.randint(1, 5000)
                lens = [a, a // 2, a // 2] + [rng.randint(1, 300) for _ in range(rng.randint(0, 5))]  # exactly half
            recs = [make_record(rng, l, rng.choice(('plain', 'plain', 'ambig', 'masked', 'mixed'))) for l in lens]
            fa = os.path.join(td, 'x.fa')
            with open(fa, 'w') as f:
                for i, r in enumerate(recs):
                    f.write('>s%d%s\n%s\n' % (i, ' ' + r['comment'] if r['comment'] else '', expand(r)))
            total = sum(len(expand(r)) for r in recs)
            runs = []
            for opts in ([], ['-s', '1'], ['-s', '100'], ['-s', '1000'], ['-s', '1', '-G', str(max(1, total))], ['-s', '1', '-G', str(total * 2 + 7)],
                         ['-s', '0', '--count-ambig'], ['-s', '1', '--trim-masked'], ['-s', '1', '--no-chastity'], ['-s', '1', '--no-chastity', '--count-ambig', '--trim-masked', '-G', str(total // 3 + 1)]):
                r = subprocess.run([FAC, *opts, fa], capture_output=True, text=True)
                runs.append({'options': opts, 'rc': r.returncode, 'stdout': r.stdout, 'stderr': r.stderr[-200:] if r.returncode else ''})
            rows.append({'case': ci, 'abyss': ver, 'records': recs, 'runs': runs})
    with open(out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r, separators=(',', ':')) + '\n')
    print(len(rows), 'cases', sum(len(r['runs']) for r in rows), 'runs', 'nonzero rc:', sum(x['rc'] != 0 for r in rows for x in r['runs']))


if __name__ == '__main__':
    main()
