#!/usr/bin/env python3
"""Real-binary oracle for ABySS 2.3.7 `MergeContigs` (R16-WP7, A23-4): apt `abyss` 2.3.7 (`/usr/lib/abyss/MergeContigs`).

A scaffold path `c0+ mN c1+ ...` is merged by the real binary (no adjacency file: every edge to the ambiguous node `mN` carries distance -(k-1)).
So the merged sequence is `c0`, then m `n`/`N`, then `c1` overlapped by k-1 characters against the tail of the placed sequence (createConsensus with
N wildcards, trailing-'n' chomp retry, alignOverlap fallback, else a single 'n' + c1): the semantic the port's `Scaffold` gap `d = m - (k-1)`
(negative d = overlap of -d bases) is built on.  The window of the second contig is mutated (substitution, IUPAC, N, indel, garbage) and the first
contig may end in lower-case n / upper-case N to exercise the chomp rule.  Some cases chain three contigs, some place contigs reversed.
Usage: python3 -I abyss_mergecontigs_real_oracle.py OUT.jsonl [N_CASES]   (needs /usr/lib/abyss/MergeContigs)."""
import json, os, random, subprocess, sys, tempfile

MC = '/usr/lib/abyss/MergeContigs'
rc = lambda s: s[::-1].translate(str.maketrans('ACGTRYMKBDHVNacgtrymkbdhvn', 'TGCAYRKMVHDBNtgcayrkmvhdbn'))
IUPAC = {'A': 'MRW', 'C': 'MSY', 'G': 'RSK', 'T': 'WYK'}


def mutate_window(rng, w, kind):
    w = list(w)
    if kind == 'exact' or not w:
        return ''.join(w)
    if kind == 'sub':
        for _ in range(rng.randint(1, 2)):
            i = rng.randrange(len(w)); w[i] = rng.choice([c for c in 'ACGT' if c != w[i]])
    elif kind == 'iupac':
        i = rng.randrange(len(w)); w[i] = rng.choice(IUPAC.get(w[i], 'N'))
    elif kind == 'n':
        for _ in range(rng.randint(1, 3)):
            w[rng.randrange(len(w))] = rng.choice('Nn')
    elif kind == 'indel':
        i = rng.randrange(len(w))
        if rng.random() < 0.5: del w[i]
        else: w.insert(i, rng.choice('ACGT'))
    elif kind == 'lower':
        for _ in range(rng.randint(1, 3)):
            i = rng.randrange(len(w)); w[i] = w[i].lower()
    elif kind == 'garbage':
        w = [rng.choice('ACGT') for _ in w]
    return ''.join(w)


def main():
    out = sys.argv[1]
    ncases = int(sys.argv[2]) if len(sys.argv) > 2 else 400
    ver = subprocess.run([MC, '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    rows = []
    kinds = ('exact', 'exact', 'sub', 'iupac', 'n', 'indel', 'lower', 'garbage')
    with tempfile.TemporaryDirectory() as td:
        for ci in range(ncases):
            rng = random.Random(23402 + ci)
            k = rng.choice((11, 15, 21, 25, 31))
            nctg = 3 if ci % 5 == 4 else 2
            G = ''.join(rng.choice('ACGT') for _ in range(rng.randint(150, 260) * nctg))
            cuts = []
            pos = 0
            contigs, path, gaps = [], [], []
            seq_parts = []
            start = 0
            for ci_ in range(nctg):
                ln = rng.randint(max(40, k + 5), 90)
                if ci_ > 0:
                    mode = rng.random()
                    if mode < 0.65:
                        m = rng.randint(1, k - 2)                       # overlap of k-1-m < 0 gap
                    elif mode < 0.75:
                        m = rng.randint(1, 4)                           # long overlap (k-5..k-2 bases)
                    else:
                        m = rng.randint(k, k + 40)                      # positive gap
                    ov = max(0, k - 1 - m)
                    gaps.append(m)
                    start = start - ov + (m - (k - 1) if m > k - 1 else 0)
                    start = max(start, 0)
                c = G[start:start + ln]
                seq_parts.append((start, ln))
                contigs.append(c)
                start += ln
            # mutate window of contig i>0 (first -d chars) and optional lower/upper n tail on the previous contig
            for i in range(1, nctg):
                m = gaps[i - 1]
                ov = max(0, k - 1 - m)
                kind = rng.choice(kinds)
                if ov > 0:
                    contigs[i] = mutate_window(rng, contigs[i][:ov + (rng.randint(0, 2) if kind == 'indel' else 0)], kind) + contigs[i][ov:] if kind != 'indel' else mutate_window(rng, contigs[i][:ov], kind) + contigs[i][ov:]
                if rng.random() < 0.35:
                    contigs[i - 1] = contigs[i - 1] + rng.choice(('n', 'nn', 'N', 'nnn', 'Nn'))
            rev = [rng.random() < 0.25 for _ in range(nctg)]
            placed = list(contigs)                                       # path orientation; the file stores the reverse complement of a reversed one
            contigs = [rc(c) if r_ else c for c, r_ in zip(placed, rev)]
            fa = os.path.join(td, 'c.fa')
            with open(fa, 'w') as f:
                for i, c in enumerate(contigs):
                    f.write('>%d %d 5\n%s\n' % (i, len(c), c))
            toks = []
            for i in range(nctg):
                if i > 0: toks.append('%dN' % gaps[i - 1])
                toks.append('%d%s' % (i, '-' if rev[i] else '+'))
            pp = os.path.join(td, 'p.path')
            open(pp, 'w').write('s\t' + ' '.join(toks) + '\n')
            of = os.path.join(td, 'o.fa')
            r = subprocess.run([MC, '-k', str(k), '-o', of, fa, pp], capture_output=True, text=True)
            if r.returncode != 0:
                print('case', ci, 'rc', r.returncode, r.stderr[-120:], file=sys.stderr)
                continue
            recs = open(of).read().split('\n')
            merged = [recs[i + 1] for i in range(0, len(recs) - 1, 2) if recs[i].startswith('>s ')][0]
            rows.append({'case': ci, 'abyss': ver, 'k': k, 'contigs': contigs, 'reversed': rev, 'gaps': gaps, 'path': toks, 'merged': merged,
                         'warned': 'does not match' in r.stderr})
    with open(out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r, separators=(',', ':')) + '\n')
    print(len(rows), 'cases;', 'warned (unmatched head):', sum(r['warned'] for r in rows))


if __name__ == '__main__':
    main()
