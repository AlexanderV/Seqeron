#!/usr/bin/env python3
"""Real-binary oracle for ABySS 2.3.7 `DistanceEst` (R16-WP7, A23-4): apt `abyss` 2.3.7 (`/usr/lib/abyss/DistanceEst`, `abyss-fixmate`),
`bwa` 0.7.17 / `bowtie2` 2.5.2 (apt) for the alignments, `samtools` only to write headers.

Every case builds a random genome, cuts it into contigs (gaps / overlaps between them, either strand), simulates paired reads (library
mean/sd, forward-reverse `fr` or reverse-forward `rf` mate-pair orientation, a few percent substitutions so soft clips appear), maps them,
runs `abyss-fixmate -h HIST`, sorts like abyss-pe (`sort -snk3 -k4`) and runs DistanceEst with a set of options.  The frozen row holds the
histogram, the contig lengths and the fixmate'd alignments that DistanceEst can use (different contigs only; everything else is ignored by
DistanceEst but the real run saw it) and the *exact stdout* of the real binary for each option set.
Usage: python3 -I abyss_distanceest_real_oracle.py OUT.jsonl [N_CASES]   (needs /usr/lib/abyss, bwa, bowtie2, samtools).
"""
import json, os, random, subprocess, sys, tempfile

ABYSS = '/usr/lib/abyss'
rc = lambda s: s[::-1].translate(str.maketrans('ACGT', 'TGCA'))


def run(cmd, **kw):
    return subprocess.run(cmd, capture_output=True, text=True, **kw)


def simulate(rng, genome, mean, sd, rl, npairs, rf, sub):
    fq1, fq2 = [], []
    for i in range(npairs):
        ins = int(rng.gauss(mean, sd))
        if ins < rl + 10 or ins > len(genome):
            continue
        p = rng.randint(0, len(genome) - ins)
        frag = genome[p:p + ins]
        a, b = frag[:rl], rc(frag)[:rl]
        if rf:                       # mate pair: reads face outward, i.e. the fragment ends are swapped
            a, b = rc(frag[:rl]), frag[-rl:]
        if rng.random() < 0.5:
            a, b = b, a
        def mut(s):
            s = list(s)
            for j in range(len(s)):
                if rng.random() < sub:
                    s[j] = rng.choice([c for c in 'ACGT' if c != s[j]])
            return ''.join(s)
        for fq, s, m in ((fq1, mut(a), 1), (fq2, mut(b), 2)):
            fq.append('@p%d/%d\n%s\n+\n%s\n' % (i, m, s, 'I' * rl))
    return ''.join(fq1), ''.join(fq2)


def main():
    out, ncases = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 12
    ver = run([ABYSS + '/DistanceEst', '--version']).stdout.splitlines()[0]
    rows = []
    with tempfile.TemporaryDirectory() as td:
        for ci in range(ncases):
            rng = random.Random(23400 + ci)
            rf = ci % 4 == 3
            mean, sd = ((2500, 250) if rf else rng.choice(((300, 20), (400, 30), (500, 50), (800, 80))))
            rl = rng.choice((75, 100, 150))
            nctg = rng.randint(3, 6)
            glen = 0
            segs = []
            pos = 0
            for _ in range(nctg):
                ln = rng.randint(max(600, 2 * mean // 3 if not rf else 1500), 4500)
                segs.append((pos, pos + ln))
                pos += ln + rng.choice((-40, -5, 0, 30, 120, 250, int(mean * 0.4)))
            G = ''.join(rng.choice('ACGT') for _ in range(max(e for s, e in segs) + 10))
            contigs = []
            for s, e in segs:
                c = G[s:e]
                contigs.append(rc(c) if rng.random() < 0.3 else c)
            fa = os.path.join(td, 'c.fa')
            with open(fa, 'w') as f:
                for i, c in enumerate(contigs):
                    f.write('>%d\n%s\n' % (i, c))
            npairs = rng.choice((3000, 5000, 8000)) * (2 if rf else 1)
            r1, r2 = simulate(rng, G, mean, sd, rl, npairs, rf, rng.choice((0.0, 0.01, 0.03)))
            q1, q2 = os.path.join(td, 'r1.fq'), os.path.join(td, 'r2.fq')
            open(q1, 'w').write(r1); open(q2, 'w').write(r2)
            aligner = ('bwa', 'bt2')[ci % 2]
            if aligner == 'bwa':
                run(['bwa', 'index', fa])
                sam = run(['bwa', 'mem', '-t', '1', '-S', '-P', fa, q1, q2]).stdout
            else:
                run(['bowtie2-build', '-q', fa, fa])
                sam = run(['bowtie2', '--local', '-p', '1', '-x', fa, '-1', q1, '-2', q2]).stdout
            sp = os.path.join(td, 'a.sam'); open(sp, 'w').write(sam)
            hist = os.path.join(td, 'h.txt')
            fm = run([ABYSS + '/abyss-fixmate', '-h', hist, sp]).stdout
            head = [l for l in fm.split('\n') if l.startswith('@')]
            body = [l for l in fm.split('\n') if l and not l.startswith('@')]
            body.sort(key=lambda l: (int(l.split('\t')[2]) if l.split('\t')[2].isdigit() else -1, int(l.split('\t')[3])))
            spath = os.path.join(td, 's.sam')
            open(spath, 'w').write('\n'.join(head + body) + '\n')
            if not os.path.exists(hist) or not open(hist).read().strip():
                print('case', ci, 'skipped: empty histogram', file=sys.stderr)
                continue
            lengths = [len(c) for c in contigs]
            k = rng.choice((21, 31, 41, 51))
            optsets = [dict(k=k, s=2 * k, n=1)]
            optsets.append(dict(k=k, s=max(2 * k, 500), n=3))
            optsets.append(dict(k=k, s=2 * k, n=5, method='mean'))
            optsets.append(dict(k=k, s=2 * k, n=2, method='median'))
            optsets.append(dict(k=k, s=2 * k, n=2, l=rng.choice((10, 25, 40))))
            optsets.append(dict(k=k, s=2 * k, n=1, q=rng.choice((0, 30, 60))))
            optsets.append(dict(k=k, s=2 * k, n=2, orient=('rf' if not rf else 'fr')))
            optsets.append(dict(k=k, s=2 * k, n=2, mind=-100, maxd=rng.choice((400, 1500, 4000))))
            exp = []
            for o in optsets:
                cmd = [ABYSS + '/DistanceEst', '-k', str(o['k']), '-s', str(o['s']), '-n', str(o['n'])]
                if o.get('l'): cmd += ['-l', str(o['l'])]
                if 'q' in o: cmd += ['-q', str(o['q'])]
                if o.get('method'): cmd += ['--' + o['method']]
                if o.get('orient'): cmd += ['--' + o['orient']]
                if 'mind' in o: cmd += ['--mind', str(o['mind']), '--maxd', str(o['maxd'])]
                r = run(cmd + [hist, spath])
                exp.append(dict(options=o, rc=r.returncode, stdout=r.stdout, stderr=r.stderr[-300:] if r.returncode else ''))
            # abyss-scaffold + MergeContigs on the distance estimates of the first option set (the pipeline of abyss-pe), for two --min-gap values
            pipe = dict(k=k, s=2 * k, n=3)
            dist = os.path.join(td, 'p.dist')
            subprocess.run([ABYSS + '/DistanceEst', '-k', str(k), '-s', str(2 * k), '-n', '3', '-o', dist, hist, spath], capture_output=True)
            scaff = []
            for mg in (50, -(k - 1) + 1):
                pth = os.path.join(td, 'sc.path')
                if os.path.exists(pth): os.remove(pth)
                r = run([ABYSS + '/abyss-scaffold', '-k', str(k), '-s', str(2 * k), '-n', '3', '--min-gap', str(mg), '-o', pth, fa, dist])
                merged = None
                if r.returncode == 0 and os.path.exists(pth):
                    of = os.path.join(td, 'sc.fa')
                    m = run([ABYSS + '/MergeContigs', '-k', str(k), '-o', of, fa, pth])
                    if m.returncode == 0:
                        recs = open(of).read().split('\n')
                        merged = [(recs[i].split()[0][1:], recs[i + 1]) for i in range(0, len(recs) - 1, 2)]
                scaff.append(dict(min_gap=mg, rc=r.returncode, path=open(pth).read() if os.path.exists(pth) else '', merged=merged,
                                  stderr=r.stderr[-200:] if r.returncode else ''))
            hist_rows = [[int(a), int(b)] for a, b in (l.split() for l in open(hist) if l.strip())]
            reads = []
            for l in body:
                f = l.split('\t')
                mate = f[6]
                if mate == '*' or mate == f[2]:
                    continue
                if mate == '=':
                    continue
                reads.append([int(f[2]) if f[2].isdigit() else -1, int(f[3]) - 1, int(f[1]), int(f[4]), f[5], int(mate) if mate.isdigit() else -1, int(f[8])])
            rows.append(dict(case=ci, aligner=aligner, abyss=ver, lengths=lengths, contigs=contigs, pipeline=pipe, scaffolds=scaff, histogram=hist_rows, reads=reads, runs=exp))
    with open(out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r, separators=(',', ':')) + '\n')
    print(len(rows), 'cases', sum(len(r['runs']) for r in rows), 'runs')


if __name__ == '__main__':
    main()
