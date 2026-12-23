#!/usr/bin/env python3
"""ASSEMBLY-SCAFFOLD-001 F2260: links of one library as real SSPACE-Basic 2.1.1 (apt sspace + bowtie) reports them (.final.evidence, -x 0), for the default
mapping of BuildScaffoldLinksFromPairs. Cases combine noisy reads (-g 0..2), reads with N, long contigs (edge mapping) and -z with a short contig that copies
part of a long contig's edge (SSPACE removes it before the mapping, so the copied reads stay unique).
Usage: python3 -I sspace_default_links_real_oracle.py OUT.jsonl [N_CASES]"""
import json, os, random, subprocess, sys, tempfile

rc = lambda s: s[::-1].translate(str.maketrans('ACGT', 'TGCA'))


def rnd(rng, n): return ''.join(rng.choice('ACGT') for _ in range(n))


def main():
    out, ncases = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 40
    rows = []
    for ci in range(ncases):
        rng = random.Random(2260000 + ci)
        rl = rng.choice((50, 75, 100)); mean, sd = rng.choice(((300, 20), (400, 30))); err = rng.choice((0.1, 0.25))
        segs, pos = [], 0
        for _ in range(rng.randint(3, 4)):
            ln = rng.randint(600, 2600); segs.append((pos, pos + ln)); pos += ln + rng.choice((20, 60, 150))
        G = rnd(rng, pos + 5)
        contigs = [G[s:e] for s, e in segs]
        contigs = [rc(c) if rng.random() < 0.3 else c for c in contigs]
        # a short contig duplicating the right edge of the first segment: removed by -z before mapping
        s0, e0 = segs[0]
        contigs.insert(rng.randrange(len(contigs) + 1), G[e0 - 250:e0])
        noise = rng.choice((0, 0.005, 0.01, 0.02))
        pairs = []
        for _ in range(int(len(G) * rng.choice((15, 25)) / (2 * rl))):
            ins = int(rng.gauss(mean, sd))
            if ins < rl + 5 or ins > len(G): continue
            p = rng.randint(0, len(G) - ins); frag = G[p:p + ins]
            r = [frag[:rl], rc(frag)[:rl]]
            if rng.random() < 0.5: r.reverse()
            for m in (0, 1):
                r[m] = ''.join(rng.choice([c for c in 'ACGT' if c != b]) if rng.random() < noise else b for b in r[m])
                if rng.random() < 0.02: i = rng.randrange(rl); r[m] = r[m][:i] + 'N' + r[m][i + 1:]
            pairs.append(r)
        runs = []
        with tempfile.TemporaryDirectory() as td:
            open(td + '/c.fa', 'w').write(''.join('>contig%d\n%s\n' % (i, c) for i, c in enumerate(contigs)))
            for m in (0, 1):
                open(td + '/r%d.fq' % m, 'w').write(''.join('@p%d/%d\n%s\n+\n%s\n' % (i, m + 1, p[m], 'I' * rl) for i, p in enumerate(pairs)))
            open(td + '/lib.txt', 'w').write('lib r0.fq r1.fq %d %s FR\n' % (mean, err))
            for oi, (g, z, k, a) in enumerate(((0, 0, 3, 0.7), (0, 300, 3, 0.7), (rng.choice((1, 2)), 300, 5, 0.7), (rng.choice((1, 2)), 0, 2, 0.5))):
                cmd = ['sspace', '-l', 'lib.txt', '-s', 'c.fa', '-b', 'o%d' % oi, '-x', '0', '-k', str(k), '-a', str(a), '-g', str(g)] + (['-z', str(z)] if z else [])
                r = subprocess.run(cmd, capture_output=True, text=True, cwd=td)
                if r.returncode: raise SystemExit(r.stderr)
                ev = td + '/o%d.final.evidence' % oi
                runs.append(dict(g=g, z=z, k=k, a=a, evidence=open(ev).read() if os.path.exists(ev) else ''))
        rows.append(dict(case=ci, insert=mean, error=err, contigs=contigs, pairs=pairs, runs=runs))
    with open(out, 'w') as f:
        for row in rows: f.write(json.dumps(row, separators=(',', ':')) + '\n')
    print(len(rows), 'cases', sum(len(r['runs']) for r in rows), 'runs')


if __name__ == '__main__':
    main()
