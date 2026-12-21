#!/usr/bin/env python3
"""Real-binary oracle for SSPACE-Basic 2.1.1 (R16-WP8, A23-8): apt `sspace` 2.1.1+dfsg-7 (`/usr/bin/sspace`, Perl) with apt `bowtie` 1.3.1.

Each case: random genome cut into 2-6 contigs (gaps 20..300 bases, a fraction reversed), error-free paired FASTQ reads (insert mean/sd, read length 75-150,
FR or RF), one library, SSPACE options -k/-a/-z/-g/-n; the frozen row holds the genome, the contig cut (start, end, reversed) and the read pairs as (position, insert size, swapped) so that the reads can be regenerated (read 1 = fragment[:rl], read 2 = reverse complement of the fragment[:rl]; RF: reverse complement of fragment[:rl] and fragment[-rl:]; swapped exchanges the two), the library line and the real `.final.evidence`,
`.final.scaffolds.fasta` and the `.summaryfile.txt` link counters.
Usage: python3 -I sspace_real_oracle.py OUT.jsonl [N_CASES]   (needs sspace + bowtie)."""
import json, os, random, subprocess, sys, tempfile

rc = lambda s: s[::-1].translate(str.maketrans('ACGT', 'TGCA'))


def fasta(path):
    out, cur, name = [], [], None
    for l in open(path):
        l = l.rstrip('\n')
        if l.startswith('>'):
            if name is not None: out.append((name, ''.join(cur)))
            name, cur = l[1:], []
        elif l: cur.append(l)
    if name is not None: out.append((name, ''.join(cur)))
    return out


def main():
    out = sys.argv[1]
    ncases = int(sys.argv[2]) if len(sys.argv) > 2 else 24
    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'sspace'], capture_output=True, text=True).stdout
    bver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'bowtie'], capture_output=True, text=True).stdout
    rows = []
    with tempfile.TemporaryDirectory() as td:
        for ci in range(ncases):
            rng = random.Random(23800 + ci)
            rf = ci % 6 == 5
            mean, sd = (2000, 150) if rf else rng.choice(((300, 20), (400, 30), (500, 40), (800, 60)))
            rl = rng.choice((75, 100, 125))
            nctg = rng.randint(2, 5)
            segs, pos = [], 0
            for _ in range(nctg):
                ln = rng.randint(mean + 150 if not rf else 2300, mean + 900 if not rf else 3200)
                segs.append((pos, pos + ln))
                pos += ln + rng.choice((20, 40, 60, 100, 150, 220, 300))
            G = ''.join(rng.choice('ACGT') for _ in range(pos + 10))
            crev = [rng.random() < 0.3 for _ in segs]
            contigs = [rc(G[s:e]) if r_ else G[s:e] for (s, e), r_ in zip(segs, crev)]
            npairs = rng.choice((260, 340)) * (2 if rf else 1)
            descr = []
            f1, f2 = [], []
            for i in range(npairs):
                ins = int(rng.gauss(mean, sd))
                if ins < rl + 10 or ins > len(G): continue
                p = rng.randint(0, len(G) - ins)
                frag = G[p:p + ins]
                a, b = frag[:rl], rc(frag)[:rl]
                if rf: a, b = rc(frag[:rl]), frag[-rl:]
                sw = rng.random() < 0.5
                if sw: a, b = b, a
                descr.append([p, ins, int(sw)])
                f1.append('@p%d/1\n%s\n+\n%s\n' % (i, a, 'I' * rl)); f2.append('@p%d/2\n%s\n+\n%s\n' % (i, b, 'I' * rl))
            os.chdir(td)
            with open('c.fa', 'w') as f:
                for i, c in enumerate(contigs): f.write('>contig%d\n%s\n' % (i, c))
            open('r1.fq', 'w').write(''.join(f1)); open('r2.fq', 'w').write(''.join(f2))
            err = rng.choice((0.1, 0.25))
            orient = 'RF' if rf else 'FR'
            open('lib.txt', 'w').write('lib1 r1.fq r2.fq %d %s %s\n' % (mean, err, orient))
            runs = []
            optsets = [dict(k=5, a=0.7, z=0), dict(k=2, a=0.7, z=0), dict(k=3, a=0.3, z=0), dict(k=2, a=0.7, z=1000)]
            for o in optsets:
                base = 'out%d' % len(runs)
                cmd = ['sspace', '-l', 'lib.txt', '-s', 'c.fa', '-k', str(o['k']), '-a', str(o['a']), '-z', str(o['z']), '-b', base, '-x', '0']
                if 'n' in o: cmd += ['-n', str(o['n'])]
                r = subprocess.run(cmd, capture_output=True, text=True)
                ev = open(base + '.final.evidence').read() if os.path.exists(base + '.final.evidence') else None
                sc = fasta(base + '.final.scaffolds.fasta') if os.path.exists(base + '.final.scaffolds.fasta') else None
                sm = open(base + '.summaryfile.txt').read() if os.path.exists(base + '.summaryfile.txt') else None
                runs.append(dict(options=o, rc=r.returncode, evidence=ev, scaffolds=sc, summary=sm, stderr=r.stderr[-200:] if r.returncode else ''))
                subprocess.run('rm -rf %s* bowtieoutput intermediate_results pairinfo reads' % base, shell=True)
            rows.append(dict(case=ci, sspace=ver, bowtie=bver, insert=mean, sd=sd, error=err, orientation=orient, readLength=rl, genome=G,
                             contigs=[[s, e, int(r_)] for (s, e), r_ in zip(segs, crev)], pairs=descr, runs=runs))
    with open(out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r, separators=(',', ':')) + '\n')
    print(len(rows), 'cases', sum(len(r['runs']) for r in rows), 'runs; failed:', sum(x['rc'] != 0 for r in rows for x in r['runs']))


if __name__ == '__main__':
    main()
