#!/usr/bin/env python3
"""Real-binary oracle for SSPACE-Basic 2.1.1 TAB libraries, -T and -p (B10 R25b, F2350-F2353): apt `sspace` 2.1.1+dfsg-7 with apt `bowtie` 1.3.1.

Row: genome, contigs [[name, seq]] (the -s file), libs [{name, insert, error, orientation, tab (text) | readLength, pairs [[p, ins, swapped]]}], runs
[{options, rc, evidence, scaffolds [(header, seq)], dot, stats [per library {pairs, ...}]}].
Usage (python3 -I): sspace_tab_real_oracle.py OUT.jsonl [N_CASES]"""
import json, os, random, re, subprocess, sys, tempfile

rc = lambda s: s[::-1].translate(str.maketrans('ACGT', 'TGCA'))


def rnd(rng, n): return ''.join(rng.choice('ACGT') for _ in range(n))


def fasta(path):
    out = []
    for l in open(path):
        l = l.rstrip('\n')
        if l.startswith('>'): out.append([l[1:], ''])
        elif l: out[-1][1] += l
    return out


STATS = [('pairs', r'Assembled pairs: (\d+)'), ('okContig', r'within contigs \(i.e. -> <-,[^\n]*: (\d+)'), ('izIssues', r'Unsatisfied in distance within contigs [^\n]*: (\d+)'),
         ('illogical', r'Unsatisfied pairing logic within contigs [^\n]*: (\d+)'), ('okPairs', r'within a given contig pair \(pre-scaffold\): (\d+)'),
         ('problemPairs', r'Unsatisfied in distance within a given contig pair [^\n]*: (\d+)'), ('insertPairs', r'based on (\d+) pairs'),
         ('mean', r'Mean insert size = (\d+)'), ('median', r'Median insert size = (\d+)')]


def stats_of(summary):
    out = []
    for block in summary.split('READ PAIRS STATS:')[1:]:
        out.append({k: int(re.search(rx, block).group(1)) for k, rx in STATS})
    return out


def build(rng, ci):
    n = rng.randint(3, 7)
    segs, pos = [], 0
    for i in range(n):
        ln = rng.choice((rng.randint(500, 1500), rng.randint(1200, 3000)))
        segs.append([pos, pos + ln])
        gap = rng.choice((rng.randint(20, 200), rng.randint(200, 600), -rng.randint(16, 45), -rng.randint(16, 45), 0, rng.randint(1, 10)))
        pos += ln + gap
    G = rnd(rng, pos + 700)
    order = list(range(n))
    rng.shuffle(order)
    contigs = []                                   # [name, genome start, end, reversed]
    for new, i in enumerate(order):
        s, e = segs[i]
        contigs.append([rng.choice(('c%d', 'NODE_%d_len', 'seq|%d')) % new, s, e, int(rng.random() < 0.35)])

    def locate(a, b):
        for name, s, e, r_ in contigs:
            if a >= s and b <= e:
                return (name, e - a, e - b) if r_ else (name, a - s, b - s)
        return None

    specs = [(300, 'FR'), (900, 'FR'), (2500, 'RF')]
    nl = rng.choice((1, 2, 2, 3, 3))
    libs = []
    have_reads = False
    for li in range(nl):
        mean, ori = specs[li]
        if rng.random() < 0.15: ori = rng.choice(('FF', 'RR', 'FR', 'RF'))
        rl = rng.choice((36, 50, 75))
        err = rng.choice((0.1, 0.25, 0.5, 1))
        as_reads = rng.random() < 0.2 and li == 0 and ori == 'FR'
        npairs = int(len(G) * rng.choice((6, 12, 20)) / mean) + 20
        if as_reads:
            have_reads = True
            pairs = []
            for _ in range(int(len(G) * 20 / 150)):
                ins = int(rng.gauss(mean, mean * 0.06))
                if ins < 90 or ins > len(G): continue
                pairs.append([rng.randint(0, len(G) - ins), ins, int(rng.random() < 0.5)])
            libs.append(dict(name='lib%d' % li, insert=mean, error=err, orientation=ori, readLength=75, pairs=pairs))
            continue
        lines = []
        for _ in range(npairs):
            ins = int(rng.gauss(mean, mean * rng.choice((0.02, 0.08, 0.3))))
            if ins < rl + 5 or ins >= len(G): continue
            p = rng.randint(0, len(G) - ins)
            # read 1 = left end of the fragment, read 2 = right end, on the strands the orientation column declares
            a = locate(p, p + rl)
            b = locate(p + ins - rl, p + ins)
            if a is None or b is None: continue
            r1 = [a[0], a[1], a[2]] if ori[0] == 'F' else [a[0], a[2], a[1]]
            r2 = [b[0], b[2], b[1]] if ori[1] == 'R' else [b[0], b[1], b[2]]
            if rng.random() < 0.5 and ori in ('FR', 'RF'):
                r1, r2 = r2, r1
            if rng.random() < 0.04:                # noise: a random place
                c = rng.choice(contigs); x = rng.randint(0, c[2] - c[1]); r2 = [c[0], x, x + rng.choice((rl, -rl))]
            lines.append('\t'.join(map(str, r1 + r2)))
            if rng.random() < 0.05: lines.append(lines[-1])      # duplicates are counted again for TAB files
        libs.append(dict(name='lib%d' % li, insert=mean, error=err, orientation=ori, tab=''.join(l + '\n' for l in lines)))
    seqs = [[c[0] + rng.choice(('', ' extra words')), rc(G[c[1]:c[2]]) if c[3] else G[c[1]:c[2]]] for c in contigs]
    opts = []
    for _ in range(3):
        o = dict(x=0, k=rng.choice((1, 2, 3, 5)), a=rng.choice((0.3, 0.5, 0.7, 0.9)), n=rng.choice((15, 15, 10, 25, 40)))
        if rng.random() < 0.3: o['T'] = rng.choice((2, 4))
        if rng.random() < 0.6: o['p'] = 1
        if have_reads and rng.random() < 0.25:
            o.update(x=1, m=20, o=5, r=0.8)
            if rng.random() < 0.5: o['t'] = 2
        opts.append(o)
    return G, seqs, libs, opts


def main():
    out = sys.argv[1]
    ncases = int(sys.argv[2]) if len(sys.argv) > 2 else 45
    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'sspace'], capture_output=True, text=True).stdout
    rows, total, failed, threads = [], 0, 0, 0
    for ci in range(ncases):
        rng = random.Random(2350000 + ci)
        G, seqs, libs, opts = build(rng, ci)
        # -T > 1 loses the read files of a threaded read library that is not followed by another one (perl threads left unjoined), so T only with TAB-only cases
        if any('pairs' in l for l in libs):
            for o in opts: o.pop('T', None)
        runs = []
        with tempfile.TemporaryDirectory() as td:
            with open(td + '/c.fa', 'w') as f:
                for n, s in seqs: f.write('>%s\n%s\n' % (n, s))
            lines = []
            for lib in libs:
                n = lib['name']
                if 'tab' in lib:
                    open(td + '/%s.tab' % n, 'w').write(lib['tab'])
                    lines.append('%s TAB %s.tab %d %s %s\n' % (n, n, lib['insert'], lib['error'], lib['orientation']))
                else:
                    rl = lib['readLength']
                    a, b = [], []
                    for p, ins, sw in lib['pairs']:
                        frag = G[p:p + ins]
                        x, y = frag[:rl], rc(frag)[:rl]
                        if sw: x, y = y, x
                        a.append(x); b.append(y)
                    for m, reads in ((1, a), (2, b)):
                        open(td + '/%s_%d.fq' % (n, m), 'w').write(''.join('@p%d/%d\n%s\n+\n%s\n' % (i, m, s, 'I' * len(s)) for i, s in enumerate(reads)))
                    lines.append('%s %s_1.fq %s_2.fq %d %s %s\n' % (n, n, n, lib['insert'], lib['error'], lib['orientation']))
            open(td + '/lib.txt', 'w').write(''.join(lines))
            for oi, o in enumerate(opts):
                base = 'out%d' % oi
                cmd = ['sspace', '-l', 'lib.txt', '-s', 'c.fa', '-b', base]
                for k, v in o.items(): cmd += ['-' + k, str(v)]
                subprocess.run('rm -rf bowtieoutput intermediate_results pairinfo reads tmp.* process_OK dotfiles', shell=True, cwd=td)
                r = subprocess.run(cmd, capture_output=True, text=True, cwd=td)
                read = lambda f: open(td + '/' + f).read() if os.path.exists(td + '/' + f) else None
                ev = read(base + '.final.evidence')
                sm = read(base + '.summaryfile.txt')
                sc = fasta(td + '/' + base + '.final.scaffolds.fasta') if os.path.exists(td + '/' + base + '.final.scaffolds.fasta') else None
                dot = read('dotfiles/%s.visual_scaffolds.part1.dot' % base)
                total += 1
                if r.returncode or not sc:
                    failed += 1
                    sys.stderr.write('case %d run %d failed %s\n%s\n' % (ci, oi, o, (r.stdout + r.stderr)[-1500:]))
                runs.append(dict(options=o, rc=r.returncode, evidence=ev, scaffolds=sc, dot=dot, stats=stats_of(sm) if sm else []))
        rows.append(dict(case=ci, sspace=ver, genome=G, contigs=seqs, libs=libs, runs=runs))
    with open(out, 'w') as f:
        for r in rows: f.write(json.dumps(r, separators=(',', ':')) + '\n')
    print(len(rows), 'cases', total, 'runs; failed:', failed)


if __name__ == '__main__':
    main()
