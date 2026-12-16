#!/usr/bin/env python3
"""Real-binary oracle for the export-only outputs of velvetg (R14c, F1192): `-exportFiltered yes` (lowCoverageContigs.fa, highCoverageContigs.fa) and `-unused_reads yes` (UnusedReads.fa and the
"using u/n reads" line of Log) of velveth / velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8; the banner prints 1.2.09), `-exp_cov auto` (read tracking is on).

One row per assembly (jsonl): kind exports, name, k, reads (short reads, or the interleaved mates), paired (the pairs are reads 2i, 2i+1), ins, sd, cut ('0', 'auto' or a number), maxcov (null = off),
contigs (strand-canonical, upper case, sorted), low / high (the sequences of lowCoverageContigs.fa / highCoverageContigs.fa as printed: node orientation, order of removal), used / total (the Log line),
unused (the 1-based ids of UnusedReads.fa, ascending).
Scenarios (cycled): errors that leave low-coverage tips, a repeat, low coverage everywhere (cut-off removes most nodes), a tight -max_coverage, paired reads, poly-A reads.

Usage: python3 -I velvet_exports_real_oracle.py OUT.jsonl [SEED [COUNT]]      (needs velveth velvetg on PATH; the rows are then gzipped with gzip_corpora.py)."""
import json, os, random, re, subprocess, sys, tempfile

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
rc = lambda s: ''.join(COMP[c] for c in reversed(s))
canon = lambda s: min(s, rc(s))


def fasta(path):
    out, cur = [], []
    if not os.path.exists(path): return out
    for line in open(path):
        if line.startswith('>'):
            if cur: out.append(''.join(cur)); cur = []
        else: cur.append(line.strip())
    if cur: out.append(''.join(cur))
    return out


def headers(path):
    return [l[1:].strip() for l in open(path) if l.startswith('>')] if os.path.exists(path) else []


def genome(rng, G, repeat):
    g = ''.join(rng.choice('ACGT') for _ in range(G))
    if repeat:
        L = rng.choice([30, 50]); a = rng.randrange(0, G // 2 - L); b = rng.randrange(G // 2, G - L); g = g[:b] + g[a:a + L] + g[b + L:]
    return g


def mutate(rng, r, err):
    return ''.join(rng.choice([x for x in 'ACGT' if x != c]) if rng.random() < err else c for c in r) if err else r


def sim_single(rng, g, L, cov, err):
    reads = []
    for _ in range(int(len(g) * cov / L)):
        st = rng.randrange(0, len(g) - L + 1); r = mutate(rng, g[st:st + L], err)
        reads.append(rc(r) if rng.random() < 0.5 else r)
    return reads


def sim_pairs(rng, g, L, cov, ins, sd, err):
    reads = []
    for _ in range(int(len(g) * cov / (2 * L))):
        f = min(max(int(rng.gauss(ins, sd)), L + 1), len(g)); st = rng.randrange(0, len(g) - f + 1); frag = g[st:st + f]
        a, b = frag[:L], rc(frag[-L:])
        if rng.random() < 0.5: a, b = rc(b), rc(a)
        reads += [mutate(rng, a, err), mutate(rng, b, err)]
    return reads


SCENARIOS = ['errors', 'repeat', 'lowcov', 'tightmax', 'paired', 'polya']


def build(rng, scenario):
    k = rng.choice([15, 17, 19, 21, 25])
    g = genome(rng, rng.randrange(220, 520), scenario in ('repeat', 'paired'))
    if scenario == 'polya':
        g = g[:60] + 'A' * (k + 4) + g[60:]
    L = rng.choice([40, 50])
    cut, maxcov, paired, ins, sd = '0', None, False, 0, 0
    if scenario == 'errors': reads = sim_single(rng, g, L, 22, 0.03); cut = rng.choice(['3', '4', 'auto'])
    elif scenario == 'repeat': reads = sim_single(rng, g, L, 20, 0.02); cut = rng.choice(['3', '5'])
    elif scenario == 'lowcov': reads = sim_single(rng, g, L, 4, 0.0); cut = rng.choice(['2', '3', 'auto'])
    elif scenario == 'tightmax': reads = sim_single(rng, g, L, 30, 0.02); maxcov = rng.choice([5, 10, 15]); cut = rng.choice(['0', '3'])
    elif scenario == 'paired':
        paired, ins, sd = True, 180, 15; reads = sim_pairs(rng, g, L, 25, ins, sd, 0.03); cut = rng.choice(['3', 'auto'])
    else: reads = sim_single(rng, g, L, 20, 0.02); cut = rng.choice(['0', '3'])
    return k, reads, paired, ins, sd, cut, maxcov


def real(k, reads, paired, ins, sd, cut, maxcov):
    with tempfile.TemporaryDirectory() as d:
        open(d + '/r.fa', 'w').write(''.join(f'>r{i}\n{s}\n' for i, s in enumerate(reads)))
        subprocess.run(['velveth', d + '/o', str(k), '-shortPaired' if paired else '-short', '-fasta', d + '/r.fa'], capture_output=True, check=True)
        args = ['velvetg', d + '/o', '-exp_cov', 'auto', '-cov_cutoff', cut, '-unused_reads', 'yes', '-exportFiltered', 'yes']
        if paired: args += ['-ins_length', str(ins), '-ins_length_sd', str(sd)]
        if maxcov is not None: args += ['-max_coverage', str(maxcov)]
        run = subprocess.run(args, capture_output=True, text=True)
        m = re.search(r'using (\d+)/(\d+) reads', run.stdout)
        used, total = int(m.group(1)), int(m.group(2))
        unused = [int(re.match(r'SEQUENCE_(\d+)_length', h).group(1)) for h in headers(d + '/o/UnusedReads.fa')]
        return dict(contigs=sorted(canon(c.upper()) for c in fasta(d + '/o/contigs.fa')), low=fasta(d + '/o/lowCoverageContigs.fa'),
                    high=fasta(d + '/o/highCoverageContigs.fa'), used=used, total=total, unused=sorted(unused))


def main(out, seed=20261218, count=72):
    rng = random.Random(seed)
    with open(out, 'w') as f:
        for i in range(count):
            scenario = SCENARIOS[i % len(SCENARIOS)]
            k, reads, paired, ins, sd, cut, maxcov = build(rng, scenario)
            row = dict(kind='exports', name=f'{scenario}{i}', k=k, reads=reads, paired=paired, ins=ins, sd=sd, cut=cut, maxcov=maxcov)
            row.update(real(k, reads, paired, ins, sd, cut, maxcov))
            f.write(json.dumps(row) + '\n')


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 20261218, int(sys.argv[3]) if len(sys.argv) > 3 else 72)
