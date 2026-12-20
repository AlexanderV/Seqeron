#!/usr/bin/env python3
"""Real-binary oracle for R16-WP15 / F1480: velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8, banner 1.2.09) on strand-specific graphs whose reads start with A^k, end with T^k or hold a
homopolymer run (the rows F1255 left open: 3 of 6 differed). The node k-mer table of the real graph builder (`kmerOccurenceTable.c`, stable `qsort` + run offsets + binary search in the
acceleration bucket) finds the FIRST of two nodes that spell the same k-mer; the port took the last one recorded.

One row per assembly (jsonl): name, k, reads, paired, ins, sd, cut, refs, contigs (as written by velvetg, not canonicalised), roadmaps, pregraph, stats (stats.txt), graph2 (Graph2, read tracking on by -amos_file).
Scenarios (ci % 6): paired, A^k at the start of first reads / second reads / both; T^k at the end of reads; unpaired; repeat-bearing genome.

Usage: python3 -I velvet_strand_polya_real_oracle.py OUT.jsonl [SEED [COUNT]]   (needs velveth velvetg on PATH; then gzip_corpora.py)."""
import json, os, random, subprocess, sys, tempfile

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
rc = lambda s: ''.join(COMP[c] for c in reversed(s))


def fasta(fn):
    out, s = [], []
    if not os.path.exists(fn):
        return out
    for l in open(fn):
        if l.startswith('>'):
            if s: out.append(''.join(s)); s = []
        else: s.append(l.strip())
    if s: out.append(''.join(s))
    return out


def run(cmd, cwd): return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)


def row(rng, ci):
    g = ''.join(rng.choice('ACGT') for _ in range(rng.choice([400, 700, 1000])))
    if ci % 3 == 0:
        L0 = rng.choice([30, 50]); a = rng.randrange(0, len(g) // 2 - L0); b = rng.randrange(len(g) // 2, len(g) - L0); g = g[:b] + g[a:a + L0] + g[b + L0:]
    L = rng.choice([50, 75]); k = rng.choice([13, 17, 19, 21, 25]); cov = rng.choice([8, 14, 24])
    paired = ci % 6 != 4
    ins = rng.choice([200, 300]); sd = ins // 10
    reads = []
    if paired:
        for _ in range(int(len(g) * cov / (2 * L))):
            f = min(max(int(rng.gauss(ins, sd)), L + 1), len(g)); st = rng.randrange(0, len(g) - f + 1); frag = g[st:st + f]
            reads += [frag[:L], rc(frag[-L:])]
    else:
        for _ in range(int(len(g) * cov / L)):
            st = rng.randrange(0, len(g) - L + 1); reads.append(g[st:st + L])
    mode = ci % 6
    step = rng.choice([5, 7, 9])
    for i in range(len(reads)):
        if i % step:
            continue
        r = reads[i]
        if mode in (0, 4) or (mode == 1 and i % 2 == 0) or (mode == 2 and i % 2 == 1) or mode == 3:
            r = 'A' * k + r
        if mode == 5:
            r = r + 'T' * k
        if mode == 3 and i % 4 == 0:
            r = r + 'T' * (k + 2)
        reads[i] = r
    return dict(name=f'sspolya{ci}', k=k, reads=reads, paired=paired, ins=ins, sd=sd, cut=rng.choice(['0', 'auto', '2']), refs=[])


if __name__ == '__main__':
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 160115
    count = int(sys.argv[3]) if len(sys.argv) > 3 else 60
    rng = random.Random(seed)
    out = open(sys.argv[1], 'w')
    for ci in range(count):
        r = row(rng, ci)
        with tempfile.TemporaryDirectory() as w:
            open(f'{w}/r.fa', 'w').write(''.join(f'>r{i}\n{s}\n' for i, s in enumerate(r['reads'])))
            run(['velveth', 'o', str(r['k']), '-strand_specific', '-shortPaired' if r['paired'] else '-short', '-fasta', 'r.fa'], w)
            a = ['-exp_cov', 'auto', '-cov_cutoff', r['cut'], '-coverage_mask', '0', '-amos_file', 'yes']
            if r['paired']: a += ['-ins_length', str(r['ins']), '-ins_length_sd', str(r['sd'])]
            run(['velvetg', 'o'] + a, w)
            rd = lambda f: open(f'{w}/o/{f}').read() if os.path.exists(f'{w}/o/{f}') else None
            r.update(contigs=fasta(f'{w}/o/contigs.fa'), roadmaps=rd('Roadmaps'), pregraph=rd('PreGraph'), stats=rd('stats.txt'), graph2=rd('Graph2'))
        out.write(json.dumps(r) + '\n')
