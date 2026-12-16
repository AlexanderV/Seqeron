#!/usr/bin/env python3
"""Real-binary oracle for the Velvet remainder (R10-WP16, F950-F969): velveth/velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8; the velveth banner still prints 1.2.09).
Rows (jsonl, one per case, contigs keep Velvet's letter case: lower case = -coverage_mask region):
  kind=even  : an even hash length given to velveth (run.c: decremented to k-1 with a notice), single reads, optional -cov_cutoff.
  kind=lone  : one read only (no contig: Velvet makes no node for k-mers seen once at the end of a read, F711).
  kind=mask  : paired reads (-shortPaired interleaved, FR), -exp_cov auto, -cov_cutoff 0 | auto, -read_trkg yes, -coverage_mask m (exportLongNodeSequences/findLowCoverageRegions).
  kind=long  : reads declared -long (passage markers; graphReConstruction.c threadSequenceThroughGraph, readCoherentGraph.c Rock Band).
  kind=ref   : -reference sequences (category REFERENCE) plus short reads.
Usage: velvet_remainder_real_oracle.py OUT.jsonl      (python3 -I; needs velveth velvetg on PATH)."""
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


def wr(path, reads):
    open(path, 'w').write(''.join(f'>r{i}\n{r}\n' for i, r in enumerate(reads)))


def genome(rng, G, repeat):
    g = ''.join(rng.choice('ACGT') for _ in range(G))
    if repeat:
        L0 = rng.choice([60, 100]); a = rng.randrange(0, G // 2 - L0); b = rng.randrange(G // 2, G - L0)
        g = g[:b] + g[a:a + L0] + g[b + L0:]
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
        f = max(int(rng.gauss(ins, sd)), L + 1); f = min(f, len(g)); st = rng.randrange(0, len(g) - f + 1); frag = g[st:st + f]
        a, b = frag[:L], rc(frag[-L:])
        if rng.random() < 0.5: a, b = rc(b), rc(a)  # fragment on the other strand: read 1 = rc of the right end
        reads += [mutate(rng, a, err), mutate(rng, b, err)]
    return reads


def main():
    out = open(sys.argv[1], 'w')
    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'velvet'], capture_output=True, text=True).stdout
    emit = lambda **r: out.write(json.dumps(r) + '\n')
    rng = random.Random(95000)
    # ---- even k ----
    for ci in range(12):
        g = genome(rng, rng.choice([800, 1200]), rng.random() < 0.5)
        L = rng.choice([40, 60, 75]); reads = sim_single(rng, g, L, rng.choice([12, 20]), rng.choice([0, 0.005, 0.01]))
        k = rng.choice([14, 16, 18, 20, 22, 24, 26, 28, 30]) if ci < 11 else 32
        mode = ['none', 'cut2', 'none', 'auto'][ci % 4]
        with tempfile.TemporaryDirectory() as w:
            wr(f'{w}/r.fa', reads)
            run(['velveth', 'o', str(k), '-short', '-fasta', 'r.fa'], w)
            run(['velvetg', 'o'] + {'none': [], 'cut2': ['-cov_cutoff', '2'], 'auto': ['-cov_cutoff', 'auto']}[mode], w)
            contigs = fasta(f'{w}/o/contigs.fa')
        emit(kind='even', name=f'e{ci}', k=k, mode=mode, reads=reads, contigs=contigs, binary='velvet ' + ver)
    # ---- lone read ----
    for ci, (n, k) in enumerate([(60, 21), (100, 31), (45, 15), (200, 25), (30, 21)]):
        r = ''.join(rng.choice('ACGT') for _ in range(n))
        with tempfile.TemporaryDirectory() as w:
            wr(f'{w}/r.fa', [r])
            run(['velveth', 'o', str(k), '-short', '-fasta', 'r.fa'], w); run(['velvetg', 'o'], w)
            contigs = fasta(f'{w}/o/contigs.fa')
        emit(kind='lone', name=f'l{ci}', k=k, reads=[r], contigs=contigs, binary='velvet ' + ver)
    # ---- coverage mask with read tracking (paired reads, exp_cov auto) ----
    for ci in range(24):
        g = genome(rng, rng.choice([1500, 2500]), rng.random() < 0.6)
        L = rng.choice([36, 50, 75]); ins = rng.choice([200, 300]); sd = ins // 10
        reads = sim_pairs(rng, g, L, rng.choice([20, 30]), ins, sd, rng.choice([0, 0, 0.003]))
        k = rng.choice([19, 21, 25, 29, 31]); k = min(k, L - 4)
        if k % 2 == 0: k -= 1
        mask = [0, 1, 2, 3, 5][ci % 5]
        cut = ['none', 'auto'][(ci // 5) % 2]
        with tempfile.TemporaryDirectory() as w:
            wr(f'{w}/r.fa', reads)
            run(['velveth', 'o', str(k), '-shortPaired', '-fasta', 'r.fa'], w)
            args = ['-exp_cov', 'auto', '-ins_length', str(ins), '-ins_length_sd', str(sd), '-read_trkg', 'yes', '-coverage_mask', str(mask)]
            # run2.c:437-446: -exp_cov auto without -cov_cutoff sets the cut-off to estimated_cov / 2 as well, so 'none' must say -cov_cutoff 0 explicitly
            args += ['-cov_cutoff', 'auto' if cut == 'auto' else '0']
            run(['velvetg', 'o'] + args, w)
            contigs = fasta(f'{w}/o/contigs.fa')
        emit(kind='mask', name=f'm{ci}', k=k, ins=ins, sd=sd, mask=mask, cut=cut, reads=reads, contigs=contigs, binary='velvet ' + ver)

    # ---- long reads (-long): Rock Band (readCoherentGraph.c) ----
    rng = random.Random(95100)
    for ci in range(30):
        G = rng.choice([1500, 2500]); g = ''.join(rng.choice('ACGT') for _ in range(G))
        for _ in range(rng.choice([1, 2])):  # repeats longer than the short reads, shorter than the long ones
            R = rng.choice([80, 120, 200]); a = rng.randrange(0, G // 2 - R); b = rng.randrange(G // 2, G - R)
            g = g[:b] + g[a:a + R] + g[b + R:]
        L = rng.choice([36, 50]); err = rng.choice([0, 0, 0.003])
        shorts = sim_single(rng, g, L, rng.choice([25, 40]), err)
        LL = rng.choice([400, 700, 1000]); longs = sim_single(rng, g, LL, rng.choice([3, 5, 8]), rng.choice([0, 0.002]))
        k = rng.choice([19, 21, 25, 29]); mult = rng.choice([2, 2, 1, 3])
        cut = ['none', 'auto'][ci % 2]; lcut = rng.choice([None, None, 1, 2])
        with tempfile.TemporaryDirectory() as w:
            wr(f'{w}/s.fa', shorts); wr(f'{w}/l.fa', longs)
            run(['velveth', 'o', str(k), '-short', '-fasta', 's.fa', '-long', '-fasta', 'l.fa'], w)
            args = ['-exp_cov', 'auto', '-cov_cutoff', 'auto' if cut == 'auto' else '0', '-long_mult_cutoff', str(mult)]
            if lcut is not None: args += ['-long_cov_cutoff', str(lcut)]
            run(['velvetg', 'o'] + args, w)
            contigs = fasta(f'{w}/o/contigs.fa')
        emit(kind='long', name=f'g{ci}', k=k, mult=mult, cut=cut, lcut=lcut, reads=shorts, longs=longs, contigs=contigs, binary='velvet ' + ver)

    # ---- long reads + paired short reads (Pebble after Rock Band) and long reads with -coverage_mask ----
    rng = random.Random(95200)
    for ci in range(30):
        G = rng.choice([2000, 3000]); g = ''.join(rng.choice('ACGT') for _ in range(G))
        for _ in range(rng.choice([1, 2])):
            R = rng.choice([80, 150, 300]); a = rng.randrange(0, G // 2 - R); b = rng.randrange(G // 2, G - R)
            g = g[:b] + g[a:a + R] + g[b + R:]
        L = rng.choice([36, 50]); ins = rng.choice([250, 400]); sd = ins // 10
        shorts = sim_pairs(rng, g, L, rng.choice([30, 40]), ins, sd, rng.choice([0, 0.003]))
        LL = rng.choice([500, 900]); longs = sim_single(rng, g, LL, rng.choice([2, 4, 6]), 0)
        k = rng.choice([19, 21, 25, 29]); mult = rng.choice([2, 2, 1]); mask = [0, 0, 1, 2][ci % 4]
        paired = ci % 3 != 0
        with tempfile.TemporaryDirectory() as w:
            wr(f'{w}/s.fa', shorts); wr(f'{w}/l.fa', longs)
            run(['velveth', 'o', str(k), '-shortPaired' if paired else '-short', '-fasta', 's.fa', '-long', '-fasta', 'l.fa'], w)
            args = ['-exp_cov', 'auto', '-cov_cutoff', 'auto', '-long_mult_cutoff', str(mult), '-coverage_mask', str(mask)]
            if paired: args += ['-ins_length', str(ins), '-ins_length_sd', str(sd)]
            run(['velvetg', 'o'] + args, w)
            contigs = fasta(f'{w}/o/contigs.fa')
        emit(kind='longpair', name=f'p{ci}', k=k, mult=mult, mask=mask, paired=paired, ins=ins, sd=sd, reads=shorts, longs=longs, contigs=contigs, binary='velvet ' + ver)


if __name__ == '__main__':
    main()
