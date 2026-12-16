#!/usr/bin/env python3
"""Real-binary oracle for Velvet's `-reference` (R13-WP, F1040-F1069): velveth / velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8; the banner still prints 1.2.09).

One row per assembly (jsonl; kind ref = references + short reads, kind reflong = references + short reads + `-long` reads, kind longpaired = short reads + `-longPaired` reads with `-ins_length_long` given or estimated, kind options = `-max_coverage` / `-conserveLong`): `velveth o k -reference -fasta ref.fa -short|-shortPaired -fasta reads.fa`, `velvetg o -exp_cov auto|N -cov_cutoff ...`.
Fields: kind (ref), name, k, refs (the reference sequences), reads, paired, ins, sd, expcov ('auto' or a number), cut ('0', 'auto' or a number), minlen, mask (-coverage_mask),
roadmaps (the Roadmaps file, byte for byte), pregraph (the PreGraph file velvetg writes: NODE blocks + SEQ blocks), contigs (contigs.fa), binary.
The scenarios cover (16, cycled): an exact reference, a diverged reference (SNPs, small indels), a partial reference, a reference with an internal repeat and with an N run,
the reverse-complement strand, two / three references, an identical copy, two or three strains of the genome (parallel reference paths: pathContainsReference), a tandem repeat, poly-A / poly-T stretches (reference and reads), reads with an N, a reference shorter than k, low coverage (reference nodes survive the cut-off), error reads.

Usage: python3 -I velvet_reference_real_oracle.py OUT.jsonl [SEED [COUNT]]  (the frozen corpus is the default 97001 / 112)      (needs velveth velvetg on PATH; the rows are then gzipped with gzip_corpora.py)."""
import json, os, random, subprocess, sys, tempfile

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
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


def wr(path, seqs, prefix='r'):
    open(path, 'w').write(''.join(f'>{prefix}{i}\n{r}\n' for i, r in enumerate(seqs)))


def genome(rng, G, repeat):
    g = ''.join(rng.choice('ACGT') for _ in range(G))
    if repeat:
        L0 = rng.choice([40, 60, 100]); a = rng.randrange(0, G // 2 - L0); b = rng.randrange(G // 2, G - L0)
        g = g[:b] + g[a:a + L0] + g[b + L0:]
    return g


def mutate(rng, r, err):
    return ''.join(rng.choice([x for x in 'ACGT' if x != c]) if rng.random() < err else c for c in r) if err else r


def diverge(rng, g, snp, indel):
    out = []
    for c in g:
        x = rng.random()
        if x < snp: out.append(rng.choice([b for b in 'ACGT' if b != c]))
        elif x < snp + indel / 2: continue
        elif x < snp + indel: out.append(c); out.append(rng.choice('ACGT'))
        else: out.append(c)
    return ''.join(out)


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
        if rng.random() < 0.5: a, b = rc(b), rc(a)
        reads += [mutate(rng, a, err), mutate(rng, b, err)]
    return reads


def references(rng, g, scenario):
    if scenario == 'exact': return [g]
    if scenario == 'rc': return [rc(g)]
    if scenario == 'diverged': return [diverge(rng, g, 0.01, 0.004)]
    if scenario == 'diverged2': return [diverge(rng, g, 0.03, 0.01)]
    if scenario == 'partial':
        a = rng.randrange(0, len(g) // 4); b = rng.randrange(3 * len(g) // 4, len(g)); return [g[a:b]]
    if scenario == 'repeat':
        r = g[:len(g) * 3 // 4]; seg = r[rng.randrange(0, 200):][:rng.choice([60, 90, 140])]; at = len(r) // 2
        return [r[:at] + seg + r[at:]]
    if scenario == 'nrun':
        r = list(g); at = rng.randrange(50, len(g) - 80); n = rng.choice([1, 3, 12])
        for i in range(at, at + n): r[i] = 'N'
        return [''.join(r)]
    if scenario == 'two':
        h = len(g) // 2; return [g[:h + 30], rc(g[h - 30:])]
    if scenario == 'short':
        return [g[:rng.choice([8, 12, 17])], g]
    if scenario == 'palin':
        h = g[:len(g) // 2]; return [h + rc(h)]
    if scenario == 'tandem':
        unit = g[:rng.choice([7, 15, 24])]; return [g[:200] + unit * rng.choice([4, 8]) + g[200:]]
    if scenario == 'poly':
        return ['A' * rng.choice([20, 35]) + g[:len(g) // 2] + 'T' * 25 + g[len(g) // 2:] + 'A' * 18]
    if scenario == 'dup':
        return [g, g]
    if scenario == 'strains':
        return [g, diverge(rng, g, 0.015, 0.002)]
    if scenario == 'strains3':
        return [diverge(rng, g, 0.01, 0), g, diverge(rng, g, 0.02, 0.003)]
    if scenario == 'three':
        t = len(g) // 3; return [g[:t + 20], rc(g[t - 20:2 * t + 20]), g[2 * t - 20:]]
    raise ValueError(scenario)


SCENARIOS = ['exact', 'rc', 'diverged', 'diverged2', 'partial', 'repeat', 'nrun', 'two', 'short', 'palin', 'tandem', 'poly', 'dup', 'three', 'strains', 'strains3']


def main():
    out = open(sys.argv[1], 'w')
    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'velvet'], capture_output=True, text=True).stdout
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 97001
    count = int(sys.argv[3]) if len(sys.argv) > 3 else 112
    rng = random.Random(seed)
    for ci in range(count):
        sc = SCENARIOS[ci % len(SCENARIOS)]
        g = genome(rng, rng.choice([500, 800, 1200]), rng.random() < 0.6)
        L = rng.choice([36, 50, 75]); err = rng.choice([0, 0, 0.004])
        k = rng.choice([13, 17, 19, 21, 25, 29, 31]); k = min(k, L - 4)
        if k % 2 == 0: k -= 1
        cov = rng.choice([4, 8, 15, 25])
        paired = ci % 3 == 2
        ins = rng.choice([200, 300]); sd = ins // 10
        refs = references(rng, g, sc)
        reads = sim_pairs(rng, g, L, cov, ins, sd, err) if paired else sim_single(rng, g, L, cov, err)
        if ci % 7 == 3:   # reads that start with a poly-A / poly-T stretch and reads with an N (velveth: N is A in the node text)
            reads = [('A' * rng.choice([k, k + 3]) + r) if i % 9 == 0 else (r[:5] + 'N' + r[6:] if i % 11 == 0 else r) for i, r in enumerate(reads)]
        expcov = 'auto' if ci % 4 else str(rng.choice([5, 10, 20]))
        cut = ['0', 'auto', '1', '2'][rng.randrange(4)]
        minlen = rng.choice([0, 0, 60])
        mask = [0, 1, 1, 2][ci % 4]
        with tempfile.TemporaryDirectory() as w:
            wr(f'{w}/ref.fa', refs, 'ref'); wr(f'{w}/r.fa', reads)
            run(['velveth', 'o', str(k), '-reference', '-fasta', 'ref.fa', '-shortPaired' if paired else '-short', '-fasta', 'r.fa'], w)
            args = ['-exp_cov', expcov, '-cov_cutoff', cut, '-coverage_mask', str(mask)]
            if paired: args += ['-ins_length', str(ins), '-ins_length_sd', str(sd)]
            if minlen: args += ['-min_contig_lgth', str(minlen)]
            run(['velvetg', 'o'] + args, w)
            rd = lambda f: open(f'{w}/o/{f}').read() if os.path.exists(f'{w}/o/{f}') else None
            row = dict(kind='ref', name=f'ref{ci}', scenario=sc, k=k, refs=refs, reads=reads, paired=paired, ins=ins, sd=sd, expcov=expcov, cut=cut, minlen=minlen, mask=mask,
                       roadmaps=rd('Roadmaps'), pregraph=rd('PreGraph'), contigs=fasta(f'{w}/o/contigs.fa'), binary='velvet ' + ver)
        out.write(json.dumps(row) + '\n')
    # references together with long reads (Rock Band treats the reference markers as long-read markers) and paired short reads
    for ci in range(count // 9):
        sc = SCENARIOS[(3 * ci + 1) % len(SCENARIOS)]
        g = genome(rng, rng.choice([1500, 2500]), True)
        L = rng.choice([36, 50]); k = rng.choice([19, 21, 25, 29]); ins = rng.choice([250, 400]); sd = ins // 10
        paired = ci % 2 == 0
        refs = references(rng, g, sc)
        shorts = sim_pairs(rng, g, L, rng.choice([25, 35]), ins, sd, 0) if paired else sim_single(rng, g, L, rng.choice([25, 35]), 0)
        longs = sim_single(rng, g, rng.choice([400, 800]), rng.choice([3, 6]), 0)
        mult = rng.choice([1, 2, 3]); lcut = rng.choice([None, 1, 2]); cut = rng.choice(['0', 'auto'])
        with tempfile.TemporaryDirectory() as w:
            wr(f'{w}/ref.fa', refs, 'ref'); wr(f'{w}/s.fa', shorts); wr(f'{w}/l.fa', longs)
            run(['velveth', 'o', str(k), '-reference', '-fasta', 'ref.fa', '-shortPaired' if paired else '-short', '-fasta', 's.fa', '-long', '-fasta', 'l.fa'], w)
            args = ['-exp_cov', 'auto', '-cov_cutoff', cut, '-long_mult_cutoff', str(mult), '-coverage_mask', '1']
            if lcut is not None: args += ['-long_cov_cutoff', str(lcut)]
            if paired: args += ['-ins_length', str(ins), '-ins_length_sd', str(sd)]
            run(['velvetg', 'o'] + args, w)
            rd = lambda f: open(f'{w}/o/{f}').read() if os.path.exists(f'{w}/o/{f}') else None
            row = dict(kind='reflong', name=f'reflong{ci}', scenario=sc, k=k, refs=refs, reads=shorts, longs=longs, paired=paired, ins=ins, sd=sd, mult=mult, lcut=lcut, cut=cut,
                       roadmaps=rd('Roadmaps'), pregraph=rd('PreGraph'), contigs=fasta(f'{w}/o/contigs.fa'), binary='velvet ' + ver)
        out.write(json.dumps(row) + '\n')
    # paired long reads (`-longPaired`, `-ins_length_long`): Pebble projects the mate of every long-read marker (projectFromLongRead), with or without references
    for ci in range(count // 8):
        G = rng.choice([2500, 3000]); g = ''.join(rng.choice('ACGT') for _ in range(G))
        for _ in range(rng.choice([1, 2])):
            R = rng.choice([80, 150, 300]); a = rng.randrange(0, G // 2 - R); b = rng.randrange(G // 2, G - R)
            g = g[:b] + g[a:a + R] + g[b + R:]
        L = rng.choice([36, 50]); k = rng.choice([19, 21, 25, 29]); ins = rng.choice([250, 400]); sd = ins // 10
        shorts_paired = ci % 3 == 0
        shorts = sim_pairs(rng, g, L, rng.choice([20, 30]), ins, sd, 0) if shorts_paired else sim_single(rng, g, L, rng.choice([20, 30]), 0)
        LL = rng.choice([300, 500]); lins = rng.choice([1200, 2000]); lsd = lins // 10
        longs = sim_pairs(rng, g, LL, rng.choice([4, 6]), lins, lsd, 0)
        given = ci % 4 != 3          # -ins_length_long given, else estimated from the pairs that share a node
        withref = ci % 5 == 4
        refs = references(rng, g, 'exact') if withref else []
        cut = rng.choice(['0', 'auto']); mult = rng.choice([1, 2])
        with tempfile.TemporaryDirectory() as w:
            wr(f'{w}/s.fa', shorts); wr(f'{w}/l.fa', longs)
            if withref: wr(f'{w}/ref.fa', refs, 'ref')
            cmd = ['velveth', 'o', str(k)] + (['-reference', '-fasta', 'ref.fa'] if withref else []) + ['-shortPaired' if shorts_paired else '-short', '-fasta', 's.fa', '-longPaired', '-fasta', 'l.fa']
            run(cmd, w)
            args = ['-exp_cov', 'auto', '-cov_cutoff', cut, '-long_mult_cutoff', str(mult), '-coverage_mask', '0']
            if given: args += ['-ins_length_long', str(lins), '-ins_length_long_sd', str(lsd)]
            if shorts_paired: args += ['-ins_length', str(ins), '-ins_length_sd', str(sd)]
            run(['velvetg', 'o'] + args, w)
            rd = lambda f: open(f'{w}/o/{f}').read() if os.path.exists(f'{w}/o/{f}') else None
            row = dict(kind='longpaired', name=f'longpaired{ci}', k=k, refs=refs, reads=shorts, longs=longs, paired=shorts_paired, ins=ins, sd=sd, given=given, lins=lins, lsd=lsd, mult=mult, cut=cut,
                       roadmaps=rd('Roadmaps'), pregraph=rd('PreGraph'), contigs=fasta(f'{w}/o/contigs.fa'), binary='velvet ' + ver)
        out.write(json.dumps(row) + '\n')
    # velvetg -max_coverage (removeHighCoverageNodes) and -conserveLong (clipTips_pg skipped, clipTipsHard keeps nodes with markers), with and without references / long reads
    for ci in range(count // 5):
        g = genome(rng, rng.choice([800, 1200]), True)
        L = rng.choice([36, 50]); k = rng.choice([19, 21, 25]); err = rng.choice([0, 0.004, 0.01])
        shorts = sim_single(rng, g, L, rng.choice([15, 30]), err)
        longs = sim_single(rng, g, rng.choice([300, 600]), rng.choice([2, 4]), 0.002)
        withref = ci % 3 != 0
        refs = references(rng, g, rng.choice(['exact', 'diverged', 'partial', 'repeat'])) if withref else []
        withlong = ci % 2 == 0
        maxcov = rng.choice([None, 12, 25, 40]); conserve = ci % 4 in (1, 2)
        cut = rng.choice(['0', 'auto'])
        with tempfile.TemporaryDirectory() as w:
            wr(f'{w}/s.fa', shorts); wr(f'{w}/l.fa', longs)
            if withref: wr(f'{w}/ref.fa', refs, 'ref')
            cmd = ['velveth', 'o', str(k)] + (['-reference', '-fasta', 'ref.fa'] if withref else []) + ['-short', '-fasta', 's.fa'] + (['-long', '-fasta', 'l.fa'] if withlong else [])
            run(cmd, w)
            args = ['-exp_cov', 'auto', '-cov_cutoff', cut, '-coverage_mask', '0']
            if maxcov is not None: args += ['-max_coverage', str(maxcov)]
            if conserve: args += ['-conserveLong', 'yes']
            run(['velvetg', 'o'] + args, w)
            rd = lambda f: open(f'{w}/o/{f}').read() if os.path.exists(f'{w}/o/{f}') else None
            row = dict(kind='options', name=f'options{ci}', k=k, refs=refs, reads=shorts, longs=longs if withlong else [], maxcov=maxcov, conserve=conserve, cut=cut,
                       roadmaps=rd('Roadmaps'), pregraph=rd('PreGraph'), contigs=fasta(f'{w}/o/contigs.fa'), binary='velvet ' + ver)
        out.write(json.dumps(row) + '\n')


if __name__ == '__main__':
    main()
