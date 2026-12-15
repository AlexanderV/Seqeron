#!/usr/bin/env python3
"""Real-binary oracle for the assembler ports (R10-WP8..WP11, F870-F909): Velvet 1.2.10, IDBA-UD 1.1.3, SGA 0.10.15, SPAdes 3.15.5, nucmer 3.23 (apt packages
velvet 1.2.10+dfsg1-8, idba 1.1.3-8, sga 0.10.15-7, spades 3.15.5+dfsg-7, mummer 3.23+dfsg-8).  Generates small random genomes (repeats, a diverged repeat copy,
substitution errors, both read strands), runs the real binaries and freezes their contigs / delta files with the inputs.
Usage: assemblers_real_oracle.py OUT.jsonl      (run with python3 -I; needs velveth velvetg idba_ud sga spades.py nucmer on PATH)."""
import json, os, random, subprocess, sys, tempfile

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
rc = lambda s: ''.join(COMP[c] for c in reversed(s))


def fasta(fn):
    out, s = [], []
    for l in open(fn):
        if l.startswith('>'):
            if s: out.append(''.join(s)); s = []
        else: s.append(l.strip())
    if s: out.append(''.join(s))
    return out


def sim_reads(rng, g, L, cov, err):
    reads = []
    for _ in range(int(len(g) * cov / L)):
        st = rng.randrange(0, len(g) - L + 1); r = g[st:st + L]
        if err: r = ''.join(rng.choice([x for x in 'ACGT' if x != c]) if rng.random() < err else c for c in r)
        reads.append(rc(r) if rng.random() < 0.5 else r)
    return reads


def run(cmd, cwd): return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)


def main():
    out = open(sys.argv[1], 'w')
    ver = lambda p: subprocess.run(['dpkg-query', '-W', '-f=${Version}', p], capture_output=True, text=True).stdout
    def emit(**r): out.write(json.dumps(r) + '\n')
    # ---- Velvet: 16 cases (odd k 15..31, cov cutoff none / 2 / auto) ----
    rng = random.Random(8800)
    rs = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
    for ci in range(16):
        G = rng.choice([800, 1200]); g = rs(G)
        if rng.random() < 0.5:
            L0 = rng.choice([40, 80]); a = rng.randrange(0, G // 2 - L0); b = rng.randrange(G // 2, G - L0); g = g[:b] + g[a:a + L0] + g[b + L0:]
        if rng.random() < 0.3:
            a = rng.randrange(0, G // 2 - 120); b = rng.randrange(G // 2, G - 120); seg = list(g[a:a + 120]); seg[60] = 'A' if seg[60] != 'A' else 'C'; g = g[:b] + ''.join(seg) + g[b + 120:]
        L = rng.choice([36, 50, 75]); cov = rng.choice([10, 20]); err = rng.choice([0, 0, 0.002, 0.01, 0.02])
        k = min(rng.choice([15, 19, 21, 25, 29, 31]), L - 4, 31)
        if k % 2 == 0: k -= 1
        reads = sim_reads(rng, g, L, cov, err)
        mode = ['none', 'none', 'cut2', 'auto'][ci % 4]
        with tempfile.TemporaryDirectory() as w:
            open(f'{w}/r.fa', 'w').write(''.join(f'>r{i}\n{r}\n' for i, r in enumerate(reads)))
            run(['velveth', 'o', str(k), '-short', '-fasta', 'r.fa'], w)
            run(['velvetg', 'o'] + {'none': [], 'cut2': ['-cov_cutoff', '2'], 'auto': ['-cov_cutoff', 'auto']}[mode], w)
            contigs = fasta(f'{w}/o/contigs.fa')
        emit(tool='velvet', name=f'w{ci}', k=k, mode=mode, reads=reads, contigs=contigs, binary='velvet ' + ver('velvet'))
    # ---- IDBA-UD: 4 cases (contigs of the largest k, >= 200) ----
    rng = random.Random(5150)
    for ci in range(4):
        G = 2000; g = rs(G)
        if ci % 3 == 0: g = g[:1100] + g[300:450] + g[1250:]
        reads = sim_reads(rng, g, 100, 30, [0, 0, 0.005, 0.01][ci % 4])
        ks = [20, 30, 40] if ci % 2 == 0 else [25, 35]
        with tempfile.TemporaryDirectory() as w:
            open(f'{w}/r.fa', 'w').write(''.join(f'>r{i}\n{r}\n' for i, r in enumerate(reads)))
            run(['idba_ud', '-r', 'r.fa', '-o', 'o', '--mink', str(ks[0]), '--maxk', str(ks[-1]), '--step', str(ks[1] - ks[0]), '--num_threads', '1'], w)
            contigs = [c for c in fasta(f'{w}/o/contig-{ks[-1]}.fa') if len(c) >= 200]
        emit(tool='idba_ud', name=f'i{ci}', ks=ks, reads=reads, contigs=contigs, binary='idba ' + ver('idba'))
    # ---- SGA: 4 cases (preprocess -p 0, index ropebwt, overlap -m 45, assemble -m 45) ----
    rng = random.Random(2012)
    for ci in range(4):
        G = 2000; g = rs(G)
        if ci % 3 == 0: g = g[:1100] + g[300:370] + g[1170:]
        reads = sim_reads(rng, g, 100, 20, [0, 0, 0, 0.003][ci % 4])
        with tempfile.TemporaryDirectory() as w:
            open(f'{w}/reads.fa', 'w').write(''.join(f'>r{i}\n{r}\n' for i, r in enumerate(reads)))
            for cm in ['sga preprocess -p 0 -o reads.pp.fa reads.fa', 'sga index -a ropebwt -t 1 reads.pp.fa', 'sga overlap -m 45 -t 1 reads.pp.fa', 'sga assemble -m 45 -o out reads.pp.asqg.gz']:
                run(cm.split(), w)
            contigs = fasta(f'{w}/out-contigs.fa')
        emit(tool='sga', name=f's{ci}', reads=reads, contigs=contigs, binary='sga ' + ver('sga'))
    # ---- SPAdes --only-assembler: 4 cases, before_rr.fasta (assembly graph contigs before repeat resolution) ----
    rng = random.Random(3155)
    for ci in range(4):
        G = 3000; g = rs(G)
        if ci % 2 == 0: g = g[:1600] + g[300:400] + g[1700:]
        reads = sim_reads(rng, g, 100, 40, [0, 0.003, 0, 0.008][ci])
        ks = [21, 33] if ci % 2 == 0 else [25]
        with tempfile.TemporaryDirectory() as w:
            open(f'{w}/reads.fa', 'w').write(''.join(f'>r{i}\n{r}\n' for i, r in enumerate(reads)))
            run(['spades.py', '--only-assembler', '-s', 'reads.fa', '-o', 'out', '-k', ','.join(map(str, ks)), '-t', '1', '--disable-gzip-output'], w)
            contigs = fasta(f'{w}/out/before_rr.fasta'); final = fasta(f'{w}/out/contigs.fasta')
        emit(tool='spades', name=f'p{ci}', ks=ks, reads=reads, contigs=contigs, final_contigs=final, binary='spades ' + ver('spades'))
    # ---- nucmer (default): 8 cases, the delta file ----
    rng = random.Random(2024)
    for ci in range(8):
        ref = rs(rng.choice([3000, 6000]))
        if ci % 3 == 0:
            u = rs(300)
            for _ in range(3):
                p = rng.randrange(0, len(ref) - 300); ref = ref[:p] + u + ref[p + 300:]
        q = list(ref)
        for _ in range(int(len(q) * rng.choice([0.001, 0.01, 0.03]))): q[rng.randrange(len(q))] = rng.choice('ACGT')
        q = ''.join(q)
        for _ in range(rng.randint(1, 6)):
            p = rng.randrange(100, len(q) - 100)
            q = q[:p] + rs(rng.randint(1, 12)) + q[p:] if rng.random() < 0.5 else q[:p] + q[p + rng.randint(1, 12):]
        if ci % 2 == 0:
            a = rng.randrange(500, len(q) // 2); b = a + rng.randint(300, 1500); q = q[:a] + rc(q[a:b]) + q[b:]
        if ci % 4 == 1: q = q[len(q) // 2:] + rs(400) + q[:len(q) // 2]
        with tempfile.TemporaryDirectory() as w:
            open(f'{w}/ref.fa', 'w').write('>ref\n' + ref + '\n'); open(f'{w}/qry.fa', 'w').write('>qry\n' + q + '\n')
            run(['nucmer', '--prefix=out', 'ref.fa', 'qry.fa'], w)
            delta = ''.join(open(f'{w}/out.delta').readlines()[1:])
        emit(tool='nucmer', name=f'n{ci}', ref=ref, qry=q, delta=delta, binary='mummer ' + ver('mummer'))


if __name__ == '__main__':
    main()
