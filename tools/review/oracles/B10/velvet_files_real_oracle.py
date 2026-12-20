#!/usr/bin/env python3
"""Real-binary oracle for the output files of velvetg (R15b, F1252): `stats.txt`, `LastGraph`, `Graph2`, `velvet_asm.afg` (`-amos_file yes`) and `contig-alignments.psa` (`-alignments yes`) of
velveth / velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8; the banner prints 1.2.09), `-exp_cov auto`, read tracking on (Graph2 is the graph after correctGraph).

One row per assembly (jsonl): kind files, name, k, reads (all short reads, library 1 then library 2), pairs1 / pairs2 (number of read PAIRS of each library; the pairs are consecutive reads), ins1 / sd1 / ins2 / sd2 (null = no
-ins_length[2]), refs + refheaders (FASTA header lines), longs, cut ('0', 'auto' or a number), minlen, and the files byte for byte: stats, lastgraph, graph2, amos, alignments, contigs (contigs.fa sequences).
Scenarios (cycled): errors (low-coverage tips and bubbles), repeat, paired, two libraries, reference (plain, name:start-finish and reverse-strand headers), reference + long reads, long reads only, low coverage (cut-off removes nodes).

Usage: python3 -I velvet_files_real_oracle.py OUT.jsonl [SEED [COUNT]]      (needs velveth velvetg on PATH; the rows are then gzipped with gzip_corpora.py)."""
import json, os, random, subprocess, sys, tempfile

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
rc = lambda s: ''.join(COMP[c] for c in reversed(s))


def fasta(fn):
    out, s = [], []
    if not os.path.exists(fn): return out
    for l in open(fn):
        if l.startswith('>'):
            if s: out.append(''.join(s)); s = []
        else: s.append(l.strip())
    if s: out.append(''.join(s))
    return out


def run(cmd, cwd): return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)


def wr(path, seqs, headers=None):
    open(path, 'w').write(''.join(f'>{headers[i] if headers else "r" + str(i)}\n{s}\n' for i, s in enumerate(seqs)))


def genome(rng, G, repeat):
    g = ''.join(rng.choice('ACGT') for _ in range(G))
    if repeat:
        L0 = rng.choice([40, 60, 100]); a = rng.randrange(0, G // 2 - L0); b = rng.randrange(G // 2, G - L0)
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
        f = min(max(int(rng.gauss(ins, sd)), L + 1), len(g)); st = rng.randrange(0, len(g) - f + 1); frag = g[st:st + f]
        a, b = frag[:L], rc(frag[-L:])
        if rng.random() < 0.5: a, b = rc(b), rc(a)
        reads += [mutate(rng, a, err), mutate(rng, b, err)]
    return reads


SCENARIOS = ['errors', 'repeat', 'paired', 'twolib', 'reference', 'reflong', 'long', 'lowcov', 'refheaders']


def build(rng, ci):
    sc = SCENARIOS[ci % len(SCENARIOS)]
    g = genome(rng, rng.choice([600, 900, 1400]), sc != 'errors')
    L = rng.choice([36, 50]); k = rng.choice([15, 19, 21, 25]); k = min(k, L - 4)
    row = dict(kind='files', name=f'{sc}{ci}', scenario=sc, k=k, pairs1=0, pairs2=0, ins1=None, sd1=None, ins2=None, sd2=None, refs=[], refheaders=[], longs=[], cut=rng.choice(['0', 'auto', '2']),
               minlen=rng.choice([0, 0, 60]))
    cov = rng.choice([15, 25])
    if sc == 'errors': reads = sim_single(rng, g, L, cov, 0.02)
    elif sc == 'repeat': reads = sim_single(rng, g, L, cov, 0.004)
    elif sc == 'lowcov': reads = sim_single(rng, g, L, 4, 0.0); row['cut'] = rng.choice(['2', '3'])
    elif sc in ('paired', 'reference', 'refheaders', 'reflong'):
        ins = rng.choice([200, 300]); row.update(ins1=ins, sd1=ins // 10)
        reads = sim_pairs(rng, g, L, cov, ins, ins // 10, 0.004); row['pairs1'] = len(reads) // 2
    elif sc == 'twolib':
        ins1, ins2 = 200, 500; row.update(ins1=ins1, sd1=ins1 // 10, ins2=ins2, sd2=ins2 // 10)
        r1 = sim_pairs(rng, g, L, cov, ins1, ins1 // 10, 0.004); r2 = sim_pairs(rng, g, L, cov, ins2, ins2 // 10, 0.004)
        reads = r1 + r2; row['pairs1'] = len(r1) // 2; row['pairs2'] = len(r2) // 2
    else: reads = sim_single(rng, g, L, cov, 0.002)
    if sc in ('reference', 'refheaders', 'reflong'):
        refs = [g[:len(g) * 3 // 4]]
        heads = ['chrA']
        if sc == 'refheaders':
            a = rng.randrange(0, 80); b = len(g) - rng.randrange(0, 80)
            refs = [g[a:b], rc(g[a:b]), g[:len(g) // 2]]
            heads = [f'chrA:{a + 1}-{b}', f'chrC:{b}-{a + 1}', 'chrB some comment']
        row['refs'] = refs; row['refheaders'] = heads
    if sc in ('reflong', 'long'):
        row['longs'] = sim_single(rng, g, rng.choice([300, 500]), rng.choice([3, 5]), 0.001)
    row['reads'] = reads
    return row


def main():
    out = open(sys.argv[1], 'w')
    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'velvet'], capture_output=True, text=True).stdout
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 150501
    count = int(sys.argv[3]) if len(sys.argv) > 3 else 36
    rng = random.Random(seed)
    for ci in range(count):
        row = build(rng, ci)
        with tempfile.TemporaryDirectory() as w:
            cmd = ['velveth', 'o', str(row['k'])]
            if row['refs']:
                wr(f'{w}/ref.fa', row['refs'], [h.split()[0] for h in row['refheaders']]); cmd += ['-reference', '-fasta', 'ref.fa']
            n1 = 2 * row['pairs1']; n2 = 2 * row['pairs2']
            reads = row['reads']
            if row['pairs1'] and row['pairs2']:
                wr(f'{w}/r1.fa', reads[:n1]); wr(f'{w}/r2.fa', reads[n1:n1 + n2]); cmd += ['-shortPaired', '-fasta', 'r1.fa', '-shortPaired2', '-fasta', 'r2.fa']
            else:
                wr(f'{w}/r1.fa', reads); cmd += ['-shortPaired' if row['pairs1'] else '-short', '-fasta', 'r1.fa']
            if row['longs']:
                wr(f'{w}/l.fa', row['longs'], [f'long{i}' for i in range(len(row['longs']))]); cmd += ['-long', '-fasta', 'l.fa']
            run(cmd, w)
            args = ['-exp_cov', 'auto', '-cov_cutoff', row['cut'], '-coverage_mask', '0', '-amos_file', 'yes', '-alignments', 'yes']
            if row['ins1']: args += ['-ins_length', str(row['ins1']), '-ins_length_sd', str(row['sd1'])]
            if row['ins2']: args += ['-ins_length2', str(row['ins2']), '-ins_length2_sd', str(row['sd2'])]
            if row['minlen']: args += ['-min_contig_lgth', str(row['minlen'])]
            run(['velvetg', 'o'] + args, w)
            rd = lambda f: open(f'{w}/o/{f}').read() if os.path.exists(f'{w}/o/{f}') else None
            row.update(stats=rd('stats.txt'), lastgraph=rd('LastGraph'), graph2=rd('Graph2'), amos=rd('velvet_asm.afg'), alignments=rd('contig-alignments.psa'), contigs=fasta(f'{w}/o/contigs.fa'),
                       binary='velvet ' + ver)
        out.write(json.dumps(row) + '\n')


if __name__ == '__main__':
    main()
