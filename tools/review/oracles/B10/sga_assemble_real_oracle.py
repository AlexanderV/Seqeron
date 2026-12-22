#!/usr/bin/env python3
"""Real-binary oracle for SGA `assemble` contig order and orientation (B10 round 13, F1070-F1072).

Generates random genomes (a repeat, 0-2 % read errors, both strands, 6-40x), runs the apt packages `sga` 0.10.15
(preprocess -p 0, index -a ropebwt, overlap -m M, assemble -m M; one thread) and freezes, per kept case, the input
ASQG (`reads.pp.asqg.gz` of `sga overlap`) with the real `-contigs.fa`, `-variants.fa` and `-graph.asqg.gz` text.
The C# side (SequenceAssembler.AssembleSgaAsqg, hashOrder) must reproduce all three byte for byte: contig order,
strand and ids follow the iteration order of google::sparse_hash_map<string, Vertex*, std::hash<string>> in `Bigraph`.

  python3 -I sga_assemble_real_oracle.py OUT.jsonl [SEED=99] [N=60]      (needs `sga` on PATH)

Cases kept: every case with >= 2 contigs, a non-empty variants file or no contig at all, plus up to 4 single-contig
ones, each with an ASQG of at most 70,000 characters (small embedded corpus).
"""
import gzip, json, os, random, subprocess, sys, tempfile

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
rc = lambda s: ''.join(COMP[c] for c in reversed(s))


def sim(rng, g, L, cov, err):
    out = []
    for _ in range(int(len(g) * cov / L)):
        st = rng.randrange(0, len(g) - L + 1)
        r = g[st:st + L]
        if err:
            r = ''.join(rng.choice([x for x in 'ACGT' if x != c]) if rng.random() < err else c for c in r)
        out.append(rc(r) if rng.random() < 0.5 else r)
    return out


def main():
    out = open(sys.argv[1], 'w')
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 99
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 60
    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'sga'], capture_output=True, text=True).stdout
    rng = random.Random(seed)
    singles = 0
    for ci in range(n):
        G = rng.choice([1500, 3000, 8000, 15000])
        g = ''.join(rng.choice('ACGT') for _ in range(G))
        if rng.random() < 0.5:
            a = rng.randrange(0, G // 2 - 100); b = rng.randrange(G // 2, G - 100); L0 = rng.choice([60, 100])
            g = g[:b] + g[a:a + L0] + g[b + L0:]
        L = rng.choice([100, 150]); cov = rng.choice([6, 10, 15, 25, 40]); err = rng.choice([0, 0.002, 0.005, 0.01, 0.02])
        m = rng.choice([45, 60])
        reads = sim(rng, g, L, cov, err)
        with tempfile.TemporaryDirectory() as w:
            open(f'{w}/reads.fa', 'w').write(''.join(f'>r{i}\n{r}\n' for i, r in enumerate(reads)))
            for cm in ['sga preprocess -p 0 -o reads.pp.fa reads.fa', 'sga index -a ropebwt -t 1 reads.pp.fa',
                       f'sga overlap -m {m} -t 1 reads.pp.fa', f'sga assemble -m {m} -o out reads.pp.asqg.gz']:
                r = subprocess.run(cm.split(), cwd=w, capture_output=True, text=True)
                assert r.returncode == 0, (cm, r.stderr[:200])
            asqg = gzip.open(f'{w}/reads.pp.asqg.gz', 'rt').read()
            contigs = open(f'{w}/out-contigs.fa').read()
            variants = open(f'{w}/out-variants.fa').read()
            graph = gzip.open(f'{w}/out-graph.asqg.gz', 'rt').read()
        nc = contigs.count('>')
        if len(asqg) > 70000:
            continue
        keep = nc >= 2 or variants or nc == 0
        if not keep and singles < 4:
            singles += 1; keep = True
        if keep:
            out.write(json.dumps(dict(name=f's{seed}_{ci}', minOverlap=m, asqg=asqg, contigs=contigs, variants=variants, graph=graph, binary='sga ' + ver)) + '\n')


main()
