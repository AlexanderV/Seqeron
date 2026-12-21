#!/usr/bin/env python3
"""Real-binary oracle of the whole SGA pipeline from raw reads (B10 round 16, F1500-F1509).

Generates random read sets (genomes with a repeat, a heterozygous haplotype, 0-2 % errors, both strands, reads shorter than the
preprocess minimum, ambiguous bases, lower case, duplicates, substrings, -e error rate) and runs the apt package `sga` 0.10.15 with one thread:
  sga preprocess -p 0 -o reads.pp.fa reads.fa ; sga index -a ropebwt -t 1 reads.pp.fa ; sga overlap -m M [-e E] -t 1 reads.pp.fa ;
  sga assemble -m M -o out reads.pp.asqg.gz
and freezes, per case: the raw reads (ids r<index of the raw read>), the parameters, and the real `reads.pp.asqg` (without the IN: file name),
`-contigs.fa`, `-variants.fa` and `-graph.asqg`. The C# side (SequenceAssembler.SgaPreprocess + SgaOverlapAsqg + AssembleSgaAsqg, i.e. the default
of AssembleStringGraph) must reproduce all four byte for byte.

  python3 -I sga_pipeline_real_oracle.py OUT.jsonl [SEED=7] [N=220] [MAXASQG=60000]      (needs `sga` on PATH)

Evidence run (R16-WP16): seeds 11 and 23, N = 260, MAXASQG = 2000000 -> 520 assemblies; the C# comparison (SgaPreprocess + SgaOverlapAsqg byte-equal to `asqg` on 520/520; AssembleSgaStringGraph
byte-equal to `contigs` / `variants` / `graph` on 462/520, all 446 without a heap-order-sensitive bubble). The stored test corpus (tests/.../TestData/Assembly/sga_pipeline_real_oracle.jsonl.gz) is the
byte-equal subset of that run that is small (<= 170,000 characters of reads + ASQG + graph), taken smallest-first until -e, variants, multi-contig, substring (SS:i:1) and dropped-read cases are covered.
"""
import gzip, json, random, subprocess, sys, tempfile

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
rc = lambda s: ''.join(COMP[c] for c in reversed(s))


def mutate(rng, s, rate):
    return ''.join(rng.choice([x for x in 'ACGT' if x != c]) if rng.random() < rate else c for c in s)


def sim(rng, gs, L, cov, err):
    out = []
    total = sum(len(g) for g in gs) // len(gs)
    for _ in range(int(total * cov / L)):
        g = rng.choice(gs)
        st = rng.randrange(0, len(g) - L + 1)
        r = g[st:st + L]
        if err:
            r = mutate(rng, r, err)
        out.append(rc(r) if rng.random() < 0.5 else r)
    return out


def main():
    out = open(sys.argv[1], 'w')
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 7
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 220
    maxasqg = int(sys.argv[4]) if len(sys.argv) > 4 else 60000
    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'sga'], capture_output=True, text=True).stdout
    rng = random.Random(seed)
    for ci in range(n):
        G = rng.choice([800, 1500, 3000, 6000])
        g = ''.join(rng.choice('ACGT') for _ in range(G))
        if rng.random() < 0.5:
            a = rng.randrange(0, G // 2 - 100); b = rng.randrange(G // 2, G - 100); L0 = rng.choice([40, 60, 100])
            g = g[:b] + g[a:a + L0] + g[b + L0:]
        gs = [g]
        if rng.random() < 0.3:
            gs.append(mutate(rng, g, rng.choice([0.002, 0.005, 0.01])))   # second haplotype: bubbles
        L = rng.choice([50, 75, 100, 150]); cov = rng.choice([6, 10, 15, 25, 40]); err = rng.choice([0, 0, 0.002, 0.005, 0.01, 0.02])
        m = rng.choice([30, 45, 45, 60]); e = rng.choice([0, 0, 0, 0.01, 0.02])
        reads = sim(rng, gs, L, cov, err)
        extra = []
        if rng.random() < 0.4:
            extra += [reads[rng.randrange(len(reads))] for _ in range(rng.randrange(1, 4))]        # exact duplicates
            extra += [rc(reads[rng.randrange(len(reads))]) for _ in range(rng.randrange(0, 3))]    # reverse-complement duplicates
            extra += [rng.choice(reads)[rng.randrange(0, 10):][:rng.randrange(40, 48)] for _ in range(rng.randrange(0, 4))]   # substrings / short
        if rng.random() < 0.3:
            extra += [rng.choice(reads)[:rng.randrange(10, 39)] for _ in range(2)]                 # shorter than preprocess minimum
            r = list(rng.choice(reads)); r[rng.randrange(len(r))] = 'N'; extra.append(''.join(r))  # ambiguous base
            extra.append(rng.choice(reads).lower())                                                 # lower case
        reads += extra
        rng.shuffle(reads)
        with tempfile.TemporaryDirectory() as w:
            open(f'{w}/reads.fa', 'w').write(''.join(f'>r{i}\n{r}\n' for i, r in enumerate(reads)))
            ovl = f'sga overlap -m {m} -t 1' + (f' -e {e}' if e else '') + ' reads.pp.fa'
            ok = True
            for cm in ['sga preprocess -p 0 -o reads.pp.fa reads.fa', 'sga index -a ropebwt -t 1 reads.pp.fa', ovl,
                       f'sga assemble -m {m} -o out reads.pp.asqg.gz']:
                r = subprocess.run(cm.split(), cwd=w, capture_output=True, text=True)
                if r.returncode != 0:
                    ok = False; sys.stderr.write(f'case {ci}: {cm} failed: {r.stderr[-200:]}\n'); break
            if not ok:
                continue
            asqg = gzip.open(f'{w}/reads.pp.asqg.gz', 'rt').read()
            contigs = open(f'{w}/out-contigs.fa').read()
            variants = open(f'{w}/out-variants.fa').read()
            graph = gzip.open(f'{w}/out-graph.asqg.gz', 'rt').read()
        if len(asqg) > maxasqg:
            continue
        out.write(json.dumps(dict(name=f'p{seed}_{ci}', minOverlap=m, errorRate=e, reads=reads, asqg=asqg, contigs=contigs, variants=variants, graph=graph,
                                  binary='sga ' + ver)) + '\n')


main()
