#!/usr/bin/env python3
"""Real-binary oracle of `sga filter -t 1` (B10 round 16, B14, F1505): which of several identical / reverse-complement-identical reads is kept, which reads are substrings,
which fail the k-mer check, in the real program's discard order.

Generates read sets (genome, 0-2 % errors, both strands, exact duplicates, reverse-complement duplicates, substrings, homopolymer / low-complexity reads), runs the apt
package `sga` 0.10.15 with ONE thread (`sga index -a ropebwt -t 1`, `sga filter -t 1 [flags]`; with more threads the claim order inside a group of identical reads depends on thread timing)
and freezes the ids of the passed and discarded reads (`seqrank` of every discarded read).

  python3 -I sga_filter_real_oracle.py OUT.jsonl [SEED=5] [N=80]      (needs `sga` on PATH)
"""
import json, random, subprocess, sys, tempfile

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
rc = lambda s: ''.join(COMP[c] for c in reversed(s))


def mutate(rng, s, rate):
    return ''.join(rng.choice([x for x in 'ACGT' if x != c]) if rng.random() < rate else c for c in s)


def main():
    out = open(sys.argv[1], 'w')
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 80
    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'sga'], capture_output=True, text=True).stdout
    rng = random.Random(seed)
    for ci in range(n):
        G = rng.choice([300, 600, 1200])
        g = ''.join(rng.choice('ACGT') for _ in range(G))
        L = rng.choice([40, 60, 100]); cov = rng.choice([8, 12, 20]); err = rng.choice([0, 0, 0.005, 0.01, 0.02])
        reads = []
        for _ in range(int(G * cov / L)):
            st = rng.randrange(0, G - L + 1)
            r = mutate(rng, g[st:st + L], err)
            reads.append(rc(r) if rng.random() < 0.5 else r)
        for _ in range(rng.randrange(0, 6)):
            reads.append(rng.choice(reads))                                   # exact duplicates
        for _ in range(rng.randrange(0, 4)):
            reads.append(rc(rng.choice(reads)))                              # reverse-complement duplicates
        for _ in range(rng.randrange(0, 5)):
            r = rng.choice(reads); a = rng.randrange(0, 10); reads.append(r[a:a + rng.randrange(30, max(31, len(r) - 10))])   # substrings
        if rng.random() < 0.3:
            reads.append('A' * 30 + rng.choice(reads)[:30])                  # homopolymer run
            reads.append(''.join(rng.choice('AT') for _ in range(60)))       # low complexity
        reads = [r.upper() for r in reads if len(r) >= 20]
        rng.shuffle(reads)
        flags = []
        if rng.random() < 0.25: flags.append('--no-duplicate-check')
        elif rng.random() < 0.25: flags.append('--substring-only')
        if rng.random() < 0.3: flags.append('--no-kmer-check')
        elif rng.random() < 0.3: flags.append('--kmer-both-strand')
        if rng.random() < 0.3: flags.append('--homopolymer-check')
        if rng.random() < 0.3: flags.append('--low-complexity-check')
        k = rng.choice([27, 27, 21, 15]); x = rng.choice([3, 3, 2, 5])
        with tempfile.TemporaryDirectory() as w:
            open(f'{w}/f.fa', 'w').write(''.join(f'>r{i}\n{r}\n' for i, r in enumerate(reads)))
            ok = True
            for cm in ['sga index -a ropebwt -t 1 f.fa', f'sga filter -t 1 -k {k} -x {x} ' + ' '.join(flags) + ' f.fa']:
                r = subprocess.run(cm.split(), cwd=w, capture_output=True, text=True)
                if r.returncode != 0:
                    ok = False; sys.stderr.write(f'case {ci}: {cm} failed: {r.stderr[-200:]}\n'); break
            if not ok:
                continue
            ids = lambda p: [l[1:].strip() for l in open(p) if l.startswith('>')]
            passed = ids(f'{w}/f.filter.pass.fa'); discarded = ids(f'{w}/f.discard.fa')
        out.write(json.dumps(dict(name=f'f{seed}_{ci}', reads=reads, flags=flags, k=k, x=x, passed=passed, discarded=discarded, binary='sga ' + ver)) + '\n')


main()
