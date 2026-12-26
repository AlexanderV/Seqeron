#!/usr/bin/env python3
"""Real-binary oracle for BayesHammer with count_filter_singletons (R34d, F3600; F3307): apt spades 3.15.5+dfsg-7.

spades.py sets count_filter_singletons for --large-genome and --meta; spades-hammer then counts k-mers in a counting quotient filter (fingerprints), so some
singletons survive.  Per case: a random genome, low-coverage reads (many singleton k-mers) with substitutions of low or high quality; `--large-genome` cases are
single-end or paired, `--meta` cases are one paired library.  Runs `spades.py <mode> --only-error-correction --phred-offset 33 -t 1` and records corrected/*.cor.fastq.
`deep` cases (paired, 60-200x) over-fill the filter (8-bit block offsets saturate).
Usage:  python3 -I spades_hammer_filter_real.py SEED N OUT.jsonl [deep]     (needs spades.py; nothing downloaded is built or run)"""
import json, os, random, re, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from spades_hammer_libs_real import make_read, fastq  # noqa: E402


def gen_case(rng, mode, deep=False):
    if deep:  # coverage far above the sizing of the filter: the counters need more slots than the table has
        g = ''.join(rng.choice('ACGT') for _ in range(rng.choice([800, 1500, 3000, 6000])))
        cov = rng.choice([60, 120, 200]); err = rng.choice([0.001, 0.003, 0.008])
        recs = []
        for _ in range(len(g) * cov // 200):
            st = rng.randint(0, len(g) - 300)
            r1, r2 = make_read(rng, g, st, 0, 100, err), make_read(rng, g, st + 200, 1, 100, err)
            if rng.random() < 0.5: r1, r2 = r2, r1
            recs.append((r1, r2))
        return True, recs
    glen = rng.choice([2000, 4000, 8000, 15000])
    g = ''.join(rng.choice('ACGT') for _ in range(glen))
    paired = mode == 'meta' or rng.random() < 0.4
    rl = rng.choice([100, 100, 150]); cov = rng.choice([3, 5, 8, 12]); err = rng.choice([0.005, 0.01, 0.02])
    recs = []
    for _ in range(glen * cov // (rl * (2 if paired else 1))):
        if paired:
            fl = max(rl + 10, int(rng.gauss(rng.choice([250, 350]), 20)))
            st = rng.randint(0, glen - fl)
            r1 = make_read(rng, g, st, 0, rl, err)
            r2 = make_read(rng, g, st + fl - rl, 1, rl, err)
            if rng.random() < 0.5: r1, r2 = r2, r1
            recs.append((r1, r2))
        else:
            recs.append((make_read(rng, g, rng.randint(0, glen - rl), rng.randint(0, 1), rl, err),))
    return paired, recs


def run(w, mode, paired, recs):
    args = ['spades.py', '--meta' if mode == 'meta' else '--large-genome', '--only-error-correction', '-t', '1', '--disable-gzip-output', '--phred-offset', '33', '-o', 'out']
    names = ['r1.fq', 'r2.fq'] if paired else ['r1.fq']
    for m, name in enumerate(names):
        with open(f'{w}/{name}', 'w') as f:
            for j, rec in enumerate(recs): f.write(f'@p{j}/{m + 1}\n{rec[m][0]}\n+\n{rec[m][1]}\n')
    args += ['-1', 'r1.fq', '-2', 'r2.fq'] if paired else ['-s', 'r1.fq']
    subprocess.run(args, cwd=w, capture_output=True, text=True)
    d = f'{w}/out/corrected'
    if not os.path.isdir(d): return None
    files = sorted(x for x in os.listdir(d) if x.endswith('.fastq'))
    def pick(tag):
        return [[s, q] for x in files if x.startswith(tag) for _, s, q in quad(f'{d}/{x}')]
    return dict(left=pick('r1.') if paired else [], right=pick('r2.') if paired else [], single=pick('r_unpaired') if paired else pick('r1.'),
                unpaired=pick('r1__unpaired') + pick('r2__unpaired'), files=files, **log_numbers(open(f'{w}/out/spades.log').read()))


def log_numbers(log):
    """hammer's own numbers: the HyperLogLog estimate, the k-mers of the index and the singletons among them."""
    n = re.search(r'There are (\d+) kmers in total\. Among them (\d+)', log)
    return dict(estimated=int(re.search(r'Estimated (\d+) distinct kmers', log).group(1)), kmers=int(n.group(1)), singletons=int(n.group(2)))


def quad(p):
    L = open(p).read().split('\n')
    return [(L[i], L[i + 1], L[i + 3]) for i in range(0, len(L) - 3, 4)]


def main():
    seed, n, outp = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    deep = len(sys.argv) > 4 and sys.argv[4] == 'deep'
    rng = random.Random(seed)
    with open(outp, 'w') as f:
        for i in range(n):
            mode = 'meta' if i % 3 == 2 else 'large'
            paired, recs = gen_case(rng, mode, deep)
            with tempfile.TemporaryDirectory() as w:
                out = run(w, mode, paired, recs)
            if out is None: raise SystemExit('spades failed, case %d' % i)
            f.write(json.dumps(dict(id=i, mode=mode, paired=paired, recs=recs, out=out), separators=(',', ':')) + '\n')
            print(i, mode, paired, out['files'], flush=True)


if __name__ == '__main__':
    main()
