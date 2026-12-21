#!/usr/bin/env python3
"""Real-binary oracle for the k-mer counters (R17-WP5, A23-9): jellyfish 2.3.1 (`count -m K [-C] [-L -U]` + `dump -c`) and KMC 3.2.4
(`kmc -kK [-b] -ci1 -cs... -fm` + `kmc_dump`), both distro packages (apt).  Freezes multi-read FASTA inputs (random ACGT, N / IUPAC / lower case,
reads shorter than k, repeats) and the two tools' k-mer tables.
Usage (python3 -I): kmer_counters_real_oracle.py SEED N OUT.jsonl"""
import json, os, random, subprocess, sys, tempfile


def sh(cmd, cwd):
    p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(' '.join(cmd) + ': ' + p.stderr)
    return p.stdout


def ver(pkg):
    return subprocess.run(['dpkg-query', '-W', '-f=${Version}', pkg], capture_output=True, text=True).stdout


def main():
    seed, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    jv, kv = ver('jellyfish'), ver('kmc')
    rows = []
    for ci in range(n):
        k = rng.choice([1, 2, 3, 4, 5, 7, 11, 13, 15, 17, 21, 25, 29, 31])
        base = ''.join(rng.choice('ACGT') for _ in range(rng.randrange(20, 120)))
        reads = []
        for _ in range(rng.randrange(1, 9)):
            r = rng.random()
            if r < 0.3: s = base[rng.randrange(0, len(base) // 2):][:rng.randrange(1, len(base))]
            elif r < 0.4: s = ''.join(rng.choice('ACGT') for _ in range(rng.randrange(1, max(2, k))))
            elif r < 0.5: s = rng.choice('AC') * rng.randrange(k, k + 30)
            else: s = ''.join(rng.choice('ACGT') for _ in range(rng.randrange(0, 150)))
            if rng.random() < 0.35 and s:
                for _ in range(rng.randrange(1, 4)):
                    p = rng.randrange(len(s)); s = s[:p] + rng.choice('NNNRYKMSWBDHVU-') + s[p + 1:]
            if rng.random() < 0.25 and s:
                a = rng.randrange(len(s)); s = s[:a] + s[a:a + rng.randrange(1, 40)].lower() + s[a + 40:]
            if rng.random() < 0.3 and s:
                s = s[::-1].translate(str.maketrans('ACGTacgt', 'TGCAtgca'))
            if s: reads.append(s)
        if not reads: reads = [base[:max(k, 5)]]
        canonical = rng.random() < 0.5
        lower, upper = rng.choice([(1, 10 ** 9), (1, 10 ** 9), (2, 10 ** 9), (1, 3), (2, 4)])
        with tempfile.TemporaryDirectory() as w:
            with open(f'{w}/in.fa', 'w') as f:
                for i, s in enumerate(reads): f.write(f'>r{i}\n{s}\n')
            jc = ['jellyfish', 'count', '-m', str(k), '-s', '1M', '-t', '1', '-L', str(lower), '-U', str(min(upper, 10 ** 9))] + (['-C'] if canonical else []) + ['-o', f'{w}/j.jf', f'{w}/in.fa']
            sh(jc, w)
            jf = {}
            for l in sh(['jellyfish', 'dump', '-c', f'{w}/j.jf'], w).splitlines():
                a, b = l.split(); jf[a] = int(b)
            os.mkdir(f'{w}/tmp')
            kc = ['kmc', f'-k{k}', '-fm', f'-ci{lower}', f'-cx{upper}', '-cs1000000', '-t1'] + ([] if canonical else ['-b']) + [f'{w}/in.fa', f'{w}/kdb', f'{w}/tmp']
            sh(kc, w)
            sh(['kmc_dump', f'{w}/kdb', f'{w}/k.txt'], w)
            kmc = {}
            for l in open(f'{w}/k.txt').read().splitlines():
                a, b = l.split(); kmc[a] = int(b)
        rows.append({'k': k, 'canonical': canonical, 'lower': lower, 'upper': upper, 'reads': reads, 'jellyfish': jf, 'kmc': kmc,
                     'binaries': {'jellyfish': jv, 'kmc': kv}})
    with open(out, 'w') as fo:
        for r in rows: fo.write(json.dumps(r, sort_keys=True) + '\n')
    print(len(rows), 'cases; k-mers jf', sum(len(r['jellyfish']) for r in rows), 'kmc', sum(len(r['kmc']) for r in rows), jv, kv)


main()
