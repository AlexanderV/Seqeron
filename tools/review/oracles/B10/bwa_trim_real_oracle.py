#!/usr/bin/env python3
"""Real-binary oracle for BWA read trimming (`bwa aln -q`, R10-WP11, F902): bwa 0.7.17 (apt: bwa 0.7.17-7).
300 exact-copy reads of a 4-kb random reference with flat / decaying / dipping / noisy quality profiles; `bwa aln -q Q` + `bwa samse` report the trimmed
read as the aligned part, so the trimmed length = (sum of M and I) of the CIGAR.  Freezes reads, qualities and the real trimmed length for Q = 10, 20, 30.
Usage: bwa_trim_real_oracle.py OUT.jsonl  (run with python3 -I; needs bwa on PATH)"""
import json, random, re, subprocess, sys, tempfile


def main():
    rng = random.Random(77)
    ref = ''.join(rng.choice('ACGT') for _ in range(4000))
    reads = []
    for i in range(300):
        L = rng.choice([50, 75, 100, 150]); st = rng.randrange(0, 4000 - L); s = ref[st:st + L]
        prof = rng.choice(['flat', 'decay', 'dip', 'noisy']); q = []
        for j in range(L):
            if prof == 'flat': v = rng.choice([30, 35, 38, 40])
            elif prof == 'decay': v = max(2, int(40 - 40 * (j / L) ** 2 * rng.uniform(0.8, 1.4)))
            elif prof == 'dip': v = rng.choice([35, 40]) if not (L * 0.5 < j < L * 0.6) else rng.choice([2, 5, 10])
            else: v = rng.randint(2, 40)
            q.append(v)
        reads.append((f'q{i}', s, q))
    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'bwa'], capture_output=True, text=True).stdout
    with tempfile.TemporaryDirectory() as w:
        open(f'{w}/ref.fa', 'w').write('>ref\n' + ref + '\n')
        open(f'{w}/r.fq', 'w').write(''.join(f"@{n}\n{s}\n+\n{''.join(chr(33 + v) for v in q)}\n" for n, s, q in reads))
        subprocess.run(['bwa', 'index', 'ref.fa'], cwd=w, capture_output=True)
        trimmed = {}
        for Q in (10, 20, 30):
            sai = subprocess.run(['bwa', 'aln', '-q', str(Q), '-t', '1', 'ref.fa', 'r.fq'], cwd=w, capture_output=True).stdout
            open(f'{w}/r.sai', 'wb').write(sai)
            sam = subprocess.run(['bwa', 'samse', 'ref.fa', 'r.sai', 'r.fq'], cwd=w, capture_output=True, text=True).stdout
            for l in sam.splitlines():
                if l.startswith('@'): continue
                f = l.split('\t'); ops = re.findall(r'(\d+)([MIDS])', f[5])
                trimmed.setdefault(f[0], {})[Q] = sum(int(n) for n, o in ops if o in 'MI')
    with open(sys.argv[1], 'w') as fo:
        for n, s, q in reads:
            fo.write(json.dumps({'name': n, 'seq': s, 'qual': ''.join(chr(33 + v) for v in q), 'trimmed': {str(k): v for k, v in trimmed[n].items()}, 'binary': 'bwa ' + ver}) + '\n')


if __name__ == '__main__':
    main()
