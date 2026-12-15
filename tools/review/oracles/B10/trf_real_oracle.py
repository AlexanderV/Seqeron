#!/usr/bin/env python3
"""Real-binary oracle for the TRF port (RepeatFinder.FindApproximateTandemRepeats / FormatTrfDatLines, R10-WP11, F900-F909).

Runs the distro `trf` 4.09.1 (apt: trf 4.09.1-6) with `-h -d` on generated sequences and parameter sets and freezes the data rows of its .dat
file (`first last period copies consensusSize %matches %indels score A C G T entropy consensus repeat`).
Usage: trf_real_oracle.py OUT.jsonl      (needs `trf` on PATH; run with python3 -I)
"""
import json, os, random, re, subprocess, sys, tempfile


def rs(rng, n): return ''.join(rng.choice('ACGT') for _ in range(n))


def mut(rng, s, p):
    o = []
    for c in s:
        r = rng.random()
        if r < p * 0.6: o.append(rng.choice([x for x in 'ACGT' if x != c]))
        elif r < p * 0.8: pass
        elif r < p: o.append(c); o.append(rng.choice('ACGT'))
        else: o.append(c)
    return ''.join(o)


def cases():
    rng = random.Random(409)
    ps = [(2, 7, 7, 80, 10, 50, 500)] * 3 + [(2, 5, 5, 80, 10, 40, 500), (3, 7, 7, 75, 20, 60, 200), (2, 3, 5, 80, 10, 50, 100), (1, 3, 3, 80, 10, 50, 500), (2, 7, 7, 80, 10, 30, 500)]
    out = []
    for i in range(160):
        unit = rs(rng, rng.choice([1, 2, 3, 4, 5, 6, 7, 9, 12, 15, 20, 24, 31, 45, 60]))
        copies = rng.choice([4, 6, 10, 20, 40])
        arr = ''.join(mut(rng, unit, rng.choice([0, 0.03, 0.08, 0.15, 0.25])) for _ in range(copies))
        seq = rs(rng, rng.randint(0, 80)) + arr + rs(rng, rng.randint(0, 80))
        if rng.random() < 0.3: seq = seq + rs(rng, 40) + mut(rng, unit, 0.05) * rng.randint(3, 8) + rs(rng, 30)
        out.append({'name': f'c{i}', 'seq': seq, 'params': list(ps[i % len(ps)])})
    rng = random.Random(910)
    ps2 = [(2, 7, 7, 80, 10, 50, 500), (2, 5, 7, 80, 10, 50, 2000), (2, 7, 7, 75, 10, 50, 500), (2, 7, 7, 80, 20, 45, 500)]
    for i in range(80):
        unit = rs(rng, rng.choice([1, 2, 3, 6, 11, 25, 50, 80, 120, 200, 300]))
        arr = ''.join(mut(rng, unit, rng.choice([0, 0.05, 0.12, 0.2])) for _ in range(rng.choice([3, 4, 5, 8, 15])))
        seq = rs(rng, rng.randint(0, 200)) + arr + rs(rng, rng.randint(0, 200))
        if rng.random() < 0.3:
            p = rng.randrange(len(seq)); seq = seq[:p] + 'N' * rng.randint(1, 12) + seq[p:]
        if rng.random() < 0.2: seq = seq.lower()
        out.append({'name': f'd{i}', 'seq': seq, 'params': list(ps2[i % 4])})
    return out


def main():
    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'trf'], capture_output=True, text=True).stdout
    with open(sys.argv[1], 'w') as fo:
        for c in cases():
            with tempfile.TemporaryDirectory() as w:
                open(f'{w}/in.fa', 'w').write(f">{c['name']}\n{c['seq']}\n")
                subprocess.run(['trf', 'in.fa', *map(str, c['params']), '-h', '-d'], cwd=w, capture_output=True)
                dat = [f for f in os.listdir(w) if f.endswith('.dat')][0]
                rows = [l.rstrip('\n') for l in open(f'{w}/{dat}') if re.match(r'^\d+ \d+ \d+ ', l)]
            fo.write(json.dumps({'name': c['name'], 'seq': c['seq'], 'params': c['params'], 'rows': rows, 'binary': 'trf ' + ver}) + '\n')


if __name__ == '__main__':
    main()
