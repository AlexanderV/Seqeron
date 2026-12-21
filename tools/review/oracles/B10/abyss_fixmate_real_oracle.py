#!/usr/bin/env python3
"""Real-binary oracle for ABySS 2.3.7 `abyss-fixmate` (R19f, F1745-F1749): apt `abyss` 2.3.7 (`/usr/lib/abyss/abyss-fixmate`).

Generated SAM files (a synthetic aligner output: header @SQ lines, pairs of every kind - different contigs, FR / RF / FF on one contig, one or both mates
unaligned, mateless alignments, `/1` `/2` names or flag bits, CIGARs with soft / hard clips, insertions, deletions, skips, random interleaving) are run with
`abyss-fixmate -h HIST -s SAME -c COV [--qname] [--all] [-l N] IN.sam`; frozen: the input lines, the arguments, stdout, the SAME file, the histogram, the coverage,
the exit status and the stderr counters.
Usage: python3 -I abyss_fixmate_real_oracle.py OUT.jsonl [N_CASES]"""
import json, os, random, subprocess, sys, tempfile

FIX = '/usr/lib/abyss/abyss-fixmate'
CIGARS = ['50M', '50M', '50M', '3S47M', '47M3S', '20M2I28M', '20M3D30M', '5H45M', '10S30M10S', '25M5N25M', '4S42M4S', '60M', '33M', '2S28M1I19M']


def cig_len(c):
    n = t = 0; num = ''
    for ch in c:
        if ch.isdigit(): num += ch; continue
        v = int(num); num = ''
        if ch in 'MX=': t += v
        elif ch in 'DNP': t += v
    return t


def make_case(rng):
    nc = rng.randint(2, 4)
    lens = [rng.randint(900, 3000) for _ in range(nc)]
    lines = [('@HD\tVN:1.0\tSO:unsorted' if rng.random() < .3 else '@SQ\tSN:ctg0\tLN:%d' % lens[0])]
    lines = ['@SQ\tSN:ctg%d\tLN:%d' % (i, l) for i, l in enumerate(lens)]
    if rng.random() < .3: lines.insert(0, '@HD\tVN:1.0\tSO:unsorted')
    recs = []
    fmt = rng.choice(('slash', 'flags', 'mixed'))
    for i in range(rng.randint(8, 40)):
        kind = rng.choices(['diff', 'fr', 'rf', 'ff', 'one', 'none', 'mateless'], [2, 8, 3, 2, 2, 1, 2])[0]
        name = 'q%d' % i
        c0 = rng.randrange(nc); c1 = rng.randrange(nc)
        if kind == 'diff':
            while c1 == c0 and nc > 1: c1 = rng.randrange(nc)
        elif kind in ('fr', 'rf', 'ff'): c1 = c0
        ins = rng.randint(180, 500)
        p0 = rng.randint(1, max(2, lens[c0] - ins - 120)); p1 = rng.randint(1, max(2, lens[c1] - 120)) if kind == 'diff' else min(lens[c1] - 60, p0 + ins - 50)
        cg0, cg1 = rng.choice(CIGARS), rng.choice(CIGARS)
        mq0, mq1 = rng.choice((0, 10, 20, 30, 40, 60)), rng.choice((0, 10, 20, 30, 40, 60))
        f0 = f1 = 0
        if kind == 'fr': f1 = 16
        elif kind == 'rf': f0 = 16
        elif kind == 'ff': f0 = f1 = 16 * rng.randint(0, 1)
        elif kind == 'diff': f0, f1 = rng.choice((0, 16)), rng.choice((0, 16))
        rec0 = [c0, p0, f0, mq0, cg0]; rec1 = [c1, p1, f1, mq1, cg1]
        if kind == 'one':
            u = rng.randint(0, 1); r = (rec0, rec1)[u]
            r[0] = None; r[1] = 0; r[2] = 4; r[3] = 0; r[4] = '*'
        if kind == 'none':
            for r in (rec0, rec1): r[0] = None; r[1] = 0; r[2] = 4; r[3] = 0; r[4] = '*'
        use_slash = fmt == 'slash' or (fmt == 'mixed' and rng.random() < .6)
        swap = rng.random() < .5
        parts = []
        for mate, r in ((1, rec0), (2, rec1)):
            flag = r[2] | (0 if use_slash else (64 if mate == 1 else 128))
            nm = name + ('/%d' % mate if use_slash else '')
            ctg = '*' if r[0] is None else 'ctg%d' % r[0]
            parts.append('%s\t%d\t%s\t%d\t%d\t%s\t*\t0\t0\tACGT\tIIII\tNM:i:0' % (nm, flag, ctg, r[1], r[3], r[4]))
        if kind == 'mateless': parts = parts[:1]
        if swap: parts.reverse()
        recs.append(parts)
    # interleave the second records later than the first ones
    order = []
    for parts in recs:
        order.append((rng.random(), 0, parts[0]))
        for j, p in enumerate(parts[1:], 1): order.append((rng.random() + 0.5 * (rng.random() < .5), j, p))
    flat = [p for _, _, p in sorted(order, key=lambda t: t[0])]
    # the first record of a pair must come before the second only for naming; any order is valid for the tool
    return lines, flat


def run_case(rng, td, ci):
    header, body = make_case(rng)
    sam = os.path.join(td, 'in.sam')
    open(sam, 'w').write('\n'.join(header + body) + '\n')
    variants = [[], ['--qname'], ['--all'], ['-l', str(rng.choice((20, 40, 47)))]]
    runs = []
    for v in variants:
        for f in ('hist', 'same', 'cov'):
            if os.path.exists(os.path.join(td, f)): os.remove(os.path.join(td, f))
        cmd = [FIX, '-h', os.path.join(td, 'hist'), '-s', os.path.join(td, 'same'), '-c', os.path.join(td, 'cov')] + v + [sam]
        r = subprocess.run(cmd, capture_output=True, text=True)
        rd = lambda f: open(os.path.join(td, f)).read() if os.path.exists(os.path.join(td, f)) else None
        runs.append({'args': v, 'rc': r.returncode, 'stdout': r.stdout, 'same': rd('same'), 'hist': rd('hist'), 'cov': rd('cov'), 'stderr': r.stderr[-400:]})
    return {'case': ci, 'sam': header + body, 'runs': runs}


def main():
    out = sys.argv[1]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    ver = subprocess.run([FIX, '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    rows = []
    with tempfile.TemporaryDirectory() as td:
        for ci in range(n):
            rows.append(run_case(random.Random(1960000 + ci), td, ci))
    with open(out, 'w') as f:
        f.write(json.dumps({'kind': 'meta', 'tool': ver}) + '\n')
        for r in rows: f.write(json.dumps(r, separators=(',', ':')) + '\n')
    print(len(rows), 'cases', sum(len(r['runs']) for r in rows), 'runs; nonzero exit:', sum(x['rc'] != 0 for r in rows for x in r['runs']))


if __name__ == '__main__':
    main()
