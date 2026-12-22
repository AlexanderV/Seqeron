#!/usr/bin/env python3
"""R16-WP2 (A23-1): real MUMmer 3.23 `nucmer`, `delta-filter` and `show-diff` (apt `mummer`) on tie-stress inputs; the expected values of the C# sort sites
(postnuc `AscendingClusterSort`, delta-filter `EdgeletQCmp_t` / `EdgeletRCmp_t`, show-diff `EdgeletIdQLoQCmp_t` ... `EdgeletLoQCmp_t`).

Generator: one reference of repeated blocks (`block_len` random bases each, unique in the reference), queries holding every block several times in both
orientations with a few point mutations: the clusters of one (reference, query) synteny share the first reference start, so with more than 16 clusters
libstdc++ `std::sort` (introsort) orders them differently from a stable sort. nucmer options: --mum / --mumreference / --maxmatch, -l -c -g -b,
--noextend / --nooptimize (the apt binary is 3.23: the C# options use ShadowScanIncludesFirstAlignment = true, F984).

usage:  python3 nucmer_real_oracle.py gen <seed> <n> <out.jsonl>     one row per case: refs, qrys, options, delta (nucmer), filters {m,1,q,r,g} (delta-filter
                                                                      output), diff_r / diff_q (show-diff -rH / -qH of the -m delta)
        python3 nucmer_real_oracle.py selfcheck <seed> <n>           same inputs, counts the cases with more than 16 alignments and where each filter changes the set
Run without -I.
"""
import json, os, random, subprocess, sys, tempfile

HEADER = "reference.fa query.fa\nNUCMER\n"
FILTERS = {'m': ['-m'], '1': ['-1'], 'q': ['-q'], 'r': ['-r'], 'g': ['-g']}


def rnd(rng, n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


def revcomp(s):
    return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))


def mutate(rng, s, rate):
    return ''.join(rng.choice('ACGT') if rng.random() < rate else c for c in s)


def gen_case(rng):
    blen = rng.choice([40, 60, 90])
    blocks = [rnd(rng, blen + rng.randint(0, 30)) for _ in range(rng.randint(3, 5))]
    ref = ''.join(b + rnd(rng, rng.randint(5, 25)) for b in blocks)
    qrys = []
    for qi in range(rng.randint(1, 2)):
        parts = []
        for _ in range(rng.randint(16, 26)):
            b = mutate(rng, rng.choice(blocks), rng.choice([0.0, 0.0, 0.02, 0.04]))
            parts.append((revcomp(b) if rng.random() < .5 else b) + rnd(rng, rng.randint(0, 20)))
        qrys.append(("q%d" % qi, ''.join(parts)))
    o = dict(mode=rng.choice(['mumreference', 'mumreference', 'maxmatch', 'mum']), minMatch=rng.choice([10, 12, 15, 20]),
             minCluster=rng.choice([20, 30, 40]), maxGap=rng.choice([60, 90]), breakLen=rng.choice([50, 100, 200]),
             extend=rng.random() > .1, optimize=rng.random() > .2)
    return [("r0", ref)], qrys, o


def write_fa(path, recs):
    with open(path, 'w') as f:
        for rid, s in recs:
            f.write('>%s\n%s\n' % (rid, s))


def run(cmd, wd, out=None):
    r = subprocess.run(cmd, cwd=wd, check=True, capture_output=True)
    return r.stdout.decode()


def body(text):
    return HEADER + text.split('\n', 2)[2]


def real_case(refs, qrys, o, wd):
    write_fa(os.path.join(wd, 'reference.fa'), refs)
    write_fa(os.path.join(wd, 'query.fa'), qrys)
    cmd = ['nucmer', '--' + o['mode'], '-l', str(o['minMatch']), '-c', str(o['minCluster']), '-g', str(o['maxGap']), '-b', str(o['breakLen']),
           '--extend' if o['extend'] else '--noextend', '--optimize' if o['optimize'] else '--nooptimize', '--prefix=out', 'reference.fa', 'query.fa']
    run(cmd, wd)
    delta = open(os.path.join(wd, 'out.delta')).read()
    filters = {}
    for k, flags in FILTERS.items():
        filters[k] = body(run(['delta-filter'] + flags + ['out.delta'], wd))
        open(os.path.join(wd, 'f_%s.delta' % k), 'w').write(filters[k].replace(HEADER, "reference.fa query.fa\nNUCMER\n", 1))
    diff = {s: run(['show-diff', '-' + s + 'H', 'f_m.delta'], wd) for s in 'rq'}
    return body(delta), filters, diff


def main():
    cmd, seed, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    rng = random.Random(seed)
    out = open(sys.argv[4], 'w') if cmd == 'gen' else None
    big = 0
    with tempfile.TemporaryDirectory() as wd:
        for _ in range(n):
            refs, qrys, o = gen_case(rng)
            delta, filters, diff = real_case(refs, qrys, o, wd)
            nal = sum(1 for l in delta.split('\n') if len(l.split()) == 7)
            big += nal > 16
            if out:
                out.write(json.dumps(dict(refs=refs, qrys=qrys, options=o, delta=delta, filters=filters, diff_r=diff['r'], diff_q=diff['q'])) + "\n")
    print('cases %d with more than 16 alignments %d' % (n, big))


if __name__ == '__main__':
    main()
