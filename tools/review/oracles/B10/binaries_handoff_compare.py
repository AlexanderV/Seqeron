#!/usr/bin/env python3
"""R1-WP13 hand-off helper (A12-7): drive REAL TRF 4.10 / MUMmer 4 `mgaps` binaries against the repository oracles.

Nothing here is run by the repository's tests; it needs binaries built by a human
(see docs/Validation/review-2026-09/R1-WP13-binaries-handoff.md). Run with `python3 -I`.

  mgaps-gen  SEED N OUTDIR               write OUTDIR/mgaps_in_<i>.txt (mgaps stdin, 1-based) + OUTDIR/mgaps_expected.json
  mgaps-run  OUTDIR MGAPS_BIN            run `mgaps -l 65 -s 90 -d 5 -f 0.12` on every input -> OUTDIR/mgaps_out_<i>.txt
  mgaps-cmp  OUTDIR                      compare the binary output with the literal-port oracle (compare_oracle.mgaps)
  trf-gen    SEED N OUTDIR               write OUTDIR/trf_<i>.fa + OUTDIR/trf_cases.json (repeat_trf_wdp_oracle.gen_params)
  trf-run    OUTDIR TRF_BIN              run `trf trf_<i>.fa M X G 80 10 50 <maxperiod> -h -ngs`-style (see doc) per case
  trf-cmp    OUTDIR GOT_JSON             compare TRF rows with the Seqeron rows (got.json, format in the doc)
"""
import importlib.util, json, os, random, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


MGAPS_ARGS = ['-l', '65', '-s', '90', '-d', '5', '-f', '0.12']   # nucmer -c 65 -g 90 -D 5 -d 0.12


def mgaps_gen(seed, n, out):
    co = load('compare_oracle')
    os.makedirs(out, exist_ok=True)
    rng = random.Random(seed)
    expected = []
    for i in range(n):
        base = co.rand_seq(rng, rng.randint(200, 900))
        q = co.mutate(rng, base, rng.choice([0.0, 0.02, 0.08]))
        if rng.random() < 0.5:
            q = q[:100] + co.rand_seq(rng, rng.randint(10, 150)) + q[100:]
        ms = co.mums(co.norm(base, '#'), co.norm(q, '$'), 12, False)
        with open(os.path.join(out, 'mgaps_in_%d.txt' % i), 'w') as f:
            f.write('> case%d\n' % i)
            for a, b, l in ms:
                f.write('%d %d %d\n' % (a + 1, b + 1, l))          # mummer output is 1-based
        expected.append(co.mgaps(ms, 5, 90, 65, 0.12))   # 0-based, Start+Simple_Adj / Len-Simple_Adj
    json.dump(expected, open(os.path.join(out, 'mgaps_expected.json'), 'w'))


def mgaps_run(out, binary):
    for fn in sorted(os.listdir(out)):
        m = re.fullmatch(r'mgaps_in_(\d+)\.txt', fn)
        if m:
            with open(os.path.join(out, fn)) as fin, open(os.path.join(out, 'mgaps_out_%s.txt' % m.group(1)), 'w') as fo:
                subprocess.run([binary] + MGAPS_ARGS, stdin=fin, stdout=fo, check=True)


def parse_mgaps(path):
    clusters, cur = [], None
    for line in open(path):
        if line.startswith('>') or line.startswith('#'):
            cur = []
            clusters.append(cur)
            continue
        p = line.split()
        if len(p) >= 3 and cur is not None:
            cur.append((int(p[0]) - 1, int(p[1]) - 1, int(p[2])))   # printed values are Start+Simple_Adj, Len-Simple_Adj
    return [c for c in clusters if c]


def mgaps_cmp(out):
    expected = json.load(open(os.path.join(out, 'mgaps_expected.json')))
    same = bad = 0
    for i, exp in enumerate(expected):
        got = parse_mgaps(os.path.join(out, 'mgaps_out_%d.txt' % i))
        exp = [[tuple(m) for m in c] for c in exp]
        if got == exp:
            same += 1
        else:
            bad += 1
            print('DIFF case', i, 'expected', exp[:2], 'got', got[:2])
    print('mgaps cases identical', same, 'different', bad)


def trf_gen(seed, n, out):
    tw = load('repeat_trf_wdp_oracle')
    os.makedirs(out, exist_ok=True)
    rng = random.Random(seed)
    cases = [tw.gen_params(rng) for _ in range(n)]
    for i, c in enumerate(cases):
        with open(os.path.join(out, 'trf_%d.fa' % i), 'w') as f:
            f.write('>case%d\n%s\n' % (i, c['seqs'][0]))
    json.dump(cases, open(os.path.join(out, 'trf_cases.json'), 'w'))


def trf_run(out, binary):
    cases = json.load(open(os.path.join(out, 'trf_cases.json')))
    for i, c in enumerate(cases):
        # -h: no HTML; -ngs not used. Writes trf_<i>.fa.<M>.<X>.<G>.80.10.50.<MaxPeriod>.dat in the CWD.
        subprocess.run([os.path.abspath(binary), 'trf_%d.fa' % i, str(c['M']), str(c['X']), str(c['G']),
                        '80', '10', '50', '500', '-h', '-d'], cwd=out, check=False)


def parse_trf(path):
    rows = []
    for line in open(path):
        p = line.split()
        if len(p) >= 15 and p[0].isdigit() and p[1].isdigit():
            # start end period copies consensusSize %matches %indels score A C G T entropy consensus repeat
            rows.append(dict(start=int(p[0]) - 1, end=int(p[1]) - 1, period=int(p[2]), copies=float(p[3]),
                             cons=p[13], pm=int(p[5]), pi=int(p[6]), score=int(p[7])))
    return rows


def rot_eq(a, b):
    return len(a) == len(b) and a in b + b


def trf_cmp(out, got_json):
    cases = json.load(open(os.path.join(out, 'trf_cases.json')))
    got = json.load(open(got_json))       # per case: [[start0, end0, consensus, copies, purity, score], ...]
    tot = ident = 0
    for i, (c, g) in enumerate(zip(cases, got)):
        path = [f for f in os.listdir(out) if f.startswith('trf_%d.fa.' % i) and f.endswith('.dat')]
        rows = parse_trf(os.path.join(out, path[0])) if path else []
        for r in rows:
            tot += 1
            if any(r['start'] == x[0] and r['end'] == x[1] and r['score'] == x[5] and rot_eq(r['cons'], x[2]) for x in g):
                ident += 1
            else:
                print('case', i, 'TRF row not reproduced:', r)
    print('TRF rows', tot, 'reproduced', ident)


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'mgaps-gen': mgaps_gen(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    elif cmd == 'mgaps-run': mgaps_run(sys.argv[2], sys.argv[3])
    elif cmd == 'mgaps-cmp': mgaps_cmp(sys.argv[2])
    elif cmd == 'trf-gen': trf_gen(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    elif cmd == 'trf-run': trf_run(sys.argv[2], sys.argv[3])
    elif cmd == 'trf-cmp': trf_cmp(sys.argv[2], sys.argv[3])
    else: print(__doc__)
