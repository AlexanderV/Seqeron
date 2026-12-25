#!/usr/bin/env python3
"""Oracle for the cutadapt read-processing options added by B10 R27b (F2550-F2557) to SequenceAssembler.RunCutadaptPipeline:
--length-tag, --strip-suffix, -z/--zero-cap, --discard-casava, -L, --info-file-paired, --max-aer.
Real binary: the distro package cutadapt 4.4 (`/usr/bin/python3.12 -I -m cutadapt`), nothing downloaded or built.

Row kinds:
  direct - options cutadapt 4.4 has (--length-tag, --strip-suffix, --zero-cap, --discard-casava): one real run.
  len2   - -L (not in 4.4): read 1 and read 2 run separately as single-end input with their own -l; no filters, so the runs are independent.
  info2  - --info-file-paired (not in 4.4): read 1 info from the paired run, read 2 info from a single-end run of read 2 with the -A adapters given as -a
           (all adapters are named, so the numbering does not matter).
  aer    - --max-aer (not in 4.4): a real run WITHOUT the filter, then predicates.py TooHighAverageErrorRate applied here (transcription of the predicate and
           of expected_errors.h, the only part not run by the binary). Single-end rows with a fixed read length are also checked against real --max-ee.

Usage (python3 -I): cutadapt_r27b_oracle.py SEED RUNS OUT.jsonl"""
import json, os, random, subprocess, sys, tempfile

PY = '/usr/bin/python3.12'
A1 = 'AGATCGGAAGAGCACACGTC'
A2 = 'AGATCGGAAGAGCGTCGTGT'


def rnd(rng, n, a='ACGT'):
    return ''.join(rng.choice(a) for _ in range(n))


def comment(rng):
    flag = rng.choice(['Y', 'N'])
    return rng.choice(['', f' 1:{flag}:0:AC', f' 2:{flag}:18:ACGT', f'  1:{flag}:0', ' x:Y:', ' a b:Y:', f'\t1:{flag}:0', ' :Y', ' 1:y:0'])


def name(rng, base):
    n = base
    if rng.random() < 0.4:
        n += rng.choice(['_len=', ' length=', ' length=', ';size=', ' xlength=', ' len.']) + rng.choice(['', '7', '151', '12a'])
    if rng.random() < 0.3:
        n += rng.choice(['_suf', '.1', '_x_suf', ' end', '_suf_suf'])
    return n


def read(rng, rid, adapter, fastq, qbase, fixed=None):
    body = rnd(rng, fixed if fixed else rng.choice([0, 1, 5, 12, 25, 40]))
    s = body
    if not fixed and rng.random() < 0.6:
        s += adapter[:rng.randint(2, len(adapter))]
    if not fixed and rng.random() < 0.1:
        s = 'NN' + s + 'N'
    q = None
    if fastq:
        low = -5 if qbase == 64 else 0
        level = rng.choice([2, 10, 15, 20, 30])
        q = ''.join(chr(qbase + (rng.randint(low, 40) if rng.random() < 0.6 else level)) for _ in s)
    return [rid, s, q]


def text(reads):
    return ''.join(f'@{n}\n{s}\n+\n{q}\n' if q is not None else f'>{n}\n{s}\n' for n, s, q in reads)


def records(data):
    if not data:
        return []
    L = data.split('\n')
    if data[0] == '@':
        return [[L[i][1:], L[i + 1], L[i + 3]] for i in range(0, len(L) - 3, 4)]
    return [[L[i][1:], L[i + 1], None] for i in range(0, len(L) - 1, 2)]


def run(args, r1, r2=None, info=False):
    """-> (out1, out2, info text, read_counts) or raises RuntimeError"""
    with tempfile.TemporaryDirectory() as d:
        ext = 'fq' if not r1 or r1[0][2] is not None else 'fa'
        open(os.path.join(d, 'in1.' + ext), 'w').write(text(r1))
        cmd = [PY, '-I', '-m', 'cutadapt', '--quiet', '--json', 'r.json'] + args + ['-o', 'o1']
        if info:
            cmd += ['--info-file', 'info.tsv']
        if r2 is not None:
            open(os.path.join(d, 'in2.' + ext), 'w').write(text(r2))
            cmd += ['-p', 'o2', 'in1.' + ext, 'in2.' + ext]
        else:
            cmd += ['in1.' + ext]
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True)
        if p.returncode:
            raise RuntimeError(p.stderr.strip().split('\n')[-1])
        get = lambda f: open(os.path.join(d, f)).read() if os.path.exists(os.path.join(d, f)) else ''
        counts = json.loads(get('r.json'))['read_counts']
        return records(get('o1')), records(get('o2')) if r2 is not None else None, get('info.tsv') if info else None, counts


TABLE = [10.0 ** (-q / 10.0) for q in range(94)]


def expected_errors(q):
    e = [0.0, 0.0, 0.0, 0.0]
    i = 0
    while i < len(q) - 3:
        for k in range(4):
            e[k] += TABLE[ord(q[i + k]) - 33]
        i += 4
    while i < len(q):
        e[0] += TABLE[ord(q[i]) - 33]
        i += 1
    return e[0] + e[1] + e[2] + e[3]


def case(rng, idx):
    kind = ['direct', 'direct', 'direct', 'len2', 'info2', 'aer'][idx % 6]
    paired = kind in ('len2', 'info2') or rng.random() < 0.4
    fastq = kind == 'aer' or rng.random() < 0.85
    qbase = 64 if kind == 'direct' and fastq and rng.random() < 0.3 else 33
    count = rng.choice([4, 12, 30])
    fixed = 20 if kind == 'aer' and not paired and rng.random() < 0.5 else None
    r1 = [read(rng, name(rng, f'r{i}') + comment(rng), A1, fastq, qbase, fixed) for i in range(count)]
    r2 = None
    if paired:
        r2 = []
        for i in range(count):
            first = r1[i][0].replace('\t', ' ').split(' ')[0]
            r2.append(read(rng, first + comment(rng), A2, fastq, qbase))

    a1, a2 = ['-a', 'one=' + A1], ['-A', 'two=' + A2]
    common = []
    if qbase == 64:
        common += ['--quality-base', '64']
    if rng.random() < 0.2:
        common += ['--trim-n']
    if fastq and rng.random() < 0.3:
        common += ['-q', rng.choice(['10', '15,15', '5'])]
    if fastq and rng.random() < 0.1:
        common += ['--nextseq-trim', '20']
    if rng.random() < 0.3:
        common += ['-x', rng.choice(['p ', 'q_'])]
    if rng.random() < 0.3:
        common += ['-y', rng.choice(['_suf', ' length=1', ' {name}'])]
    if rng.random() < 0.2 and kind in ('direct', 'len2'):
        common += ['--action', rng.choice(['lowercase', 'mask', 'retain'])]

    row = dict(kind=kind, paired=paired, fastq=fastq, r1=r1, r2=r2)
    if kind == 'direct':
        args = a1 + (a2 if paired and rng.random() < 0.6 else []) + common
        chosen = False
        while not chosen:
            if rng.random() < 0.5:
                args += ['--length-tag', rng.choice(['length=', 'len=', 'size=', 'len.'])]
                chosen = True
            if rng.random() < 0.4:
                for _ in range(rng.choice([1, 1, 2, 3])):
                    args += ['--strip-suffix', rng.choice(['_suf', '.1', ' end', 'Y:0:AC', '', '_x'])]
                chosen = True
            if fastq and rng.random() < (0.9 if qbase == 64 else 0.25):
                args += [rng.choice(['--zero-cap', '-z'])]
                chosen = True
            if rng.random() < 0.4:
                args += ['--discard-casava']
                chosen = True
        if paired and rng.random() < 0.3:
            args += ['--pair-filter', rng.choice(['any', 'both', 'first'])]
        if rng.random() < 0.2:
            args += ['-m', '10']
        if fastq and qbase == 33 and rng.random() < 0.2:
            args += ['--max-ee', rng.choice(['0.5', '2'])]
        row['args'] = args
        out1, out2, info, counts = run(args, r1, r2, info=rng.random() < 0.4)
        row.update(out1=out1, out2=out2, counts=counts)
        if info is not None:
            row['info'] = info
    elif kind == 'len2':
        lengths = rng.choice([(None, 15), (30, 12), (10, -8), (None, -20), (25, 0), (-14, 30)])
        uses1 = a1 + common
        args = a1 + a2 + common + ([] if lengths[0] is None else ['-l', str(lengths[0])]) + ['-L', str(lengths[1])]
        swap = lambda xs: [{'-A': '-a'}.get(x, x) for x in xs]
        out1, _, _, _ = run(uses1 + ([] if lengths[0] is None else ['-l', str(lengths[0])]), r1)
        out2, _, _, _ = run(swap(a2) + common + ['-l', str(lengths[1])], r2)
        row.update(args=args, out1=out1, out2=out2)
    elif kind == 'info2':
        args = a1 + a2 + common
        out1, out2, info, _ = run(args, r1, r2, info=True)
        _, _, info2, _ = run(['-a', a2[1]] + common, r2, info=True)
        row.update(args=args, out1=out1, out2=out2, info=info, info2=info2)
    else:
        args = (a1 if fixed is None else []) + (a2 if paired and rng.random() < 0.6 else []) + [x for x in common if x not in ('-x', '-y')]
        args = []
        if fixed is None:
            args = a1 + (a2 if paired and rng.random() < 0.6 else []) + (['-q', '5'] if rng.random() < 0.3 else [])
        mode = rng.choice(['any', 'both', 'first']) if paired else 'any'
        rate = rng.choice([0.0123, 0.0517, 0.1013, 0.2011, 0.4003])
        out1, out2, _, _ = run(args, r1, r2) if args else (r1, r2, None, None)
        high = lambda r: len(r[1]) != 0 and expected_errors(r[2]) / len(r[1]) > rate
        keep1, keep2, dropped = [], [], 0
        for i, x in enumerate(out1):
            if paired:
                p1, p2 = high(x), high(out2[i])
                bad = (p1 or p2) if mode == 'any' else (p1 and p2) if mode == 'both' else p1
            else:
                bad = high(x)
            if bad:
                dropped += 1
                continue
            keep1.append(x)
            if paired:
                keep2.append(out2[i])
        if fixed is not None:
            # independent of the transcription: with one read length, --max-aer r is --max-ee r*L (the rates are chosen off the attainable values)
            ee1, _, _, _ = run(['--max-ee', repr(rate * fixed)], r1)
            assert ee1 == keep1, (rate, ee1, keep1)
            row['checked_by_max_ee'] = True
        row.update(args=args + ['--max-aer', str(rate)] + (['--pair-filter', mode] if paired else []), out1=keep1, out2=keep2 if paired else None, dropped=dropped)
    return row


def main():
    seed, runs, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    with open(out, 'w') as f:
        for i in range(runs):
            row = case(rng, i)
            row['id'] = i
            f.write(json.dumps(row, separators=(',', ':')) + '\n')


main()
