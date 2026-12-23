#!/usr/bin/env python3
"""Real-binary oracle for the BWA-MEM SAM output and paired-end port (R25c, F2370-F2389).

Generates references (several sequences with repeats and N runs) and reads, runs the apt `bwa index` + `bwa mem -t 1` (0.7.17) with the option set of the row and freezes every SAM
record line unchanged (header dropped); the port is compared line by line (all fields and tags).

Usage:  python3 -I bwa_mem_sam_real_oracle.py SEED N_ROWS UNITS_PER_ROW OUT.jsonl MODE
        MODE = se (single end, short reads) | selong (pacbio / ont2d / intractg long reads) | pe (paired end: rescue, discordant, unmapped, chimeric, batches)
Nothing here is built or run from downloaded code (the binary is the installed apt package)."""
import json, os, random, subprocess, sys, tempfile


def rc(s):
    return s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))


def rs(rng, n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


def mutate(rng, s, sub, indel):
    out = []
    for c in s:
        r = rng.random()
        if r < sub:
            out.append(rng.choice([x for x in 'ACGT' if x != c]))
        elif r < sub + indel / 2:
            continue
        elif r < sub + indel:
            out.append(c)
            out.append(rs(rng, rng.choice([1, 1, 1, 2, 5])))
        else:
            out.append(c)
    return ''.join(out)


def make_refs(rng, lo=1500, hi=5000):
    units = [rs(rng, rng.choice([60, 150, 400, 900])) for _ in range(3)]
    seqs = []
    for _ in range(rng.randint(1, 3)):
        parts = [rs(rng, rng.randint(lo, hi))]
        for _ in range(rng.randint(0, 3)):
            u = rng.choice(units)
            u = mutate(rng, u, rng.choice([0.0, 0.01, 0.03]), 0.002)
            parts.append(rc(u) if rng.random() < 0.4 else u)
            parts.append(rs(rng, rng.randint(200, 1500)))
        if rng.random() < 0.15:
            parts.append(rs(rng, 30) * rng.randint(2, 8))
        s = ''.join(parts)
        if rng.random() < 0.2:
            p = rng.randint(100, len(s) - 100)
            s = s[:p] + 'N' * rng.randint(1, 40) + s[p + 10:]
        seqs.append(s)
    return seqs


def qual(rng, n):
    q = rng.choice(['I', 'F', '#', '5'])
    return ''.join(q if rng.random() < 0.9 else rng.choice('!+5?I') for _ in range(n))


def window(rng, refs, length):
    for _ in range(100):
        r = rng.choice(refs)
        if len(r) > length:
            st = rng.randint(0, len(r) - length)
            return r[st:st + length]
    return rs(rng, length)


def noisy(rng, refs, s, kind):
    n = len(s)
    if kind == 'sub':
        s = mutate(rng, s, rng.choice([0.01, 0.03, 0.08]), 0.0)
    elif kind == 'indel':
        s = mutate(rng, s, 0.01, rng.choice([0.01, 0.03]))
    elif kind == 'tail':
        cut = rng.randint(5, n // 2)
        s = s[:n - cut] + rs(rng, cut) if rng.random() < 0.5 else rs(rng, cut) + s[cut:]
    elif kind == 'chim':
        o = window(rng, refs, n)
        if rng.random() < 0.5:
            o = rc(o)
        cut = rng.randint(n // 4, 3 * n // 4)
        s = s[:cut] + o[cut:]
    elif kind == 'nbase':
        s = list(s)
        for _ in range(rng.randint(1, 6)):
            s[rng.randrange(len(s))] = rng.choice('NNNRY')
        s = ''.join(s)
    elif kind == 'junk':
        s = rs(rng, n)
    elif kind == 'noseed':          # no exact 19-mer survives: only mate rescue finds it
        s = list(s)
        p = rng.randint(8, 14)
        while p < n:
            s[p] = rng.choice([x for x in 'ACGT' if x != s[p]])
            p += rng.randint(10, 18)
        s = ''.join(s)
    elif kind == 'gap':
        p = rng.randint(n // 3, 2 * n // 3)
        s = s[:p] + (rs(rng, rng.randint(1, 30)) + s[p:] if rng.random() < 0.5 else s[p + rng.randint(1, 30):])
    return s


SE_KINDS = ['exact', 'sub', 'sub', 'indel', 'indel', 'tail', 'chim', 'chim', 'nbase', 'junk', 'gap']
SE_OPTS = [[], [], [], ['-a'], ['-a', '-Y'], ['-Y'], ['-M'], ['-a', '-M'], ['-5'], ['-q'], ['-5', '-Y'], ['-h', '1'], ['-h', '20'], ['-T', '0'], ['-T', '60'],
           ['-R', '@RG\\tID:g1\\tSM:s'], ['-C'], ['-a', '-T', '10'], ['-A', '2'], ['-A', '3'], ['-y', '0'], ['-k', '15'], ['-w', '10'], ['-d', '30'], ['-c', '20'], ['-U', '9']]
PE_OPTS = [[], [], [], [], ['-a'], ['-Y'], ['-M'], ['-S'], ['-P'], ['-S', '-P'], ['-a', '-Y'], ['-U', '0'], ['-U', '100'], ['-m', '1'], ['-h', '1'], ['-T', '0'], ['-5'],
           ['-A', '2'], ['-I', '300,30'], ['-I', '250,50,600,50'], ['-K', '2000'], ['-K', '7000'], ['-R', '@RG\\tID:g1']]


def se_row(rng, units):
    refs = make_refs(rng)
    reads = []
    for i in range(units):
        n = rng.choice([25, 40, 75, 100, 100, 150, 150, 250, 400])
        s = noisy(rng, refs, window(rng, refs, n), rng.choice(SE_KINDS))
        if rng.random() < 0.5:
            s = rc(s)
        name = f'q{i}' + ('/1' if rng.random() < 0.03 else '')
        reads.append([name, s, qual(rng, len(s)) if rng.random() < 0.8 else None])
    args = rng.choice(SE_OPTS)
    if '-C' in args:
        for r in reads:
            r.append(rng.choice(['', 'XX:Z:abc', 'BC:Z:ACGT']) or None)
    return refs, reads, args


def selong_row(rng, units):
    refs = make_refs(rng, 4000, 9000)
    preset = rng.choice(['pacbio', 'ont2d', 'intractg', None])
    reads = []
    for i in range(units):
        n = rng.choice([200, 600, 1200, 2500, 4000])
        s = window(rng, refs, n)
        if preset in ('pacbio', 'ont2d'):
            s = mutate(rng, s, rng.choice([0.02, 0.05]), rng.choice([0.05, 0.1, 0.15]))
        else:
            s = mutate(rng, s, rng.choice([0.002, 0.02]), rng.choice([0.001, 0.01]))
        if rng.random() < 0.3:
            s = noisy(rng, refs, s, rng.choice(['chim', 'tail', 'gap', 'nbase']))
        if rng.random() < 0.5:
            s = rc(s)
        reads.append([f'q{i}', s, None])
    args = (['-x', preset] if preset else []) + rng.choice([[], [], ['-a'], ['-Y']])
    return refs, reads, args


def pe_row(rng, units):
    refs = make_refs(rng, 2500, 6000)
    mean = rng.choice([220, 300, 450, 700])
    sd = rng.choice([1, 15, 30, 80])
    orient = rng.choice(['FR', 'FR', 'FR', 'FR', 'RF', 'FF'])
    rl = rng.choice([50, 75, 100, 150, 100, 150, 260, 300])          # >= 250: mate rescue takes ksw_i16, else ksw_u8
    args = rng.choice(PE_OPTS)
    reads = []
    for i in range(units):
        kind = rng.choice(['proper'] * 10 + ['discord', 'junk1', 'junkboth', 'noseed1', 'noseed2', 'chim', 'insert', 'short'])
        ln = max(20, int(rng.gauss(mean, sd)))
        if kind == 'insert':
            ln = rng.choice([mean * 4, rl, rl + 5, mean * 2])
        if kind == 'short':
            ln = rng.randint(20, rl)
        frag = window(rng, refs, max(ln, 20))
        a, b = frag[:rl], frag[-(rng.choice([rl, rl, rl, max(30, rl // 2)])):]
        if kind == 'discord':
            b = window(rng, refs, rl)
        if orient == 'FR':
            m1, m2 = a, rc(b)
        elif orient == 'RF':
            m1, m2 = rc(a), b
        else:
            m1, m2 = a, b
        if rng.random() < 0.5:
            m1, m2 = m2, m1
        ends = []
        for j, m in enumerate((m1, m2)):
            k = rng.choice(['exact', 'exact', 'sub', 'sub', 'indel', 'tail', 'nbase'])
            if (kind == 'junk1' and j == 1) or kind == 'junkboth':
                k = 'junk'
            if (kind == 'noseed1' and j == 0) or (kind == 'noseed2' and j == 1):
                k = 'noseed'
            if kind == 'chim' and j == 0:
                k = 'chim'
            if len(m) < 30 and k == 'tail':
                k = 'exact'
            ends.append(noisy(rng, refs, m, k))
        suffix = rng.random() < 0.05
        reads.append([[f'p{i}' + ('/1' if suffix else ''), ends[0], qual(rng, len(ends[0]))], [f'p{i}' + ('/2' if suffix else ''), ends[1], qual(rng, len(ends[1]))]])
    return refs, reads, args


def write_reads(path, reads):
    with open(path, 'w') as f:
        for r in reads:
            name, s, q = r[0], r[1], r[2]
            comment = r[3] if len(r) > 3 and r[3] else None
            head = name + (' ' + comment if comment else '')
            f.write(f'@{head}\n{s}\n+\n{q}\n' if q else f'>{head}\n{s}\n')


def run(refs, reads, args, paired):
    with tempfile.TemporaryDirectory() as w:
        with open(f'{w}/ref.fa', 'w') as f:
            for i, r in enumerate(refs):
                f.write(f'>r{i}\n{r}\n')
        if paired:
            write_reads(f'{w}/1.fq', [p[0] for p in reads])
            write_reads(f'{w}/2.fq', [p[1] for p in reads])
            inputs = [f'{w}/1.fq', f'{w}/2.fq']
        else:
            write_reads(f'{w}/1.fq', reads)
            inputs = [f'{w}/1.fq']
        subprocess.run(['bwa', 'index', f'{w}/ref.fa'], capture_output=True, check=True)
        p = subprocess.run(['bwa', 'mem', '-t', '1', *args, f'{w}/ref.fa', *inputs], capture_output=True, check=True, text=True)
        return [l for l in p.stdout.split('\n') if l and not l.startswith('@')]


def gen(seed, n_rows, units, outp, mode):
    rng = random.Random(seed)
    total = records = 0
    with open(outp, 'w') as f:
        for i in range(n_rows):
            refs, reads, args = {'se': se_row, 'selong': selong_row, 'pe': pe_row}[mode](rng, units)
            sam = run(refs, reads, args, mode == 'pe')
            total += len(reads)
            records += len(sam)
            f.write(json.dumps(dict(id=i, mode=mode, args=args, refs=[[f'r{j}', r] for j, r in enumerate(refs)], reads=reads, sam=sam), separators=(',', ':')) + '\n')
    print('rows', n_rows, 'units', total, 'records', records)


if __name__ == '__main__':
    gen(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5])
