#!/usr/bin/env python3
"""Real-binary oracle for the BWA-MEM single-end port (R19a-WP14, F1450-F1479; A23 B7).

Generates random references (several sequences, interspersed and inverted repeats with a few differences), simulates reads (exact, substitutions, indels, soft-clipped tails, chimeric junctions, ambiguous bases,
both strands, lengths 25-300) and runs the apt `bwa index` + `bwa mem -a -Y -t 1` (bwa 0.7.17-r1188). The records of every read (all alignments: primary, supplementary, secondary) are reduced to
(reference, 0-based position, reference span, strand, query begin/end on the read, AS, XS, MAPQ, flags, CIGAR); the port reproduces the alignment regions of `mem_align1` and compares them after the
`mem_reg2sam` filter (`ReportedRegions`).

Usage:  python3 -I bwa_mem_real_oracle.py SEED N_REFS READS_PER_REF OUT.jsonl [mode]       mode = default | long | edges | rep (many short sequences; repetitive seeds) | long (long error-prone reads of 400-2500 bases: the seed Smith-Waterman filter, region patching)
Nothing here is built or run from downloaded code (the binary is the installed apt package)."""
import json, os, random, re, subprocess, sys, tempfile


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
            out.append(rng.choice('ACGT'))
        else:
            out.append(c)
    return ''.join(out)


def make_refs(rng, n_refs, strategy='default'):
    seqs = []
    if strategy == 'edges':       # many short sequences, as the edges of an assembly graph (SPAdes BWAIndex)
        for _ in range(rng.randint(15, 40)):
            seqs.append(rs(rng, rng.choice([22, 30, 55, 120, 300, 900, 2500])))
        base = rs(rng, 1500)
        seqs += [base, mutate(rng, base, 0.02, 0.003)]
        return seqs
    if strategy == 'rep':         # microsatellites and a unit repeated hundreds of times (max_occ, repetitive seeds)
        unit = rs(rng, rng.choice([2, 3, 7, 25]))
        parts = [rs(rng, 800), unit * rng.randint(30, 120), rs(rng, 600)]
        rep = rs(rng, 40)
        for _ in range(rng.choice([60, 300, 650])):
            parts += [mutate(rng, rep, 0.02, 0.0), rs(rng, rng.randint(5, 60))]
        parts.append(rs(rng, 500))
        return [''.join(parts)]
    unit = [rs(rng, rng.choice([60, 150, 400, 900])) for _ in range(3)]
    for i in range(n_refs):
        parts = [rs(rng, rng.randint(1500, 6000))]
        for _ in range(rng.randint(1, 3)):
            u = rng.choice(unit)
            u = mutate(rng, u, 0.01, 0.002) if rng.random() < 0.7 else u
            parts.append(rc(u) if rng.random() < 0.4 else u)
            parts.append(rs(rng, rng.randint(500, 3000)))
        seqs.append(''.join(parts))
    return seqs


def simulate(rng, refs, n, strategy):
    reads = []
    for i in range(n):
        kind = rng.choice(['exact', 'sub', 'indel', 'tail', 'chim', 'nbase', 'sub', 'indel'])
        rl = rng.choice([25, 36, 50, 75, 100, 100, 150, 250, 300])
        if strategy == 'long':
            kind = rng.choice(['sub', 'indel', 'indel', 'chim', 'tail'])
            rl = rng.choice([400, 700, 1000, 1500, 2500])
        ri = rng.randrange(len(refs))
        r = refs[ri]
        if strategy == 'edges':
            rl = min(rl, len(r) - 1)
        if len(r) <= rl + 10 and strategy != 'edges':
            continue
        if rl < 18:
            continue
        st = rng.randint(0, max(0, len(r) - rl))
        s = r[st:st + rl]
        if kind == 'sub':
            s = mutate(rng, s, rng.choice([0.01, 0.03, 0.06]), 0.0)
        elif kind == 'indel':
            s = mutate(rng, s, 0.005, rng.choice([0.01, 0.03]) if strategy != 'long' else rng.choice([0.05, 0.1, 0.15]))
        elif kind == 'tail':
            cut = rng.randint(5, rl // 2)
            s = s[:rl - cut] + rs(rng, cut) if rng.random() < 0.5 else rs(rng, cut) + s[cut:]
        elif kind == 'chim':
            rj = rng.randrange(len(refs))
            r2 = refs[rj]
            if len(r2) < rl:
                r2 = r
            st2 = rng.randint(0, len(r2) - rl)
            cut = rng.randint(rl // 4, 3 * rl // 4)
            s = s[:cut] + r2[st2 + cut:st2 + rl]
            s = s if rng.random() < 0.5 else rc(s)
        elif kind == 'nbase':
            s = list(s)
            for _ in range(rng.randint(1, 3)):
                s[rng.randrange(len(s))] = 'N'
            s = ''.join(s)
        if rng.random() < 0.5:
            s = rc(s)
        reads.append(s)
    return reads


CIG = re.compile(r'(\d+)([MIDNSHP=X])')


def parse_sam(path):
    per = {}
    for line in open(path):
        if line.startswith('@'):
            continue
        f = line.rstrip('\n').split('\t')
        name, flag, rname, pos, mapq, cigar = f[0], int(f[1]), f[2], int(f[3]), int(f[4]), f[5]
        rec = dict(flag=flag, mapq=mapq)
        tags = {t.split(':')[0]: t.split(':')[2] for t in f[11:] if t.count(':') >= 2}
        if flag & 4:
            per.setdefault(name, [])
            continue
        ops = [(int(n), c) for n, c in CIG.findall(cigar)]
        ref_len = sum(n for n, c in ops if c in 'MD=X')
        lclip = ops[0][0] if ops[0][1] in 'SH' else 0
        rclip = ops[-1][0] if ops[-1][1] in 'SH' else 0
        qlen = sum(n for n, c in ops if c in 'MIS=XH')
        rev = bool(flag & 16)
        qb = rclip if rev else lclip
        qe = qlen - (lclip if rev else rclip)
        rec.update(rname=rname, pos=pos - 1, span=ref_len, rev=rev, qb=qb, qe=qe, AS=int(tags.get('AS', -1)), XS=int(tags['XS']) if 'XS' in tags else None, cigar=cigar, qlen=qlen)
        per.setdefault(name, []).append(rec)
    return per


def gen(seed, n_refs, per_ref, outp, mode):
    rng = random.Random(seed)
    rows = []
    for _ in range(n_refs):
        refs = make_refs(rng, rng.randint(1, 3), mode)
        reads = simulate(rng, refs, per_ref, mode)
        with tempfile.TemporaryDirectory() as w:
            with open(f'{w}/ref.fa', 'w') as f:
                for i, r in enumerate(refs):
                    f.write(f'>r{i}\n{r}\n')
            with open(f'{w}/reads.fa', 'w') as f:
                for i, s in enumerate(reads):
                    f.write(f'>q{i}\n{s}\n')
            subprocess.run(['bwa', 'index', f'{w}/ref.fa'], capture_output=True, check=True)
            subprocess.run(['bwa', 'mem', '-a', '-Y', '-t', '1', f'{w}/ref.fa', f'{w}/reads.fa'], stdout=open(f'{w}/out.sam', 'w'), stderr=subprocess.DEVNULL, check=True)
            per = parse_sam(f'{w}/out.sam')
        rows.append(dict(id=len(rows), refs=[[f'r{i}', r] for i, r in enumerate(refs)], reads=reads, sam=[per.get(f'q{i}', []) for i in range(len(reads))]))
    with open(outp, 'w') as f:
        for r in rows:
            f.write(json.dumps(r, separators=(',', ':')) + '\n')
    print('rows', len(rows), 'reads', sum(len(r['reads']) for r in rows))


if __name__ == '__main__':
    gen(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5] if len(sys.argv) > 5 else 'default')
