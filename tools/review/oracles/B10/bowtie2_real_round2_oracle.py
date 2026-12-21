#!/usr/bin/env python3
"""Real-binary oracle, round 2, for the Bowtie 2 read placement paths of SequenceAssembler (R16-WP4, F1350-F1359).

Round 1 (`bowtie2_real_oracle.py`, F860-F869) fed FASTA reads (every quality 'I') in the default `--sensitive` / `--sensitive-local` presets.
This script runs the distro `bowtie2` 2.5.2 (apt: bowtie2 2.5.2-1) on FASTQ reads with real quality strings and freezes, per option set, the SAM
fields the C# side reproduces:

  single-end ("se" rows):  mode / args, name, read, qual (Phred+33 as written to the FASTQ), real {pos, cigar, as, xs, mapq, rev}
                           (qual64: the Phred+64 string actually written for `--phred64` rows)
  paired-end ("pe" rows):  mate1 / mate2 {flag, pos, cigar, as, xs, ys, mapq, tlen, rnext, pnext} (null = unaligned mate), yt = CP / DP / UP / UU

Option matrix: quality-aware mismatch penalties (`--mp`, `--ignore-quals`), N handling (`--np`, `--n-ceil`), gap penalties (`--rdg`, `--rfg`, `--gbar`), `--score-min`,
local scoring (`--ma`), seed options (`-L`, `-i` with the C / L / S / G function types, `-D`, `-R`), the eight presets (`--very-fast` ... `--very-sensitive-local`),
`--trim5` / `--trim3`, `--phred64`, `--seed`, `--norc`, `--nofw`; and for pairs `-I/-X`, `--fr/--rf/--ff`, `--no-mixed`, `--no-discordant`, `--dovetail`, `--no-contain`, `--no-overlap`, `--local`.
Everything is deterministic (`-p 1`, default `--seed 0`).

usage:  python3 -I bowtie2_real_round2_oracle.py OUT.jsonl
Needs only the `bowtie2` / `bowtie2-build` binaries; no Bowtie 2 code is compiled or fetched.  Frozen file: tests/.../TestData/Assembly/bowtie2_real_round2_oracle.jsonl.gz
(`gzip_corpora.py`).  Re-running reproduces the frozen bytes with the same bowtie2 build.
"""
import json, os, random, re, subprocess, sys, tempfile

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
rc = lambda s: ''.join(COMP[c] for c in reversed(s))


def rnd_seq(rng, n): return ''.join(rng.choice('ACGT') for _ in range(n))


def mutate(rng, s, nmm, nindel=0, nn=0):
    s = list(s)
    for p in rng.sample(range(len(s)), min(nmm, len(s))):
        s[p] = rng.choice([c for c in 'ACGT' if c != s[p]])
    s = ''.join(s)
    for _ in range(nindel):
        p = rng.randrange(12, len(s) - 12)
        s = s[:p] + rnd_seq(rng, rng.randint(1, 3)) + s[p:] if rng.random() < .5 else s[:p] + s[p + rng.randint(1, 3):]
    s = list(s)
    for p in rng.sample(range(len(s)), min(nn, len(s))): s[p] = 'N'
    return ''.join(s)


def quals(rng, n):
    kind = rng.choice(['I', 'low', 'rand', 'desc', 'mixed', 'hash'])
    if kind == 'I': return 'I' * n
    if kind == 'hash': return '#' * n                                # Phred 2
    if kind == 'low': return ''.join(chr(33 + rng.randint(5, 15)) for _ in range(n))
    if kind == 'rand': return ''.join(chr(33 + rng.randint(2, 41)) for _ in range(n))
    if kind == 'desc': return ''.join(chr(33 + max(2, 40 - (i * 38) // max(1, n - 1))) for i in range(n))
    return ''.join(chr(33 + rng.choice([2, 10, 20, 30, 40])) for _ in range(n))


def make_ref(rng, n, rep_len=80, copies=3):
    base = rnd_seq(rng, n)
    rep = base[200:200 + rep_len]
    ref = base
    for k in range(copies - 1):
        at = n // 3 * (k + 1)
        ref = ref[:at] + rep[:] + ref[at:]
    return ref


def run(ref_fa, args, fq1, fq2=None):
    cmd = ['bowtie2', '-p', '1', '--no-hd', '-x', ref_fa[:-3], *args]
    cmd += ['-U', fq1] if fq2 is None else ['-1', fq1, '-2', fq2]
    return subprocess.run(cmd, check=True, capture_output=True, text=True).stdout.splitlines()


def parse(line):
    f = line.split('\t')
    flag = int(f[1])
    if flag & 4: return None
    g = lambda tag: (lambda m: int(m.group(1)) if m else None)(re.search(tag + r':i:(-?\d+)', line))
    return {'flag': flag, 'pos': int(f[3]), 'cigar': f[5], 'as': g('AS'), 'xs': g('XS'), 'ys': g('YS'), 'mapq': int(f[4]), 'tlen': int(f[8]),
            'rnext': f[6], 'pnext': int(f[7]), 'rev': bool(flag & 16), 'yt': re.search(r'YT:Z:(\w+)', line).group(1)}


def se_reads(rng, ref, n):
    out = []
    for i in range(n):
        L = rng.choice([40, 50, 60, 75, 100, 120])
        st = rng.randint(0, len(ref) - L)
        s = mutate(rng, ref[st:st + L], rng.choice([0, 1, 2, 3, 4, 6]), rng.choice([0, 0, 0, 1, 2]), rng.choice([0, 0, 0, 1, 2]))
        if rng.random() < 0.15: s = rnd_seq(rng, rng.randint(5, 25)) + s
        if rng.random() < 0.5: s = rc(s)
        out.append((f'Q{i}', s, quals(rng, len(s))))
    return out


SE_END = [[], ['--ignore-quals'], ['--mp', '4,2'], ['--mp', '2,1'], ['--mp', '8,3'], ['--np', '3'], ['--rdg', '3,2'], ['--rfg', '7,4'],
          ['--score-min', 'L,0,-1.2'], ['--score-min', 'L,-5,-0.3'], ['--n-ceil', 'L,0,0.5'], ['--n-ceil', 'C,1'], ['--gbar', '10'], ['-L', '16'], ['-L', '28', '-i', 'S,1,0.5'],
          ['-i', 'C,6'], ['-i', 'L,3,0.1'], ['-i', 'G,5,2'], ['-D', '3', '-R', '1'], ['-D', '30', '-R', '4'],
          ['--very-fast'], ['--fast'], ['--sensitive'], ['--very-sensitive'], ['--trim5', '4'], ['--trim3', '6'], ['--trim5', '3', '--trim3', '5'], ['--phred64'], ['--seed', '7'], ['--norc'], ['--nofw']]
SE_LOC = [['--local'], ['--local', '--ignore-quals'], ['--local', '--ma', '3'], ['--local', '--ma', '1', '--score-min', 'G,10,6'], ['--local', '--mp', '4,2'],
          ['--local', '--np', '3'], ['--local', '--n-ceil', 'L,0,0.5'], ['--local', '-L', '16'], ['--local', '-i', 'S,1,2'], ['--local', '-D', '3', '-R', '1'],
          ['--very-fast-local'], ['--fast-local'], ['--sensitive-local'], ['--very-sensitive-local'], ['--local', '--trim5', '3', '--trim3', '3'],
          ['--local', '--rdg', '3,2', '--rfg', '4,2'], ['--local', '--gbar', '8'], ['--local', '--phred64'], ['--local', '--seed', '5'], ['--local', '--norc'], ['--local', '--nofw']]

PE_ARGS = [[], ['-I', '150', '-X', '300'], ['-X', '800'], ['--ff'], ['--rf'], ['--no-mixed'], ['--no-discordant'], ['--no-mixed', '--no-discordant'], ['--dovetail'],
           ['--no-contain'], ['--no-overlap'], ['--dovetail', '--no-contain'], ['--ignore-quals'], ['--very-fast'], ['--very-sensitive'],
           ['--local'], ['--local', '--ma', '3'], ['--local', '--no-mixed'], ['--local', '--dovetail'], ['--local', '-I', '100', '-X', '350'], ['--ff', '--no-mixed'], ['--rf', '--no-discordant']]


def pe_pairs(rng, ref, n):
    out = []
    for i in range(n):
        typ = i % 12
        L1 = rng.choice([40, 50, 60, 75, 100]); L2 = rng.choice([40, 50, 60, 75, 100])
        F = rng.randint(max(L1, L2) + 20, 480)
        if typ == 4: F = rng.randint(max(L1, L2), min(L1, L2) + max(L1, L2) - 10)         # overlap
        if typ == 5: F = max(L1, L2); L2 = min(L1, L2) if L1 > L2 else L2                    # containment (same span)
        if typ == 7: F = rng.randint(520, 1400)                                              # too far
        if typ == 8: F = rng.randint(max(L1, L2) + 5, 120)                                   # short fragment
        st = rng.randint(0, len(ref) - F - 5)
        frag = ref[st:st + F]
        if typ == 5:                                                                          # containment: mate 2 lies inside mate 1
            L1 = max(L1, L2 + 10); F = L1; frag = ref[st:st + F]
            m1 = frag; o = rng.randint(0, L1 - L2); m2 = rc(frag[o:o + L2])
        elif typ == 6:                                                                        # dovetail: the reverse mate starts before the forward mate
            m1 = frag[F - L1:F] if F > L1 else frag[:L1]
            m2 = rc(frag[:L2])
        else:
            m1, m2 = frag[:L1], rc(frag[F - L2:])
        if typ == 2: m2 = rc(m2)                                                              # ff
        if typ == 3: m1, m2 = rc(m1), rc(m2)                                                   # rf-like
        if typ == 1: m1, m2 = rc(frag[F - L1:]), frag[:L2]                                    # mate 1 downstream reverse, mate 2 upstream forward
        if typ == 10: m2 = rc(m2)
        mm = lambda s: mutate(rng, s, rng.choice([0, 0, 1, 2, 4]), rng.choice([0, 0, 0, 1]), rng.choice([0, 0, 0, 1]))
        m1, m2 = mm(m1), mm(m2)
        if typ == 9: m2 = rnd_seq(rng, len(m2))                                               # unalignable mate
        if typ == 11 and rng.random() < .5: m1 = rnd_seq(rng, len(m1))
        out.append((f'P{i}', m1, quals(rng, len(m1)), m2, quals(rng, len(m2)), typ))
    return out


def write_fq(path, recs, phred64=False):
    with open(path, 'w') as f:
        for n, s, q in recs:
            if phred64: q = ''.join(chr(ord(c) + 31) for c in q)
            f.write(f'@{n}\n{s}\n+\n{q}\n')


def main():
    outp = sys.argv[1]
    ver = subprocess.run(['bowtie2', '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    with open(outp, 'w') as fo, tempfile.TemporaryDirectory() as w:
        # ---- single end
        rng = random.Random(1350)
        for sid, rseed, size in (('S1', 1350, 5200), ('S2', 1351, 3000)):
            rng = random.Random(rseed)
            ref = make_ref(rng, size, rep_len=90, copies=3)
            reads = se_reads(rng, ref, 90 if sid == 'S1' else 60)
            open(f'{w}/{sid}.fa', 'w').write('>ref\n' + ref + '\n')
            subprocess.run(['bowtie2-build', '-q', f'{w}/{sid}.fa', f'{w}/{sid}'], check=True, stdout=subprocess.DEVNULL)
            fo.write(json.dumps({'kind': 'ref', 'set': sid, 'ref': ref, 'binary': ver}) + '\n')
            for args in SE_END + SE_LOC:
                sub = reads if args in ([], ['--local']) or sid == 'S1' else reads[:30]
                if sid == 'S2' and args not in ([], ['--local']) and not any(a in args for a in ('--very-fast', '--very-sensitive', '--ignore-quals', '--mp', '--phred64')): continue
                p64 = '--phred64' in args
                write_fq(f'{w}/r.fq', sub, p64)
                sam = {f.split('\t')[0]: f for f in run(f'{w}/{sid}.fa', args, f'{w}/r.fq')}
                for n, s, q in sub:
                    rec = parse(sam[n])
                    fo.write(json.dumps({'kind': 'se', 'set': sid, 'args': args, 'name': n, 'read': s, 'qual': q, 'real': rec}) + '\n')
        # ---- paired end
        rng = random.Random(1352)
        ref = make_ref(rng, 9000, rep_len=120, copies=3)
        pairs = pe_pairs(rng, ref, 96)
        open(f'{w}/P.fa', 'w').write('>ref\n' + ref + '\n')
        subprocess.run(['bowtie2-build', '-q', f'{w}/P.fa', f'{w}/P'], check=True, stdout=subprocess.DEVNULL)
        fo.write(json.dumps({'kind': 'ref', 'set': 'P', 'ref': ref, 'binary': ver}) + '\n')
        write_fq(f'{w}/1.fq', [(n, a, b) for n, a, b, _, _, _ in pairs])
        write_fq(f'{w}/2.fq', [(n, c, d) for n, _, _, c, d, _ in pairs])
        for args in PE_ARGS:
            lines = run(f'{w}/P.fa', args, f'{w}/1.fq', f'{w}/2.fq')
            by = {}
            for l in lines:
                f = l.split('\t'); by.setdefault(f[0], {})[1 if int(f[1]) & 0x40 else 2] = l
            for n, a, b, c, d, typ in pairs:
                m1, m2 = parse(by[n][1]), parse(by[n][2])
                yt = re.search(r'YT:Z:(\w+)', by[n][1]).group(1)
                fo.write(json.dumps({'kind': 'pe', 'set': 'P', 'args': args, 'name': n, 'type': typ, 'read1': a, 'qual1': b, 'read2': c, 'qual2': d, 'yt': yt,
                                     'mate1': m1, 'mate2': m2}) + '\n')


if __name__ == '__main__':
    main()
