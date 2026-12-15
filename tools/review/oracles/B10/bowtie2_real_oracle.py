#!/usr/bin/env python3
"""Real-binary oracle for the Bowtie 2 placement paths of SequenceAssembler (R10-WP7, F860-F869).

Runs the distro `bowtie2` 2.5.2 (apt: bowtie2 2.5.2-1) on generated references/reads (FASTA reads, so every base quality is 'I')
and freezes its SAM fields (POS, CIGAR, AS, XS, MAPQ, strand) next to the reads.  The C# side (`AlignRead` with the
`Heuristic` search) is run by `tests/.../SequenceAssembler_Bowtie2RealBinary_R10WP7_Tests.cs`; this script only needs the
binary.  Usage:  bowtie2_real_oracle.py OUT.jsonl [--cs CS_TSV_PREFIX]   (the optional --cs marks rows where the C# result
equals the real one at freeze time; CS TSV columns: name, pos1, cigar, AS, XS|-, MAPQ, flag16).
"""
import itertools, json, os, random, re, subprocess, sys, tempfile

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
rc = lambda s: ''.join(COMP[c] for c in reversed(s))


def rnd_seq(rng, n): return ''.join(rng.choice('ACGT') for _ in range(n))


def mutate(rng, s, nmm, nindel=0):
    s = list(s)
    for p in rng.sample(range(len(s)), nmm):
        s[p] = rng.choice([c for c in 'ACGT' if c != s[p]])
    s = ''.join(s)
    for _ in range(nindel):
        p = rng.randrange(10, len(s) - 10)
        s = s[:p] + rnd_seq(rng, rng.randint(1, 4)) + s[p:] if rng.random() < .5 else s[:p] + s[p + rng.randint(1, 4):]
    return s


def build_corpus():
    out = []
    # set A: 7000-base reference, local reads of 150..3000 bases (F775: real Bowtie 2 truncates >= 2000-base local alignments)
    rng = random.Random(775)
    refA = rnd_seq(rng, 7000)
    readsA = []
    for L in (150, 500, 1000, 1500, 1900, 2000, 2000, 2200, 2200, 2500, 2500, 3000, 3000):
        st = rng.randint(100, 7000 - L - 100)
        s = mutate(rng, refA[st:st + L], max(2, L // 100))
        readsA.append((f'A{len(readsA)}_{L}', rc(s) if len(readsA) % 3 == 2 else s))
    out.append(('A', refA, readsA))
    # set B: 19.5-kb reference with a repeat (600 bp, 3 and 12 differences), mixed reads
    rng = random.Random(8601)
    base = rnd_seq(rng, 18000)
    rep = base[3000:3600]
    refB = base[:9000] + mutate(rng, rep, 12) + base[9000:12000] + mutate(rng, rep, 3) + base[12000:]
    readsB = []
    for i in range(240):
        L = rng.choice([30, 50, 75, 100, 150, 250, 400, 1000, 1800, 2100])
        st = rng.randint(0, len(refB) - L)
        if i % 4 == 0 and L <= 600: st = rng.randint(3000, 3600 - L)
        s = mutate(rng, refB[st:st + L], int(L * rng.choice([0, 0.01, 0.03, 0.08])), rng.choice([0, 0, 1, 2, 3]))
        if rng.random() < 0.1:
            p = rng.randrange(len(s)); s = s[:p] + 'N' + s[p + 1:]
        if rng.random() < 0.15: s = rnd_seq(rng, rng.randint(5, 40)) + s
        if rng.random() < 0.5: s = rc(s)
        readsB.append((f'B{i}_{L}', s))
    out.append(('B', refB, readsB))
    # set C: gaps (1-4 bases) at read offsets 0..15 in a repeat-free reference (end-to-end gap placement near the gap barrier)
    rng = random.Random(77)
    refC = rnd_seq(rng, 9000)
    readsC = []
    for k in range(16):
        for t in range(12):
            L = rng.choice([50, 60, 80, 100]); st = rng.randint(0, 8000)
            g = rng.randint(1, 4); kind = rng.choice('ID')
            if kind == 'I': r = (refC[st:st + L][:k] + rnd_seq(rng, g) + refC[st:st + L][k:])[:L]
            else:
                seg = refC[st:st + L + g]; r = (seg[:k] + seg[k + g:])[:L]
            if t % 2: r = rc(r)
            readsC.append((f'C{len(readsC)}_{kind}{g}_{k}', r))
    out.append(('C', refC, readsC))
    # set D: a 60-base repeat twice in a 1660-base reference; exact reads and reads with one mismatch at offsets 3..57 (tie placement between
    # the two copies is decided by the read-seeded random source)
    rng = random.Random(5)
    rep = rnd_seq(rng, 60)
    refD = rnd_seq(rng, 500) + rep + rnd_seq(rng, 700) + rep + rnd_seq(rng, 400)
    readsD = []
    for p in (None, 3, 15, 30, 45, 57):
        for t in range(20):
            s = rep if p is None else rep[:p] + ('A' if rep[p] != 'A' else 'C') + rep[p + 1:]
            readsD.append((f'D{"x" if p is None else p}_{t}', s))
    out.append(('D', refD, readsD))
    return out


def run_bowtie2(ref, reads, mode, work):
    open(f'{work}/ref.fa', 'w').write('>ref\n' + ref + '\n')
    open(f'{work}/r.fa', 'w').write(''.join(f'>{n}\n{s}\n' for n, s in reads))
    subprocess.run(['bowtie2-build', '-q', f'{work}/ref.fa', f'{work}/ref'], check=True, stdout=subprocess.DEVNULL)
    sam = subprocess.run(['bowtie2', f'--{mode}', '--no-hd', '-f', '-x', f'{work}/ref', '-U', f'{work}/r.fa'],
                         check=True, capture_output=True, text=True).stdout
    res = {}
    for l in sam.splitlines():
        f = l.split('\t')
        if f[1] == '4': res[f[0]] = None; continue
        xs = re.search(r'XS:i:(-?\d+)', l)
        res[f[0]] = {'pos': int(f[3]), 'cigar': f[5], 'as': int(re.search(r'AS:i:(-?\d+)', l).group(1)),
                     'xs': int(xs.group(1)) if xs else None, 'mapq': int(f[4]), 'rev': bool(int(f[1]) & 16)}
    return res


def main():
    outp = sys.argv[1]
    cs = {}
    if '--cs' in sys.argv:
        pre = sys.argv[sys.argv.index('--cs') + 1]
        for mode in ('local', 'end-to-end'):
            for l in open(f'{pre}_{mode}.tsv'):
                f = l.rstrip('\n').split('\t')
                cs[(mode, f[0])] = None if f[1] == 'unaligned' else {'pos': int(f[1]), 'cigar': f[2], 'as': int(f[3]), 'xs': None if f[4] == '-' else int(f[4]), 'mapq': int(f[5]), 'rev': f[6] == '16' or f[6] == 'True'}
    ver = subprocess.run(['bowtie2', '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    with open(outp, 'w') as fo:
        for sid, ref, reads in build_corpus():
            fo.write(json.dumps({'set': sid, 'ref': ref, 'binary': ver}) + '\n')
            for mode in ('local', 'end-to-end'):
                with tempfile.TemporaryDirectory() as w:
                    real = run_bowtie2(ref, reads, mode, w)
                for n, s in reads:
                    row = {'set': sid, 'mode': mode, 'name': n, 'read': s, 'real': real[n]}
                    if cs: row['agrees'] = cs.get((mode, n)) == real[n]
                    fo.write(json.dumps(row) + '\n')


if __name__ == '__main__':
    main()
