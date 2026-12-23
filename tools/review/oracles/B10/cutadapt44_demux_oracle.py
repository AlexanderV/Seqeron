#!/usr/bin/env python3
"""Real-binary oracle for cutadapt demultiplexing, side outputs, info/rest/wildcard files and the adapter index
(`SequenceAssembler.RunCutadaptPipeline`, B10 R25b, F2340-F2343): the DISTRO package cutadapt 4.4 (`/usr/bin/python3.12 -I -m cutadapt`), nothing downloaded or built.

Each row = one cutadapt run: the command-line tokens, the adapter FASTA files, the input reads, every output file the run wrote (name -> records), the info / rest /
wildcard texts and the read counts of --json, or the error message.

Usage (python3 -I): cutadapt44_demux_oracle.py SEED RUNS OUT.jsonl"""
import json, os, random, subprocess, sys, tempfile

PY = '/usr/bin/python3.12'
RC = str.maketrans('ACGTN', 'TGCAN')
A1 = 'AGATCGGAAGAGCACACGTC'
A2 = 'AGATCGGAAGAGCGTCGTGT'


def rnd(rng, n, a='ACGT'):
    return ''.join(rng.choice(a) for _ in range(n))


def mutate(rng, s, nerr):
    s = list(s)
    for _ in range(nerr):
        if not s:
            break
        p = rng.randrange(len(s))
        o = rng.choice('ssidN')
        if o == 's': s[p] = rng.choice('ACGT')
        elif o == 'd': del s[p]
        elif o == 'N': s[p] = 'N'
        else: s.insert(p, rng.choice('ACGT'))
    return ''.join(s)


def barcodes(rng, n, length):
    out = []
    while len(out) < n:
        b = rnd(rng, length if rng.random() < 0.8 else length + rng.choice([-1, 1, 2]))
        if out and rng.random() < 0.25:            # near-duplicates make ambiguous affixes
            b = list(rng.choice(out)); b[rng.randrange(len(b))] = rng.choice('ACGT'); b = ''.join(b)
        if b not in out:
            out.append(b)
    return out


def read(rng, i, seq, fastq):
    q = ''.join(chr(33 + rng.randint(2, 40)) if rng.random() < 0.2 else chr(33 + 38) for _ in range(len(seq))) if fastq else None
    return [f'r{i}' + rng.choice(['', ' 1:N:0:AC', ' x y']), seq, q]


def case(rng, idx):
    kind = ['front_idx', 'back_idx', 'few', 'paired_name', 'combinatorial', 'pair_adapters', 'side', 'info', 'mixed_idx', 'untrimmed', 'error'][idx % 11]
    paired = kind in ('paired_name', 'combinatorial', 'pair_adapters') or (kind in ('side', 'untrimmed') and rng.random() < 0.5)
    fastq = rng.random() < 0.8
    files, args = {}, []
    n1 = rng.choice([2, 3, 4]) if kind in ('few', 'combinatorial', 'pair_adapters', 'info', 'side', 'untrimmed') else rng.choice([6, 7, 9, 12, 24])
    L = rng.choice([4, 6, 8, 10])
    bc = barcodes(rng, n1, L)
    bc2 = barcodes(rng, rng.choice([2, 3]) if kind == 'combinatorial' else n1, L)
    front = kind != 'back_idx' and not (kind == 'mixed_idx' and rng.random() < 0.3)
    named = rng.random() < 0.75

    def add(flag, seqs, anchored, fname, prefix):
        opt = '-g' if flag == 'front' else '-a'
        if flag == 'front2': opt = '-G'
        if flag == 'back2': opt = '-A'
        five = opt in ('-g', '-G')
        if rng.random() < 0.6:
            files[fname] = ''.join(f'>{prefix}{j}{" d" if j % 3 == 0 else ""}\n{s}\n' for j, s in enumerate(seqs))
            spec = f'file:{fname}'
            if anchored:
                spec = '^' + spec if five else 'file$:' + fname
            return [opt, spec]
        out = []
        for j, s in enumerate(seqs):
            t = (('^' + s) if five else (s + '$')) if anchored else s
            out += [opt, (f'{prefix}{j}=' if named else '') + t]
        return out

    anchored = kind in ('front_idx', 'back_idx', 'mixed_idx') or rng.random() < 0.5
    if kind == 'error':
        anchored = True
    args += add('front' if front else 'back', bc, anchored, 'bc.fa', 'b')
    extra = []
    if kind == 'mixed_idx':                                 # unindexable adapters in front of the indexed ones
        extra = [rng.choice([A1, 'AGATCGGAAG', 'NNNNCTGA', 'CTGTCTCTTAT'])]
        args = (['-a', extra[0]] + args) if rng.random() < 0.5 else (args + ['-a', extra[0]])
        if rng.random() < 0.5:
            sfx = barcodes(rng, rng.choice([2, 6, 8]), L)
            args += add('back', sfx, True, 'sf.fa', 's')
            extra += sfx
    ad2 = None
    if kind in ('combinatorial', 'pair_adapters'):
        args += add('front2', bc2, kind == 'pair_adapters' and anchored or rng.random() < 0.4, 'bc2.fa', 'c')
        ad2 = bc2
    elif paired and rng.random() < 0.5:
        args += ['-A', A2]
    if rng.random() < 0.6 and kind != 'error':
        args += ['-e', rng.choice(['0.1', '0.17', '0.2', '0.25', '0.3', '1'])]
    if rng.random() < 0.2: args += ['--no-indels']
    if rng.random() < 0.12: args += ['--no-index']
    if rng.random() < 0.1 and kind in ('few', 'info'): args += ['--times', '2']
    if rng.random() < 0.15: args += ['--action', rng.choice(['mask', 'lowercase', 'none', 'retain'])] if '--times' not in args else ['--action', 'mask']
    if rng.random() < 0.15: args += ['-O', str(rng.choice([1, 4, 5]))]
    if kind == 'pair_adapters':
        args += ['--pair-adapters']
        if '--times' in args:
            i = args.index('--times'); del args[i:i + 2]
    if rng.random() < 0.12: args += ['-u', str(rng.choice([1, -2, 2]))]
    if fastq and rng.random() < 0.15: args += ['-q', rng.choice(['10', '15,15'])]

    demux = kind not in ('side', 'info') or (kind == 'side' and rng.random() < 0.4)
    if kind == 'combinatorial':
        args += ['-o', '{name1}-{name2}.1.fq', '-p', '{name1}-{name2}.2.fq']
    elif demux:
        args += ['-o', 'd_{name}.1.fq']
        if paired: args += ['-p', 'd_{name}.2.fq']
    else:
        args += ['-o', 'out.1.fq']
        if paired: args += ['-p', 'out.2.fq']

    discard_u = rng.random() < 0.2
    if kind == 'untrimmed' or (kind != 'combinatorial' and rng.random() < 0.12):
        args += ['--untrimmed-output', 'un.1.fq'] + (['--untrimmed-paired-output', 'un.2.fq'] if paired else [])
        discard_u = False
    if discard_u:
        args += ['--discard-untrimmed']
    if kind == 'side' or rng.random() < 0.15:
        m = rng.choice([1, 8, 20]); args += ['-m', str(m)]
        if rng.random() < 0.8: args += ['--too-short-output', 'ts.1.fq'] + (['--too-short-paired-output', 'ts.2.fq'] if paired else [])
    if kind == 'side' or rng.random() < 0.1:
        args += ['-M', str(rng.choice([15, 25, 35]))]
        if rng.random() < 0.8: args += ['--too-long-output', 'tl.1.fq'] + (['--too-long-paired-output', 'tl.2.fq'] if paired else [])
    if paired and rng.random() < 0.2: args += ['--pair-filter', rng.choice(['any', 'both', 'first'])]
    if kind == 'side' and rng.random() < 0.3: args += ['--max-n', rng.choice(['0', '1', '0.1'])]
    if kind == 'info' or rng.random() < 0.15:
        args += ['--info-file', 'info.tsv']
        if rng.random() < 0.6:
            args += ['--rest-file', 'rest.txt']
        if rng.random() < 0.5:
            args += ['--wildcard-file', 'wild.txt']
    if kind == 'info' and rng.random() < 0.4:
        args += ['-g', rng.choice(['lnk=GGTAC...TTGCA', '^GGTAC...TTGCA', 'w=CCNNNGAT', '^TTNAC'])]
        for f in ('--rest-file', '--wildcard-file'):           # these crash in cutadapt when the last match is linked
            if '...' in args[-1] and f in args:
                i = args.index(f); del args[i:i + 2]
    if kind == 'error':
        bad = rng.choice(['name_one_side', 'trimmed', 'combo_pair', 'untrimmed_twice', 'combo_untrimmed', 'same_path', 'one_side'])
        args = [a for a in args]
        for flag in ('-o', '-p', '--untrimmed-output', '--untrimmed-paired-output', '--too-short-output', '--too-short-paired-output',
                     '--too-long-output', '--too-long-paired-output'):
            while flag in args:
                i = args.index(flag); del args[i:i + 2]
        args = [a for a in args if a != '--discard-untrimmed']
        if bad == 'name_one_side': paired, args = True, args + ['-o', 'd_{name}.fq', '-p', 'o2.fq']
        elif bad == 'trimmed': args += ['-o', 'd_{name}.fq', '--discard-trimmed']; paired = False
        elif bad == 'combo_pair': paired, args = True, args + ['-o', '{name1}{name2}.1', '-p', '{name1}{name2}.2', '--pair-adapters', '-G', 'ACGTA']
        elif bad == 'untrimmed_twice': args += ['-o', 'd_{name}.fq', '--discard-untrimmed', '--untrimmed-output', 'u.fq']; paired = False
        elif bad == 'combo_untrimmed': paired, args = True, args + ['-o', '{name1}{name2}.1', '-p', '{name1}{name2}.2', '-G', 'ACGTA', '--untrimmed-output', 'u1', '--untrimmed-paired-output', 'u2']
        elif bad == 'same_path': paired, args = False, args + ['-o', 'x.fq', '--untrimmed-output', 'x.fq']
        else: paired, args = True, args + ['-o', 'o1', '-p', 'o2', '--untrimmed-output', 'u1']

    r1, r2 = [], []
    for i in range(rng.choice([15, 30, 40])):
        def one(codes, is_front):
            ins = rnd(rng, rng.choice([0, 3, 10, 18, 30, 40])) if rng.random() < 0.7 else rnd(rng, rng.randint(1, 45))
            u = rng.random()
            if u < 0.78 and codes:
                j = rng.randrange(len(codes))
                b = mutate(rng, codes[j], rng.choice([0, 0, 0, 1, 1, 2, 3]))
                if rng.random() < 0.1: b = b[rng.randint(0, 2):] if is_front else b[:max(0, len(b) - rng.randint(0, 2))]
                s = b + ins if is_front else ins + b
            else:
                j = -1; s = ins
            if extra and rng.random() < 0.4: s += mutate(rng, rng.choice(extra), rng.choice([0, 1]))
            if rng.random() < 0.15: s = rnd(rng, rng.randint(1, 3)) + s if is_front else s + rnd(rng, rng.randint(1, 3))
            if rng.random() < 0.04: s = s.replace('A', 'N', rng.randint(1, 2))
            if kind == 'info' and rng.random() < 0.4:
                s = rng.choice(['GGTAC', 'GTAC', 'CCAGTGAT', 'TTGAC', '']) + s + rng.choice(['', 'TTGCA', 'TTGCAGG'])
            if rng.random() < 0.05: s = s.lower()
            return s, j
        s1, j = one(bc, front)
        r1.append(read(rng, i, s1, fastq))
        if paired:
            codes2 = ad2
            if kind == 'pair_adapters' and j >= 0 and rng.random() < 0.8:
                codes2 = [ad2[j]]
            if codes2 is None:
                s2 = rnd(rng, rng.randint(0, 30)) + (A2[:rng.randint(3, 20)] if rng.random() < 0.5 else '')
            else:
                s2 = one(codes2, True)[0]
            r2.append([r1[-1][0], s2, read(rng, i, s2, fastq)[2]])
    return dict(kind=kind, args=args, files=files, paired=paired, fastq=fastq, r1=r1, r2=r2 if paired else None)


def run(row):
    with tempfile.TemporaryDirectory() as w:
        for name, text in row['files'].items():
            open(f'{w}/{name}', 'w').write(text)
        ext = 'fq' if row['fastq'] else 'fa'

        def wr(path, recs):
            with open(path, 'w') as f:
                for n, s, q in recs:
                    f.write(f'@{n}\n{s}\n+\n{q}\n' if row['fastq'] else f'>{n}\n{s}\n')
        inputs = [f'in1.{ext}']
        wr(f'{w}/in1.{ext}', row['r1'])
        if row['paired']:
            inputs.append(f'in2.{ext}')
            wr(f'{w}/in2.{ext}', row['r2'])
        args = [a if row['fastq'] else a.replace('.fq', '.fa') for a in row['args']]
        row['args'] = args
        # cutadapt 4.4 cannot write its JSON report for combinatorial demultiplexing with --discard-untrimmed (AssertionError in report.py: dropped pairs are not counted)
        report = not ('--discard-untrimmed' in args and any('{name1}' in a for a in args))
        before = set(os.listdir(w))
        p = subprocess.run([PY, '-I', '-m', 'cutadapt', '-j', '1', '--quiet', *(['--json', 'rep.json'] if report else []), *args, *inputs], cwd=w, capture_output=True, text=True)
        if p.returncode != 0:
            row['error'] = (p.stderr.strip().splitlines() or ['?'])[-1]
            return
        out = {}
        for name in sorted(set(os.listdir(w)) - before - {'rep.json'}):
            data = open(f'{w}/{name}', errors='strict').read()
            if name in ('info.tsv', 'rest.txt', 'wild.txt'):
                row[name.split('.')[0]] = data
                continue
            L = data.split('\n')
            if not data:
                recs = []
            elif data[0] == '@':
                recs = [[L[i][1:], L[i + 1], L[i + 3]] for i in range(0, len(L) - 3, 4)]
            else:
                recs = [[L[i][1:], L[i + 1], None] for i in range(0, len(L) - 1, 2)]
            out[name] = recs
        row['out'] = out
        if not report:
            return
        rcn = json.load(open(f'{w}/rep.json'))['read_counts']
        counts = {'input': rcn['input'], 'output': rcn['output'], 'with1': rcn.get('read1_with_adapter') or 0, 'with2': rcn.get('read2_with_adapter') or 0}
        for k, v in rcn['filtered'].items():
            counts[k] = v or 0
        row['counts'] = counts


def main():
    seed, runs, path = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    errors = 0
    with open(path, 'w') as f:
        for i in range(runs):
            row = case(rng, i)
            run(row)
            row['id'] = i
            if 'error' in row:
                errors += 1
                if row['kind'] != 'error':
                    print('unexpected error', i, row['kind'], row['error'], row['args'], file=sys.stderr)
            f.write(json.dumps(row, separators=(',', ':')) + '\n')
    print(runs, 'runs', errors, 'errors')


if __name__ == '__main__':
    main()
