#!/usr/bin/env python3
"""Real-binary oracle for Velvet's binary sequence store (`velveth -create_binary`, `CnyUnifiedSeq` + `.names`; B10 R25b, F2360-F2364): apt velvet 1.2.10+dfsg1-8
(the banner prints 1.2.09); samtools only converts the SAM text into the BAM velveth reads. Nothing downloaded or built.

Each row: the velveth command line, the input files (base64), the bytes of CnyUnifiedSeq (time stamp set to 0) and the .names text, the text `Sequences` file of the same
command without -create_binary, and whether velvetg gives the same contigs.fa / stats.txt / LastGraph / UnusedReads.fa on both directories (and Roadmaps of velveth).

Usage (python3 -I): velvet_binary_real_oracle.py SEED CASES OUT.jsonl"""
import base64, bz2, gzip, json, os, random, subprocess, sys, tempfile


def rc(s): return s[::-1].translate(str.maketrans('ACGTacgtN', 'TGCAtgcaN'))


def rnd(rng, n): return ''.join(rng.choice('ACGT') for _ in range(n))


def noisy(rng, s):
    s = list(s)
    for i in range(len(s)):
        r = rng.random()
        if r < 0.005: s[i] = rng.choice('ACGT')
        elif r < 0.008: s[i] = 'N'
        elif r < 0.010: s[i] = rng.choice('RYxn.-')
        elif r < 0.02: s[i] = s[i].lower()
    return ''.join(s)


def length(rng, kind):
    if kind == 'edge': return rng.choice([0, 1, 3, 4, 5, 20, 21, 22, 59, 60, 61, 125, 126, 127, 128, 129, 130, 131, 132, 200, 255, 256, 300])
    if kind == 'long': return rng.randint(100, 2500)
    return rng.choice([rng.randint(36, 110), rng.randint(36, 110), rng.randint(120, 140)])


def records(rng, genome, n, kind, fmt):
    out = []
    for i in range(n):
        L = min(length(rng, kind), len(genome))
        p = rng.randrange(0, len(genome) - L + 1)
        s = noisy(rng, genome[p:p + L])
        if rng.random() < 0.5: s = rc(s)
        if fmt.startswith('raw'):
            out.append((None, s))
        else:
            out.append((f'read{i}' + rng.choice(['', '/1', ' descr', '\tz', ':a:b']), s))
    return out


def encode(rng, recs, fmt):
    base = fmt.split('.')[0]
    if base == 'fasta':
        t = ''.join(f'>{n}\n' + ('\n'.join(s[i:i + 70] for i in range(0, len(s), 70)) + '\n' if s else '\n') for n, s in recs)
    elif base == 'fastq':
        t = ''.join(f'@{n}\n{s}\n+\n{"I" * len(s)}\n' for n, s in recs)
    elif base == 'raw':
        t = ''.join(s + '\n' for _, s in recs)
    else:
        t = ''.join(f'>{n}\n{s}\n' for n, s in recs)
    b = t.encode()
    if fmt.endswith('.gz') or fmt == 'auto.gz': return gzip.compress(b, mtime=0)
    if fmt == 'auto.bz2': return bz2.compress(b)
    return b


FLAG = {0: '-short', 1: '-shortPaired', 2: '-short2', 3: '-shortPaired2', 4: '-long', 5: '-longPaired', 6: '-reference'}


def files_case(rng, ci, td):
    big = ci % 37 == 5
    kind = rng.choice(['normal', 'normal', 'edge', 'long'])
    genome = rnd(rng, rng.randint(400, 2500) if not big else 4000)
    files, cmd = [], []
    nfiles = rng.choice([1, 1, 2, 2, 3])
    cats = [rng.choice([0, 1, 2, 3, 4, 5]) for _ in range(nfiles)]
    if rng.random() < 0.3: cats = [6] + cats
    for fi, cat in enumerate(cats):
        fmt = rng.choice(['fasta', 'fasta', 'fastq', 'raw', 'fasta.gz', 'fastq.gz', 'raw.gz', 'auto.gz', 'auto.bz2', 'auto'])
        if cat == 6:
            fmt = rng.choice(['fasta', 'fasta.gz'])
            recs = [(f'chr{j}', rnd(rng, rng.randint(0, 30)) + 'N' * rng.choice([0, 0, 1, 7]) + noisy(rng, genome[j * 100:j * 100 + rng.randint(30, 600)]) + 'N' * rng.choice([0, 0, 3]))
                    for j in range(rng.randint(1, 3))]
        else:
            n = rng.randint(1, 30) if not big else 1200
            if cat % 2 == 1: n = 2 * max(1, n // 2) if rng.random() < 0.85 else n
            recs = records(rng, genome, n, kind, fmt)
        sep = cat in (1, 3, 5) and not fmt.startswith('raw') and len(recs) % 2 == 0 and rng.random() < 0.35
        ext = fmt.replace('.', '_')
        flag = '-fmtAuto' if fmt.startswith('auto') else '-' + fmt
        if sep:
            left, right = recs[0::2], recs[1::2]
            a, b = encode(rng, left, fmt), encode(rng, right, fmt)
            open(f'{td}/f{fi}a.{ext}', 'wb').write(a); open(f'{td}/f{fi}b.{ext}', 'wb').write(b)
            cmd += [FLAG[cat], flag, '-separate', f'f{fi}a.{ext}', f'f{fi}b.{ext}', '-interleaved']
            files.append(dict(category=cat, format=fmt, content=base64.b64encode(a).decode(), mate=base64.b64encode(b).decode()))
        else:
            a = encode(rng, recs, fmt)
            open(f'{td}/f{fi}.{ext}', 'wb').write(a)
            cmd += [FLAG[cat], flag, f'f{fi}.{ext}']
            files.append(dict(category=cat, format=fmt, content=base64.b64encode(a).decode()))
    return dict(kind='files', files=files), cmd


def sam_case(rng, ci, td, fmt):
    genome = rnd(rng, 1500)
    refs = [('chr1', genome[:700]), ('chr2', genome[700:])]
    ref = ''.join(f'>{n}\n{s}\n' for n, s in refs).encode()
    open(f'{td}/ref.fa', 'wb').write(ref)
    paired = rng.random() < 0.5
    lines = ['@HD\tVN:1.6\tSO:unsorted'] + [f'@SQ\tSN:{n}\tLN:{len(s)}' for n, s in refs]
    for q in range(rng.randint(3, 40)):
        parts = 2 if paired and rng.random() < 0.85 else 1
        for j in range(parts):
            ri = rng.randrange(2)
            L = min(rng.choice([rng.randint(20, 100), 127, 128, 150]), len(refs[ri][1]) - 1)
            p = rng.randrange(0, len(refs[ri][1]) - L)
            s = noisy(rng, refs[ri][1][p:p + L]).upper().replace('.', 'N').replace('-', 'N').replace('X', 'N')
            flag = (16 if rng.random() < 0.5 else 0) | ((0x41 if j == 0 else 0x81) if parts == 2 else 0)
            cig = rng.choice([f'{L}M', f'{L}M', f'5S{L - 5}M', f'10M2I{L - 12}M', f'10M3D{L - 10}M', f'7M{L - 7}M'])
            if rng.random() < 0.08:
                lines.append(f'q{q}\t{flag | 4}\t*\t0\t0\t*\t*\t0\t0\t{s}\t*')
            else:
                lines.append(f'q{q}\t{flag}\t{refs[ri][0]}\t{p + 1}\t60\t{cig}\t*\t0\t0\t{s}\t*')
                if rng.random() < 0.1:
                    lines.append(f'q{q}\t{flag}\t{refs[ri][0]}\t{max(1, p - 3)}\t60\t{L}M\t*\t0\t0\t{s}\t*')
    sam = ('\n'.join(lines) + '\n').encode()
    open(f'{td}/x.sam', 'wb').write(sam)
    row = dict(kind=fmt, files=[dict(category=6, format='fasta', content=base64.b64encode(ref).decode())], paired=paired)
    name = 'x.sam'
    if fmt == 'bam':
        bam = subprocess.run(['samtools', 'view', '-b', f'{td}/x.sam'], capture_output=True, check=True).stdout
        open(f'{td}/x.bam', 'wb').write(bam)
        name = 'x.bam'
        row['bam'] = base64.b64encode(bam).decode()
    row['sam'] = lines
    return row, ['-reference', '-fasta', 'ref.fa', '-shortPaired' if paired else '-short', '-' + fmt, name]


def run(cmd, cwd):
    p = subprocess.run(cmd, cwd=cwd, capture_output=True)
    return p.returncode, (p.stdout + p.stderr).decode(errors='replace')


def read(path):
    return open(path, 'rb').read() if os.path.exists(path) else None


def main():
    seed, ncases, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'velvet'], capture_output=True, text=True).stdout
    rows = []
    for ci in range(ncases):
        rng = random.Random(seed * 1000 + ci)
        with tempfile.TemporaryDirectory() as td:
            row, inputs = sam_case(rng, ci, td, 'bam' if ci % 12 == 3 else 'sam') if ci % 6 == 3 else files_case(rng, ci, td)
            k = rng.choice([15, 21, 31])
            strand = rng.random() < 0.15
            if strand: inputs.append('-strand_specific')
            e1, log1 = run(['velveth', 'txt', str(k), *inputs], td)
            e2, log2 = run(['velveth', 'bin', str(k), *inputs, '-create_binary'], td)
            row.update(case=ci, velvet=ver, k=k, strand=strand, command=inputs, exit_text=e1, exit_binary=e2)
            seqs = read(f'{td}/txt/Sequences')
            data = read(f'{td}/bin/CnyUnifiedSeq')
            row['sequences'] = None if seqs is None else seqs.decode('latin-1')
            if data is not None and len(data) >= 72:
                data = data[:24] + bytes(8) + data[32:]
            row['binary'] = None if data is None else base64.b64encode(data).decode()
            names = read(f'{td}/bin/CnyUnifiedSeq.names')
            row['names'] = None if names is None else names.decode('latin-1')
            if e1 == 0 and e2 == 0:
                row['same_roadmaps'] = read(f'{td}/txt/Roadmaps') == read(f'{td}/bin/Roadmaps')
                args = ['-read_trkg', 'yes', '-unused_reads', 'yes']
                if rng.random() < 0.5: args += ['-exp_cov', 'auto']
                g1, _ = run(['velvetg', 'txt', *args], td)
                g2, glog = run(['velvetg', 'bin', *args], td)
                row['velvetg'] = dict(args=args, exit_text=g1, exit_binary=g2, binary_log=glog[-400:] if g2 else '')
                if g1 == 0 and g2 == 0:
                    row['velvetg'].update({f: read(f'{td}/txt/{f}') == read(f'{td}/bin/{f}') for f in ('contigs.fa', 'stats.txt', 'LastGraph', 'UnusedReads.fa')})
            else:
                row['log'] = (log1 if e1 else log2)[-400:]
        rows.append(row)
    with open(out, 'w') as f:
        for r in rows: f.write(json.dumps(r, separators=(',', ':')) + '\n')
    ok = [r for r in rows if r['exit_text'] == 0 and r['exit_binary'] == 0]
    print(len(rows), 'rows; both velveth ok:', len(ok), '; exit differs:', sum(r['exit_text'] != r['exit_binary'] for r in rows), '; roadmaps equal:', sum(r['same_roadmaps'] for r in ok))
    for key in ('contigs.fa', 'stats.txt', 'LastGraph', 'UnusedReads.fa'):
        print(key, sum(1 for r in ok if r['velvetg'].get(key) is True), 'equal,', sum(1 for r in ok if r['velvetg'].get(key) is False), 'differ')
    print('velvetg exit differs:', sum(r['velvetg']['exit_text'] != r['velvetg']['exit_binary'] for r in ok))


if __name__ == '__main__':
    main()
