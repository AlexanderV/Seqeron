#!/usr/bin/env python3
"""Real-binary oracle for cutadapt's statistics report (--report full|minimal, --json), --rename, -x/-y, --poly-a and --revcomp in the pipeline
(`SequenceAssembler.RunCutadaptPipeline`, B10 R26b, F2451-F2453): the DISTRO package cutadapt 4.4 (`/usr/bin/python3.12 -I -m cutadapt`), nothing downloaded or built.
The C# test runs the rows with Cutadapt44Scoring, Cutadapt44Index and Cutadapt44PolyA (the 4.4 behaviours of the port; the port's reference version is 5.2).

Each row: command-line tokens, adapter FASTA files, input reads, every written file, the report text from "=== Summary ===" (or the two minimal lines), the
statistics keys of --json, or the error.

Usage (python3 -I): cutadapt44_report_oracle.py SEED RUNS OUT.jsonl"""
import json, os, random, subprocess, sys, tempfile

PY = '/usr/bin/python3.12'
A1 = 'AGATCGGAAGAGCACACGTC'
A2 = 'AGATCGGAAGAGCGTCGTGT'
RC = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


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


def adapter(rng, paired_flag):
    """one -a/-g/-b specification and a generator of a read containing it (not ;rightmost: cutadapt 4.4 ignores it)"""
    core = rnd(rng, rng.choice([6, 8, 10, 13, 20]))
    kind = rng.choice(['back', 'back', 'back', 'front', 'front', 'anywhere', 'anchor5', 'anchor3', 'nonint5', 'nonint3', 'linked', 'wild'])
    name = f'n{rng.randrange(1000)}=' if rng.random() < 0.4 else ''
    params = ''
    if rng.random() < 0.15: params += rng.choice([';noindels', ';e=0.2', ';o=5', ';e=0.25'])
    other = rnd(rng, 8)
    if kind == 'back': flag, spec, shape = 'a', core, 'tail'
    elif kind == 'front': flag, spec, shape = 'g', core, 'head'
    elif kind == 'anywhere': flag, spec, shape = 'b', core, 'any'
    elif kind == 'anchor5': flag, spec, shape, params = 'g', '^' + core, 'head0', params.replace(';o=5', '')
    elif kind == 'anchor3': flag, spec, shape, params = 'a', core + '$', 'tail0', params.replace(';o=5', '')
    elif kind == 'nonint5': flag, spec, shape = 'g', 'X' + core, 'head0'
    elif kind == 'nonint3': flag, spec, shape = 'a', core + 'X', 'tail0'
    elif kind == 'linked':
        flag, shape = rng.choice(['a', 'g']), 'linked'
        spec = rng.choice(['', '^']) + core + '...' + other
    else:
        flag, shape = 'a', 'tail'
        core = core[:2] + 'NN' + core[4:]
        spec = core
    opt = '-' + (flag.upper() if paired_flag else flag)

    def make(body):
        c = core.replace('N', rng.choice('ACGT'))
        c = mutate(rng, c, rng.choice([0, 0, 0, 0, 1, 1, 2, 3]))
        if rng.random() < 0.25 and shape in ('tail', 'head', 'any'):
            cut = rng.randint(1, max(1, len(c) - 3))
            partial_tail, partial_head = c[:cut], c[cut:]
        else:
            partial_tail, partial_head = c, c
        if shape == 'tail':
            return body + partial_tail + (rnd(rng, rng.randint(1, 8)) if partial_tail == c and rng.random() < 0.5 else '')
        if shape == 'tail0': return body + c
        if shape == 'head': return (rnd(rng, rng.randint(1, 6)) if rng.random() < 0.3 else '') + partial_head + body
        if shape == 'head0': return c + body
        if shape == 'any': return rng.choice([partial_head + body, body + partial_tail, body[:5] + c + body[5:]])
        return c + body + (mutate(rng, other, rng.choice([0, 1])) + rnd(rng, rng.choice([0, 4])) if rng.random() < 0.8 else '')
    return opt, name + spec + params, make


TEMPLATES = ['{id}_{adapter_name} {comment}', '{header} a={adapter_name};m={match_sequence}', '{id} {cut_prefix}|{cut_suffix}', '{id}\\t{rc}:{adapter_name}',
             '{header}', 'x{id}y {id}', '{id} {match_sequence}', 'pre_{header}']
PAIRED_TEMPLATES = ['{id}_{r1.cut_prefix}_{r2.cut_prefix} {comment}', '{id} {rn} {adapter_name} {r1.adapter_name} {r2.match_sequence}', '{id} {r1.match_sequence}|{match_sequence} {r2.comment}',
                    '{header}', '{id}:{r2.adapter_name} {r1.header}', '{id} {r1.cut_suffix}{r2.cut_suffix}']


def case(rng, idx):
    kind = ['plain', 'rename', 'affix', 'polya', 'filters', 'revcomp', 'demux', 'report', 'anchored'][idx % 9]
    paired = rng.random() < (0.0 if kind == 'revcomp' else 0.4)
    fastq = rng.random() < 0.85
    files, args, makers1, makers2 = {}, [], [], []
    n1 = rng.choice([1, 1, 2, 3])
    if kind == 'anchored':
        n1 = rng.choice([6, 7, 9])
    for _ in range(n1):
        if kind == 'anchored':
            core = rnd(rng, rng.choice([8, 10]))
            five = idx % 2 == 0
            opt = '-g' if five else '-a'
            args += [opt, '^' + core if five else core + '$']
            makers1.append(lambda body, c=core, f=five: (mutate(rng, c, rng.choice([0, 0, 1])) + body) if f else body + mutate(rng, c, rng.choice([0, 0, 1])))
        else:
            o, spec, make = adapter(rng, False)
            args += [o, spec]
            makers1.append(make)
    pair_adapters = paired and kind == 'plain' and rng.random() < 0.25
    if paired and (pair_adapters or rng.random() < 0.6):
        for _ in range(n1 if pair_adapters else rng.choice([1, 2])):
            o, spec, make = adapter(rng, True)
            args += [o, spec]
            makers2.append(make)
    linked = any('...' in a for a in args)
    if pair_adapters:
        args += ['--pair-adapters']
    if rng.random() < 0.3: args += ['-e', rng.choice(['0.1', '0.15', '0.2', '0.25', '0', '1'])]
    if rng.random() < 0.1: args += ['--no-indels']
    if rng.random() < 0.1: args += ['-O', str(rng.choice([1, 4, 6]))]
    times2 = rng.random() < 0.15 and not pair_adapters
    if times2: args += ['--times', '2']
    if rng.random() < 0.15: args += ['--action', 'mask' if times2 else rng.choice(['mask', 'lowercase', 'none', 'retain', 'trim'])]
    if rng.random() < 0.25 or kind == 'rename':
        args += ['-u', str(rng.choice([1, 3, -2]))]
        if rng.random() < 0.4: args += ['-u', str(rng.choice([-1, -3]) if int(args[-1]) > 0 else rng.choice([1, 2]))]
    if paired and rng.random() < 0.2: args += ['-U', str(rng.choice([2, -2]))]
    if fastq and rng.random() < 0.25: args += ['-q', rng.choice(['10', '15,15', '0', '20'])]
    if fastq and paired and rng.random() < 0.1: args += ['-Q', rng.choice(['10', '25'])]
    if fastq and rng.random() < 0.08: args += ['--nextseq-trim', '20']
    if kind == 'polya' or rng.random() < 0.08: args += ['--poly-a']
    if rng.random() < 0.1: args += ['-l', str(rng.choice([20, 40, -15]))]
    if rng.random() < 0.1: args += ['--trim-n']
    if kind == 'revcomp' and not pair_adapters: args += ['--revcomp']
    if kind == 'rename':
        args += ['--rename', rng.choice(PAIRED_TEMPLATES if paired else TEMPLATES)]
    if kind == 'affix' or (kind == 'revcomp' and rng.random() < 0.3):
        if '--rename' not in args:
            if rng.random() < 0.8: args += ['-x', rng.choice(['p_', '{name}/', 'S {name} '])]
            if rng.random() < 0.8: args += ['-y', rng.choice([' {name}', '_s', ';{name};{name}'])]
    if kind == 'filters' or rng.random() < 0.15:
        if rng.random() < 0.7: args += ['-m', rng.choice(['1', '15', '30', '10:20' if paired else '12'])]
        if rng.random() < 0.6: args += ['-M', rng.choice(['40', '60', '25'])]
        if rng.random() < 0.5: args += ['--max-n', rng.choice(['0', '2', '0.05'])]
        if fastq and rng.random() < 0.4: args += ['--max-ee', rng.choice(['0.1', '1', '3'])]
    if paired and rng.random() < 0.15: args += ['--pair-filter', rng.choice(['any', 'both', 'first'])]

    demux = kind == 'demux'
    if demux and paired and makers2 and rng.random() < 0.3 and not pair_adapters:
        args += ['-o', '{name1}-{name2}.1.fq', '-p', '{name1}-{name2}.2.fq']
    elif demux:
        args += ['-o', 'd_{name}.1.fq'] + (['-p', 'd_{name}.2.fq'] if paired else [])
    else:
        args += ['-o', 'out.1.fq'] + (['-p', 'out.2.fq'] if paired else [])
    r = rng.random()
    if r < 0.12: args += ['--discard-untrimmed']
    elif r < 0.2 and not demux: args += ['--discard-trimmed']
    elif r < 0.28 and not demux: args += ['--untrimmed-output', 'un.1.fq'] + (['--untrimmed-paired-output', 'un.2.fq'] if paired else [])
    info = (kind in ('rename', 'affix', 'revcomp') and rng.random() < 0.7) or rng.random() < 0.15
    if info: args += ['--info-file', 'info.tsv']
    if rng.random() < 0.08: args += ['--gc-content', rng.choice(['30', '70', '45.5'])]
    minimal = kind == 'report' and rng.random() < 0.3
    if minimal: args += ['--report', 'minimal']

    many = kind in ('report', 'anchored') and rng.random() < 0.6
    count = rng.choice([60, 120]) if many else rng.choice([3, 10, 25])
    bias = rng.choice('ACGT') if rng.random() < 0.4 else None
    r1, r2 = [], []
    for i in range(count):
        def one(makers):
            body = rnd(rng, rng.choice([0, 5, 12, 25, 40, 55]))
            if bias and rng.random() < 0.95: body += bias
            s = rng.choice(makers)(body) if makers and rng.random() < 0.85 else body
            if makers and times2 and rng.random() < 0.4: s = rng.choice(makers)(s)
            if 'polya' == kind or rng.random() < 0.05:
                tail = ''.join('A' if rng.random() < 0.9 else rng.choice('CGT') for _ in range(rng.choice([0, 1, 2, 3, 4, 8, 15])))
                s = s + tail
                if rng.random() < 0.4: s = 'T' * rng.choice([1, 2, 3, 6, 10]) + s
            if rng.random() < 0.05: s = 'NN' + s + 'N'
            if kind == 'revcomp' and rng.random() < 0.5: s = s[::-1].translate(RC)
            if rng.random() < 0.04: s = s.lower()
            return s

        def qual(s):
            return ''.join(chr(33 + (rng.randint(2, 41) if rng.random() < 0.25 else 38)) for _ in s) if fastq else None
        base = f'r{i}'
        comment = rng.choice(['', ' 1:N:0:AC', ' x  y', '\tz', '  lead'])
        s1 = one(makers1)
        sfx = paired and rng.random() < 0.3
        r1.append([base + ('/1' if sfx else '') + comment, s1, qual(s1)])
        if paired:
            s2 = one(makers2) if makers2 else rnd(rng, rng.randint(0, 30)) + (A2[:rng.randint(3, 20)] if rng.random() < 0.3 else '')
            r2.append([base + ('/2' if sfx else '') + rng.choice(['', ' 2:N:0:AC', comment]), s2, qual(s2)])
    if paired and rng.random() < 0.03:
        r2[-1][0] = 'other' + r2[-1][0]
    return dict(kind=kind, args=args, files=files, paired=paired, fastq=fastq, r1=r1, r2=r2 if paired else None)


def records(data):
    L = data.split('\n')
    if not data:
        return []
    if data[0] == '@':
        return [[L[i][1:], L[i + 1], L[i + 3]] for i in range(0, len(L) - 3, 4)]
    return [[L[i][1:], L[i + 1], None] for i in range(0, len(L) - 1, 2)]


def run(row, extra_command=None):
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
        report = not ('--discard-untrimmed' in args and any('{name1}' in a for a in args))
        before = set(os.listdir(w))
        command = extra_command or [PY, '-I', '-m', 'cutadapt']
        p = subprocess.run([*command, '-j', '1', *(['--json', 'rep.json'] if report else []), *args, *inputs], cwd=w, capture_output=True, text=True)
        if p.returncode != 0:
            row['error'] = (p.stderr.strip().splitlines() or ['?'])[-1]
            lines = [l for l in p.stderr.splitlines() if 'ERROR' in l or 'Error' in l]
            row['error'] = lines[-1] if lines else row['error']
            return
        out = {}
        for name in sorted(set(os.listdir(w)) - before - {'rep.json'}):
            data = open(f'{w}/{name}', errors='strict').read()
            if name == 'info.tsv':
                row['info'] = data
                continue
            out[name] = records(data)
        row['out'] = out
        text = p.stdout
        if '--report' in args:
            row['minimal'] = text[text.index('status\t'):].rstrip('\n')
        else:
            row['report'] = text[text.index('=== Summary ==='):].rstrip() if '=== Summary ===' in text else text.rstrip().splitlines()[-1]
        row['ambiguous'] = 'cannot be assigned uniquely' in p.stderr
        if not report:
            return
        d = json.load(open(f'{w}/rep.json'))
        row['json'] = {k: d[k] for k in ('read_counts', 'basepair_counts', 'adapters_read1', 'adapters_read2') if k in d}


def main():
    seed, runs, path = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    errors = {}
    with open(path, 'w') as f:
        for i in range(runs):
            row = case(rng, i)
            run(row)
            row['id'] = i
            if 'error' in row:
                errors[row['error'][-90:]] = errors.get(row['error'][-90:], 0) + 1
            f.write(json.dumps(row, separators=(',', ':')) + '\n')
    print(runs, 'runs, errors:', errors)


if __name__ == '__main__':
    main()
