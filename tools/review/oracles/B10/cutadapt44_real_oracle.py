#!/usr/bin/env python3
"""Real-binary oracle for AdapterTrimming / TrimReads against cutadapt 4.4 (R17-WP6, A23-7).

Runs the DISTRO package (apt: cutadapt 4.4-1build2, python3-dnaio 1.2.0) as `/usr/bin/python3.12 -I -m cutadapt` (the pip 5.2 copy under
python3.13 must not be picked up).  Generates option sets + reads, runs the real tool (-o, --info-file) and freezes options, reads and the
tool's output / info lines.  Nothing is downloaded or built.

Usage (python3 -I): cutadapt44_real_oracle.py adapters SEED N OUT.jsonl     single-end adapter cases (types, -e/-O/-n/--no-indels/-N/--match-read-wildcards/--action/--rc, linked)
                    cutadapt44_real_oracle.py quality SEED N OUT.jsonl      -q / --nextseq-trim / --poly-a / -m / --quality-base cases (single end)
"""
import json, random, subprocess, sys, tempfile, os

PY = '/usr/bin/python3.12'
IUPAC = 'RYSWKMBDHVN'


def rnd(rng, n, alpha='ACGT'):
    return ''.join(rng.choice(alpha) for _ in range(n))


def mutate(rng, s, rate):
    out = []
    for c in s:
        r = rng.random()
        if r < rate / 3: out.append(rng.choice('ACGT'))
        elif r < 2 * rate / 3: pass
        elif r < rate: out.append(c); out.append(rng.choice('ACGT'))
        else: out.append(c)
    return ''.join(out)


def version():
    return subprocess.run([PY, '-I', '-m', 'cutadapt', '--version'], capture_output=True, text=True).stdout.strip()


def run(args, reads, extra_in=None):
    with tempfile.TemporaryDirectory() as w:
        with open(f'{w}/in.fq', 'w') as f:
            for n, s, q in reads:
                f.write(f'@{n}\n{s}\n+\n{q}\n')
        cmd = [PY, '-I', '-m', 'cutadapt', '-j', '1', '--quiet', '-o', f'{w}/out.fq', '--info-file', f'{w}/info.txt'] + args + [f'{w}/in.fq']
        p = subprocess.run(cmd, capture_output=True, text=True)
        if p.returncode != 0:
            return {'error': (p.stderr.strip().splitlines() or ['?'])[-1]}
        out = {}
        lines = open(f'{w}/out.fq').read().split('\n')
        for i in range(0, len(lines) - 3, 4):
            nm = lines[i][1:]
            out[nm.split(' ')[0]] = (lines[i + 1], lines[i + 3], nm.endswith(' rc'))
        info = {}
        for l in open(f'{w}/info.txt').read().split('\n'):
            if not l: continue
            f = l.split('\t')
            info.setdefault(f[0].split(' ')[0], []).append(f)
        return {'out': out, 'info': info}


def adapter_variants(rng, ad):
    core = ''.join(c for c in ad if c in 'ACGTNRYSWKMBDHV')
    return core


def gen_adapters(seed, n, out):
    rng = random.Random(seed)
    ver = version()
    kinds = ['a', 'a', 'a', 'g', 'g', 'b', 'aX', 'a$', 'gX', 'g^', 'linkedA', 'linkedG', 'multi']
    cases = []
    while len(cases) < n:
        kind = rng.choice(kinds)
        L = rng.choice([5, 8, 10, 12, 15, 20, 25])
        base = rnd(rng, L)
        if rng.random() < 0.15:
            p = rng.randrange(L); base = base[:p] + rng.choice(IUPAC) + base[p + 1:]
        base2 = rnd(rng, rng.choice([6, 10, 14]))
        specs = []  # (flag, text)
        if kind == 'a': specs = [('-a', base)]
        elif kind == 'g': specs = [('-g', base)]
        elif kind == 'b': specs = [('-b', base)]
        elif kind == 'aX': specs = [('-a', base + 'X')]
        elif kind == 'a$': specs = [('-a', base + '$')]
        elif kind == 'gX': specs = [('-g', 'X' + base)]
        elif kind == 'g^': specs = [('-g', '^' + base)]
        elif kind == 'linkedA': specs = [('-a', rng.choice(['^', '']) + base + '...' + base2 + rng.choice(['', '$']))]
        elif kind == 'linkedG': specs = [('-g', rng.choice(['^', '']) + base + '...' + base2)]
        else:
            specs = [(rng.choice(['-a', '-g', '-b']), base), (rng.choice(['-a', '-g']), base2)]
        if rng.random() < 0.15 and kind in ('a', 'g', 'b'):
            sp = specs[0]; specs[0] = (sp[0], sp[1] + ';e=%s' % rng.choice(['0', '0.2', '1']))
        opts = {'errorRate': rng.choice([0.1, 0.1, 0.0, 0.05, 0.2, 0.3, 1.0, 2.0]),
                'minOverlap': rng.choice([3, 3, 1, 5, 8]), 'times': rng.choice([1, 1, 1, 2, 3]),
                'indels': rng.random() > 0.2, 'adapterWildcards': rng.random() > 0.15,
                'readWildcards': rng.random() < 0.15, 'action': rng.choice(['trim'] * 6 + ['retain', 'mask', 'lowercase', 'none']),
                'revcomp': rng.random() < 0.12}
        if opts['action'] == 'retain' and opts['times'] > 1: opts['times'] = 1
        args = []
        for fl, t in specs: args += [fl, t]
        args += ['-e', repr(opts['errorRate']) if opts['errorRate'] < 1 else str(int(opts['errorRate'])), '-O', str(opts['minOverlap']), '-n', str(opts['times']), '--action', opts['action']]
        if not opts['indels']: args.append('--no-indels')
        if not opts['adapterWildcards']: args.append('-N')
        if opts['readWildcards']: args.append('--match-read-wildcards')
        if opts['revcomp']: args.append('--revcomp')
        # reads
        advars = [t.replace('X', '').replace('^', '').replace('$', '').split(';')[0] for _, t in specs]
        pieces = []
        for ad in advars:
            pieces += ad.split('...')
        reads = []
        for i in range(12):
            insert = rnd(rng, rng.randrange(0, 45))
            def variant():
                ad = rng.choice(pieces)
                ad = ''.join(rng.choice('ACGT') if c in IUPAC else c for c in ad)
                r = rng.random()
                if r < 0.35: return ad
                if r < 0.55: return ad[:rng.randrange(1, len(ad) + 1)]
                if r < 0.7: return ad[rng.randrange(0, len(ad)):]
                if r < 0.9: return mutate(rng, ad, 0.12)
                return ''
            s = rnd(rng, rng.randrange(0, 4)) * (rng.random() < 0.4) + variant() + insert + variant() + rnd(rng, rng.randrange(0, 8)) * (rng.random() < 0.5)
            if rng.random() < 0.1 and s:
                p = rng.randrange(len(s)); s = s[:p] + rng.choice(['N'] + list(IUPAC)) + s[p + 1:]
            if rng.random() < 0.1:
                s = s.lower() if rng.random() < 0.5 else s[:len(s) // 2].lower() + s[len(s) // 2:]
            reads.append((f'r{i}', s, 'I' * len(s)))
        res = run(args, reads)
        row = {'kind': kind, 'args': args, 'specs': [{'flag': f, 'text': t} for f, t in specs], 'options': opts, 'binary': 'cutadapt ' + ver,
               'reads': [{'name': nm, 'seq': s} for nm, s, _ in reads]}
        if 'error' in res:
            row['error'] = res['error']
        else:
            row['expected'] = []
            for nm, s, _ in reads:
                o = res['out'].get(nm) or res['out'].get(nm + ' rc')
                row['expected'].append({'name': nm, 'kept': o is not None, 'seq': o[0] if o else None, 'rc': bool(o and o[2]),
                                        'info': [f[1:4] + [f[7]] if len(f) > 4 else f[1:] for f in res['info'].get(nm, [])]})
        cases.append(row)
    with open(out, 'w') as fo:
        for c in cases: fo.write(json.dumps(c) + '\n')
    errs = sum(1 for c in cases if 'error' in c)
    print(f'{len(cases)} cases, {errs} rejected, {ver}')


def gen_quality(seed, n, out):
    rng = random.Random(seed)
    ver = version()
    cases = []
    while len(cases) < n:
        opts = {'qFront': rng.choice([0, 0, 0, 5, 10, 20]), 'qBack': rng.choice([0, 10, 20, 30, 35]), 'nextseq': rng.choice([None, None, None, 10, 20, 25]),
                'polyA': rng.random() < 0.3, 'minLength': rng.choice([0, 0, 5, 20, 30]), 'base': rng.choice([33, 33, 33, 64]), }
        args = []
        if opts['qFront'] or opts['qBack']:
            args += ['-q', f"{opts['qFront']},{opts['qBack']}"] if opts['qFront'] else ['-q', str(opts['qBack'])]
        if opts['nextseq'] is not None: args += ['--nextseq-trim', str(opts['nextseq'])]
        if opts['polyA']: args.append('--poly-a')
        if opts['minLength']: args += ['-m', str(opts['minLength'])]
        if opts['base'] != 33: args += ['--quality-base', str(opts['base'])]
        reads = []
        for i in range(25):
            L = rng.randrange(1, 90)
            s = ''.join(rng.choice('ACGT') if rng.random() > 0.03 else 'N' for _ in range(L))
            if rng.random() < 0.3: s = s[:L // 2] + 'A' * rng.randrange(0, 25) + (rng.choice(['', 'C', 'GA']) if rng.random() < 0.3 else '')
            if rng.random() < 0.2: s = s + 'G' * rng.randrange(1, 25)
            if rng.random() < 0.15: s = 'T' * rng.randrange(0, 10) + s
            if rng.random() < 0.1: s = s.lower()
            L = len(s)
            prof = rng.choice(['flat', 'decay', 'dip', 'noisy', 'highG'])
            q = []
            for j in range(L):
                if prof == 'flat': v = rng.choice([30, 35, 38, 40])
                elif prof == 'decay': v = max(2, int(40 - 40 * (j / max(L, 1)) ** 2 * rng.uniform(0.8, 1.4)))
                elif prof == 'dip': v = rng.choice([35, 40]) if not (L * 0.5 < j < L * 0.6) else rng.choice([2, 5, 10])
                elif prof == 'highG': v = 37 if (s[j] in 'Gg' and j > L // 2) else rng.choice([8, 12, 25, 36])
                else: v = rng.randint(2, 40)
                q.append(v)
            reads.append((f'r{i}', s, ''.join(chr(opts['base'] + v) for v in q)))
        res = run(args, reads)
        row = {'args': args, 'options': opts, 'binary': 'cutadapt ' + ver,
               'reads': [{'name': nm, 'seq': s, 'qual': q} for nm, s, q in reads]}
        if 'error' in res:
            row['error'] = res['error']
        else:
            row['expected'] = [{'name': nm, 'kept': nm in res['out'], 'seq': res['out'][nm][0] if nm in res['out'] else None,
                                'qual': res['out'][nm][1] if nm in res['out'] else None} for nm, _, _ in reads]
        cases.append(row)
    with open(out, 'w') as fo:
        for c in cases: fo.write(json.dumps(c) + '\n')
    print(f'{len(cases)} cases, {sum(1 for c in cases if "error" in c)} rejected, {ver}')


if __name__ == '__main__':
    mode, seed, n, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    {'adapters': gen_adapters, 'quality': gen_quality}[mode](seed, n, out)
