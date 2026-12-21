#!/usr/bin/env python3
"""Real-binary oracle for the cutadapt paired-end pipeline (`SequenceAssembler.RunCutadaptPipeline`, R19d, F1365, F1700-F1729): the DISTRO package cutadapt 4.4
(`/usr/bin/python3.12 -I -m cutadapt`, apt cutadapt 4.4-1build2 with python3-dnaio 1.2.0), nothing downloaded or built.

Each row = one cutadapt run on ~25 read pairs: the options, the pairs, the output records (-o/-p, or one interleaved file with --interleaved) and the counts of the
`--json` report (read_counts.filtered.*, read1/read2_with_adapter, output).  Features (>= 200 pairs each): -A, -G, -B, --pair-filter, --pair-adapters, --interleaved,
-M, --max-n, --discard-trimmed / --discard-untrimmed, and the combined pipeline (-u/-U, --nextseq-trim, -q/-Q, -a/-A, -l, --trim-n, -m, -M, --max-n).
Usage (python3 -I): cutadapt44_paired_oracle.py SEED PAIRS_PER_RUN OUT.jsonl"""
import json, os, random, subprocess, sys, tempfile

PY = '/usr/bin/python3.12'
A1 = 'AGATCGGAAGAGCACACGTC'   # 3' adapter read 1
A2 = 'AGATCGGAAGAGCGTCGTGT'   # 3' adapter read 2
G1 = 'GGTACCTAGCTTAAC'       # 5' adapter read 1
G2 = 'CCATGGTCAGAATTG'       # 5' adapter read 2
B2 = 'TTGACCGTAACCGGA'       # -B adapter
RC = str.maketrans('ACGTN', 'TGCAN')


def rc(s): return s.translate(RC)[::-1]


def rnd(rng, n, alpha='ACGT'): return ''.join(rng.choice(alpha) for _ in range(n))


def mutate(rng, s, rate):
    o = []
    for c in s:
        r = rng.random()
        if r < rate / 3: o.append(rng.choice('ACGT'))
        elif r < 2 * rate / 3: pass
        elif r < rate: o.append(c); o.append(rng.choice('ACGT'))
        else: o.append(c)
    return ''.join(o)


def quals(rng, n, kind):
    if kind == 0: return ''.join(chr(33 + rng.choice([30, 35, 38, 40])) for _ in range(n))
    if kind == 1: return ''.join(chr(33 + max(2, 40 - int(i * rng.uniform(0.1, 0.9)))) for i in range(n))
    if kind == 2: return ''.join(chr(33 + rng.randint(2, 40)) for _ in range(n))
    return ''.join(chr(33 + (rng.randint(2, 12) if rng.random() < 0.15 else 38)) for _ in range(n))


def make_pairs(rng, n, ads):
    """ads: dict with optional a1/a2 (3'), g1/g2 (5'), b2 (anywhere) adapter sequences appended / prepended to the inserts with probability."""
    pairs = []
    for i in range(n):
        ins = rnd(rng, rng.choice([0, 3, 8, 15, 22, 30, 40, 55]) if rng.random() < 0.6 else rng.randint(1, 70))
        if rng.random() < 0.12: ins = ins[:rng.randint(0, len(ins))] + 'N' * rng.randint(1, 6) + ins[len(ins) // 2:]
        s1, s2 = ins, rc(ins)
        if 'a1' in ads and rng.random() < 0.6: s1 += mutate(rng, ads['a1'][:rng.randint(4, len(ads['a1']))], rng.choice([0, 0, 0.1]))
        if 'a2' in ads and rng.random() < 0.6: s2 += mutate(rng, ads['a2'][:rng.randint(4, len(ads['a2']))], rng.choice([0, 0, 0.1]))
        if 'g1' in ads and rng.random() < 0.5: s1 = mutate(rng, ads['g1'][-rng.randint(4, len(ads['g1'])):], rng.choice([0, 0, 0.1])) + s1
        if 'g2' in ads and rng.random() < 0.5: s2 = mutate(rng, ads['g2'][-rng.randint(4, len(ads['g2'])):], rng.choice([0, 0, 0.1])) + s2
        if 'b2' in ads and rng.random() < 0.5:
            b = ads['b2']
            s2 = (b[:rng.randint(4, len(b))] + s2) if rng.random() < 0.5 else (s2 + b[:rng.randint(4, len(b))])
        if rng.random() < 0.3: s1 += rnd(rng, rng.randint(1, 12))
        if rng.random() < 0.3: s2 += rnd(rng, rng.randint(1, 12))
        if rng.random() < 0.08: s1 = s1.replace('A', 'N', rng.randint(1, 3))
        if rng.random() < 0.08: s2 = s2.replace('C', 'N', rng.randint(1, 3))
        k = rng.randrange(4)
        name = f'p{i}'
        comment = rng.choice(['', ' 1:N:0:ATCACG', ' x'])
        pairs.append(((name + '/1' + comment, s1, quals(rng, len(s1), k)), (name + '/2' + comment.replace('1:N', '2:N'), s2, quals(rng, len(s2), rng.randrange(4)))))
    return pairs


def run(args, pairs, interleaved=False):
    with tempfile.TemporaryDirectory() as w:
        def wr(path, recs):
            with open(path, 'w') as f:
                for n, s, q in recs: f.write(f'@{n}\n{s}\n+\n{q}\n')
        if interleaved:
            wr(f'{w}/in.fq', [r for p in pairs for r in p])
            cmd = [PY, '-I', '-m', 'cutadapt', '-j', '1', '--quiet', '--interleaved', '--json', f'{w}/rep.json', '-o', f'{w}/out.fq', *args, f'{w}/in.fq']
        else:
            wr(f'{w}/in1.fq', [p[0] for p in pairs]); wr(f'{w}/in2.fq', [p[1] for p in pairs])
            cmd = [PY, '-I', '-m', 'cutadapt', '-j', '1', '--quiet', '--json', f'{w}/rep.json', '-o', f'{w}/o1.fq', '-p', f'{w}/o2.fq', *args, f'{w}/in1.fq', f'{w}/in2.fq']
        p = subprocess.run(cmd, capture_output=True, text=True)
        if p.returncode != 0: return {'error': (p.stderr.strip().splitlines() or ['?'])[-1]}
        def rd(path):
            L = open(path).read().split('\n'); return [(L[i][1:], L[i + 1], L[i + 3]) for i in range(0, len(L) - 3, 4)]
        rep = json.load(open(f'{w}/rep.json'))
        rcn = rep['read_counts']
        counts = {'input': rcn['input'], 'output': rcn['output'], 'with1': rcn.get('read1_with_adapter') or 0, 'with2': rcn.get('read2_with_adapter') or 0}
        for k, v in rcn['filtered'].items(): counts[k] = v or 0
        if interleaved:
            recs = rd(f'{w}/out.fq'); out1, out2 = recs[0::2], recs[1::2]
        else:
            out1, out2 = rd(f'{w}/o1.fq'), rd(f'{w}/o2.fq')
        return {'out1': out1, 'out2': out2, 'counts': counts}


def adapters(a):  # option-string helpers
    return a


FEATURES = {
    # -A: 3' adapter on read 2
    'A': (dict(a1=A1, a2=A2), [
        ['-A', A2], ['-A', A2, '-e', '0.2'], ['-A', A2, '-O', '8'], ['-a', A1, '-A', A2], ['-a', A1, '-A', A2, '--times', '2'],
        ['-A', A2 + 'X'], ['-A', A2[:12] + '$'], ['-A', A2 + ';e=0.05'], ['-A', A2, '--no-indels'], ['-A', A2, '-N'], ['-A', A2, '--match-read-wildcards'],
        ['-A', A2, '--action=mask'], ['-A', A2, '--action=lowercase'], ['-A', A2, '--action=retain'], ['-A', A2, '--action=none'],
        ['-a', A1, '-A', A2, '-m', '15'], ['-A', A2, '-A', 'GGGG', '-O', '4'], ['-A', 'name=' + A2 + ';o=6'], ['-A', A2, '-e', '2'], ['-a', A1, '-A', A2, '-e', '0.15', '-O', '5']]),
    # -G: 5' adapter on read 2
    'G': (dict(g1=G1, g2=G2, a1=A1, a2=A2), [
        ['-G', G2], ['-G', '^' + G2], ['-G', 'X' + G2], ['-G', G2, '-e', '0.2'], ['-g', G1, '-G', G2], ['-g', '^' + G1, '-G', '^' + G2], ['-G', G2, '-O', '7'],
        ['-G', G2, '--no-indels'], ['-G', G2, '--times', '2'], ['-G', G2 + ';anywhere'], ['-G', G2, '--action=mask'], ['-G', G2, '--action=lowercase'],
        ['-G', G2 + '...' + A2], ['-G', G2 + '...' + A2, '-g', G1 + '...' + A1], ['-G', '^' + G2 + '...' + A2 + ';optional'], ['-G', G2, '-g', G1, '-m', '10'],
        ['-G', G2, '-A', A2, '-a', A1, '-g', G1], ['-G', G2, '-N'], ['-G', G2, '--match-read-wildcards'], ['-G', G2[3:] + ';rightmost']]),
    # -B: 5'/3' adapter on read 2
    'B': (dict(b2=B2, a1=A1), [
        ['-B', B2], ['-B', B2, '-e', '0.2'], ['-B', B2, '-O', '6'], ['-b', A1, '-B', B2], ['-B', B2, '--times', '2'], ['-B', B2, '--no-indels'], ['-B', B2, '-N'],
        ['-B', B2, '--action=mask'], ['-B', B2, '--action=lowercase'], ['-B', B2, '--action=retain'], ['-B', B2, '--action=none'], ['-B', B2, '-m', '12'],
        ['-B', B2 + ';e=0.3'], ['-B', B2, '--match-read-wildcards'], ['-B', B2[:10], '-O', '4'], ['-B', B2, '-b', A1, '--times', '2', '-e', '0.15'],
        ['-B', 'n=' + B2], ['-B', B2, '-e', '1'], ['-b', B2, '-B', B2], ['-B', B2, '-O', '10']]),
    # --pair-filter modes with filters
    'pair_filter': (dict(a1=A1, a2=A2), [
        ['-a', A1, '-A', A2, '-m', '20', '--pair-filter=any'], ['-a', A1, '-A', A2, '-m', '20', '--pair-filter=both'], ['-a', A1, '-A', A2, '-m', '20', '--pair-filter=first'],
        ['-a', A1, '-A', A2, '-m', '20:10', '--pair-filter=any'], ['-a', A1, '-A', A2, '-m', '20:10', '--pair-filter=both'], ['-a', A1, '-A', A2, '-m', '20:10', '--pair-filter=first'],
        ['-a', A1, '-A', A2, '--discard-untrimmed', '--pair-filter=any'], ['-a', A1, '-A', A2, '--discard-untrimmed', '--pair-filter=both'], ['-a', A1, '-A', A2, '--discard-untrimmed', '--pair-filter=first'],
        ['-a', A1, '-A', A2, '--discard-trimmed', '--pair-filter=any'], ['-a', A1, '-A', A2, '--discard-trimmed', '--pair-filter=both'], ['-a', A1, '-A', A2, '--discard-trimmed', '--pair-filter=first'],
        ['-a', A1, '-A', A2, '-M', '30', '--pair-filter=both'], ['-a', A1, '-A', A2, '-M', '30', '--pair-filter=first'], ['-a', A1, '-A', A2, '--max-n', '0', '--pair-filter=both'],
        ['-a', A1, '-A', A2, '--max-n', '1', '--pair-filter=first'], ['-a', A1, '-A', A2, '--max-n', '0.1', '--pair-filter=any'], ['-A', A2, '--discard-untrimmed', '--pair-filter=any'],
        ['-a', A1, '--discard-untrimmed', '--pair-filter=first'], ['-A', A2, '--discard-untrimmed', '--pair-filter=both', '-m', '10'], ['-a', A1, '-A', A2, '-m', '15', '-M', '40', '--pair-filter=both']]),
    # --pair-adapters
    'pair_adapters': (dict(a1=A1, a2=A2, g1=G1, g2=G2), [
        ['-a', A1, '-A', A2, '--pair-adapters'], ['-a', A1, '-a', 'CCCCGTGTAGGT', '-A', A2, '-A', 'TTTTACACGTAA', '--pair-adapters'], ['-g', G1, '-G', G2, '--pair-adapters'],
        ['-a', A1, '-A', A2, '--pair-adapters', '-e', '0.2'], ['-a', A1, '-A', A2, '--pair-adapters', '--action=mask'], ['-a', A1, '-A', A2, '--pair-adapters', '--action=lowercase'],
        ['-a', A1, '-A', A2, '--pair-adapters', '--action=retain'], ['-a', A1, '-A', A2, '--pair-adapters', '--action=none'], ['-a', A1, '-A', A2, '--pair-adapters', '--discard-untrimmed'],
        ['-a', A1, '-A', A2, '--pair-adapters', '-m', '15'], ['-a', A1, '-A', A2, '--pair-adapters', '-O', '8'], ['-a', A1, '-A', A2, '--pair-adapters', '--no-indels'],
        ['-a', A1, '-A', A2, '--pair-adapters', '--discard-trimmed'], ['-a', A1 + 'X', '-A', A2 + 'X', '--pair-adapters'], ['-g', '^' + G1, '-G', '^' + G2, '--pair-adapters'],
        ['-a', A1, '-a', A1[:10], '-A', A2, '-A', A2[:10], '--pair-adapters', '-O', '5'], ['-a', A1, '-A', A2, '--pair-adapters', '--pair-filter=both', '--discard-untrimmed'],
        ['-a', A1, '-A', A2, '--pair-adapters', '-q', '10', '-m', '10'], ['-a', A1, '-A', A2, '--pair-adapters', '-u', '2', '-U', '2'], ['-a', A1, '-A', A2, '--pair-adapters', '-N']]),
    # -M
    'M': (dict(a1=A1, a2=A2), [
        ['-M', '30'], ['-M', '30:20'], ['-M', ':25'], ['-M', '35:'], ['-m', '10', '-M', '40'], ['-m', '10:5', '-M', '40:30'], ['-a', A1, '-A', A2, '-M', '25'],
        ['-a', A1, '-A', A2, '-M', '25:15'], ['-a', A1, '-A', A2, '-M', '25:15', '--pair-filter=both'], ['-a', A1, '-A', A2, '-M', '25:15', '--pair-filter=first'],
        ['-a', A1, '-M', '20'], ['-A', A2, '-M', '20'], ['-M', '0'], ['-M', '1'], ['-M', '60'], ['-M', '15:15'], ['-a', A1, '-A', A2, '-m', '5', '-M', '30'],
        ['-a', A1, '-A', A2, '-M', '12:'], ['-q', '15', '-M', '30'], ['-u', '3', '-U', '3', '-M', '25']]),
    # --max-n
    'max_n': (dict(a1=A1, a2=A2), [
        ['--max-n', '0'], ['--max-n', '1'], ['--max-n', '2'], ['--max-n', '3'], ['--max-n', '0.05'], ['--max-n', '0.1'], ['--max-n', '0.25'], ['--max-n', '0.5'],
        ['-a', A1, '-A', A2, '--max-n', '0'], ['-a', A1, '-A', A2, '--max-n', '0.1'], ['-a', A1, '-A', A2, '--max-n', '1', '--pair-filter=both'],
        ['-a', A1, '-A', A2, '--max-n', '0', '--pair-filter=first'], ['-a', A1, '-A', A2, '--max-n', '0.2', '--pair-filter=both'], ['-a', A1, '-A', A2, '--max-n', '4'],
        ['--max-n', '0', '--match-read-wildcards', '-a', A1], ['-a', A1, '-A', A2, '--max-n', '0', '-m', '10'], ['-a', A1, '-A', A2, '--max-n', '0.3', '-M', '40'],
        ['-q', '10', '--max-n', '0'], ['-u', '2', '-U', '2', '--max-n', '1'], ['--max-n', '10']]),
    # --discard-trimmed / --discard-untrimmed
    'discard': (dict(a1=A1, a2=A2, g1=G1, g2=G2), [
        ['-a', A1, '-A', A2, '--discard-trimmed'], ['-a', A1, '-A', A2, '--discard-untrimmed'], ['-a', A1, '--discard-untrimmed'], ['-A', A2, '--discard-untrimmed'],
        ['-a', A1, '--discard-trimmed'], ['-A', A2, '--discard-trimmed'], ['-g', G1, '-G', G2, '--discard-untrimmed'], ['-g', G1, '-G', G2, '--discard-trimmed'],
        ['-a', A1, '-G', G2, '--discard-untrimmed'], ['-a', A1, '-G', G2, '--discard-trimmed'], ['-a', A1, '-A', A2, '--discard-untrimmed', '-m', '15'],
        ['-a', A1, '-A', A2, '--discard-trimmed', '-m', '15'], ['-a', A1, '-A', A2, '--discard-untrimmed', '--times', '2'], ['-a', A1, '-A', A2, '--discard-untrimmed', '-e', '0.2'],
        ['-a', A1, '-A', A2, '--discard-untrimmed', '--action=mask'], ['-a', A1, '-A', A2, '--discard-trimmed', '--action=none'], ['-a', A1, '-A', A2, '--discard-untrimmed', '--action=none'],
        ['-a', A1, '--discard-untrimmed', '--pair-filter=both'], ['-A', A2, '--discard-untrimmed', '--pair-filter=first'], ['-a', A1, '-A', A2, '--discard-trimmed', '-q', '10']]),
    # --interleaved: the same pipelines on one interleaved file
    'interleaved': (dict(a1=A1, a2=A2, g1=G1, g2=G2), [
        ['-a', A1, '-A', A2], ['-a', A1, '-A', A2, '-m', '15'], ['-g', G1, '-G', G2], ['-a', A1, '-A', A2, '--discard-untrimmed'], ['-a', A1, '-A', A2, '--pair-filter=both', '-m', '20:5'],
        ['-a', A1, '-A', A2, '--pair-adapters'], ['-u', '2', '-U', '3'], ['-q', '10', '-Q', '15', '-m', '10'], ['-a', A1, '-A', A2, '--max-n', '0'], ['-a', A1, '-A', A2, '-M', '30'],
        ['-a', A1, '-A', A2, '--action=mask'], ['-A', A2], ['-a', A1], ['-a', A1, '-A', A2, '--times', '2'], ['-a', A1, '-A', A2, '--discard-trimmed'], ['-a', A1, '-A', A2, '-l', '25'],
        ['-a', A1, '-A', A2, '--trim-n'], ['--nextseq-trim', '20', '-a', A1, '-A', A2], ['-a', A1, '-A', A2, '-e', '0.2', '-O', '6'], ['-a', A1, '-A', A2, '-m', '10', '-M', '35']]),
    # combined pipeline in cutadapt order
    'pipeline': (dict(a1=A1, a2=A2, g1=G1, g2=G2), [
        ['-u', '3', '-U', '2', '-a', A1, '-A', A2, '-m', '10'], ['-u', '-3', '-U', '-2', '-a', A1, '-A', A2], ['-u', '2', '-u', '-2', '-U', '4', '-a', A1, '-A', A2],
        ['-q', '10', '-a', A1, '-A', A2], ['-q', '5,10', '-Q', '15', '-a', A1, '-A', A2, '-m', '10'], ['-q', '10', '-Q', '0', '-a', A1, '-A', A2], ['--nextseq-trim', '20', '-a', A1, '-A', A2],
        ['--nextseq-trim', '20', '-q', '15', '-u', '2', '-a', A1, '-A', A2, '-m', '12'], ['-a', A1, '-A', A2, '-l', '30'], ['-a', A1, '-A', A2, '-l', '-20'], ['-a', A1, '-A', A2, '--trim-n'],
        ['-u', '1', '-q', '10', '-a', A1, '-A', A2, '-l', '40', '--trim-n', '-m', '12', '-M', '36', '--max-n', '0.2'], ['-g', G1, '-G', G2, '-a', A1, '-A', A2, '-q', '10', '-m', '15'],
        ['-a', A1, '-A', A2, '--max-ee', '1'], ['-a', A1, '-A', A2, '--max-ee', '3', '-q', '8'], ['-a', A1, '-A', A2, '-m', '10', '--max-n', '0', '--discard-untrimmed'],
        ['-q', '15', '--quality-base', '33', '-a', A1, '-A', A2], ['-u', '3', '-a', A1, '-A', A2, '-q', '10', '--pair-filter=both', '-m', '20'], ['--nextseq-trim', '10', '-U', '3', '-A', A2],
        ['-u', '2', '-q', '20', '-a', A1 + 'X', '-A', A2 + 'X', '--times', '2', '-m', '8', '-M', '60', '--max-n', '3']]),
}


def main():
    seed, per, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    ver = subprocess.run([PY, '-I', '-m', 'cutadapt', '--version'], capture_output=True, text=True).stdout.strip()
    rng = random.Random(seed)
    rows = []
    for feat, (ads, sets) in FEATURES.items():
        for args in sets:
            pairs = make_pairs(rng, per, ads)
            inter = feat == 'interleaved'
            r = run(args, pairs, inter)
            row = {'feature': feat, 'args': args, 'interleaved': inter, 'reads1': [p[0] for p in pairs], 'reads2': [p[1] for p in pairs], 'cutadapt': ver}
            row.update(r)
            rows.append(row)
    with open(out, 'w') as fo:
        for r in rows: fo.write(json.dumps(r) + '\n')
    errs = [r for r in rows if 'error' in r]
    print(len(rows), 'rows', len(errs), 'errors')
    for e in errs[:10]: print(e['feature'], e['args'], e['error'])


if __name__ == '__main__':
    main()
