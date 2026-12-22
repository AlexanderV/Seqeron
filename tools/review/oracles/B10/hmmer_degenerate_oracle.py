#!/usr/bin/env python3
"""Real-binary oracle for hmmsearch scoring of degenerate residues, --nonull2 and workaround_bug_h74 (R19d, F1389, F1630-F1639): HMMER 3.4 (apt: hmmer 3.4+dfsg-2).

Same output schema as hmmer_default_oracle.py (this script loads its parser).  Families are built with `hmmbuild --amino`; targets are the usual homolog /
random / multi-domain / fragment / biased kinds in which residues are replaced by the degenerate letters X, B, Z, J (also lower case), the one-to-one U and O,
singly, in runs and at high density.  Option sets: default, --nonull2 (all and default reporting), inclusion thresholds (workaround_bug_h74: a domain that
passes the domain inclusion threshold inside a sequence that fails the sequence inclusion threshold is not included), --cut_ga, --nobias, --max.
Usage: hmmer_degenerate_oracle.py OUT.jsonl   (needs hmmbuild/hmmsearch; run with python3 -I from any directory)"""
import importlib.util, json, os, random, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('hmmer_default_oracle', os.path.join(HERE, 'hmmer_default_oracle.py'))
base = importlib.util.module_from_spec(spec); spec.loader.exec_module(base)
AA, BG, parse = base.AA, base.BG, base.parse

CONFIGS = {
    'default': [],
    'all': ['-E', '1e9', '--domE', '1e9'],
    'nonull2': ['--nonull2', '-E', '1e9', '--domE', '1e9'],
    'nonull2_inc': ['--nonull2', '-E', '1e9', '--domE', '1e9', '--incE', '1e-3', '--incdomE', '1e-3'],
    'h74_a': ['-E', '1e9', '--domE', '1e9', '--incE', '1e9', '--incdomE', '1e-30'],
    'h74_b': ['-E', '1e9', '--domE', '1e9', '--incE', '1', '--incdomE', '1e-6'],
    'h74_t': ['-T', '-100', '--domT', '-100', '--incT', '-100', '--incdomT', '200'],
    'h74_c': ['-E', '1e9', '--domE', '1e9', '--incE', '1e-40', '--incdomE', '1e9'],
    'h74_d': ['-T', '-100', '--domT', '-100', '--incT', '150', '--incdomT', '-100'],
    'h74_nonull2': ['--nonull2', '-E', '1e9', '--domE', '1e9', '--incE', '1e9', '--incdomE', '1e-30'],
    'cut_ga': ['--cut_ga'],
    'nobias': ['--nobias', '-E', '1e9', '--domE', '1e9'],
    'max': ['--max', '-E', '1e9', '--domE', '1e9'],
}


def main():
    rng = random.Random(1389)
    rp = lambda n: ''.join(rng.choices(AA, weights=BG, k=n))

    def evolve(s, sub, indel):
        o = []
        for c in s:
            r = rng.random()
            if r < sub: o.append(rng.choice(AA))
            elif r < sub + indel / 2: continue
            elif r < sub + indel: o.append(c); o.extend(rng.choices(AA, k=rng.randint(1, 3)))
            else: o.append(c)
        return ''.join(o)

    def biased(n):
        a = rng.sample(AA, 3)
        return ''.join(rng.choice(a) if rng.random() < 0.7 else rng.choice(AA) for _ in range(n))

    def degenerate(s):
        mode = rng.randrange(6)
        s = list(s)
        n = len(s)
        if mode == 0:  # a few single degenerate letters
            for _ in range(rng.randint(1, 4)): s[rng.randrange(n)] = rng.choice('XBZJ')
        elif mode == 1:  # density 5-20 %
            d = rng.uniform(0.05, 0.2)
            for i in range(n):
                if rng.random() < d: s[i] = rng.choice('XXBZJ')
        elif mode == 2:  # runs of X
            for _ in range(rng.randint(1, 3)):
                a = rng.randrange(n); l = rng.randint(2, 12)
                for i in range(a, min(n, a + l)): s[i] = 'X'
        elif mode == 3:  # one-to-one U / O plus lower-case degenerates
            for _ in range(rng.randint(1, 5)): s[rng.randrange(n)] = rng.choice('UOxbzj')
        elif mode == 4:  # degenerate replaces the true residue only (B for D/N, Z for E/Q, J for I/L)
            for i in range(n):
                c = s[i]
                if rng.random() < 0.3: s[i] = {'D': 'B', 'N': 'B', 'E': 'Z', 'Q': 'Z', 'I': 'J', 'L': 'J'}.get(c, c)
        else:  # dense: 40 % X inside a homolog
            for i in range(n):
                if rng.random() < 0.4: s[i] = rng.choice('XXXBZJ')
        return ''.join(s)

    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'hmmer'], capture_output=True, text=True).stdout
    w = tempfile.mkdtemp()
    rows = []
    for f in range(8):
        anc = rp(rng.choice([60, 100, 160, 240]))
        msa = [evolve(anc, rng.choice([0.1, 0.25, 0.4]), 0) for _ in range(25)]
        open(f'{w}/fam{f}.sto', 'w').write('# STOCKHOLM 1.0\n' + ''.join(f's{i} {s}\n' for i, s in enumerate(msa)) + '//\n')
        subprocess.run(['hmmbuild', '--amino', '-n', f'fam{f}', f'{w}/fam{f}.hmm', f'{w}/fam{f}.sto'], check=True, capture_output=True)
        targets = []
        for t in range(90):
            kind = t % 9
            if kind == 0: s = evolve(anc, rng.choice([0.1, 0.3, 0.5]), rng.choice([0, 0.05]))
            elif kind == 1: s = rp(rng.randint(40, 300))
            elif kind == 2: s = rp(rng.randint(10, 80)) + evolve(anc[rng.randint(0, 20):], 0.3, 0.05) + rp(rng.randint(10, 80))
            elif kind == 3: s = evolve(anc, 0.3, 0.02) + rp(rng.randint(5, 60)) + evolve(anc, 0.45, 0.02)
            elif kind == 4: s = evolve(anc, 0.3, 0.02) + rp(rng.randint(5, 40)) + evolve(anc, 0.4, 0.02) + rp(rng.randint(5, 40)) + evolve(anc, 0.5, 0.02)
            elif kind == 5: a = rng.randint(0, len(anc) // 2); s = rp(rng.randint(0, 30)) + evolve(anc[a:a + len(anc) // 2 + 5], 0.2, 0.02) + rp(rng.randint(0, 30))
            elif kind == 6: s = biased(rng.randint(60, 300))
            elif kind == 7: s = evolve(anc, 0.25, 0.03)
            else: s = evolve(anc, 0.2, 0.02) + rp(rng.randint(5, 30)) + evolve(anc, 0.35, 0.02)
            if t % 10 != 9: s = degenerate(s)  # one in ten stays plain as a control
            targets.append((f'f{f}_t{t}', s))
        open(f'{w}/tg{f}.fa', 'w').write(''.join(f'>{n}\n{s}\n' for n, s in targets))
        subprocess.run(['hmmsearch', '-E', '1e9', '--domE', '1e9', '-o', f'{w}/cal{f}.txt', '--notextw', f'{w}/fam{f}.hmm', f'{w}/tg{f}.fa'], check=True, capture_output=True)
        cal = parse(open(f'{w}/cal{f}.txt').read())
        ss = sorted(x['score'] for x in cal['seqs']); ds = sorted(d['score'] for v in cal['doms'].values() for d in v)
        q = lambda a, p: a[min(len(a) - 1, int(p * len(a)))] if a else 10.0
        cut = {'GA': (q(ss, .5), q(ds, .4)), 'TC': (q(ss, .7), q(ds, .6)), 'NC': (q(ss, .3), q(ds, .2))}
        txt = open(f'{w}/fam{f}.hmm').read()
        ins = ''.join(f'{k}    {a:.2f} {b:.2f};\n' for k, (a, b) in cut.items())
        txt = txt.replace('STATS LOCAL MSV', ins + 'STATS LOCAL MSV', 1)
        open(f'{w}/fam{f}.hmm', 'w').write(txt)
        rows.append({'kind': 'hmm', 'fam': f, 'text': txt, 'binary': 'hmmer ' + ver})
        for n, s in targets: rows.append({'kind': 'target', 'fam': f, 'name': n, 'seq': s})
        for cn, args in CONFIGS.items():
            subprocess.run(['hmmsearch', '--notextw', '-o', f'{w}/o.txt', *args, f'{w}/fam{f}.hmm', f'{w}/tg{f}.fa'], check=True, capture_output=True)
            p = parse(open(f'{w}/o.txt').read())
            rows.append({'kind': 'run', 'fam': f, 'config': cn, 'args': args, 'nseq': p['nseq'], 'domZ': p['domZ'], 'seqs': p['seqs'], 'doms': p['doms']})
    with open(sys.argv[1], 'w') as fo:
        for r in rows: fo.write(json.dumps(r) + '\n')


if __name__ == '__main__':
    main()
