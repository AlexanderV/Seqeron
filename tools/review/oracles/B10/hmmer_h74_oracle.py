#!/usr/bin/env python3
"""Real-binary search for the hidden envelopes of workaround_bug_h74 (round 20d, F2000-F2009): HMMER 3.4 (apt: hmmer 3.4+dfsg-2).

p7_tophits.c hides all but one envelope of a hit when stochastic clustering of a region gives two envelopes with an IDENTICAL optimal-accuracy alignment (EBI report #h74, Dec 2009).
The targets here are built to make that likely: tandem repeats of domain fragments (period 5 .. full length, 2 .. 8 copies, with and without spacers and mutations), overlapping
duplications (the second copy starts inside the first), exact doubles, periodic low-complexity runs. Output schema of hmmer_default_oracle.py (kind hmm / target / run), option sets
default, all (-E 1e9 --domE 1e9), max, nobias.
Usage: python3 -I hmmer_h74_oracle.py OUT.jsonl [SEED [FAMILIES [TARGETS_PER_FAMILY]]]   (needs hmmbuild/hmmsearch)"""
import importlib.util, json, os, random, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('hmmer_default_oracle', os.path.join(HERE, 'hmmer_default_oracle.py'))
base = importlib.util.module_from_spec(spec); spec.loader.exec_module(base)
AA, BG, parse = base.AA, base.BG, base.parse
CONFIGS = {'default': [], 'all': ['-E', '1e9', '--domE', '1e9'], 'max': ['--max', '-E', '1e9', '--domE', '1e9'], 'nobias': ['--nobias', '-E', '1e9', '--domE', '1e9']}


def main():
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
    nfam = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    nt = int(sys.argv[4]) if len(sys.argv) > 4 else 400
    rng = random.Random(seed)
    rp = lambda n: ''.join(rng.choices(AA, weights=BG, k=n))

    def evolve(s, sub, indel=0.0):
        o = []
        for c in s:
            r = rng.random()
            if r < sub: o.append(rng.choice(AA))
            elif r < sub + indel / 2: continue
            elif r < sub + indel: o.append(c); o.extend(rng.choices(AA, k=rng.randint(1, 3)))
            else: o.append(c)
        return ''.join(o)

    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'hmmer'], capture_output=True, text=True).stdout
    w = tempfile.mkdtemp()
    rows = []
    for f in range(nfam):
        anc = rp(rng.choice([40, 60, 90, 140, 220]))
        msa = [evolve(anc, rng.choice([0.05, 0.15, 0.3]), 0) for _ in range(25)]
        open(f'{w}/fam{f}.sto', 'w').write('# STOCKHOLM 1.0\n' + ''.join(f's{i} {s}\n' for i, s in enumerate(msa)) + '//\n')
        subprocess.run(['hmmbuild', '--amino', '-n', f'fam{f}', f'{w}/fam{f}.hmm', f'{w}/fam{f}.sto'], check=True, capture_output=True)
        targets = []
        for t in range(nt):
            kind = t % 8
            L = len(anc)
            if kind == 0:     # tandem repeat of a fragment
                a = rng.randrange(0, L - 20); fr = anc[a:a + rng.randint(15, L - a)]
                s = ''.join(evolve(fr, rng.choice([0, 0.05, 0.2])) + rp(rng.randint(0, 4)) for _ in range(rng.randint(2, 8)))
            elif kind == 1:   # overlapping duplication: the second copy starts inside the first
                x = rng.randint(L // 4, 3 * L // 4); s = evolve(anc[:x + rng.randint(5, L - x)], rng.choice([0, 0.1])) + evolve(anc[rng.randint(0, x):], rng.choice([0, 0.1, 0.3]))
            elif kind == 2:   # doubles, with and without spacer
                s = evolve(anc, rng.choice([0, 0.05])) + rp(rng.randint(0, 3)) + evolve(anc, rng.choice([0, 0.05, 0.2]))
            elif kind == 3:   # short period repeats
                per = rng.randint(3, 12); u = anc[rng.randrange(0, L - per):][:per]; s = rp(rng.randint(0, 10)) + u * rng.randint(4, 30) + rp(rng.randint(0, 10))
            elif kind == 4:   # repeats of the consensus-like start
                s = (anc[:rng.randint(10, L)] + rp(rng.randint(0, 2))) * rng.randint(2, 6)
            elif kind == 5:   # triples with different divergence
                s = evolve(anc, 0.05) + evolve(anc, 0.25) + evolve(anc, 0.4)
            elif kind == 6:   # homolog flanked by a partial copy of itself
                s = anc[rng.randint(0, L // 2):] + evolve(anc, 0.1) + anc[:rng.randint(5, L // 2)]
            else:             # biased composition with embedded domain
                a = rng.sample(AA, 3); s = ''.join(rng.choice(a) for _ in range(rng.randint(10, 60))) + evolve(anc, 0.2) + ''.join(rng.choice(a) for _ in range(rng.randint(10, 60)))
            targets.append((f'f{f}_t{t}', s))
        open(f'{w}/tg{f}.fa', 'w').write(''.join(f'>{n}\n{s}\n' for n, s in targets))
        txt = open(f'{w}/fam{f}.hmm').read()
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
