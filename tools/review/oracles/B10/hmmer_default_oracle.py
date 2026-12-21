#!/usr/bin/env python3
"""Real-binary oracle for the Plan7ProfileHmm hmmsearch pipeline WITHOUT --max (R16-WP18, F1530-F1534): HMMER 3.4 (apt: hmmer 3.4+dfsg-2).

Builds protein families (`hmmbuild --amino`, generated Stockholm), patches GA/TC/NC lines (two values each) into the profile text, and searches generated
targets (homologs with substitutions and indels, random, flanked, two- and three-domain, fragments, biased composition) with the DEFAULT pipeline
(MSV / bias / Viterbi / Forward filters, bias on) under several option sets: default, -E/--domE, -T/--domT, --incE/--incdomE, --incT/--incdomT, -Z/--domZ,
--cut_ga/--cut_tc/--cut_nc, --nobias, --F1/--F2/--F3.  The text output is parsed: sequence table (E-value, score, bias, best domain) and every reported
domain (flag '!'/'?', score, bias, c-Evalue, i-Evalue, hmm/ali/env coordinates), plus Z / domZ / reported count.
Usage: hmmer_default_oracle.py OUT.jsonl   (needs hmmbuild/hmmsearch; run with python3 -I)"""
import json, random, re, subprocess, sys, tempfile

AA = 'ACDEFGHIKLMNPQRSTVWY'
BG = [0.0825, 0.0137, 0.0545, 0.0675, 0.0386, 0.0707, 0.0227, 0.0596, 0.0584, 0.0966, 0.0242, 0.0406, 0.0470, 0.0393, 0.0553, 0.0656, 0.0534, 0.0687, 0.0108, 0.0292]

CONFIGS = {
    'default': [],
    'e_wide': ['-E', '200', '--domE', '200'],
    'inc': ['-E', '1e9', '--domE', '1e9', '--incE', '1e-5', '--incdomE', '1e-3'],
    'all': ['-E', '1e9', '--domE', '1e9'],
    'score': ['-T', '10', '--domT', '5', '--incT', '20', '--incdomT', '12'],
    'zfix': ['-E', '50', '--domE', '50', '-Z', '5000', '--domZ', '200'],
    'cut_ga': ['--cut_ga'], 'cut_tc': ['--cut_tc'], 'cut_nc': ['--cut_nc'],
    'nobias': ['--nobias', '-E', '1e9', '--domE', '1e9'],
    'f_loose': ['--F1', '0.2', '--F2', '0.05', '--F3', '0.01', '-E', '1e9', '--domE', '1e9'],
    'f_tight': ['--F1', '0.005', '--F2', '1e-5', '--F3', '1e-7', '-E', '1e9', '--domE', '1e9'],
}

SEQ_RE = re.compile(r'^\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\d+)\s+(\S+)\s*(.*)$')
DOM_RE = re.compile(r'^\s+(\d+) ([!?])\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\d+)\s+(\d+) (\S\S)\s+(\d+)\s+(\d+) (\S\S)\s+(\d+)\s+(\d+) (\S\S)\s+(\S+)\s*$')


def parse(text):
    out = {'seqs': [], 'doms': {}}
    m = re.search(r'Target sequences:\s+(\d+)', text); out['nseq'] = int(m.group(1)) if m else None
    m = re.search(r'Domain search space\s+\(domZ\):\s+(\S+)', text); out['domZ'] = float(m.group(1))
    m = re.search(r'Z\) of .*', text)
    cur = None
    sec = 0
    for l in text.splitlines():
        if l.startswith('Scores for complete sequences'): sec = 1; continue
        if l.startswith('Domain annotation for each sequence'): sec = 2; continue
        if l.startswith('Internal pipeline statistics'): sec = 3; continue
        if sec == 1:
            if l.strip().startswith('------') or l.strip().startswith('E-value') or l.strip().startswith('---') or not l.strip() or 'inclusion threshold' in l or 'No hits' in l: continue
            x = SEQ_RE.match(l)
            if x: out['seqs'].append(dict(name=x.group(9), E=float(x.group(1)), score=float(x.group(2)), bias=float(x.group(3)), bestE=float(x.group(4)), bestScore=float(x.group(5)), bestBias=float(x.group(6)), exp=float(x.group(7)), n=int(x.group(8))))
        elif sec == 2:
            if l.startswith('>> '): cur = l[3:].split()[0]; out['doms'][cur] = []; continue
            x = DOM_RE.match(l)
            if x and cur:
                g = x.groups()
                out['doms'][cur].append(dict(n=int(g[0]), inc=g[1] == '!', score=float(g[2]), bias=float(g[3]), cE=float(g[4]), iE=float(g[5]), hmm=[int(g[6]), int(g[7])], ali=[int(g[9]), int(g[10])], env=[int(g[12]), int(g[13])], acc=float(g[15])))
    m = re.search(r'Z\s*=\s*(\S+)', text)
    return out


def main():
    rng = random.Random(35)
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

    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'hmmer'], capture_output=True, text=True).stdout
    w = tempfile.mkdtemp()
    rows = []
    for f in range(8):
        anc = rp(rng.choice([60, 100, 160, 240]))
        msa = [evolve(anc, rng.choice([0.1, 0.25, 0.4]), 0) for _ in range(25)]
        open(f'{w}/fam{f}.sto', 'w').write('# STOCKHOLM 1.0\n' + ''.join(f's{i} {s}\n' for i, s in enumerate(msa)) + '//\n')
        subprocess.run(['hmmbuild', '--amino', '-n', f'fam{f}', f'{w}/fam{f}.hmm', f'{w}/fam{f}.sto'], check=True, capture_output=True)
        targets = []
        for t in range(80):
            kind = t % 8
            if kind == 0: s = evolve(anc, rng.choice([0.4, 0.6, 0.7, 0.75, 0.8]), rng.choice([0, 0.05, 0.1]))
            elif kind == 1: s = rp(rng.randint(40, 300))
            elif kind == 2: s = rp(rng.randint(10, 80)) + evolve(anc[rng.randint(0, 20):], 0.3, 0.05) + rp(rng.randint(10, 80))
            elif kind == 3: s = evolve(anc, 0.3, 0.02) + rp(rng.randint(5, 60)) + evolve(anc, 0.45, 0.02)
            elif kind == 4: s = evolve(anc, 0.3, 0.02) + rp(rng.randint(5, 40)) + evolve(anc, 0.4, 0.02) + rp(rng.randint(5, 40)) + evolve(anc, 0.5, 0.02)
            elif kind == 5: a = rng.randint(0, len(anc) // 2); s = rp(rng.randint(0, 30)) + evolve(anc[a:a + len(anc) // 2 + 5], 0.2, 0.02) + rp(rng.randint(0, 30))
            elif kind == 6: s = biased(rng.randint(60, 300))
            else: s = evolve(anc, rng.choice([0.25, 0.5, 0.65]), 0.03)[:rng.randint(20, len(anc))] + biased(rng.randint(20, 120))
            targets.append((f'f{f}_t{t}', s))
        open(f'{w}/tg{f}.fa', 'w').write(''.join(f'>{n}\n{s}\n' for n, s in targets))
        # calibrate GA/TC/NC from an unfiltered-threshold default run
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
