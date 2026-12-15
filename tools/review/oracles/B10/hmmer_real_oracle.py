#!/usr/bin/env python3
"""Real-binary oracle for the Plan7ProfileHmm hmmsearch pipeline (R10-WP11, F900-F909): HMMER 3.4 (apt: hmmer 3.4+dfsg-2).

Builds three protein families (`hmmbuild --amino` on a generated Stockholm alignment), searches generated targets (homologs with substitutions and
indels, random sequences, flanked and two-domain homologs) with `hmmsearch --max` (all heuristic filters off: sequence scores, bias, envelopes, domain
scores) and with default filters (`-E 1e9 --domE 1e9 -Z 1`: a target is listed iff it passes MSV, bias, Viterbi and Forward filters) and freezes the
HMM texts and the real values.  Usage: hmmer_real_oracle.py OUT.jsonl   (needs hmmbuild/hmmsearch; run with python3 -I)"""
import json, os, random, subprocess, sys, tempfile

AA = 'ACDEFGHIKLMNPQRSTVWY'
BG = [0.0825, 0.0137, 0.0545, 0.0675, 0.0386, 0.0707, 0.0227, 0.0596, 0.0584, 0.0966, 0.0242, 0.0406, 0.0470, 0.0393, 0.0553, 0.0656, 0.0534, 0.0687, 0.0108, 0.0292]
KEEP = (0, 2, 3)


def main():
    rng = random.Random(34)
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

    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'hmmer'], capture_output=True, text=True).stdout
    w = tempfile.mkdtemp()
    rows = []
    for f in range(6):
        anc = rp(rng.choice([60, 100, 160, 240]))
        msa = [evolve(anc, rng.choice([0.1, 0.25, 0.4]), 0) for _ in range(25)]
        with open(f'{w}/fam{f}.sto', 'w') as fo:
            fo.write('# STOCKHOLM 1.0\n' + ''.join(f's{i} {s}\n' for i, s in enumerate(msa)) + '//\n')
        subprocess.run(['hmmbuild', '--amino', '-n', f'fam{f}', f'{w}/fam{f}.hmm', f'{w}/fam{f}.sto'], check=True, capture_output=True)
        targets = []
        for t in range(60):
            kind = t % 4
            if kind == 0: s = evolve(anc, rng.choice([0.2, 0.4, 0.6]), rng.choice([0, 0.05, 0.1]))
            elif kind == 1: s = rp(rng.randint(40, 300))
            elif kind == 2: s = rp(rng.randint(10, 80)) + evolve(anc[rng.randint(0, 20):], 0.3, 0.05) + rp(rng.randint(10, 80))
            else: s = evolve(anc, 0.3, 0.02) + rp(rng.randint(5, 60)) + evolve(anc, 0.45, 0.02)
            targets.append((f'f{f}_t{t}', s))
        if f not in KEEP: continue
        open(f'{w}/tg{f}.fa', 'w').write(''.join(f'>{n}\n{s}\n' for n, s in targets))
        common = ['-E', '1e9', '--domE', '1e9', '-Z', '1']
        subprocess.run(['hmmsearch', '--max', '--tblout', f'{w}/max{f}.tbl', '--domtblout', f'{w}/max{f}.dom', *common, f'{w}/fam{f}.hmm', f'{w}/tg{f}.fa'], check=True, capture_output=True)
        subprocess.run(['hmmsearch', '--tblout', f'{w}/def{f}.tbl', *common, f'{w}/fam{f}.hmm', f'{w}/tg{f}.fa'], check=True, capture_output=True)
        tbl, dom, dflt = {}, {}, set()
        for l in open(f'{w}/max{f}.tbl'):
            if l.startswith('#'): continue
            x = l.split(); tbl[x[0]] = dict(score=float(x[5]), bias=float(x[6]))
        for l in open(f'{w}/max{f}.dom'):
            if l.startswith('#'): continue
            x = l.split(); dom.setdefault(x[0], []).append(dict(start=int(x[19]), end=int(x[20]), score=float(x[13]), bias=float(x[14])))
        for l in open(f'{w}/def{f}.tbl'):
            if not l.startswith('#'): dflt.add(l.split()[0])
        rows.append({'kind': 'hmm', 'fam': f, 'text': open(f'{w}/fam{f}.hmm').read(), 'binary': 'hmmer ' + ver})
        for n, s in targets:
            rows.append({'kind': 'target', 'fam': f, 'name': n, 'seq': s, 'max': tbl.get(n), 'domains': dom.get(n, []), 'default_reported': n in dflt})
    with open(sys.argv[1], 'w') as fo:
        for r in rows: fo.write(json.dumps(r) + '\n')


if __name__ == '__main__':
    main()
