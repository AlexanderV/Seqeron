#!/usr/bin/env python3
"""Real-binary oracle for BUSCO protein mode (R16-WP9, A23-6): `busco -m proteins` 5.5.0 (apt busco 5.5.0-2, hmmer 3.4) on bacteria_odb10.

The lineage data (hmms/, scores_cutoff, lengths_cutoff, links_to_ODB10.txt, dataset.cfg) is obtained with busco's own `--download` (data only) and
reduced to a deterministic subset of profiles (a reduced lineage directory; BUSCO classifies the profiles it finds in lengths_cutoff / hmms).
Proteomes are generated from the profile emissions: complete (HMM walk with substitutions), duplicated (2..3 copies, near / below the 0.85 score
rule), fragmented (windows of 15..80 % of the model), tandem two-domain targets, chimeras of two profiles, extended / very large targets and random
decoys.  Each proteome is run through `busco -i X.faa -m proteins -l LINEAGE -o NAME --offline`; the frozen record holds the proteome, the
full_table.tsv rows (id, status, sequence, score, length) and the short_summary counts.
Usage (python3 -I): busco_proteins_real_oracle.py <busco_downloads/lineages/bacteria_odb10> <workdir> <out_profiles.jsonl> <out_cases.jsonl> [n_profiles] [n_cases]; the last two cases carry contig:start-end protein ids
"""
import json, math, os, random, re, shutil, subprocess, sys

AA = 'ACDEFGHIKLMNPQRSTVWY'
BG = [0.0787945, 0.0151600, 0.0535222, 0.0668298, 0.0397062, 0.0695071, 0.0229198, 0.0590092, 0.0594422, 0.0963728,
      0.0237718, 0.0414386, 0.0482904, 0.0395639, 0.0540978, 0.0683364, 0.0540687, 0.0673417, 0.0114135, 0.0304133]


def parse_hmm(text):
    lines = text.splitlines()
    M = int([l for l in lines if l.startswith('LENG')][0].split()[1])
    i = next(n for n, l in enumerate(lines) if l.startswith('HMM ')) + 2
    if lines[i].split()[0] == 'COMPO':
        i += 1
    p = lambda t: 0.0 if t == '*' else math.exp(-float(t))
    ins0 = [p(t) for t in lines[i].split()[:20]]; i += 1
    trans = {0: [p(t) for t in lines[i].split()[:7]]}; i += 1
    mat, ins = {}, {0: ins0}
    for k in range(1, M + 1):
        f = lines[i].split()
        mat[k] = [p(t) for t in f[1:21]]
        ins[k] = [p(t) for t in lines[i + 1].split()[:20]]
        trans[k] = [p(t) for t in lines[i + 2].split()[:7]]
        i += 3
    return M, mat, ins, trans


def walk(model, rng, start=1, end=None, beta=2.0):
    """Samples one path through the match/insert/delete states of the model between match positions start..end."""
    M, mat, ins, tr = model
    end = end or M
    out, k, st = [], start, 'M'
    while k <= end:
        if st == 'M':
            out.append(rng.choices(AA, weights=[x ** beta for x in mat[k]])[0])
            if k == end:
                break
            t = tr[k]
            st = rng.choices(['M', 'I', 'D'], weights=[t[0], t[1], t[2]])[0]
            if st != 'I':
                k += 1
        elif st == 'I':
            out.append(rng.choices(AA, weights=ins[k])[0])
            t = tr[k]
            st = rng.choices(['M', 'I'], weights=[t[3], t[4]])[0]
            if st == 'M':
                k += 1
        else:  # delete state k
            if k == end:
                break
            t = tr[k]
            st = rng.choices(['M', 'D'], weights=[t[5], t[6]])[0]
            k += 1
    return ''.join(out)


def noisy(s, rng, rate):
    return ''.join(rng.choices(AA, weights=BG)[0] if rng.random() < rate else c for c in s)


def rand_prot(rng, n):
    return ''.join(rng.choices(AA, weights=BG, k=n))


def make_proteome(models, ids, rng, pid, coords=False):
    prot, plan = [], []
    n = [0]

    def add(seq, kind, buscos):
        n[0] += 1
        name = f'p{pid}_{n[0]:04d}'
        prot.append((name, seq))
        plan.append({'name': name, 'kind': kind, 'buscos': buscos})

    for b in ids:
        m = models[b]
        M = m[0]
        r = rng.random()
        if r < 0.10:
            continue  # absent
        if r < 0.38:
            add(noisy(walk(m, rng), rng, rng.choice([0.0, 0.05, 0.15, 0.3, 0.45, 0.6])), 'complete', [b])
        elif r < 0.52:
            lo = rng.randint(1, max(1, M // 2))
            hi = min(M, lo + int(M * rng.uniform(0.15, 0.8)))
            add(noisy(walk(m, rng, lo, hi, 3.0), rng, rng.choice([0.0, 0.1])), 'fragment', [b])
        elif r < 0.68:
            for _ in range(rng.choice([2, 2, 3])):
                add(noisy(walk(m, rng), rng, rng.choice([0.0, 0.05, 0.2, 0.35, 0.5])), 'dup', [b])
        elif r < 0.78:
            a, c = walk(m, rng), walk(m, rng)
            add(a + rand_prot(rng, rng.randint(0, 40)) + c, 'tandem', [b])
        elif r < 0.86:
            add(rand_prot(rng, rng.randint(10, 400)) + walk(m, rng) + rand_prot(rng, rng.randint(10, 300)), 'extended', [b])
        elif r < 0.94:
            b2 = rng.choice(ids)
            m2 = models[b2]
            lo, lo2 = rng.randint(1, max(1, M // 3)), rng.randint(1, max(1, m2[0] // 3))
            add(walk(m, rng, lo, min(M, lo + int(M * 0.7))) + rand_prot(rng, 5) + walk(m2, rng, lo2, min(m2[0], lo2 + int(m2[0] * 0.7))),
                'chimera', [b, b2])
        else:
            add(walk(m, rng), 'complete', [b])
    # special encodings: identical copies (score ties), residues outside the 20 letters (X B Z J: expected-score degeneracies; U O: one-to-one degeneracies), lower case, a terminal stop
    for b in rng.sample(ids, min(4, len(ids))):
        m = models[b]
        s0 = walk(m, rng, beta=3.0)
        form = rng.choice(['identical', 'ambig', 'unusual', 'lower', 'stop'])
        if form == 'identical':
            add(s0, 'identical', [b])
            add(s0, 'identical', [b])
        elif form == 'ambig':
            t = list(s0)
            for _ in range(rng.randint(1, 4)):
                t[rng.randrange(len(t))] = rng.choice('XBZJ')
            add(''.join(t), 'ambig', [b])
        elif form == 'unusual':  # U (scored as C) and O (scored as K) only
            t = list(s0)
            for _ in range(rng.randint(1, 4)):
                t[rng.randrange(len(t))] = rng.choice('UO')
            add(''.join(t), 'unusual', [b])
        elif form == 'lower':
            add(s0.lower(), 'lower', [b])
        else:
            add(s0 + '*', 'stop', [b])
    for _ in range(rng.randint(10, 40)):
        add(rand_prot(rng, rng.randint(30, 500)), 'decoy', [])
    rng.shuffle(prot)
    if coords:  # contig:start-end ids (BUSCO remove_overlaps also runs on proteins with such names), partly overlapping
        for i, (name, seq) in enumerate(prot):
            c = f'ctg{i % 3}'
            a = (i // 3) * 150 + rng.randint(0, 80)
            nm = f'{c}:{a}-{a + 3 * len(seq)}'
            plan[[q['name'] for q in plan].index(name)]['name'] = nm
            prot[i] = (nm, seq)
    return prot, plan


def read_tsv(path):
    rows = []
    for l in open(path):
        if l.startswith('#') or not l.strip():
            continue
        f = l.rstrip('\n').split('\t')
        rows.append(f)
    return rows


def main():
    src, work, outp, outc = sys.argv[1:5]
    nprof = int(sys.argv[5]) if len(sys.argv) > 5 else 36
    ncase = int(sys.argv[6]) if len(sys.argv) > 6 else 14
    rng = random.Random(1606)
    allids = sorted(f[:-4] for f in os.listdir(f'{src}/hmms'))
    texts = {b: open(f'{src}/hmms/{b}.hmm').read() for b in allids}
    cand = [b for b in allids if 60 <= parse_hmm(texts[b])[0] <= 420]
    ids = sorted(rng.sample(cand, nprof))
    lin = os.path.join(work, 'lineage', 'mini_odb10')
    shutil.rmtree(lin, ignore_errors=True)
    os.makedirs(lin + '/hmms')
    for b in ids:
        shutil.copy(f'{src}/hmms/{b}.hmm', f'{lin}/hmms/{b}.hmm')
    for fn in ('scores_cutoff', 'lengths_cutoff', 'links_to_ODB10.txt'):
        with open(f'{src}/{fn}') as fi, open(f'{lin}/{fn}', 'w') as fo:
            fo.writelines(l for l in fi if l.split()[0] in ids)
    cfg = open(f'{src}/dataset.cfg').read().replace('number_of_BUSCOs=124', f'number_of_BUSCOs={nprof}').replace('name=bacteria_odb10', 'name=mini_odb10')
    open(f'{lin}/dataset.cfg', 'w').write(cfg)
    for d in ('info', 'ancestral', 'ancestral_variants'):
        if os.path.exists(f'{src}/{d}') and os.path.isdir(f'{src}/{d}'):
            shutil.copytree(f'{src}/{d}', f'{lin}/{d}')
        elif os.path.exists(f'{src}/{d}'):
            shutil.copy(f'{src}/{d}', f'{lin}/{d}')

    scores = dict(l.split()[:2] for l in open(f'{lin}/scores_cutoff'))
    lens = {l.split()[0]: l.split()[1:] for l in open(f'{lin}/lengths_cutoff')}
    ver = lambda p: subprocess.run(['dpkg-query', '-W', '-f=${Version}', p], capture_output=True, text=True).stdout
    meta = {'busco': ver('busco'), 'hmmer': ver('hmmer'), 'lineage': 'bacteria_odb10 (subset)'}
    with open(outp, 'w') as fo:
        for b in ids:
            fo.write(json.dumps({'id': b, 'hmm': texts[b], 'score': scores[b], 'length': lens[b]}) + '\n')
    models = {b: parse_hmm(texts[b]) for b in ids}
    with open(outc, 'w') as fo:
        for c in range(ncase):
            crng = random.Random(7000 + c)
            pool = ids if c % 3 else crng.sample(ids, nprof * 2 // 3)
            prot, plan = make_proteome(models, pool, crng, c, coords=c >= ncase - 2)
            faa = f'{work}/case{c}.faa'
            with open(faa, 'w') as f:
                for name, s in prot:
                    f.write(f'>{name}\n{s}\n')
            out = f'case{c}'
            shutil.rmtree(f'{work}/{out}', ignore_errors=True)
            r = subprocess.run(['busco', '-i', faa, '-l', lin, '-m', 'proteins', '-o', out, '--out_path', work, '--offline', '-c', '1', '-f'],
                               capture_output=True, text=True)
            if r.returncode != 0:
                sys.stderr.write(r.stdout[-2000:] + r.stderr[-3000:])
                raise SystemExit(1)
            rd = f'{work}/{out}/run_mini_odb10'
            ft = read_tsv(f'{rd}/full_table.tsv')
            rows = [{'busco': f[0], 'status': f[1], 'sequence': f[2] if len(f) > 2 else None,
                     'score': float(f[3]) if len(f) > 3 else None, 'length': float(f[4]) if len(f) > 4 else None} for f in ft]
            fo.write(json.dumps({'case': c, 'proteins': prot, 'plan': plan, 'full_table': rows, 'meta': meta}) + '\n')
            print(c, len(prot), {s: sum(1 for x in rows if x['status'] == s) for s in ('Complete', 'Duplicated', 'Fragmented', 'Missing')}, file=sys.stderr)


if __name__ == '__main__':
    main()
