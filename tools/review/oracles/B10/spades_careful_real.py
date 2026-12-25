#!/usr/bin/env python3
"""Real spades.py 3.15.5 (apt) --careful rows: the final contigs.fasta / scaffolds.fasta, i.e. spades-core AND the mismatch corrector (spades-corrector-core, bwa 0.7.17), plus
direct rows of spades-corrector-core on contigs with injected errors (B10 r27a, F2500-F2509).

usage:  python3 -I spades_careful_real.py OUTDIR [N]     (writes spades_r27a_careful_real.jsonl and spades_r27a_corrector_real.jsonl; gzip them with gzip_corpora.py)

End-to-end rows use the genomes and reads of spades_single_real.py (-s, -1 -2 -s, --hqmp1-* -s; with and without --only-assembler). Corrector rows: random genomes with repeats and a second
haplotype, contigs cut from them with substitutions / insertions / deletions / N, paired and unpaired reads with errors and chimeras (hard-clipped supplementary records), run as
spades-corrector-core <corrector.info> <contigs.fasta> with one library (paired-end with left/right and/or single reads, or single), -t 1, strategy mapped_squared (the shipped corrector.info).
"""
import json, os, random, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_single_real as S

CORE = '/usr/libexec/spades/spades-corrector-core'


def rnd(r, n): return ''.join(r.choice('ACGT') for _ in range(n))


def mutate(r, s, sub, ins, dele, n=0.0, maxind=3):
    out = []; i = 0
    while i < len(s):
        x = r.random()
        if x < sub: out.append(r.choice([c for c in 'ACGT' if c != s[i]])); i += 1
        elif x < sub + ins: out.append(rnd(r, r.randint(1, maxind)))
        elif x < sub + ins + dele: i += r.randint(1, maxind)
        elif x < sub + ins + dele + n: out.append('N'); i += 1
        else: out.append(s[i]); i += 1
    return ''.join(out)


def corrector_case(seed):
    r = random.Random(seed)
    g = rnd(r, r.randint(500, 1800))
    if r.random() < 0.5:
        u = rnd(r, r.randint(80, 300)); p, q = sorted((r.randrange(len(g)), r.randrange(len(g))))
        g = g[:p] + u + g[p:q] + mutate(r, u, 0.02, 0, 0) + g[q:]
    haps = [g]
    if r.random() < 0.6: haps.append(mutate(r, g, r.choice([0.003, 0.01, 0.03]), r.choice([0, 0.001]), r.choice([0, 0.001])))
    frac = r.choice([0.5, 0.3, 0.15])
    ncont = r.randint(1, 3)
    cuts = sorted(r.sample(range(150, len(g) - 150), ncont - 1)) if ncont > 1 else []
    bounds = [0] + cuts + [len(g)]
    contigs = []
    for a, b in zip(bounds, bounds[1:]):
        c = mutate(r, g[a:b], r.choice([0, 0.002, 0.01]), r.choice([0, 0.001, 0.004]), r.choice([0, 0.001, 0.004]), r.choice([0, 0, 0.001]))
        contigs.append(S.rc(c) if r.random() < 0.5 else c)
    L = r.choice([75, 100])
    cov = r.choice([8, 25, 40])
    ins = r.choice([220, 320])
    err = r.choice([0, 0.005, 0.02]); ierr = r.choice([0, 0.001, 0.005])

    def read(s):
        x = mutate(r, s, err, ierr, ierr)
        return x[:L] if len(x) >= 30 else s[:L]

    def pick(): return haps[1] if len(haps) > 1 and r.random() < frac else haps[0]

    left = []; right = []; single = []
    mode = r.choice(['pe', 'pe', 'pe+s', 's', 'pe'])
    if mode != 's':
        for _ in range(int(len(g) * cov / (2 * L))):
            h = pick(); I = max(L, int(r.gauss(ins, ins * 0.1))); I = min(I, len(h) - 1)
            p = r.randrange(len(h) - I); f = h[p:p + I]
            a = read(f[:L + 20]); b = read(S.rc(f)[:L + 20])
            if r.random() < 0.03:
                q = r.randrange(len(h) - L); a = a[:L // 2] + h[q:q + L // 2]
            if r.random() < 0.02: b = rnd(r, L)
            if r.random() < 0.5: a, b = b, a
            left.append(a); right.append(b)
    if mode != 'pe':
        for _ in range(int(len(g) * cov / L / (1 if mode == 's' else 4))):
            h = pick(); p = r.randrange(len(h) - L); a = read(h[p:p + L + 20])
            if r.random() < 0.05:
                q = r.randrange(len(h) - L); a = a[:L // 2] + h[q:q + L // 2]
            single.append(S.rc(a) if r.random() < 0.5 else a)
    return {'seed': seed, 'contigs': contigs, 'left': left, 'right': right, 'single': single}


def fasta(path, seqs, prefix):
    with open(path, 'w') as f:
        for i, s in enumerate(seqs): f.write('>%s%d\n%s\n' % (prefix, i, s))


def run_corrector(c):
    d = tempfile.mkdtemp(prefix='corr_')
    try:
        fasta(d + '/contigs.fasta', c['contigs'], 'NODE_')
        lib = {'orientation': 'fr', 'type': 'paired-end' if c['left'] else 'single'}
        if c['left']:
            fasta(d + '/l.fasta', c['left'], 'r'); fasta(d + '/r.fasta', c['right'], 'r')
            lib['left reads'] = [d + '/l.fasta']; lib['right reads'] = [d + '/r.fasta']
        if c['single']:
            fasta(d + '/s.fasta', c['single'], 'r'); lib['single reads'] = [d + '/s.fasta']
        with open(d + '/ds.yaml', 'w') as f: json.dump([lib], f)
        with open(d + '/corrector.info', 'w') as f:
            json.dump(dict(dataset=d + '/ds.yaml', work_dir=d + '/tmp', output_dir=d + '/out', max_nthreads=1, strategy='mapped_squared',
                           bwa='/usr/bin/bwa', log_filename='log.properties'), f)
        os.mkdir(d + '/tmp')
        p = subprocess.run([CORE, d + '/corrector.info', d + '/contigs.fasta'], capture_output=True, text=True, timeout=300)
        if p.returncode: return None
        out = S.readfa(d + '/out/corrected_contigs.fasta')
        return dict(c, expected=out)
    finally:
        shutil.rmtree(d)


def careful_case(seed, kind):
    c = S.case(seed, kind)
    if not c: return None
    c['careful'] = True
    if c['mode'] == 'isolate': c['mode'] = 'default'
    return c


def run_careful(c, work):
    """spades.py --careful; contigs / scaffolds are the FINAL files (after the corrector), before_rr is kept to check the stage inputs."""
    shutil.rmtree(work, ignore_errors=True); os.makedirs(work)
    a = ['spades.py', '-t', '1', '-m', '4', '-o', 'out', '--disable-gzip-output', '--careful']
    if not c['hammer']: a += ['--only-assembler']
    if c['mode'] != 'default': a += ['--' + c['mode']]
    if c['k']: a += ['-k', ','.join(map(str, c['k']))]
    if 'r1' in c:
        S.write(work + '/1.fa', c['r1']); S.write(work + '/2.fa', c['r2']); a += ['-1', '1.fa', '-2', '2.fa']
    f = 's.fq' if c['hammer'] else 's.fa'
    if c['reads']: S.write(work + '/' + f, c['reads'], c.get('quals')); a += ['-s', f]
    r = subprocess.run(a, cwd=work, capture_output=True, text=True, timeout=600)
    if r.returncode: return None
    c['contigs'] = S.readfa(work + '/out/contigs.fasta'); c['scaffolds'] = S.readfa(work + '/out/scaffolds.fasta')
    c['core_contigs'] = S.readfa(work + '/out/misc/assembled_contigs.fasta')
    return c if c['contigs'] is not None else None


if __name__ == '__main__':
    out = sys.argv[1]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 120
    with ThreadPoolExecutor(4) as ex:
        direct = [x for x in ex.map(lambda s: run_corrector(corrector_case(s)), range(n)) if x]
    with open(os.path.join(out, 'spades_r27a_corrector_real.jsonl'), 'w') as f:
        for x in direct: f.write(json.dumps(x, separators=(',', ':')) + '\n')
    W = tempfile.mkdtemp(prefix='spades_careful_')
    cases = [careful_case(s, k) for k, start, m in (('asm', 20000, n), ('hammer', 23000, n // 3), ('mixed', 25000, n // 2)) for s in range(start, start + m)]
    cases = [c for c in cases if c and sum(map(len, c['reads'] + c.get('r1', []) + c.get('r2', []))) <= 30000]
    with ThreadPoolExecutor(4) as ex:
        rows = [x for x in ex.map(lambda t: run_careful(t[1], os.path.join(W, 'c%d' % t[0])), enumerate(cases)) if x]
    shutil.rmtree(W, ignore_errors=True)
    with open(os.path.join(out, 'spades_r27a_careful_real.jsonl'), 'w') as f:
        for x in rows: f.write(json.dumps(x, separators=(',', ':')) + '\n')
    print(len(direct), 'corrector rows;', len(rows), 'careful rows;',
          sum(x['contigs'] != x['core_contigs'] for x in rows), 'of them changed by the corrector')
