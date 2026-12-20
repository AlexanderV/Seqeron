#!/usr/bin/env python3
"""Real-binary runner for the `spades.py` driver defaults and options that the port had to add (R16-WP10, F1390-F1399; A23-10).

Generates small genomes (optional repeat) and reads with substitution errors (single-end or one paired-end library, FASTA, `--only-assembler`), runs the apt `spades.py` (spades 3.15.5+dfsg)
with the option sets below and records per case: the reads (start * 2 + strand + sparse edits, the compact form of spades_paired_real.py), the library layout and, for every run, the command line
options, the `K*` directories that were created (= the k list the driver chose), `before_rr.fasta` (contigs of the graph before repeat resolution), the final `contigs.fasta` and `scaffolds.fasta`.

Usage:  python3 -I spades_modes_real.py KIND SEED N OUT.jsonl
  preset  explicit -k; runs: base, careful, isolate, sc, sc_careful   (error rates 1-3 %, coverage 15-30; the presets change tip / bulge / EC parameters, so errors separate them; rows without any effect are thinned to one in five)
  cov     explicit -k; runs: base, cov_auto, cov_value (a float in [2, 12]), cov_off   (an extra 400-600 base segment at coverage 2-6 beside the main genome at 20-40: the model's low threshold and the values separate it)   (rows on which neither cutoff changes the graph are thinned to one in five)
  autok   no -k (`-k auto`): read length 40 .. 260 (single-end and paired); runs: auto, auto_sc (the --sc driver keeps K_MERS_SHORT)
  norr    explicit -k, one library; runs: base, disable_rr
  careful runs: base, careful, careful_init (the generated K*/configs of --careful with the pre-R16 `init_clean.tip_condition` / `ec_condition` of simplification.info restored through --configs-dir); only rows
          where careful differs from careful_init are kept (the initial tip clipper / EC remover must not run under --careful: F1391); error rates 2-5 %
  pack    OUT.jsonl IN.jsonl ...   concatenates the corpora of the kinds above in the given order and renumbers `id` (the embedded spades_r16_modes_real.jsonl: preset, careful, autok, cov, norr)
  isomode SEED N   --isolate against --isolate with `mode base` in isolate_mode.info (through --configs-dir) on N generated paired datasets: the `mode isolate` token changes nothing (R16-WP10: 14 of 14 equal)
  smode   SM-CORPUS.jsonl[.gz] N   --sc against --sc with `scaffolding_mode old_pe_2015` (the mda_mode.info value `old` replaced through --configs-dir) on the first N rows of a PathExtend corpus of the
          tests (spades_r14_pe_real: paired-end only, spades_r15c_mp_real: with hq-mate-pair libraries): prints per row whether the final contigs / scaffolds differ (R16-WP10: 0 of 33 / 22 of 22)
Nothing here is built or run from downloaded code (the binary is the installed apt package)."""
import json, os, random, subprocess, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_paired_real as pr  # noqa: E402

RUNS = {
    'base': ['--only-assembler'],
    'careful': ['--only-assembler', '--careful'],
    'isolate': ['--isolate'],
    'sc': ['--sc', '--only-assembler'],
    'careful_init': None,
    'sc_careful': ['--sc', '--only-assembler', '--careful'],
    'cov_auto': ['--only-assembler', '--cov-cutoff', 'auto'],
    'cov_off': ['--only-assembler', '--cov-cutoff', 'off'],
    'auto': ['--only-assembler'],
    'auto_sc': ['--sc', '--only-assembler'],
    'disable_rr': ['--only-assembler', '--disable-rr'],
}


_CAREFUL_INIT_CONFIGS = []


def careful_init_configs():
    """A copy of /usr/share/spades/configs whose careful_mode.info keeps the tip / EC conditions of the initial cleaning (the behaviour of the port before R16-WP10)."""
    if not _CAREFUL_INIT_CONFIGS:
        import shutil
        d = tempfile.mkdtemp()
        shutil.copytree('/usr/share/spades/configs', d + '/configs')
        p = d + '/configs/debruijn/careful_mode.info'
        text = open(p).read()
        assert 'tip_condition   ""' in text and 'ec_condition    ""' in text
        open(p, 'w').write(text.replace('tip_condition   ""', 'tip_condition   "{ tc_lb 3.5, cb auto }"').replace('ec_condition    ""', 'ec_condition    "{ ec_lb 10, cb 2.0 }"'))
        _CAREFUL_INIT_CONFIGS.append(d + '/configs')
    return _CAREFUL_INIT_CONFIGS[0]


def make_genome(rng, size):
    g = pr.rs(rng, size)
    if rng.random() < 0.4 and size >= 2000:
        g = g[:size // 2] + g[300:300 + rng.choice([60, 120, 200])] + g[size // 2:]
    return g


def make_reads(rng, genome, rl, err, cov, paired, insert, sd, island=None):
    """Reads over the genome; `island` = (start, coverage): the genome from `start` on is a separate segment sequenced at its own (low) coverage, as a contaminant or an unevenly amplified region."""
    parts = [(0, len(genome), cov)] if island is None else [(0, island[0], cov), (island[0], len(genome), island[1])]
    specs = []
    for st, en, c in parts:
        if paired:
            pairs = pr.sim_pairs(rng, genome, [[st, en]], rl, insert, sd, c, err, 'fr', 0)
            specs += [x for a, b in pairs for x in (a, b)]
        else:
            for _ in range(max(2, int(c * (en - st) / rl))):
                start = rng.randint(st, en - rl)
                strand = rng.randint(0, 1)
                edits = []
                for off in range(rl):
                    if err and rng.random() < err:
                        edits.append([off, rng.choice('ACGT'.replace(genome[start + off], ''))])
                specs.append([start, strand, edits])
    return specs, [pr.materialize(genome, rl, x) for x in specs]


def run_real(w, name, args_, ks, reads, paired):
    out = f'{w}/out_{name}'
    args = ['spades.py'] + args_
    if ks:
        args += ['-k', ','.join(map(str, ks))]
    args += ['-t', '1', '--disable-gzip-output', '-o', out]
    if paired:
        f1, f2 = f'{w}/l_1.fa', f'{w}/l_2.fa'
        if not os.path.exists(f1):
            with open(f1, 'w') as a, open(f2, 'w') as b:
                for j in range(0, len(reads), 2):
                    a.write(f'>p{j // 2}/1\n{reads[j]}\n'); b.write(f'>p{j // 2}/2\n{reads[j + 1]}\n')
        args += ['--pe1-1', f1, '--pe1-2', f2, '--pe1-fr']
    else:
        f1 = f'{w}/s.fa'
        if not os.path.exists(f1):
            with open(f1, 'w') as a:
                for j, r in enumerate(reads):
                    a.write(f'>s{j}\n{r}\n')
        args += ['-s', f1]
    subprocess.run(args, cwd=w, capture_output=True, text=True)
    if not os.path.exists(f'{out}/before_rr.fasta'):
        return None
    rec = dict(args=args_, kdirs=sorted((d for d in os.listdir(out) if d.startswith('K')), key=lambda d: int(d[1:])), beforeRr=pr.fasta(f'{out}/before_rr.fasta'))
    for key, fn in (('contigs', 'contigs.fasta'), ('scaffolds', 'scaffolds.fasta')):
        rec[key] = pr.fasta(f'{out}/{fn}') if os.path.exists(f'{out}/{fn}') else []
    return rec


def gen(kind, seed, n, outp):
    rng = random.Random(seed)
    rows = []
    while len(rows) < n:
        size = rng.choice([1500, 2000, 2500])
        rl = 100
        paired = kind != 'cov' or rng.random() < 0.5
        err, cov = rng.choice([0.01, 0.02, 0.03]), rng.choice([20, 30, 40])
        if kind == 'careful':
            err, cov = rng.choice([0.02, 0.03, 0.05]), rng.choice([12, 20, 30])
        ks = rng.choice([[21, 33], [21, 33, 55], [25], [21, 33, 55]])
        if kind == 'autok':
            rl = rng.choice([40, 50, 60, 76, 100, 130, 150, 151, 200, 250, 260])
            size = max(size, 4 * rl + 600)
            ks = None
            err, cov = rng.choice([0.0, 0.005, 0.01]), rng.choice([15, 20])
        genome = make_genome(rng, size)
        island = None
        if kind == 'cov':
            island = (len(genome), rng.choice([2, 3, 4, 6]))
            genome += pr.rs(rng, rng.choice([400, 600]))
        insert, sd = (max(2 * rl + 60, rng.choice([250, 300, 400])), 20) if paired else (0, 0)
        specs, reads = make_reads(rng, genome, rl, err, cov, paired, insert, sd, island)
        if paired and len(reads) % 2:
            reads = reads[:-1]; specs = specs[:-1]
        value = round(rng.uniform(2, 12), 1)
        plan = {'preset': ['base', 'careful', 'isolate', 'sc', 'sc_careful'],
                'cov': ['base', 'cov_auto', 'cov_value', 'cov_off'],
                'autok': ['auto', 'auto_sc'],
                'norr': ['base', 'disable_rr'],
                'careful': ['base', 'careful', 'careful_init']}[kind]
        runs = {}
        with tempfile.TemporaryDirectory() as w:
            for name in plan:
                a = ['--only-assembler', '--cov-cutoff', str(value)] if name == 'cov_value' else (RUNS['careful'] + ['--configs-dir', careful_init_configs()] if name == 'careful_init' else RUNS[name])
                res = run_real(w, name, a, ks, reads, paired)
                if res is None:
                    runs = None
                    break
                runs[name] = res
        if runs is None:
            continue
        canon = lambda l: sorted(min(x, pr.rc(x)) for x in l)
        graph = lambda name: canon(runs[name]['beforeRr'])
        if kind == 'careful' and graph('careful') == graph('careful_init'):
            continue
        # keep every row on which an option changes the graph and one neutral row in five (rows without any effect do not test the option)
        if kind == 'preset' and graph('sc') == graph('base') and graph('careful') == graph('base') and graph('sc_careful') == graph('sc') and rng.random() > 0.2:
            continue
        if kind == 'cov' and graph('cov_auto') == graph('base') and graph('cov_value') == graph('base') and rng.random() > 0.2:
            continue
        rows.append(dict(id=len(rows), kind=kind, ks=ks, genome=genome, readLength=rl, reads=[sp[0] * 2 + sp[1] for sp in specs], edits={str(i): sp[2] for i, sp in enumerate(specs) if sp[2]},
                         paired=paired, libs=([dict(idx=[0, len(specs) // 2], orient='fr', insert=float(insert), sd=float(sd))] if paired else []), runs=runs))
    with open(outp, 'w') as f:
        for r in rows:
            f.write(json.dumps(r, separators=(',', ':')) + '\n')
    print('rows', len(rows))


def isomode(seed, n):
    import shutil
    cfg = tempfile.mkdtemp()
    shutil.copytree('/usr/share/spades/configs', cfg + '/configs')
    iso = cfg + '/configs/debruijn/isolate_mode.info'
    text = open(iso).read()
    assert 'mode isolate' in text
    open(iso, 'w').write(text.replace('mode isolate', 'mode base'))
    rng = random.Random(seed)
    same = total = 0
    while total < n:
        genome = make_genome(rng, rng.choice([2000, 3000]))
        specs, reads = make_reads(rng, genome, 100, rng.choice([0.01, 0.02, 0.03]), rng.choice([15, 25, 40]), True, 300, 20)
        reads = reads[:len(reads) // 2 * 2]
        with tempfile.TemporaryDirectory() as w:
            a = run_real(w, 'a', ['--isolate'], None, reads, True)
            shutil.rmtree(w + '/out_a')
            b = run_real(w, 'a', ['--isolate', '--configs-dir', cfg + '/configs'], None, reads, True)
        if a is None or b is None:
            continue          # spades-core aborted (too little coverage): not a case
        total += 1
        same += a['beforeRr'] == b['beforeRr'] and a['contigs'] == b['contigs'] and a['scaffolds'] == b['scaffolds']
    print('equal', same, 'of', total)


def smode(path, n):
    import gzip, shutil
    cfg = tempfile.mkdtemp()
    shutil.copytree('/usr/share/spades/configs', cfg + '/configs')
    mda = cfg + '/configs/debruijn/mda_mode.info'
    text = open(mda).read()
    assert '    scaffolding_mode old\n' in text
    open(mda, 'w').write(text.replace('    scaffolding_mode old\n', '    scaffolding_mode old_pe_2015\n'))
    rows = [json.loads(l) for l in (gzip.open(path, 'rt') if path.endswith('.gz') else open(path))][:n]

    def run(r, extra):
        reads = [pr.materialize(r['genome'], r['readLength'], [v // 2, v % 2, r['edits'].get(str(i), [])]) for i, v in enumerate(r['reads'])]
        with tempfile.TemporaryDirectory() as w:
            args = ['spades.py', '--sc', '--only-assembler', '-k', ','.join(map(str, r['ks'])), '-t', '1', '--disable-gzip-output', '-o', w + '/out'] + extra
            counts = {}
            for li, l in enumerate(r['libs']):
                idx = l['idx']
                idx = list(range(idx[0], idx[1])) if len(idx) == 2 else idx
                t = l.get('type', 'pe')
                counts[t] = counts.get(t, 0) + 1
                f1, f2 = f'{w}/l{li}_1.fa', f'{w}/l{li}_2.fa'
                with open(f1, 'w') as a, open(f2, 'w') as b:
                    for j in idx:
                        a.write(f'>p{j}/1\n{reads[2 * j]}\n'); b.write(f'>p{j}/2\n{reads[2 * j + 1]}\n')
                args += [f'--{t}{counts[t]}-1', f1, f'--{t}{counts[t]}-2', f2, f'--{t}{counts[t]}-{l["orient"]}']
            subprocess.run(args, cwd=w, capture_output=True)
            o = w + '/out'
            if not os.path.exists(o + '/before_rr.fasta'):
                return None
            return pr.fasta(o + '/contigs.fasta'), (pr.fasta(o + '/scaffolds.fasta') if os.path.exists(o + '/scaffolds.fasta') else [])

    differ = total = 0
    for r in rows:
        a, b = run(r, []), run(r, ['--configs-dir', cfg + '/configs'])
        if a is None or b is None:
            continue
        total += 1
        d = (a[0] != b[0], a[1] != b[1])
        differ += any(d)
        print(r['id'], r.get('mode'), d)
    print('differ', differ, 'of', total)


if __name__ == '__main__':
    if sys.argv[1] == 'pack':
        with open(sys.argv[2], 'w') as out:
            n = 0
            for path in sys.argv[3:]:
                for line in open(path):
                    row = json.loads(line)
                    row['id'] = n
                    n += 1
                    out.write(json.dumps(row, separators=(',', ':')) + '\n')
        print('packed', n)
    elif sys.argv[1] == 'isomode':
        isomode(int(sys.argv[2]), int(sys.argv[3]))
    elif sys.argv[1] == 'smode':
        smode(sys.argv[2], int(sys.argv[3]))
    else:
        gen(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
