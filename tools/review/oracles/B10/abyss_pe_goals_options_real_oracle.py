#!/usr/bin/env python3
"""Real `abyss-pe` 2.3.7 (apt `abyss`) rows for P40: single-end reads only (`se=` without `lib`, also with `mp=`), the goals `unitigs unitigs-graph`,
`contigs contigs-graph` and `scaffolds scaffolds-graph stats`, and the per-stage `*_OPTIONS` variables (also `NAME_de`, `SCAFFOLD_DE_S`, `SCAFFOLD_DE_N`).

Each row is one run in Bloom (`B=`) or single-process `ABYSS` mode: the inputs, the variables, the options as typed values (`stages`, the JSON of
AbyssPeStageOptions), the exit code and every file written (without .sam.gz and links).

Usage: python3 -I abyss_pe_goals_options_real_oracle.py OUT.jsonl [N=300] [SEED0=4000000] [--single]
       python3 -I abyss_pe_goals_options_real_oracle.py --select OUT.jsonl IN.jsonl   (the frozen corpus: every goal and option several times, small rows first;
       gzip -n into TestData/Assembly/abyss_pe_goals_options_real_oracle.jsonl.gz)."""
import gzip, json, os, random, shutil, subprocess, sys, tempfile

ENV = dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT='1', OMPI_ALLOW_RUN_AS_ROOT_CONFIRM='1')
rc = lambda s: s[::-1].translate(str.maketrans('ACGTacgt', 'TGCAtgca'))
seq = lambda r, n: ''.join(r.choice('ACGT') for _ in range(n))
mutate = lambda r, s, p: ''.join(r.choice([c for c in 'ACGT' if c != b]) if p and r.random() < p else b for b in s)


def genome(r):
    g = seq(r, r.randint(300, 700))
    for _ in range(r.randint(1, 4)):
        t = r.randrange(4)
        if t == 0: u = seq(r, r.randint(25, 150)); g += u + seq(r, r.randint(120, 500)) + u + seq(r, r.randint(120, 500))
        elif t == 1: u = seq(r, r.randint(5, 40)); g += u * r.randint(2, 6) + seq(r, r.randint(200, 600))
        elif t == 2: u = seq(r, r.randint(30, 100)); g += u + seq(r, r.randint(200, 500)) + rc(u) + seq(r, r.randint(200, 500))
        else: g += seq(r, r.randint(300, 900))
    return g


# stage option -> (program option, values); None = a flag (value False is written as the negating flag)
def flag(on, off=None):
    return ('flag', on, off)


STAGES = {
    'abyss': ('ABYSS_OPTIONS', {'chastity': flag(None, '--no-chastity'), 'trimMasked': flag(None, '--no-trim-masked')}),
    'rResolver': ('RRESOLVER_OPTIONS', {'threshold': ('-t', [1, 2, 8]), 'extract': ('-x', [1, 2, 8]), 'minTests': ('-m', [5, 10]),
                                        'maxTests': ('-M', [20, 60]), 'branching': ('-n', [1, 5]), 'maxReadSize': ('-R', [60, 500]), 'bloomFactor': ('-f', [0.5, 2.0])}),
    'filterGraph': ('FILTERGRAPH_OPTIONS', {'minCoverage': ('-c', [2, 5]), 'maxCoverage': ('-C', [20, 60]), 'minLength': ('-l', [40, 100]),
                                            'maxLength': ('-L', [500, 2000]), 'minOverlap': ('-m', [0, 5, 20]), 'islandLength': ('-T', [100, 500]),
                                            'tipLength': ('-t', [50, 200]), 'shim': flag('--shim', '--no-shim'), 'shimMaxDegree': ('--shim-max-degree=', [0, 2, 5]),
                                            'assemble': flag('--assemble', None)}),
    'popBubbles': ('POPBUBBLES_OPTIONS', {'maxBranches': ('-a', [0, 1, 4]), 'bubbleLength': ('-b', [0, 40, 100]), 'identity': ('-p', [0.5, 0.99]),
                                          'minCoverage': ('-c', [5, 20]), 'scaffold': flag('--scaffold', None)}),
    'map': ('MAP_OPTIONS', {'minAlign': ('-l', [25, 50, 60])}),
    'fixMate': ('FIXMATE_OPTIONS', {'minAlign': ('-l', [25, 50]), 'printAll': flag('--all', None)}),
    'distanceEst': ('DISTANCEEST_OPTIONS', {'minMapQuality': ('-q', [0, 1, 50]), 'minDistance': ('--mind=', [-5, 0, 50]), 'maxDistance': ('--maxd=', [100, 1000]),
                                            'method': ('--', ['median', 'mean', 'mle'])}),
    'scaffoldDistanceEst': ('SCAFFOLD_DE_OPTIONS', {'minMapQuality': ('-q', [0, 50]), 'maxDistance': ('--maxd=', [500, 3000]), 'method': ('--', ['median', 'mean', 'mle'])}),
    'overlap': ('OVERLAP_OPTIONS', {'minOverlap': ('-m', [0, 1, 30]), 'scaffold': flag(None, '--no-scaffold'), 'maskRepeat': flag(None, '--no-merge-repeat')}),
    'simpleGraph': ('SIMPLEGRAPH_OPTIONS', {'minPairs': ('-n', [1, 20]), 'seedLength': ('-s', [50, 800]), 'distanceError': ('-d', [0, 30]),
                                            'scaffold': flag(None, '--no-scaffold'), 'extend': flag('--extend', None)}),
    'mergePaths': ('MERGEPATHS_OPTIONS', {'seedLength': ('-s', [0, 50, 800]), 'genomeSize': ('-G', [1000, 100000]), 'greedy': flag('--greedy', None)}),
    'pathConsensus': ('PATHCONSENSUS_OPTIONS', {'distanceError': ('-d', [0, 30]), 'branches': ('-a', [0, 1, 8]), 'identity': ('-p', [0.5, 1.0])}),
    'scaffold': ('SCAFFOLD_OPTIONS', {'n': ('-n', ['1', '3', '2-6']), 's': ('-s', ['100', '500', '100-1000']), 'minGap': ('--min-gap=', [1, 200]),
                                      'maxGap': ('--max-gap=', [10, 300]), 'complex': flag('--complex', None), 'lineSearch': flag('--line', None)}),
    'longSeqDist': ('LONGSEQDIST_OPTIONS', {'minGap': ('--min-gap=', [1, 500])}),
    'fac': ('FAC_OPTIONS', {'minLength': ('-t', [0, 100, 1000]), 'genomeSize': ('-G', [3000, 100000]), 'countAmbiguous': flag('--count-ambig', None),
                            'trimMasked': flag('--trim-masked', None)}),
}


def option(r, key):
    """One value of one option of a stage: (typed value, command-line text)."""
    kind = STAGES[key][1]
    name = r.choice(sorted(kind))
    spec = kind[name]
    if spec[0] == 'flag':
        on = spec[1] is not None
        return name, on, spec[1] if on else spec[2]
    v = r.choice(spec[1])
    text = '--' + v if spec[0] == '--' else spec[0] + str(v)
    typed = {'median': 'Median', 'mean': 'Mean', 'mle': 'MaximumLikelihood'}.get(v, v)
    return name, typed, text


def case(seed, single=False):
    r = random.Random(seed)
    g = genome(r)
    g2 = mutate(r, g, r.choice([.001, .004])) if r.random() < .4 else g
    rl = r.randint(60, 90)
    k = r.choice([21, 25, 31, 41])
    err = r.choice([0, 0, .002])
    mode = r.choice(['se', 'se', 'se+mp', 'pe', 'pe', 'pe+mp'])
    libs, se = [], []
    cov = r.choice([15, 25])

    def library(name, insert, cov, pe, mp):
        r1, r2 = [], []
        for _ in range(int(len(g) * cov / (2 * rl)) + 2):
            src = g if r.random() < .5 else g2
            f = max(rl, int(r.gauss(insert, insert / 15)))
            if f >= len(src): continue
            i = r.randrange(0, len(src) - f); s = src[i:i + f]
            if r.random() < .5: s = rc(s)
            a, b = s[:rl], rc(s[-rl:])
            if mp: a, b = rc(a), rc(b)
            r1.append(mutate(r, a, err)); r2.append(mutate(r, b, err))
        if r1: libs.append({'name': name, 'pe': pe, 'mp': mp, 'r1': r1, 'r2': r2})

    if mode.startswith('pe'):
        library('pa', r.randint(2 * rl + 40, 450), cov, True, False)
    if mode.endswith('mp'):
        library('ma', r.randint(700, min(1200, max(700, len(g) - 50))), 10, False, True)
    if mode.startswith('se') or r.random() < .15:
        for _ in range(int(len(g) * (cov if mode.startswith('se') else 3) / rl)):
            i = r.randrange(0, len(g) - rl)
            s = mutate(r, (g if r.random() < .5 else g2)[i:i + rl], err)
            se.append(rc(s) if r.random() < .5 else s)

    params = {'k': k, 's': r.choice([100, 200, 500]), 'n': r.choice([2, 3, 5])}
    if r.random() < .5: params['B'] = r.choice(['100k', '1M'])
    if mode.endswith('mp'): params['N'] = r.choice([2, 3, 5])
    goal = r.choice(['', '', '', 'unitigs', 'contigs', 'scaffolds']) if mode.startswith('se') else r.choice(['', '', '', '', 'unitigs', 'contigs'])
    # without a named goal abyss-pe demands B or np (the error rule is then the default goal): with neither, paired rows name the default goals
    if not any(l['pe'] or l['mp'] for l in libs) and goal == '': params.setdefault('B', '1M')
    long = None
    if goal in ('', 'scaffolds') and r.random() < .15:
        a, b = len(g) // 4, len(g) // 2
        long = [g[a - 100 if a > 100 else 0:b + 100], g[b:]]

    stages, options = {}, {}
    chosen = 1 if single else r.choice([0, 1, 1, 2, 2, 3])
    pool = [key for key in STAGES
            if (key != 'rResolver' or 'B' in params) and (key != 'longSeqDist' or long)
            and (key not in ('map', 'fixMate', 'distanceEst') or libs) and (key != 'scaffoldDistanceEst' or mode.endswith('mp'))
            and (key not in ('scaffold', 'fac') or goal in ('', 'scaffolds'))]
    for key in r.sample(pool, min(chosen, len(pool))):
        name, typed, text = option(r, key)
        stages[key] = {name: typed}
        options[STAGES[key][0]] = text
    extra = {}
    if libs and r.random() < (.0 if single else .1):
        target = r.choice(libs)
        name, typed, text = option(r, 'distanceEst')
        target['de'] = {name: typed}
        options[target['name'] + '_de'] = text
    if mode.endswith('mp') and not single and r.random() < .2:
        extra['scaffoldDeS'] = r.choice([50, 300]); options['SCAFFOLD_DE_S'] = extra['scaffoldDeS']
    if mode.endswith('mp') and not single and r.random() < .2:
        extra['scaffoldDeN'] = r.choice([1, 8]); options['SCAFFOLD_DE_N'] = extra['scaffoldDeN']
    unchaste, masked = [], []
    if 'abyss' in stages:                       # reads that the option changes: chastity flags and lower-case ends (single-end reads only)
        if not se:
            i = r.randrange(0, len(g) - rl)
            se = [g[i:i + rl] for _ in range(3)]
        unchaste = sorted(r.sample(range(len(se)), min(len(se), 10)))
        for i in sorted(r.sample(range(len(se)), min(len(se), 25))):
            cut = r.randint(1, 20)
            se[i] = se[i][:-cut] + se[i][-cut:].lower(); masked.append(i)
    row = dict(seed=seed, mode=mode, params=params, goal=goal, libs=libs, se=se, unchaste=unchaste, long=long, stages=stages, options=options, **extra)
    return row


def run(row):
    d = tempfile.mkdtemp()
    try:
        args = ['abyss-pe', '-C', d, 'name=x', 'j=1'] + ['%s=%s' % kv for kv in row['params'].items()]
        args += ['%s=%s' % kv for kv in row['options'].items()]
        inputs = []
        for lib in row['libs']:
            names = []
            for mate, key in ((1, 'r1'), (2, 'r2')):
                p = '%s_%d.fa' % (lib['name'], mate); names.append(p)
                open(os.path.join(d, p), 'w').write(''.join('>%sq%d/%d\n%s\n' % (lib['name'], i, mate, s) for i, s in enumerate(lib[key])))
            args.append('%s=%s' % (lib['name'], ' '.join(names))); inputs += names
        pes = [l['name'] for l in row['libs'] if l['pe']]; mps = [l['name'] for l in row['libs'] if l['mp']]
        if pes: args.append('lib=' + ' '.join(pes))
        if mps: args.append('mp=' + ' '.join(mps))
        if row['se']:
            bad = set(row['unchaste'])
            open(os.path.join(d, 'se.fa'), 'w').write(''.join('>s%d%s\n%s\n' % (i, ' 1:Y:0:ACGT' if i in bad else '', s) for i, s in enumerate(row['se'])))
            args.append('se=se.fa'); inputs.append('se.fa')
        if row['long']:
            open(os.path.join(d, 'long.fa'), 'w').write(''.join('>lng_%d\n%s\n' % x for x in enumerate(row['long'])))
            args += ['long=lng', 'lng=long.fa']; inputs.append('long.fa')
        named = row['goal'] or ('' if 'B' in row['params'] else 'scaffolds')
        goals = {'': [], 'unitigs': ['unitigs', 'unitigs-graph'], 'contigs': ['contigs', 'contigs-graph'],
                 'scaffolds': ['scaffolds', 'scaffolds-graph'] + (['long-scaffs', 'long-scaffs-graph'] if row['long'] else []) + ['stats']}
        args += goals[named]
        try:
            p = subprocess.run(args, capture_output=True, env=ENV, timeout=120)
        except subprocess.TimeoutExpired:
            return None
        files = {}
        for name in sorted(os.listdir(d)):
            path = os.path.join(d, name)
            if name in inputs or os.path.islink(path) or name.endswith('.gz') or '.fa.' in name and not name.endswith('.fai'): continue
            files[name] = open(path, encoding='latin-1').read()
        stderr = p.stderr.decode(errors='replace')
        return dict(row, exit=p.returncode, files=files if p.returncode == 0 else {}, error=stderr[-400:] if p.returncode else '')
    finally:
        shutil.rmtree(d, ignore_errors=True)


def measure(row):
    """A single-option row with `effective`: the files (or the exit code) differ from the run without the option."""
    result = run(row)
    if result and len(row['options']) == 1:
        plain = run(dict(row, options={}))
        result['effective'] = bool(plain) and (plain['exit'], plain['files']) != (result['exit'], result['files'])
    return result


def features(row):
    fs = {'mode=' + row['mode'], 'goal=' + row['goal'], 'B' if 'B' in row['params'] else 'ABYSS'}
    for key, value in row['stages'].items():
        fs.update('%s.%s' % (key, name) for name in value)
    fs.update(x for x in ('scaffoldDeS', 'scaffoldDeN', 'long') if row.get(x))
    if any('de' in l for l in row['libs']): fs.add('NAME_de')
    if row['exit']: fs.add('fail')
    if row.get('effective'):
        fs.update('effective ' + x for x in list(fs) if '.' in x)
    return fs


def select(out, source):
    rows = [json.loads(l) for l in open(source)]
    rows.sort(key=lambda r: len(gzip.compress(json.dumps(r).encode(), 6, mtime=0)))
    seen, chosen = {}, []
    for row in (x for x in rows if x.get('effective')):           # first the smallest effective row of every option
        new = [x for x in features(row) if x.startswith('effective ') and x not in seen]
        if not new: continue
        chosen.append(row)
        for x in features(row): seen[x] = seen.get(x, 0) + 1
    for row in rows:
        if row in chosen: continue
        want = 3 if any(x.startswith(('mode=', 'goal=')) for x in features(row)) else 1
        new = [x for x in features(row) if seen.get(x, 0) < (want if x.startswith(('mode=', 'goal=')) else 1)]
        if not new: continue
        chosen.append(row)
        for x in features(row): seen[x] = seen.get(x, 0) + 1
    with open(out, 'w') as f:
        for row in sorted(chosen, key=lambda r: r['seed']):
            f.write(json.dumps(row, separators=(',', ':')) + '\n')


def main():
    if sys.argv[1] == '--select':
        return select(sys.argv[2], sys.argv[3])
    single = '--single' in sys.argv
    sys.argv = [a for a in sys.argv if a != '--single']
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    seed0 = int(sys.argv[3]) if len(sys.argv) > 3 else 4000000
    from concurrent.futures import ThreadPoolExecutor
    with open(sys.argv[1], 'w') as out, ThreadPoolExecutor(4) as pool:
        for row in pool.map(lambda i: measure(case(seed0 + i, single)), range(n)):
            if row:
                out.write(json.dumps(row, separators=(',', ':')) + '\n')


if __name__ == '__main__':
    main()
