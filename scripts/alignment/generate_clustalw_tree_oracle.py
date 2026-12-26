#!/usr/bin/env python3
"""ALIGN-MULTI-001 (audit A2-14f, B09 WP105 / F396) oracle: the ClustalW 2.1 tree commands, run for real.

Seqeron API: ClustalWProgram.Execute (stdout / stderr / exit code / files of the program) and ClustalWProgram.Run (files only).

Reference (run here): the installed `clustalw` 2.1 (Debian 2.1+lgpl-7, -O2).  Every case is run TWICE in two fresh temporary directories;
a case whose two runs differ in stdout / stderr / exit code / any output file is NOT an oracle row (it is listed in the side file
`<OUT>.nondeterministic.txt` and counted in the summary), the program's own non-determinism is recorded, never hidden.

Groups (>= 300 sets each):
  tree        -TREE (NJ) on DNA / protein sets, 2..14 sequences, name styles, -TYPE, -QUIET, -INFILE / bare file name, -CLUSTERING=NJ
  bootstrap   -BOOTSTRAP[=n] (default 1000 trials; n = 1 ... 400, invalid values), with -SEED / -KIMURA / -TOSSGAPS / -BOOTLABELS
  outputtree  -OUTPUTTREE=nj|phylip|dist|nexus (several, invalid) with -TREE and -BOOTSTRAP
  kimura      -KIMURA with -TREE / -BOOTSTRAP / -OUTPUTTREE=dist, DNA and protein, divergent sets (the overspill warnings)
  tossgaps    -TOSSGAPS on gapped input (-TREE / -BOOTSTRAP)
  pim         -PIM (the percent-identity matrix .pim and its stdout echo)
  stats       -STATS=file with -TREE / -BOOTSTRAP / -CONVERT / -ALIGN (for -ALIGN only the files are compared; the log line carries the clock)
  seed        -SEED=n with -BOOTSTRAP (valid / invalid / edge values)
  bootlabels  -BOOTLABELS=node|branch with -BOOTSTRAP

Output: JSON lines (gzip):
  {"id","group","mode","args":[...],"files":{name:text},"stdout","stderr","rc","out":{name:text}}
`mode` is "full" (stdout, stderr, rc and every output file are compared) or "files" (only `out`, for -ALIGN: the progress text of the alignment itself is
not emulated).  For -STATS with -ALIGN the time in `logging job: x on <asctime>` is masked as `<TIME>`.
Usage: python3 scripts/alignment/generate_clustalw_tree_oracle.py OUTFILE.jsonl.gz [setsPerGroup=300] [seed=15]      (needs `clustalw` on PATH)
"""
import gzip, json, os, random, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

TIMEOUT = 60
# the program under test: the installed `clustalw`, or the binary named by CLUSTALW_ORACLE_BIN (the -O0 build of the hand-off package for -CLUSTERING=UPGMA)
BIN = os.environ.get('CLUSTALW_ORACLE_BIN', 'clustalw')
TIME_RE = re.compile(r'( on )\w{3} \w{3} [ \d]\d \d\d:\d\d:\d\d \d{4}')
DNA = 'ACGT'
AA = 'ACDEFGHIKLMNPQRSTVWY'


# ----------------------------------------------------------------------------------------------------------------------- running
def read_dir(d, inputs):
    out = {}
    for n in sorted(os.listdir(d)):
        p = os.path.join(d, n)
        if not os.path.isfile(p):
            continue
        with open(p, 'rb') as f:
            t = f.read().decode('latin-1')
        if n in inputs and inputs[n] == t:
            continue
        out[n] = t
    return out


def run_once(args, files):
    d = tempfile.mkdtemp(prefix='cwo')
    try:
        for n, t in files.items():
            with open(os.path.join(d, n), 'wb') as f:
                f.write(t.encode('latin-1'))
        try:
            # a clean environment: the program gets nothing but PATH (no MODE / HOME-like variables of the host)
            r = subprocess.run([BIN] + args, capture_output=True, cwd=d, timeout=TIMEOUT, env={'PATH': os.environ.get('PATH', '/usr/bin:/bin')})
            rc, so, se = r.returncode, r.stdout.decode('latin-1'), r.stderr.decode('latin-1')
        except subprocess.TimeoutExpired:
            return None
        return rc, so, se, read_dir(d, files)
    finally:
        shutil.rmtree(d, ignore_errors=True)


def mask(res):
    rc, so, se, out = res
    out = {n: TIME_RE.sub(r'\1<TIME>', t) for n, t in out.items()}
    return rc, so, se, out


def run_case(case):
    a = run_once(case['args'], case['files'])
    b = run_once(case['args'], case['files'])
    if a is None or b is None:
        return case, 'hang'
    a, b = mask(a), mask(b)
    if a != b:
        return case, 'nondeterministic'
    case['rc'], case['stdout'], case['stderr'], case['out'] = a[0], a[1], a[2], a[3]
    return case, None


# ----------------------------------------------------------------------------------------------------------------------- sequences
def mutate(rnd, seq, alphabet, rate, indel):
    out = []
    for c in seq:
        r = rnd.random()
        if r < rate:
            out.append(rnd.choice(alphabet))
        elif r < rate + indel:
            continue
        elif r < rate + 2 * indel:
            out.append(c)
            out.append(rnd.choice(alphabet))
        else:
            out.append(c)
    return ''.join(out) or rnd.choice(alphabet)


def make_set(rnd, kind=None, n=None, divergence=None, gaps=False, ambiguity=False, minlen=12, maxlen=140):
    kind = kind or rnd.choice(['dna', 'dna', 'protein'])
    alphabet = DNA if kind == 'dna' else AA
    n = n or rnd.choice([2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 8, 9, 10, 12, 14])
    L = rnd.randint(minlen, maxlen)
    root = ''.join(rnd.choice(alphabet) for _ in range(L))
    div = divergence if divergence is not None else rnd.choice([0.0, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75])
    seqs = []
    if div >= 0.9:
        seqs = [''.join(rnd.choice(alphabet) for _ in range(rnd.randint(minlen, maxlen))) for _ in range(n)]
    else:
        # a small tree: sequences derived from a few clade ancestors
        clades = [mutate(rnd, root, alphabet, div / 2, div / 8) for _ in range(rnd.randint(1, 3))]
        for _ in range(n):
            seqs.append(mutate(rnd, rnd.choice(clades), alphabet, div / 2, div / 8))
    if ambiguity:
        amb = 'NRYKMSWN' if kind == 'dna' else 'XBZXJ'
        seqs = [''.join(rnd.choice(amb) if rnd.random() < 0.04 else c for c in s) for s in seqs]
    if gaps:
        seqs = [add_gaps(rnd, s) for s in seqs]
    if kind == 'dna' and rnd.random() < 0.1:
        seqs = [s.replace('T', 'U') for s in seqs]
    return kind, seqs


def add_gaps(rnd, s):
    out = []
    i = 0
    while i < len(s):
        if rnd.random() < 0.05:
            out.append('-' * rnd.randint(1, 5))
        out.append(s[i])
        i += 1
    if rnd.random() < 0.3:
        out.append('-' * rnd.randint(1, 6))
    if rnd.random() < 0.3:
        out.insert(0, '-' * rnd.randint(1, 6))
    return ''.join(out)


def make_names(rnd, n):
    style = rnd.random()
    if style < 0.55:
        return [f's{j + 1}' for j in range(n)]
    if style < 0.75:
        return [f'seq_{rnd.choice("ABCDEFG")}{j + 1:02d}' for j in range(n)]
    if style < 0.9:
        return [f'Species_name_number_{j + 1}' for j in range(n)]
    pool = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_.|-'
    names = []
    seen = set()
    while len(names) < n:
        x = ''.join(rnd.choice(pool) for _ in range(rnd.randint(1, 16)))
        if x[0] in '-.|':
            x = 'x' + x
        if x.lower() in seen:
            continue
        seen.add(x.lower())
        names.append(x)
    return names


def fasta(names, seqs, width=None, rnd=None):
    out = []
    for n, s in zip(names, seqs):
        out.append('>' + n)
        w = width or 60
        for i in range(0, len(s), w):
            out.append(s[i:i + w])
    return '\n'.join(out) + '\n'


def degenerate(rnd):
    """edge sets: one sequence, tiny, identical, all ambiguity, mostly gaps, wildly different lengths, no common residue"""
    kind = rnd.choice(['dna', 'protein'])
    alphabet = DNA if kind == 'dna' else AA
    n = rnd.choice([1, 2, 2, 3, 3, 4, 5])
    what = rnd.choice(['one', 'tiny', 'identical', 'ambiguous', 'gappy', 'lengths', 'disjoint', 'single', 'empty'])
    if what == 'one':
        return kind, [''.join(rnd.choice(alphabet) for _ in range(rnd.randint(5, 40)))]
    if what == 'tiny':
        return kind, [''.join(rnd.choice(alphabet) for _ in range(rnd.randint(1, 3))) for _ in range(n)]
    if what == 'identical':
        s = ''.join(rnd.choice(alphabet) for _ in range(rnd.randint(5, 50)))
        return kind, [s] * max(n, 2)
    if what == 'ambiguous':
        amb = 'N' if kind == 'dna' else 'X'
        return kind, [''.join(rnd.choice([amb, amb, rnd.choice(alphabet)]) for _ in range(rnd.randint(8, 30))) for _ in range(max(n, 2))]
    if what == 'gappy':
        return kind, [''.join(rnd.choice(['-', '-', rnd.choice(alphabet)]) for _ in range(rnd.randint(8, 30))) for _ in range(max(n, 2))]
    if what == 'lengths':
        return kind, [''.join(rnd.choice(alphabet) for _ in range(L)) for L in rnd.sample([2, 3, 8, 30, 90, 150], max(n, 2))]
    if what == 'disjoint':
        return kind, ['A' * rnd.randint(5, 30), 'C' * rnd.randint(5, 30), 'G' * rnd.randint(5, 30), 'T' * rnd.randint(5, 30)][:max(n, 2)] if kind == 'dna' \
            else ['A' * rnd.randint(5, 30), 'W' * rnd.randint(5, 30), 'C' * rnd.randint(5, 30)][:max(n, 2)]
    if what == 'single':
        return kind, [rnd.choice(alphabet)] * max(n, 2)
    return kind, [''.join(rnd.choice(alphabet) for _ in range(10)), '']


def seq_file(rnd, **kw):
    if rnd.random() < 0.12:
        kind, seqs = degenerate(rnd)
    else:
        kind, seqs = make_set(rnd, **kw)
    names = make_names(rnd, len(seqs))
    fname = rnd.choice(['in.fa', 'in.fa', 'seqs.fasta', 'a.b.fa', 'x', 'data.txt', 'in.seq'])
    return kind, fname, fasta(names, seqs, rnd.choice([None, 60, 20, 80])), names, seqs


def case_args(rnd, fname, extra, style=None):
    style = style or rnd.choice(['infile', 'infile', 'bare'])
    first = [f'-INFILE={fname}'] if style == 'infile' else [fname]
    args = first + extra
    return [casing(rnd, a) for a in args]


def casing(rnd, a):
    if not a.startswith('-') or a.upper().startswith('-INFILE') or a.upper().startswith('-OUTFILE') or a.upper().startswith('-STATS'):
        # keep the file part, only the option name may change case
        if '=' in a and a.startswith('-'):
            k, v = a.split('=', 1)
            return rnd.choice([k, k.lower(), k.upper()]) + '=' + v
        return a
    if '=' in a:
        k, v = a.split('=', 1)
        return rnd.choice([k, k.lower(), k.upper()]) + '=' + v
    return rnd.choice([a, a.lower(), a.upper()])


def common_flags(rnd, rate=0.25):
    f = []
    if rnd.random() < rate:
        f.append(rnd.choice(['-TYPE=DNA', '-TYPE=PROTEIN', '-TYPE=dna', '-TYPE=protein', '-TYPE=BAD']))
    if rnd.random() < rate / 2:
        f.append('-QUIET')
    if rnd.random() < rate / 3:
        f.append('-OUTFILE=o.out')
    if rnd.random() < rate / 3:
        f.append('-CLUSTERING=NJ')
    return f


# ----------------------------------------------------------------------------------------------------------------------- groups
def g_tree(rnd, i):
    kind, fname, text, names, seqs = seq_file(rnd, ambiguity=rnd.random() < 0.15, gaps=rnd.random() < 0.2)
    extra = ['-TREE'] + common_flags(rnd)
    return fname, text, extra


def g_bootstrap(rnd, i):
    kind, fname, text, names, seqs = seq_file(rnd, n=rnd.choice([3, 4, 5, 6, 7, 8, 10]), minlen=20, maxlen=90, gaps=rnd.random() < 0.15)
    b = rnd.choice(['-BOOTSTRAP', '-BOOTSTRAP', f'-BOOTSTRAP={rnd.choice([1, 2, 5, 10, 25, 50, 100, 200, 400])}'])
    if rnd.random() < 0.05:
        b = rnd.choice(['-BOOTSTRAP=0', '-BOOTSTRAP=-5', '-BOOTSTRAP=abc', '-BOOTSTRAP=1.5', '-BOOTSTRAP='])
    extra = [b] + common_flags(rnd, 0.15)
    if rnd.random() < 0.3:
        extra.append(f'-SEED={rnd.randint(1, 1000)}')
    if rnd.random() < 0.3:
        extra.append('-KIMURA')
    if rnd.random() < 0.2:
        extra.append('-TOSSGAPS')
    if rnd.random() < 0.3:
        extra.append(rnd.choice(['-BOOTLABELS=node', '-BOOTLABELS=branch']))
    return fname, text, extra


def g_outputtree(rnd, i):
    kind, fname, text, names, seqs = seq_file(rnd, n=rnd.choice([2, 3, 4, 5, 6, 8]), minlen=15, maxlen=80)
    verb = rnd.choice(['-TREE', '-TREE', '-BOOTSTRAP=' + str(rnd.choice([3, 10, 40]))])
    opts = []
    for _ in range(rnd.choice([1, 1, 1, 2, 2, 3, 4])):
        opts.append(rnd.choice(['nj', 'phylip', 'dist', 'nexus', 'NJ', 'PHYLIP', 'Dist', 'NEXUS', 'clustal', 'none', 'bad', 'ph', '']))
    extra = [verb] + [f'-OUTPUTTREE={o}' for o in opts]
    if rnd.random() < 0.25:
        extra.append('-PIM')
    return fname, text, extra


def g_kimura(rnd, i):
    div = rnd.choice([0.05, 0.2, 0.4, 0.6, 0.75, 0.9, 1.0, 1.0])
    kind, fname, text, names, seqs = seq_file(rnd, divergence=div, n=rnd.choice([2, 3, 4, 5, 6, 8]), minlen=15, maxlen=100)
    verb = rnd.choice(['-TREE', '-TREE', '-BOOTSTRAP=' + str(rnd.choice([2, 8, 30]))])
    extra = [verb, '-KIMURA'] + common_flags(rnd, 0.1)
    if rnd.random() < 0.3:
        extra.append('-OUTPUTTREE=dist')
    return fname, text, extra


def g_tossgaps(rnd, i):
    kind, fname, text, names, seqs = seq_file(rnd, gaps=True, n=rnd.choice([2, 3, 4, 5, 6, 8, 10]), minlen=15, maxlen=100, divergence=rnd.choice([0.0, 0.05, 0.2, 0.4]))
    verb = rnd.choice(['-TREE', '-TREE', '-BOOTSTRAP=' + str(rnd.choice([2, 8, 30]))])
    extra = [verb, '-TOSSGAPS'] + common_flags(rnd, 0.1)
    if rnd.random() < 0.3:
        extra.append('-KIMURA')
    if rnd.random() < 0.3:
        extra.append('-OUTPUTTREE=dist')
    return fname, text, extra


def g_pim(rnd, i):
    kind, fname, text, names, seqs = seq_file(rnd, gaps=rnd.random() < 0.4, ambiguity=rnd.random() < 0.2)
    verb = rnd.choice(['-TREE', '-TREE', '-BOOTSTRAP=' + str(rnd.choice([2, 8]))])
    extra = [verb, '-PIM'] + common_flags(rnd, 0.1)
    if rnd.random() < 0.2:
        extra.append('-OUTPUTTREE=dist')
    return fname, text, extra


def g_stats(rnd, i):
    verb = rnd.choice(['-TREE', '-TREE', '-BOOTSTRAP=' + str(rnd.choice([2, 8])), '-CONVERT -OUTPUT=' + rnd.choice(['FASTA', 'GDE', 'PIR', 'GCG', 'PHYLIP', 'NEXUS']), '-ALIGN', '-ALIGN'])
    # -ALIGN of sequences that already contain gap characters is the alignment engine's business (the program keeps them as input gaps): not part of this oracle
    gaps = rnd.random() < 0.2 and '-ALIGN' not in verb
    kind, fname, text, names, seqs = seq_file(rnd, n=rnd.choice([2, 3, 4, 5, 6, 8]), minlen=15, maxlen=80, gaps=gaps)
    if '-ALIGN' in verb and any('-' in s for s in seqs):
        seqs = [s.replace('-', '') or 'A' for s in seqs]
        text = fasta(names, seqs)
    sfile = rnd.choice(['st.txt', 'stats.log', 'st'])
    extra = verb.split(' ') + [f'-STATS={sfile}']
    if rnd.random() < 0.3:
        extra.append(rnd.choice(['-PIM', '-KIMURA', '-QUIET', '-TOSSGAPS']))
    extra += common_flags(rnd, 0.1)
    return fname, text, extra, {sfile: 'previous line\n'} if rnd.random() < 0.15 else {}


def g_seed(rnd, i):
    kind, fname, text, names, seqs = seq_file(rnd, n=rnd.choice([3, 4, 5, 6, 8]), minlen=20, maxlen=80)
    seed = rnd.choice([str(rnd.randint(1, 100000)), '1', '0', '-1', '111', '2147483647', '2147483648', '99999999999', 'abc', '', '1.5', '7x',
                       str(rnd.randint(1, 30)), str(rnd.randint(1, 30)), str(rnd.randint(1000, 10**9))])
    extra = [f'-BOOTSTRAP={rnd.choice([2, 5, 20, 100])}', f'-SEED={seed}']
    if rnd.random() < 0.25:
        extra.append('-KIMURA')
    return fname, text, extra


def g_bootlabels(rnd, i):
    kind, fname, text, names, seqs = seq_file(rnd, n=rnd.choice([3, 4, 5, 6, 8, 10]), minlen=20, maxlen=80)
    extra = [f'-BOOTSTRAP={rnd.choice([2, 10, 50, 200])}', '-BOOTLABELS=' + rnd.choice(['node', 'branch', 'NODE', 'Branch', 'node', 'bad', 'both', '1', '2'])]
    if rnd.random() < 0.3:
        extra.append('-OUTPUTTREE=nexus')
    if rnd.random() < 0.2:
        extra.append(f'-SEED={rnd.randint(1, 50)}')
    return fname, text, extra


GROUPS = {'tree': g_tree, 'bootstrap': g_bootstrap, 'outputtree': g_outputtree, 'kimura': g_kimura, 'tossgaps': g_tossgaps, 'pim': g_pim,
          'stats': g_stats, 'seed': g_seed, 'bootlabels': g_bootlabels}


def make_cases(group, count, seed):
    rnd = random.Random(f'{seed}/{group}')
    cases = []
    i = 0
    while len(cases) < count:
        i += 1
        r = GROUPS[group](rnd, i)
        fname, text, extra = r[0], r[1], r[2]
        files = {fname: text}
        if len(r) > 3:
            files.update(r[3])
        args = case_args(rnd, fname, extra)
        mode = 'files' if '-ALIGN' in [a.upper() for a in args] else 'full'
        cases.append({'id': f'{group}-{len(cases) + 1:04d}', 'group': group, 'mode': mode, 'args': args, 'files': files})
    return cases


def main():
    out = sys.argv[1]
    per = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    seed = sys.argv[3] if len(sys.argv) > 3 else '15'
    groups = os.environ.get('GROUPS', ','.join(GROUPS)).split(',')
    over = int(per * 1.08) + 4
    allcases = []
    for g in groups:
        allcases += make_cases(g, over, seed)
    results = {g: [] for g in groups}
    bad = []
    with ThreadPoolExecutor(max_workers=os.cpu_count() or 4) as ex:
        for case, problem in ex.map(run_case, allcases):
            if problem:
                bad.append((case['id'], problem, case['args']))
            else:
                results[case['group']].append(case)
    with open(out, 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as gz:   # no file name in the header: the same bytes whatever the path
        for g in groups:
            rows = results[g][:per]
            if len(rows) < per:
                print(f'WARNING group {g}: only {len(rows)} deterministic cases', file=sys.stderr)
            for row in rows:
                gz.write((json.dumps(row, ensure_ascii=True, separators=(',', ':')) + '\n').encode('ascii'))
            print(f'{g}: {len(rows)} oracle rows', file=sys.stderr)
    with open(out + '.nondeterministic.txt', 'w') as f:
        for b in bad:
            f.write(f'{b[0]}\t{b[1]}\t{" ".join(b[2])}\n')
    print(f'non-deterministic or hanging cases (not oracle rows): {len(bad)}', file=sys.stderr)


if __name__ == '__main__':
    main()
