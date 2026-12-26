#!/usr/bin/env python3
"""ALIGN-MULTI-001 (audit R15-6b / R15-9b, B09 WP110 / F416) oracle: the ALIGNMENT commands of ClustalW 2.1 as a process (stdout / stderr / exit status / files), run for real.

Seqeron API: ClustalWProgram.Execute (the progress text of -ALIGN, -NEWTREE, -USETREE, -PROFILE, -SEQUENCES: "Start of Pairwise alignments", the pairwise scores, "Guide tree file created",
"There are n groups", "Group g: ...", "Alignment Score", "... file created", the tree-read errors, the profile reading messages) and, through it, the programs that start clustalw (EMBOSS emma).

Reference (run here): the installed `clustalw` 2.1 (Debian 2.1+lgpl-7).  Every case is run TWICE in two fresh temporary directories; a case whose two runs differ in stdout / stderr / exit status /
any file is NOT an oracle row (side file `<OUT>.nondeterministic.txt`).  The only masked values: the clock of `-STATS` (`<TIME>`) and the random names `/tmp/fileXXXXXX.dnd` of the temporary
guide-tree files of `-ITERATION=TREE` (`/tmp/file<TMP>.dnd`: mkstemp).  A case on which the program dies by a signal or never ends is not a row (it has no defined output).

Groups (>= 300 sets each; rows hold the program's own refusals as well):
  align       -ALIGN (also implied) of DNA / protein sets: every -OUTPUT format, -OUTORDER, -OUTFILE, -NEWTREE, -QUIET, -STATS, -TYPE, the alignment parameters (matrices, gap penalties, -QUICKTREE ...)
  newtree     -NEWTREE=file alone (the guide tree only)
  usetree     -USETREE=file with valid, odd and damaged trees (the read errors of the program)
  quick       -QUICKTREE with -KTUPLE / -WINDOW / -TOPDIAGS / -PAIRGAP / -SCORE=PERCENT|ABSOLUTE (the "Not Aligned" lines, the %lg scores)
  iteration   -ITERATION=TREE|ALIGNMENT|NONE with -NUMITER
  gaps        -ALIGN of files that contain gap characters (the program keeps them as input gaps: Alignment::resetAlign, gapPos2)
  profile     -PROFILE1 / -PROFILE2 -PROFILE (trees: -USETREE1/2, -NEWTREE1/2), profiles in every input format
  sequences   -PROFILE1 / -PROFILE2 -SEQUENCES (-USETREE, -NEWTREE)
  proftype    profile files whose type disagrees (protein profile + DNA profile, letters outside the IUB set in a DNA profile, a type statement against the residues)

Output: JSON lines (gzip) {"id","group","mode":"full","args":[...],"files":{name:text},"stdout","stderr","rc","out":{name:text}}.
Usage: python3 scripts/alignment/generate_clustalw_align_run_oracle.py OUTFILE.jsonl.gz [setsPerGroup=300] [seed=15]      (needs `clustalw` on PATH)
"""
import gzip, json, os, random, re, sys, importlib.util
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import generate_clustalw_tree_oracle as T  # noqa: E402
import generate_clustalw_input_formats_oracle as F  # noqa: E402


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


C = load('generate_clustalw_commands_oracle')
TMP_RE = re.compile(r'/tmp/file[A-Za-z0-9]{6}\.dnd')
GROUPS = ['align', 'newtree', 'usetree', 'quick', 'iteration', 'gaps', 'profile', 'sequences', 'proftype']
OUTPUTS = ['CLUSTAL', 'GCG', 'GDE', 'PHYLIP', 'PIR', 'NEXUS', 'FASTA', 'GCG', 'CLUSTAL']


def mask(res):
    rc, so, se, out = T.mask(res)
    return rc, TMP_RE.sub('/tmp/file<TMP>.dnd', so), TMP_RE.sub('/tmp/file<TMP>.dnd', se), {n: TMP_RE.sub('/tmp/file<TMP>.dnd', t) for n, t in out.items()}


def run_case(case):
    a = T.run_once(case['args'], case['files'])
    b = T.run_once(case['args'], case['files'])
    if a is None or b is None:
        return case, 'hang'
    if a[0] < 0 or b[0] < 0:
        return case, 'crash'
    a, b = mask(a), mask(b)
    if a != b:
        return case, 'nondeterministic'
    case['rc'], case['stdout'], case['stderr'], case['out'] = a[0], a[1], a[2], a[3]
    return case, None


# ----------------------------------------------------------------------------------------------------------------------- options
def alg_options(rnd, kind, rate=0.5):
    """the alignment parameters that change the numbers of the progress text (the algorithm itself is covered by the earlier oracles)"""
    o = []
    if rnd.random() > rate:
        return o
    if rnd.random() < 0.3:
        o.append(f'-GAPOPEN={rnd.choice([2, 5, 8, 10, 12.5, 15, 20, 30])}')
    if rnd.random() < 0.3:
        o.append(f'-GAPEXT={rnd.choice([0.05, 0.2, 0.5, 1, 3.3, 6.66])}')
    if rnd.random() < 0.2:
        o.append(f'-MAXDIV={rnd.choice([0, 10, 30, 50, 70, 100])}')
    if rnd.random() < 0.1:
        o.append('-NOWEIGHTS')
    if rnd.random() < 0.15:
        o.append('-NEGATIVE')
    if kind == 'dna':
        if rnd.random() < 0.2:
            o.append(f'-TRANSWEIGHT={rnd.choice([0, 0.25, 0.5, 1])}')
        if rnd.random() < 0.2:
            o.append('-DNAMATRIX=' + rnd.choice(['IUB', 'CLUSTALW']))
        if rnd.random() < 0.2:
            o.append('-PWDNAMATRIX=' + rnd.choice(['IUB', 'CLUSTALW']))
    else:
        if rnd.random() < 0.25:
            o.append('-MATRIX=' + rnd.choice(['BLOSUM', 'PAM', 'ID', 'GONNET']))
        if rnd.random() < 0.15:
            o.append('-PWMATRIX=' + rnd.choice(['BLOSUM', 'PAM', 'ID', 'GONNET']))
        if rnd.random() < 0.2:
            o.append('-NOPGAP')
        if rnd.random() < 0.2:
            o.append('-NOHGAP')
        if rnd.random() < 0.2:
            o.append(f'-GAPDIST={rnd.choice([0, 1, 2, 4, 8, 20])}')
        if rnd.random() < 0.1:
            o.append('-HGAPRESIDUES=' + ''.join(rnd.sample('ACDEFGHIKLMNPQRSTVWY', rnd.randint(1, 8))))
    if rnd.random() < 0.15:
        o.append(f'-PWGAPOPEN={rnd.choice([3, 5, 10, 15, 20])}')
    if rnd.random() < 0.15:
        o.append(f'-PWGAPEXT={rnd.choice([0.05, 0.5, 1, 3.33, 6.66])}')
    if rnd.random() < 0.1:
        o.append(rnd.choice(['-ENDGAPS', '-USE_ENDGAPS']))
    return o


def quick_options(rnd, kind):
    o = ['-QUICKTREE']
    if rnd.random() < 0.6:
        kmax = 4 if kind == 'dna' else 2
        k = rnd.randint(1, kmax)
        o.append(f'-KTUPLE={k}')
        if rnd.random() < 0.5:
            o.append(f'-WINDOW={rnd.randint(k + 1, k + 8)}')
        if rnd.random() < 0.5:
            o.append(f'-TOPDIAGS={rnd.randint(k + 1, k + 8)}')
        if rnd.random() < 0.5:
            o.append(f'-PAIRGAP={rnd.randint(k + 1, k + 10)}')
    if rnd.random() < 0.4:
        o.append('-SCORE=' + rnd.choice(['PERCENT', 'ABSOLUTE', 'percent', 'bad']))
    if rnd.random() < 0.05:
        o.append(rnd.choice(['-KTUPLE=0', '-KTUPLE=9', '-KTUPLE=x', '-WINDOW=0', '-TOPDIAGS=-3']))
    return o


def out_options(rnd, base='o', rate=0.5):
    o = []
    if rnd.random() < rate:
        fmt = rnd.choice(OUTPUTS)
        o.append('-OUTPUT=' + rnd.choice([fmt, fmt.lower()]))
        if rnd.random() < 0.3:
            o.append('-OUTORDER=' + rnd.choice(['INPUT', 'ALIGNED']))
        if rnd.random() < 0.2:
            o.append('-OUTPUT=' + rnd.choice(OUTPUTS))
    elif rnd.random() < 0.2:
        o.append('-OUTORDER=' + rnd.choice(['INPUT', 'ALIGNED']))
    if rnd.random() < 0.4:
        o.append(f'-OUTFILE={rnd.choice([base + ".out", base + ".aln", "x"])}')
    if rnd.random() < 0.08:
        o.append('-QUIET')
    return o


def type_flag(rnd, kind):
    r = rnd.random()
    if r < 0.45:
        return ['-TYPE=' + rnd.choice([kind.upper(), kind.lower()])]
    if r < 0.5:
        return [rnd.choice(['-TYPE=BAD', '-TYPE=DNA', '-TYPE=PROTEIN'])]     # also the type that disagrees with the residues
    return []


def flavour(rnd, args):
    return [T.casing(rnd, a) for a in args]


def sets(rnd, **kw):
    if rnd.random() < 0.1:
        kind, seqs = T.degenerate(rnd)
        kind = kind
    else:
        kind, seqs = T.make_set(rnd, **kw)
    names = T.make_names(rnd, len(seqs))
    return kind, names, seqs


# ----------------------------------------------------------------------------------------------------------------------- groups
def g_align(rnd, i):
    kind, names, seqs = sets(rnd, ambiguity=rnd.random() < 0.1, minlen=10, maxlen=rnd.choice([40, 90, 140]))
    fname = rnd.choice(['in.fa', 'in.fa', 'seqs.fasta', 'a.b.fa', 'x', 'data.txt'])
    args = [] + type_flag(rnd, kind) + alg_options(rnd, kind) + out_options(rnd)
    if rnd.random() < 0.2:
        args.append('-QUICKTREE')
    if rnd.random() < 0.2:
        args.append('-NEWTREE=' + rnd.choice(['t.dnd', 'tree', 'in.dnd']))
    if rnd.random() < 0.1:
        args.append('-STATS=' + rnd.choice(['st.txt', 'stats.log']))
    files = {fname: T.fasta(names, seqs, rnd.choice([None, 60, 20]))}
    if rnd.random() < 0.15:
        fmt = rnd.choice(['pir', 'msf', 'rsf', 'embl', 'clustal', 'gde'])
        rows = [s for s in seqs]
        lines = F.WRITERS[fmt](rnd, kind, names, [s for s in rows])
        fname = rnd.choice(F.FILENAMES[fmt])
        files = {fname: F.join(rnd, lines)}
    verb = rnd.choice(['-ALIGN', '-ALIGN', ''])
    head = [f'-INFILE={fname}'] if rnd.random() < 0.7 else [fname]
    return head + ([verb] if verb else []) + args, files


def g_newtree(rnd, i):
    kind, names, seqs = sets(rnd, minlen=10, maxlen=100)
    args = ['-NEWTREE=' + rnd.choice(['t.dnd', 'tree', 'in.dnd', 'o.out'])] + type_flag(rnd, kind) + alg_options(rnd, kind, 0.3)
    if rnd.random() < 0.25:
        args += quick_options(rnd, kind)
    if rnd.random() < 0.1:
        args.append('-QUIET')
    if rnd.random() < 0.1:
        args.append('-OUTFILE=o.aln')
    return ['-INFILE=in.fa'] + args, {'in.fa': T.fasta(names, seqs)}


def g_usetree(rnd, i):
    kind, names, seqs = sets(rnd, n=rnd.choice([2, 3, 4, 5, 6, 8, 10]), minlen=10, maxlen=90)
    own = None
    if rnd.random() < 0.3:
        r = T.run_once(['-INFILE=in.fa', '-NEWTREE=own.dnd'] + (['-TYPE=' + kind.upper()]), {'in.fa': T.fasta(names, seqs)})
        own = r[3].get('own.dnd') if r else None
    tree = C.user_tree(rnd, names, own)
    args = ['-USETREE=u.dnd'] + type_flag(rnd, kind) + alg_options(rnd, kind, 0.3) + out_options(rnd, rate=0.3)
    if rnd.random() < 0.1:
        args.insert(0, '-ALIGN')
    return ['-INFILE=in.fa'] + args, {'in.fa': T.fasta(names, seqs), 'u.dnd': tree}


def g_quick(rnd, i):
    kind, names, seqs = sets(rnd, minlen=6, maxlen=120, divergence=rnd.choice([None, 0.2, 0.5, 0.75, 1.0]))
    args = ['-ALIGN'] + type_flag(rnd, kind) + quick_options(rnd, kind) + alg_options(rnd, kind, 0.2) + out_options(rnd, rate=0.2)
    return ['-INFILE=in.fa'] + args, {'in.fa': T.fasta(names, seqs)}


def g_iteration(rnd, i):
    kind, names, seqs = sets(rnd, n=rnd.choice([2, 3, 4, 5, 6, 8]), minlen=10, maxlen=70)
    it = rnd.choice(['TREE', 'ALIGNMENT', 'NONE', 'tree', 'alignment', 'bad'])
    args = ['-ALIGN', f'-ITERATION={it}'] + type_flag(rnd, kind) + alg_options(rnd, kind, 0.3) + out_options(rnd, rate=0.2)
    if rnd.random() < 0.6:
        args.append(f'-NUMITER={rnd.choice([1, 2, 3, 5, 0, -1, 9, 20])}')
    if rnd.random() < 0.15:
        args += quick_options(rnd, kind)[:1]
    return ['-INFILE=in.fa'] + args, {'in.fa': T.fasta(names, seqs)}


def gapped_fasta(rnd, names, seqs):
    rows = []
    for s in seqs:
        t = T.add_gaps(rnd, s)
        if rnd.random() < 0.3:
            t = t.replace('-', rnd.choice(['-', '.', '-']))
        rows.append(t)
    return T.fasta(names, rows), rows


def g_gaps(rnd, i):
    kind, names, seqs = sets(rnd, minlen=10, maxlen=90, ambiguity=rnd.random() < 0.1)
    files = {}
    r = rnd.random()
    if r < 0.6:
        text, rows = gapped_fasta(rnd, names, seqs)
        files['in.fa'] = text
        fname = 'in.fa'
    else:
        # the alignment formats carry gaps as well: MSF / CLUSTAL / GDE / PIR files of an alignment
        fmt = rnd.choice(['msf', 'clustal', 'gde', 'pir', 'rsf', 'embl'])
        rows = F.gappy(rnd, seqs)
        fname = rnd.choice(F.FILENAMES[fmt])
        files[fname] = F.join(rnd, F.WRITERS[fmt](rnd, kind, names, rows))
    args = ['-ALIGN'] + type_flag(rnd, kind) + alg_options(rnd, kind, 0.3) + out_options(rnd, rate=0.4)
    if rnd.random() < 0.2:
        args.append('-OUTPUT=FASTA')
    if rnd.random() < 0.1:
        args.append('-STATS=st.txt')
    return [f'-INFILE={fname}'] + args, files


def aligned_profile(rnd, kind, names, seqs):
    """the sequences aligned by the program (equal rows) as a profile; falls back to a gapped padding"""
    r = T.run_once(['-INFILE=p.fa', '-ALIGN', '-OUTPUT=FASTA', '-OUTORDER=INPUT', '-OUTFILE=p.out', '-TYPE=' + kind.upper()], {'p.fa': T.fasta(names, seqs)})
    rows = {}
    if r and 'p.out' in r[3]:
        cur = None
        for line in r[3]['p.out'].split('\n'):
            if line.startswith('>'):
                cur = line[1:].strip()
                rows[cur] = ''
            elif cur:
                rows[cur] += line.strip()
    if len(rows) == len(names) and all(n in rows for n in names):
        return [rows[n] for n in names]
    return F.gappy(rnd, seqs)


def profile_files(rnd, kind, names, seqs, cut, fmt_choice=True):
    files = {}
    rows = aligned_profile(rnd, kind, names, seqs) if rnd.random() < 0.7 else F.gappy(rnd, seqs)
    part1 = (names[:cut], [rows[j] if len(set(map(len, rows))) == 1 else seqs[j] for j in range(cut)])
    part2 = (names[cut:], [rows[j] if len(set(map(len, rows))) == 1 else seqs[j] for j in range(cut, len(names))])
    # profile 2 may be aligned separately: its own rows (unequal rows are a list of sequences, which -SEQUENCES takes)
    for tag, (nn, rr) in (('a', part1), ('b', part2)):
        if rr and len(set(map(len, rr))) > 1:
            pass
        fmt = rnd.choices(['pearson', 'msf', 'pir', 'clustal', 'gde', 'rsf', 'embl'], [8, 2, 2, 2, 1, 1, 1])[0] if fmt_choice else 'pearson'
        if fmt == 'pearson':
            files[tag + '.in'] = T.fasta(nn, rr)
        else:
            lines = [x for x in F.WRITERS[fmt](rnd, kind, nn, rr) if not x.startswith(';')]
            files[tag + '.in'] = F.join(rnd, lines)
    return files


def g_profile(rnd, i, sequences=False):
    kind, names, seqs = sets(rnd, n=rnd.randint(3, 9), minlen=10, maxlen=90, divergence=rnd.choice([0.05, 0.2, 0.4]))
    if len(seqs) < 3:
        kind, names, seqs = sets(rnd, n=4, minlen=10, maxlen=60)
    cut = rnd.randint(1, len(seqs) - 1)
    files = profile_files(rnd, kind, names, seqs, cut)
    args = ['-PROFILE1=a.in', '-PROFILE2=b.in', '-SEQUENCES' if sequences else '-PROFILE'] + type_flag(rnd, kind) + alg_options(rnd, kind, 0.3) + out_options(rnd, rate=0.4)
    n1, n2 = names[:cut], names[cut:]
    r = rnd.random()
    if not sequences:
        if r < 0.3:
            for tag, nn, opt in (('u1', n1, '-USETREE1=u1.dnd'), ('u2', n2, '-USETREE2=u2.dnd')):
                if rnd.random() < 0.7 and len(nn) >= 2:
                    files[tag + '.dnd'] = C.user_tree(rnd, nn, None)
                    args.append(opt)
        elif r < 0.45:
            args.append(rnd.choice(['-NEWTREE1=x1.dnd', '-NEWTREE2=x2.dnd']))
            if rnd.random() < 0.3:
                args.append('-NEWTREE2=x2.dnd')
    else:
        if r < 0.25:
            files['u.dnd'] = C.user_tree(rnd, names, None)
            args.append('-USETREE=u.dnd')
        elif r < 0.4:
            args.append('-NEWTREE=x.dnd')
    if rnd.random() < 0.05:
        args.append(rnd.choice(['-USETREE1=u1.dnd', '-USETREE2=u2.dnd', '-NEWTREE1=x.dnd']))
    return args, files


def g_sequences(rnd, i):
    return g_profile(rnd, i, sequences=True)


def g_proftype(rnd, i):
    """the types of the two files disagree (or the residues disagree with the type statement)"""
    kind1, names1, seqs1 = sets(rnd, n=rnd.randint(2, 4), minlen=10, maxlen=50, divergence=0.1)
    kind2 = rnd.choice(['dna', 'protein'])
    _, names2, seqs2 = sets(rnd, kind=kind2, n=rnd.randint(1, 3), minlen=10, maxlen=50, divergence=0.1)
    names2 = [n + 'b' for n in names2]
    r = rnd.random()
    if r < 0.4:
        # a DNA profile that contains letters outside the IUB set (protein letters)
        kind1 = 'dna'
        seqs1 = [''.join(c if rnd.random() > 0.08 else rnd.choice('EFILPQ') for c in s) for s in T.make_set(rnd, kind='dna', n=len(names1), minlen=10, maxlen=50)[1]]
    files = {'a.in': T.fasta(names1, aligned_profile(rnd, kind1, names1, seqs1)), 'b.in': T.fasta(names2, seqs2 if rnd.random() < 0.5 else F.gappy(rnd, seqs2))}
    args = ['-PROFILE1=a.in', '-PROFILE2=b.in', rnd.choice(['-PROFILE', '-SEQUENCES'])]
    if rnd.random() < 0.6:
        args.append('-TYPE=' + rnd.choice(['DNA', 'PROTEIN']))
    args += out_options(rnd, rate=0.2)
    if rnd.random() < 0.2:
        # the type statement of an MSF file against its residues
        fmt = 'msf'
        files['b.in'] = F.join(rnd, F.WRITERS[fmt](rnd, rnd.choice(['dna', 'protein']), names2, F.gappy(rnd, seqs2)))
    return args, files


GEN = {'align': g_align, 'newtree': g_newtree, 'usetree': g_usetree, 'quick': g_quick, 'iteration': g_iteration, 'gaps': g_gaps, 'profile': g_profile, 'sequences': g_sequences, 'proftype': g_proftype}


def make_cases(group, count, seed):
    rnd = random.Random(f'{seed}/{group}')
    cases = []
    i = 0
    while len(cases) < count:
        i += 1
        args, files = GEN[group](rnd, i)
        cases.append({'id': f'{group}-{len(cases) + 1:04d}', 'group': group, 'mode': 'full', 'args': flavour(rnd, args), 'files': files})
    return cases


def main():
    out = sys.argv[1]
    per = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    seed = sys.argv[3] if len(sys.argv) > 3 else '15'
    groups = os.environ.get('CW_GROUPS', ','.join(GROUPS)).split(',')
    over = int(per * 1.25) + 6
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
    with open(out, 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as gz:
        for g in groups:
            rows = results[g][:per]
            if len(rows) < per:
                print(f'WARNING group {g}: only {len(rows)} deterministic cases', file=sys.stderr)
            from collections import Counter
            print(f'{g}: {len(rows)} oracle rows; rc {sorted(Counter(r["rc"] for r in rows).items())}', file=sys.stderr)
            for row in rows:
                gz.write((json.dumps(row, ensure_ascii=True, separators=(',', ':')) + '\n').encode('ascii'))
    with open(out + '.nondeterministic.txt', 'w') as f:
        for b in bad:
            f.write(f'{b[0]}\t{b[1]}\t{" ".join(b[2])}\n')
    from collections import Counter
    print('not oracle rows:', sorted(Counter(b[1] for b in bad).items()), file=sys.stderr)


if __name__ == '__main__':
    main()
