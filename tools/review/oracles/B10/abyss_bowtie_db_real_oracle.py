#!/usr/bin/env python3
"""Real-binary oracle for `abyss-pe aligner=bowtie` and `abyss-pe db=` (R31a): apt `abyss` 2.3.7 and `bowtie` 1.3.1; the SQLite file is read with python's sqlite3.

Rows of kind "sam" are one `bowtie -S [options] INDEX -` run of FASTQ reads against several contigs (repeats, N, short reads, contig ends): the first 11 SAM columns.
Rows of kind "pe" are one real `abyss-pe -C DIR name=x j=1 ... scaffolds scaffolds-graph [long-scaffs long-scaffs-graph] stats` (cs=1: `contigs contigs-graph`)
with `aligner=bowtie` (every output file) or `db=x.sqlite` (every counter table: its rows in insertion order, without the columns run_id, run_stage, species_name,
strain_name, library_name, exec_path, command_line and time_finish_*, and without NULLs). The `db` rows cover the default pipeline, ss, ss with kc, np=1, K, K with np=1, B,
aligner=map-ssq, cs=1, mate-pair and several libraries, long=, and the aligners whose programs refuse --db (the pipeline fails).
Usage: python3 -I abyss_bowtie_db_real_oracle.py OUT.jsonl [dev] | --select OUT.jsonl DEV.jsonl   (as root export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1). Seeds are fixed.
Without `dev` the frozen corpus is written (`select`: the smallest rows of each mode); with `dev` every candidate is."""
import glob, gzip, json, os, random, shutil, sqlite3, subprocess, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from abyss_pe_real_oracle import library, library2  # noqa: E402
from abyss_pe_libs_real_oracle import case, long_case, quals  # noqa: E402
from abyss_r29a_real_oracle import sam_case  # noqa: E402

HIDDEN = ('run_id', 'run_stage', 'species_name', 'strain_name', 'library_name', 'exec_path', 'command_line')
TABLES = ('ABYSS_assembly', 'AdjList', 'MergeContigs', 'abyss_map', 'abyss_fixmate', 'DistanceEst', 'SimpleGraph', 'MergePaths', 'PathOverlap', 'PathConsensus', 'abyss_scaffold')


def bowtie_case(ci, seed):
    contigs, reads = sam_case(ci, seed)
    rng = random.Random(seed * 31 + ci)
    out = []
    for name, s, q in reads:
        s = list(s)
        if rng.random() < .05:
            for _ in range(rng.randint(1, 4)):
                s[rng.randrange(len(s))] = rng.choice('NRn')
        if rng.random() < .05:
            s = s[:rng.randint(1, 12)]
        s = ''.join(s)
        if rng.random() < .7:
            q = ''.join(chr(33 + rng.choice([0, 2, 4, 5, 14, 15, 24, 25, 40, 40])) for _ in s)
        if rng.random() < .3:
            name += ' 1:N:0:ACG'
        out.append([name, s, q[:len(s)]])
    opts = {}
    if ci % 3 == 1:
        opts = {'n': rng.randint(0, 3), 'l': rng.choice([5, 10, 18, 19, 20, 28, 35]), 'e': rng.choice([30, 70, 120, 300])}
        if rng.random() < .3: opts['maxbts'] = rng.choice([1, 3, 10])
        if rng.random() < .3: opts['nomaqround'] = 1
        if rng.random() < .3: opts['seed'] = rng.randint(1, 99)
    return contigs, out, opts


def sam_row(ci, seed):
    contigs, reads, opts = bowtie_case(ci, seed)
    td = tempfile.mkdtemp()
    try:
        t = os.path.join(td, 't.fa')
        with open(t, 'w') as f:
            f.write(''.join('>%d\n%s\n' % (i, c) for i, c in enumerate(contigs)))
        subprocess.run(['bowtie-build', t, t], capture_output=True, check=True)
        args = []
        for k, v in opts.items():
            args += ['--nomaqround'] if k == 'nomaqround' else ['--' + k if len(k) > 1 else '-' + k, str(v)]
        fq = ''.join('@%s\n%s\n+\n%s\n' % tuple(r) for r in reads)
        p = subprocess.run(['bowtie', '-S'] + args + [t, '-'], input=fq, capture_output=True, text=True, check=True)
        sam = ['\t'.join(l.split('\t')[:11]) for l in p.stdout.splitlines() if not l.startswith('@')]
        return {'kind': 'sam', 'seed': seed, 'case': ci, 'contigs': contigs, 'reads': reads, 'options': opts, 'sam': sam}
    finally:
        shutil.rmtree(td, ignore_errors=True)


def pe_case(mode, ci, seed):
    """(params, libs, se, se_q, longs) of one candidate."""
    rng = random.Random(seed * 101 + ci)
    longs, se_q = [], None
    if mode in ('libs', 'libs-bowtie'):
        params, libs, se, se_q = case(ci, seed)
    elif mode == 'long':
        params, libs, se, se_q, longs = long_case(ci, seed)
    else:
        gen = library if mode in ('B', 'K', 'Knp') or ci % 2 else library2
        params, r1, r2, se = gen(ci, seed)
        params = dict(params)
        if params.get('graph') == 'asqg':
            params['graph'] = 'gfa2'
        libs = [{'name': 'pe1', 'pe': True, 'mp': False, 'r1': r1, 'r2': r2}]
        if gen is library and mode != 'B':
            for x in ('e', 't', 'c', 'kc'):
                if rng.random() < .07: params[x] = rng.choice([0, 1, 2, 3])
            if rng.random() < .1: params['b'] = 0
        if mode in ('ss', 'ss-kc'):
            params['ss'] = 1
        if mode == 'ss-kc':                               # --kc deletes k-mers that EdgesGenerated must not count
            params['kc'] = rng.choice([2, 3])
        if mode in ('np', 'Knp'):
            params['np'] = 1
        if mode in ('K', 'Knp'):
            for x in ('a', 'b', 'p', 'd', 'G', 'e', 'E', 'c', 't', 'kc', 'm'):
                params.pop(x, None)
            if rng.random() < .85:
                params.pop('ss', None)
            params['K'] = rng.randint(max(2, params['k'] // 5), params['k'] // 2)
        if mode == 'B':
            params['B'] = rng.choice(['500k', '1M'])
            params.pop('graph', None)
    if mode in ('map-ssq', 'kaligner-fail', 'bowtie-fail', 'bowtie', 'libs-bowtie', 'cs'):
        params.pop('ss', None)
    if mode == 'map-ssq': params['aligner'] = 'map-ssq'
    if mode == 'kaligner-fail': params['aligner'] = 'kaligner'
    if mode in ('bowtie', 'libs-bowtie', 'bowtie-fail'):
        params['aligner'] = 'bowtie'
        for l in libs:                                   # bowtie reads FASTQ
            if 'q1' not in l:
                for side in ('1', '2'):
                    l['q' + side] = [quals(rng, r, 33) for r in l['r' + side]] if rng.random() < .7 else ['I' * len(r) for r in l['r' + side]]
        if se and se_q is None:
            se_q = ['I' * len(r) for r in se]
    if mode == 'cs': params['cs'] = 1
    return params, libs, se, se_q, longs


def pe_row(mode, ci, seed, env):
    params, libs, se, se_q, longs = pe_case(mode, ci, seed)
    db = 'bowtie' not in mode or mode == 'bowtie-fail'
    td = tempfile.mkdtemp()
    inputs = set()

    def write(name, reads, qual, ids, unchaste=()):
        inputs.add(name)
        with open(os.path.join(td, name), 'w') as f:
            for i, a in enumerate(reads):
                f.write('>%s\n%s\n' % (ids(i), a) if qual is None else '@%s%s\n%s\n+\n%s\n' % (ids(i), ' 1:Y:0:A' if i in unchaste else '', a, qual[i]))

    try:
        args = []
        for l in libs:
            ext = 'fq' if 'q1' in l else 'fa'
            for side in (1, 2):
                u = {j // 2 for j in l.get('unchaste', []) if j % 2 == side - 1}
                write('%s_%d.%s' % (l['name'], side, ext), l['r%d' % side], l.get('q%d' % side), lambda i: '%sq%d/%d' % (l['name'], i, side), u)
            args.append('%s=%s_1.%s %s_2.%s' % (l['name'], l['name'], ext, l['name'], ext))
        lib = [l['name'] for l in libs if l['pe']]
        args.insert(0, 'lib=' + ' '.join(lib))
        if any(l['mp'] and not l['pe'] for l in libs) or any(l['mp'] for l in libs) and len(lib) > 1:
            args.append('mp=' + ' '.join(l['name'] for l in libs if l['mp']))
        if longs:
            args.append('long=' + ' '.join(l['name'] for l in longs))
            for l in longs:
                write(l['name'] + '.fa', l['seqs'], None, lambda i: '%s_%d' % (l['name'], i))
                args.append('%s=%s.fa' % (l['name'], l['name']))
        if se:
            write('se.fq' if se_q else 'se.fa', se, se_q, lambda i: 's%d' % i)
            args.append('se=' + ('se.fq' if se_q else 'se.fa'))
        goals = ['contigs', 'contigs-graph'] if mode == 'cs' else ['scaffolds', 'scaffolds-graph'] + (['long-scaffs', 'long-scaffs-graph'] if longs else []) + ['stats']
        cmd = ['abyss-pe', '-C', td, 'name=x', 'j=1'] + args + ['%s=%s' % kv for kv in params.items()] + (['db=x.sqlite'] if db else []) + goals
        p = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=600)
        row = {'kind': 'pe', 'mode': mode, 'seed': seed, 'case': ci, 'params': params, 'libs': libs, 'se': se, 'se_q': se_q, 'exit': p.returncode}
        if longs:
            row['long'] = longs
        if p.returncode != 0:
            row['stderr_tail'] = p.stderr[-600:]
        elif db:
            con = sqlite3.connect(os.path.join(td, 'x.sqlite'))
            names = {r[0] for r in con.execute("select name from sqlite_master where type = 'table'")}
            row['db'] = {}
            for table in TABLES:
                if table in names:
                    cur = con.execute('select * from %s order by rowid' % table)
                    cols = [d[0] for d in cur.description]
                    row['db'][table] = [{c: v for c, v in zip(cols, r) if v is not None and c not in HIDDEN and not c.startswith('time_finish')} for r in cur]
            row['other_tables'] = sorted(names - set(TABLES) - {'Species', 'Strains', 'Libraries', 'Run_pe'})
            con.close()
        else:
            files = {}
            for path in sorted(glob.glob(os.path.join(td, '*'))):
                name = os.path.basename(path)
                if name not in inputs and not name.endswith(('.gz', '.ebwt')) and not os.path.islink(path):
                    files[name] = open(path).read()
            row['files'] = files
        return row
    finally:
        shutil.rmtree(td, ignore_errors=True)


# (mode, seed, candidates, successful rows kept, failing rows kept)
MODES = (('default', 31000, 40, 8, 1), ('ss', 32000, 16, 3, 0), ('ss-kc', 32500, 8, 2, 0), ('np', 33000, 24, 6, 0), ('K', 34000, 24, 4, 0), ('Knp', 35000, 24, 4, 0), ('B', 36000, 16, 3, 0),
         ('map-ssq', 37000, 8, 2, 0), ('cs', 38000, 12, 3, 0), ('libs', 39000, 30, 6, 0), ('long', 40000, 16, 3, 0), ('kaligner-fail', 41000, 2, 0, 1),
         ('bowtie-fail', 42000, 2, 0, 1), ('bowtie', 43000, 30, 6, 1), ('libs-bowtie', 44000, 24, 4, 0))


def size(row):
    return len(gzip.compress(json.dumps(row).encode(), 9, mtime=0))


def select(rows):
    """The frozen corpus of the candidates: per mode the smallest successful and failing rows; of the sam rows of seed 1 the smallest with options and with defaults."""
    out = []
    for mode, _, _, good, bad in MODES:
        cand = sorted((r for r in rows if r['kind'] == 'pe' and r['mode'] == mode), key=lambda r: r['case'])
        kept = sorted((r for r in cand if r['exit'] == 0), key=size)[:good] + sorted((r for r in cand if r['exit'] != 0), key=size)[:bad]
        out += sorted(kept, key=lambda r: r['case'])
    sams = sorted((r for r in rows if r['kind'] == 'sam' and r['seed'] == 1), key=size)
    keep = [r for flag in (True, False) for r in [r for r in sams if bool(r['options']) == flag][:12]]
    return out + sorted(keep, key=lambda r: r['case'])


def write_rows(out, rows):
    with open(out, 'w') as f:
        f.write(''.join(json.dumps(r) + '\n' for r in rows))


def main():
    if sys.argv[1] == '--select':                        # --select OUT.jsonl DEV.jsonl
        with open(sys.argv[3]) as f:
            return write_rows(sys.argv[2], select([json.loads(line) for line in f]))
    out, dev = sys.argv[1], len(sys.argv) > 2
    env = dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT='1', OMPI_ALLOW_RUN_AS_ROOT_CONFIRM='1', LC_ALL='C')
    rows = []
    for mode, seed, n, _, _ in MODES:
        cand = [pe_row(mode, ci, seed, env) for ci in range(n)]
        failed = sum(r['exit'] != 0 for r in cand)
        print(mode, len(cand) - failed, 'ran,', failed, 'failed', file=sys.stderr)
        rows += cand
    rows += [sam_row(ci, 1) for ci in range(150)] + ([sam_row(ci, 2) for ci in range(300)] if dev else [])
    write_rows(out, rows if dev else select(rows))


if __name__ == '__main__':
    main()
