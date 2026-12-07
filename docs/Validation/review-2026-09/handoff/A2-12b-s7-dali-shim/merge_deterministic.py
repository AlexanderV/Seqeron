#!/usr/bin/env python3
"""Keeps the sets of two identical runs (B09 WP96, F387). usage: merge_deterministic.py RUN_A_DIR RUN_B_DIR OUT_DIR [--lib] [--idx P0,P1,...] [--reference S7_ORACLE.tsv.gz]   |   merge_deterministic.py --health RUN_DIR   |   merge_deterministic.py --preflight RUN_DIR --idx POSITION [--reference S7_ORACLE.tsv.gz]
Reads RUN_x_DIR/tcoffee_external_oracle.tsv (generator rows: feature flags seqs rows extra; the k-th row is the k-th set of the job list) and writes
  OUT_DIR/tcoffee_external_oracle.tsv   the rows of run A of every set that is EQUAL in both runs (first column `idx` = the position of the set in the job list; all sets are kept, the 15 / N stops too)
  OUT_DIR/nondeterministic.tsv          idx, flags, seqs, rows A, rows B, the first difference, for every set that differs (not recorded as oracle; the raw rows of both runs stay in their own directories)
Equal = same rows AND, call by call in the order of the shim logs, the same arguments, return code and `Query` / `Sbjct` block, and the same standard output of the shim after every run of >= 5 digits
(process numbers, times) is replaced by N. The standard error of t_coffee carries temporary paths and is not compared.
Library mode (B09 WP99, F390; `./run.sh lib`): --lib also compares, for the two runs, the library text of the full run and of the `-lib_only` run (extra.lib; process numbers ignored), their return codes and the DaliLite calls of the second t_coffee
run (extra.shim_only). --idx = the positions of the sets in the job list of the generator that the run used (ONLY, any order): the k-th row of a run belongs to the k-th smallest position, and `idx` is that position (default 0, 1, 2, ...).
--reference = the oracle tcoffee_dali_shim_oracle.tsv.gz of the run of this package without `-out_lib`: for every kept set the final alignment (rows) and the standard output the shim gave for every call (both t_coffee runs) must equal that run
(`-out_lib` must not change the alignment, and DaliLite must repeat itself); the result is printed as the REFERENCE line and written to OUT_DIR/reference_check.tsv (a difference is a finding, the set stays recorded).
--health RUN_DIR: the HEALTH lines of one raw run (exit status 1 = HEALTH FAILED: in some kind of run every DaliLite call failed).
--preflight RUN_DIR --idx POSITION (B09 WP101 / F392, `./run.sh lib3`): RUN_DIR = ONE set run exactly like the first run (no library switches). Exit status 1 (and a PREFLIGHT FAILED line) if there is no DaliLite call, if a call has a return code != 0, if an extract
(pdb1.pdb / pdb2.pdb in the listing of the wrapper log) is missing or has fewer than 100 bytes, or, with --reference, if the final alignment or the shim output of any call differs from the first run's oracle (the set has a Query / Sbjct block there)."""
import csv, gzip, json, os, re, sys

csv.field_size_limit(10 ** 9)


def load(path):
    with open(path, newline='') as f:
        r = csv.reader(f, delimiter='\t')
        h = next(r)
        return h, [dict(zip(h, x)) for x in r]


def calls(extra, key='shim'):
    """The shim logs of a set in the order of their start: (args, rc, block, normalised shim stdout)."""
    res = []
    for fn in sorted(extra.get(key, {}), key=lambda n: (int(n.split('_')[1]), int(n.split('_')[2].split('.')[0]))):
        c = json.loads(extra[key][fn])
        res.append((c['args'], c['rc'], tuple(c['block']), re.sub(r'\d{5,}', 'N', c['shim_stdout'])))
    return res


def compare_calls(label, ca, cb):
    if len(ca) != len(cb): return '%sthe number of DaliLite calls differs: %d / %d' % (label, len(ca), len(cb))
    for k, (x, y) in enumerate(zip(ca, cb)):
        for name, u, v in zip(('args', 'rc', 'block', 'shim stdout'), x, y):
            if u != v: return '%scall %d: %s differs' % (label, k, name)
    return None


def lib_norm(text):
    """A library text without what is not its content: process numbers (>= 5 digits) and the footer line `! CPU <n>` (t_coffee writes the CPU time of the run in milliseconds: B09 WP102 / F393 found it as the only difference of the one set that lib3 listed as
    nondeterministic, `! CPU 160` against `! CPU 0` in two runs of identical inputs whose DaliLite calls and every other line are equal)."""
    return re.sub(r'(?m)^! CPU \d+\s*$', '! CPU N', re.sub(r'\d{5,}', 'N', text))


def difference(a, b, lib=False):
    if a['rows'] != b['rows']: return 'rows differ: %s / %s' % (a['rows'][:80], b['rows'][:80])
    if (a['flags'], a['seqs']) != (b['flags'], b['seqs']): return 'the sets differ'
    ea, eb = json.loads(a['extra']), json.loads(b['extra'])
    d = compare_calls('', calls(ea), calls(eb))
    if d is None and lib:
        la, lb = ea.get('lib'), eb.get('lib')
        if la is None or lb is None: return 'a run has no library record (extra.lib): was OUT_LIB=1 set?'
        for name in ('full', 'only'):
            if None in (la[name], lb[name]) and la[name] != lb[name]: return 'library (%s): written in one run only' % name
            if la[name] is not None and lib_norm(la[name]) != lib_norm(lb[name]): return 'library (%s) differs' % name
        if (la['rc_full'], la['rc_only']) != (lb['rc_full'], lb['rc_only']): return 'return codes of t_coffee differ'
        d = compare_calls('lib_only run: ', calls(ea, 'shim_only'), calls(eb, 'shim_only'))
        for key in ('ctl', 'leak'):                                                            # lib2: the control runs (the command of the first run, no -out_lib; WP100 / F391)
            if d is None and (key in ea or key in eb):
                if (key in ea) != (key in eb): return 'the %s run (extra.%s) exists in one run only' % (key, key)
                if (ea[key]['rows'], ea[key]['rc']) != (eb[key]['rows'], eb[key]['rc']): return 'the %s run: rows or return code differ' % key
                d = compare_calls('%s run: ' % key, calls(ea, 'shim_' + key), calls(eb, 'shim_' + key))
    return d


def health(extra):
    """(calls, calls with a return code != 0, calls that wrote a Query / Sbjct block) of every t_coffee run of a set that has DaliLite logs: HEALTH of the run = does DaliLite work at all."""
    res = {}
    for label, key in (('full', 'shim'), ('only', 'shim_only'), ('ctl', 'shim_ctl'), ('leak', 'shim_leak')):
        cs = calls(extra, key)
        if key in extra: res[label] = (len(cs), sum(1 for c in cs if c[1] != 0), sum(1 for c in cs if c[2]))
    return res


def health_report(rows):
    """The HEALTH lines for a list of set records (dicts with 'extra'): a run in which every DaliLite call failed is a run without a success path, however deterministic."""
    tot = {}
    for a in rows:
        for label, (n, bad, blocks) in health(json.loads(a['extra'])).items():
            t = tot.setdefault(label, [0, 0, 0]); t[0] += n; t[1] += bad; t[2] += blocks
    lines = ['HEALTH %s run: %d DaliLite calls, %d with a return code != 0, %d with a Query / Sbjct block' % (label, n, bad, blocks) for label, (n, bad, blocks) in sorted(tot.items())]
    if any(n and bad == n for n, bad, _ in tot.values()): lines.append('HEALTH FAILED: in at least one kind of run EVERY DaliLite call failed (the run did not reach the structure aligners: not a success-path oracle, whatever the merge says)')
    elif any(bad for _, bad, _ in tot.values()): lines.append('HEALTH WARNING: some DaliLite calls failed')
    return lines


def load_reference(reference_path):
    """{position: (flags, seqs, rows, [normalised shim output of every call])} of the oracle of the first run."""
    ref = {}
    with gzip.open(reference_path, 'rt', newline='') as f:
        for line in f:
            if line.startswith('#') or not line.strip(): continue
            x = line.rstrip('\n').split('\t')                       # idx flags seqs rows extra
            ref[int(x[0])] = (x[1], x[2], x[3], [re.sub(r'\d{5,}', 'N', c['out']) for c in json.loads(x[4])['calls']])
    return ref


def extract_sizes(extra, key='dali'):
    """The sizes of pdb1.pdb / pdb2.pdb that the wrapper logs of the DaliLite calls list (`ls -l` of the working directory, after DaliLite ran): (call log name, file name, bytes); the 1-byte extracts of the dead runs show up here."""
    res = []
    for fn, text in sorted(extra.get(key, {}).items()):
        for m in re.finditer(r'^\S{10}\s+\d+\s+\S+\s+\S+\s+(\d+)\s+\S+\s+\d+\s+\S+\s+(pdb[12]\.pdb)\s*$', text, re.M): res.append((fn, m.group(2), int(m.group(1))))
    return res


def preflight(run_dir, position, reference=None, min_bytes=100):
    """(ok, lines) of the pre-flight of `./run.sh lib3`: ONE set run like the first run must show a working DaliLite and the first run's result."""
    _, recs = load(run_dir + '/tcoffee_external_oracle.tsv')
    if len(recs) != 1: return False, ['PREFLIGHT FAILED: %d sets in %s (expected exactly 1)' % (len(recs), run_dir)]
    a = recs[0]
    e = json.loads(a['extra'])
    cs = calls(e)
    sizes = extract_sizes(e)
    lines = ['PREFLIGHT set %d: rows %s; %d DaliLite calls, %d with a return code != 0, %d with a Query / Sbjct block; extracts: %s' % (position, a['rows'][:60], len(cs), sum(1 for c in cs if c[1] != 0), sum(1 for c in cs if c[2]), ' '.join('%s=%d' % (n, b) for _, n, b in sizes) or 'none listed')]
    bad = []
    if not cs: bad.append('no DaliLite call was made (t_coffee did not reach the structure aligner)')
    if any(c[1] != 0 for c in cs): bad.append('%d of %d DaliLite calls failed' % (sum(1 for c in cs if c[1] != 0), len(cs)))
    if not sizes: bad.append('the wrapper log lists no pdb1.pdb / pdb2.pdb extract')
    if any(b < min_bytes for _, _, b in sizes): bad.append('an extract has fewer than %d bytes (the structure that t_coffee hands to DaliLite is empty)' % min_bytes)
    if reference:
        ref = load_reference(reference)
        if position not in ref: bad.append('the reference has no row for position %d' % position)
        else:
            flags, seqs, rows, outs = ref[position]
            if (a['flags'], a['seqs']) != (flags, seqs): bad.append('not the same set as the reference')
            elif a['rows'] != rows: bad.append('the final alignment differs from the first run: %s / %s' % (a['rows'][:80], rows[:80]))
            elif [c[3] for c in cs] != outs: bad.append('the shim output of the calls differs from the first run (%d / %d calls)' % (len(cs), len(outs)))
    lines.append('PREFLIGHT FAILED: ' + '; '.join(bad) if bad else 'PREFLIGHT OK: DaliLite works, the extracts are not empty%s' % (' and the set equals the first run' if reference else ''))
    return not bad, lines


def reference_check(kept, positions, reference_path):
    """(report rows, number equal): the final alignment and the shim output of every call of a kept set against the same set of the run without -out_lib."""
    ref = load_reference(reference_path)
    report, equal = [], 0
    for k, a in kept:
        pos = positions[k]
        if pos not in ref: report.append((pos, 'the reference has no row for this position')); continue
        flags, seqs, rows, outs = ref[pos]
        e = json.loads(a['extra'])
        diff = None
        if (a['flags'], a['seqs']) != (flags, seqs): diff = 'not the same set as the reference'
        elif a['rows'] != rows: diff = 'the final alignment with -out_lib differs from the reference: %s / %s' % (a['rows'][:80], rows[:80])
        else:
            for label, key in (('full run', 'shim'), ('-lib_only run', 'shim_only')):
                mine = [c[3] for c in calls(e, key)]
                if mine != outs: diff = '%s: the shim output of the calls differs from the reference (%d / %d calls)' % (label, len(mine), len(outs)); break
        if diff is None and 'ctl' in e:
            if e['ctl']['rows'] != rows: diff = 'CONTROL (the command of the first run, no -out_lib) differs from the reference: %s / %s' % (e['ctl']['rows'][:80], rows[:80])
            elif [c[3] for c in calls(e, 'shim_ctl')] != outs: diff = 'CONTROL: the shim output of the calls differs from the reference'
        if diff is None: equal += 1
        else: report.append((pos, diff))
    return report, equal


def main(dir_a, dir_b, out, lib=False, positions=None, reference=None):
    h, ra = load(dir_a + '/tcoffee_external_oracle.tsv')
    _, rb = load(dir_b + '/tcoffee_external_oracle.tsv')
    if len(ra) != len(rb): raise SystemExit('the runs have %d and %d sets' % (len(ra), len(rb)))
    positions = sorted(positions) if positions else list(range(len(ra)))
    if len(positions) != len(ra): raise SystemExit('--idx names %d positions, the runs have %d sets' % (len(positions), len(ra)))
    os.makedirs(out, exist_ok=True)
    kept, bad = [], []
    for k, (a, b) in enumerate(zip(ra, rb)):
        d = difference(a, b, lib)
        if d is None: kept.append((k, a))
        else: bad.append((k, a, b, d))
    with open(out + '/tcoffee_external_oracle.tsv', 'w') as f:
        f.write('idx\t' + '\t'.join(h) + '\n')
        for k, a in kept: f.write(str(positions[k]) + '\t' + '\t'.join(a[c] for c in h) + '\n')
    with open(out + '/nondeterministic.tsv', 'w') as f:
        f.write('idx\tflags\tseqs\trows_a\trows_b\tdifference\n')
        for k, a, b, d in bad: f.write('\t'.join([str(positions[k]), a['flags'], a['seqs'], a['rows'], b['rows'], d]) + '\n')
    stops = sum(1 for _, a in kept if a['rows'].startswith('FAIL:'))
    print('MERGE: %d sets, %d equal in both runs (%d alignments, %d stops), %d nondeterministic' % (len(ra), len(kept), len(kept) - stops, stops, len(bad)))
    for k, a, b, d in bad: print('  NONDET set', positions[k], d)
    if lib:
        for line in health_report([a for _, a in kept]): print(line)
    if reference:
        report, equal = reference_check(kept, positions, reference)
        with open(out + '/reference_check.tsv', 'w') as f:
            f.write('idx\tdifference\n')
            for pos, d in report: f.write('%d\t%s\n' % (pos, d))
        leaks = [json.loads(a['extra']).get('leak') for _, a in kept]
        if any(leaks): print('LEAK: %d of %d kept sets: the run with OUT_LIB / ONLY left in the environment gives the same final alignment as the control run without them' % (sum(1 for (k, a), l in zip(kept, leaks) if l and (l['rows'] == json.loads(a['extra']).get('ctl', {}).get('rows'))), len(kept)))
        print('REFERENCE: %d of %d kept sets equal the run without -out_lib (final alignment and shim output of every call), %d differ' % (equal, len(kept), len(report)))
        for pos, d in report: print('  REFERENCE set', pos, d)


if __name__ == '__main__':
    args = sys.argv[1:]
    if len(args) == 2 and args[0] == '--health':                    # one raw run directory (the canary of `./run.sh lib2`)
        _, recs = load(args[1] + '/tcoffee_external_oracle.tsv')
        for r in recs: e = json.loads(r['extra']); print('CANARY set rows:', r['rows'][:60], '| control rows:', e.get('ctl', {}).get('rows', '-')[:60], '| leak rows:', e.get('leak', {}).get('rows', '-')[:60])
        lines = health_report(recs)
        for line in lines: print(line)
        sys.exit(1 if any(l.startswith('HEALTH FAILED') for l in lines) else 0)
    if args and args[0] == '--preflight':                          # B09 WP101 / F392: one set run like the first run (`./run.sh lib3`)
        opts = dict(zip(args[2::2], args[3::2]))
        ok, lines = preflight(args[1], int(opts['--idx']), opts.get('--reference'))
        for line in lines: print(line)
        sys.exit(0 if ok else 1)
    lib = '--lib' in args
    opts, rest = {}, []
    it = iter(args)
    for x in it:
        if x == '--lib': continue
        if x in ('--idx', '--reference'): opts[x] = next(it)
        else: rest.append(x)
    if len(rest) != 3: raise SystemExit(__doc__)
    main(*rest, lib=lib, positions=[int(x) for x in opts['--idx'].split(',')] if '--idx' in opts else None, reference=opts.get('--reference'))
