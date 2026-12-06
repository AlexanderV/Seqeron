#!/usr/bin/env python3
"""Keeps the sets of two identical runs (B09 WP96, F387). usage: merge_deterministic.py RUN_A_DIR RUN_B_DIR OUT_DIR [--lib] [--idx P0,P1,...] [--reference S7_ORACLE.tsv.gz]   |   merge_deterministic.py --health RUN_DIR
Reads RUN_x_DIR/tcoffee_external_oracle.tsv (generator rows: feature flags seqs rows extra; the k-th row is the k-th set of the job list) and writes
  OUT_DIR/tcoffee_external_oracle.tsv   the rows of run A of every set that is EQUAL in both runs (first column `idx` = the position of the set in the job list; all sets are kept, the 15 / N stops too)
  OUT_DIR/nondeterministic.tsv          idx, flags, seqs, rows A, rows B, the first difference, for every set that differs (not recorded as oracle; the raw rows of both runs stay in their own directories)
Equal = same rows AND, call by call in the order of the shim logs, the same arguments, return code and `Query` / `Sbjct` block, and the same standard output of the shim after every run of >= 5 digits
(process numbers, times) is replaced by N. The standard error of t_coffee carries temporary paths and is not compared.
Library mode (B09 WP99, F390; `./run.sh lib`): --lib also compares, for the two runs, the library text of the full run and of the `-lib_only` run (extra.lib; process numbers ignored), their return codes and the DaliLite calls of the second t_coffee
run (extra.shim_only). --idx = the positions of the sets in the job list of the generator that the run used (ONLY, any order): the k-th row of a run belongs to the k-th smallest position, and `idx` is that position (default 0, 1, 2, ...).
--reference = the oracle tcoffee_dali_shim_oracle.tsv.gz of the run of this package without `-out_lib`: for every kept set the final alignment (rows) and the standard output the shim gave for every call (both t_coffee runs) must equal that run
(`-out_lib` must not change the alignment, and DaliLite must repeat itself); the result is printed as the REFERENCE line and written to OUT_DIR/reference_check.tsv (a difference is a finding, the set stays recorded)."""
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
            if la[name] is not None and re.sub(r'\d{5,}', 'N', la[name]) != re.sub(r'\d{5,}', 'N', lb[name]): return 'library (%s) differs' % name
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


def reference_check(kept, positions, reference_path):
    """(report rows, number equal): the final alignment and the shim output of every call of a kept set against the same set of the run without -out_lib."""
    ref = {}
    with gzip.open(reference_path, 'rt', newline='') as f:
        for line in f:
            if line.startswith('#') or not line.strip(): continue
            x = line.rstrip('\n').split('\t')                       # idx flags seqs rows extra
            ref[int(x[0])] = (x[1], x[2], x[3], [re.sub(r'\d{5,}', 'N', c['out']) for c in json.loads(x[4])['calls']])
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
        for line in health_report(recs): print(line)
        sys.exit(0)
    lib = '--lib' in args
    opts, rest = {}, []
    it = iter(args)
    for x in it:
        if x == '--lib': continue
        if x in ('--idx', '--reference'): opts[x] = next(it)
        else: rest.append(x)
    if len(rest) != 3: raise SystemExit(__doc__)
    main(*rest, lib=lib, positions=[int(x) for x in opts['--idx'].split(',')] if '--idx' in opts else None, reference=opts.get('--reference'))
