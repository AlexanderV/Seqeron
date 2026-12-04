#!/usr/bin/env python3
"""Keeps the sets of two identical runs (B09 WP96, F387). usage: merge_deterministic.py RUN_A_DIR RUN_B_DIR OUT_DIR
Reads RUN_x_DIR/tcoffee_external_oracle.tsv (generator rows: feature flags seqs rows extra; the k-th row is the k-th set of the job list) and writes
  OUT_DIR/tcoffee_external_oracle.tsv   the rows of run A of every set that is EQUAL in both runs (first column `idx` = the position of the set in the job list; all sets are kept, the 15 / N stops too)
  OUT_DIR/nondeterministic.tsv          idx, flags, seqs, rows A, rows B, the first difference, for every set that differs (not recorded as oracle; the raw rows of both runs stay in their own directories)
Equal = same rows AND, call by call in the order of the shim logs, the same arguments, return code and `Query` / `Sbjct` block, and the same standard output of the shim after every run of >= 5 digits
(process numbers, times) is replaced by N. The standard error of t_coffee carries temporary paths and is not compared."""
import csv, json, os, re, sys

csv.field_size_limit(10 ** 9)


def load(path):
    with open(path, newline='') as f:
        r = csv.reader(f, delimiter='\t')
        h = next(r)
        return h, [dict(zip(h, x)) for x in r]


def calls(extra):
    """The shim logs of a set in the order of their start: (args, rc, block, normalised shim stdout)."""
    res = []
    for fn in sorted(extra.get('shim', {}), key=lambda n: (int(n.split('_')[1]), int(n.split('_')[2].split('.')[0]))):
        c = json.loads(extra['shim'][fn])
        res.append((c['args'], c['rc'], tuple(c['block']), re.sub(r'\d{5,}', 'N', c['shim_stdout'])))
    return res


def difference(a, b):
    if a['rows'] != b['rows']: return 'rows differ: %s / %s' % (a['rows'][:80], b['rows'][:80])
    if (a['flags'], a['seqs']) != (b['flags'], b['seqs']): return 'the sets differ'
    ca, cb = calls(json.loads(a['extra'])), calls(json.loads(b['extra']))
    if len(ca) != len(cb): return 'the number of DaliLite calls differs: %d / %d' % (len(ca), len(cb))
    for k, (x, y) in enumerate(zip(ca, cb)):
        for name, u, v in zip(('args', 'rc', 'block', 'shim stdout'), x, y):
            if u != v: return 'call %d: %s differs' % (k, name)
    return None


def main(dir_a, dir_b, out):
    h, ra = load(dir_a + '/tcoffee_external_oracle.tsv')
    _, rb = load(dir_b + '/tcoffee_external_oracle.tsv')
    if len(ra) != len(rb): raise SystemExit('the runs have %d and %d sets' % (len(ra), len(rb)))
    os.makedirs(out, exist_ok=True)
    kept, bad = [], []
    for k, (a, b) in enumerate(zip(ra, rb)):
        d = difference(a, b)
        if d is None: kept.append((k, a))
        else: bad.append((k, a, b, d))
    with open(out + '/tcoffee_external_oracle.tsv', 'w') as f:
        f.write('idx\t' + '\t'.join(h) + '\n')
        for k, a in kept: f.write(str(k) + '\t' + '\t'.join(a[c] for c in h) + '\n')
    with open(out + '/nondeterministic.tsv', 'w') as f:
        f.write('idx\tflags\tseqs\trows_a\trows_b\tdifference\n')
        for k, a, b, d in bad: f.write('\t'.join([str(k), a['flags'], a['seqs'], a['rows'], b['rows'], d]) + '\n')
    stops = sum(1 for _, a in kept if a['rows'].startswith('FAIL:'))
    print('MERGE: %d sets, %d equal in both runs (%d alignments, %d stops), %d nondeterministic' % (len(ra), len(kept), len(kept) - stops, stops, len(bad)))
    for k, a, b, d in bad: print('  NONDET set', k, d)


if __name__ == '__main__':
    main(*sys.argv[1:4])
