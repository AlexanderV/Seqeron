#!/usr/bin/env python3
"""Real ABySS 2.3.7 `SimpleGraph --max-cost=C` rows for F6105, on the inputs of the `simplegraph` rows of abyss_tools_r25a_real_oracle.jsonl.gz.

For each C the first rows (up to a limit) whose output differs from the default run are kept; C also covers the `unsigned` parsing (-1, +3).
Usage: python3 abyss_simplegraph_maxcost_real_oracle.py TestData/Assembly/abyss_tools_r25a_real_oracle.jsonl.gz > rows.jsonl"""
import gzip, json, os, subprocess, sys, tempfile


def run(r, extra, d):
    open(d + '/g', 'w').write(r['graph']); open(d + '/e', 'w').write(r['estimates'])
    a = ['/usr/lib/abyss/SimpleGraph', '-k%d' % r['k'], '-j1', '-o', d + '/o']
    a += ['%s%d' % (o, r[f]) for f, o in (('n', '-n'), ('s', '-s'), ('d', '-d')) if r.get(f) is not None]
    a += (['--no-scaffold'] if r.get('noScaffold') else []) + (['--extend'] if r.get('extend') else [])
    p = subprocess.run(a + extra + [d + '/g', d + '/e'], capture_output=True, text=True, check=True)
    return open(d + '/o').read(), p.stdout


def main():
    rows = [json.loads(l) for l in gzip.open(sys.argv[1], 'rt')]
    rows = sorted((r for r in rows if r.get('kind') == 'simplegraph' and r.get('exit') == 0), key=lambda r: len(r['graph']) + len(r['estimates']))
    with tempfile.TemporaryDirectory() as d:
        for cost, limit in (('0', 6), ('1', 8), ('+3', 8), ('10', 5), ('100', 3), ('-1', 3)):
            kept = 0
            for r in rows:
                out, stdout = run(r, ['--max-cost=' + cost], d)
                if cost not in ('100', '-1') and (out, stdout) == run(r, [], d):
                    continue
                row = {k: r[k] for k in ('k', 'n', 's', 'd', 'noScaffold', 'extend', 'graph', 'estimates')}
                print(json.dumps(dict(row, maxCost=int(cost) % 2 ** 32, out=out, stdout=stdout), separators=(',', ':')))
                kept += 1
                if kept == limit:
                    break


if __name__ == '__main__':
    main()
