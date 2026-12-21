#!/usr/bin/env python3
"""Row T4 of S2.18: reads the TSV that t4_cells.py wrote and judges each cell: the counts of t64, the full walk (and t32 where it ran) must be equal (nodes, leaves, depth, the sum of the edges) and equal to the header's node count; the container must equal
the reference where the table has it; the RssAnon of t64 (the larger of the two samplers) must not exceed the stated bound + 64 MB, with bound = B0 + 112 bytes x H + 16 MB, B0 = the larger of the two samplers over the `open` run of the same cell and
H = the height of the tree that the visitor saw (the open frames of the walk never exceed it). Prints one line a cell and the TSV with the verdicts.
usage: python3 -I t4_report.py CELLS.tsv [--out SUMMARY.tsv]      Stdlib only; sends nothing anywhere."""
import csv
import sys


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def main(argv):
    path = argv[0]
    out = argv[argv.index('--out') + 1] if '--out' in argv else None
    rows = list(csv.DictReader(open(path), delimiter='\t'))
    cells = {}
    for r in rows:
        cells.setdefault((r['kind'], r['n']), {})[r['mode']] = r
    lines = []
    for (kind, n), modes in sorted(cells.items(), key=lambda kv: (int(kv[0][1]), kv[0][0])):
        t64, walk, t32, opn = modes.get('t64'), modes.get('walk'), modes.get('t32'), modes.get('open')
        problems = []
        counts = lambda r: (r['nodes'], r['leaves'], r['depth'], r['edge_sum']) if r else None
        header = (t64 or walk or {}).get('header_nodes')
        for name, r in (('t64', t64), ('walk', walk), ('t32', t32)):
            if r and (r['exit_code'] != '0' or r['result'] != 'ok'):
                problems.append(f'{name}: exit {r["exit_code"]} result {r["result"]}')
            if r and r['nodes'] != header:
                problems.append(f'{name} nodes {r["nodes"]} != header {header}')
        if t64 and walk and counts(t64) != counts(walk):
            problems.append(f't64 {counts(t64)} != walk {counts(walk)}')
        if t64 and t32 and (counts(t64) != counts(t32) or t64['events_sha256'] != t32['events_sha256']):
            problems.append('t64 and t32 differ (counts or the hash of the events)')
        ref = (t64 or {}).get('container_sha256_equals_reference', '')
        if ref == 'NO':
            problems.append('the container differs from the reference')
        b0 = max(num(opn['rssanon_own_peak_mb']) or 0, num(opn['rssanon_indep_peak_mb']) or 0) if opn else None
        fig = max(num(t64['rssanon_own_peak_mb']) or 0, num(t64['rssanon_indep_peak_mb']) or 0) if t64 else None
        height = num(t64['height']) if t64 else None
        bound = (b0 + (112 * height / 1e6) + 16) if (b0 is not None and height is not None) else None
        mem = 'MET' if (fig is not None and bound is not None and fig <= bound + 64) else 'NOT MET'
        verdict = 'MET' if not problems and mem == 'MET' else 'NOT MET'
        lines.append({'kind': kind, 'n': n, 'counts_equal': 'yes' if not [p for p in problems if 'rss' not in p] else 'NO', 'container_vs_reference': ref, 'nodes': (t64 or {}).get('nodes'), 'leaves': (t64 or {}).get('leaves'), 'depth': (t64 or {}).get('depth'),
                      'height': (t64 or {}).get('height'), 'B0_mb': b0, 'rssanon_t64_mb': fig, 'bound_mb': None if bound is None else round(bound, 1), 'bound_plus_64_mb': None if bound is None else round(bound + 64, 1), 'memory': mem,
                      't64_s': (t64 or {}).get('seconds'), 'walk_s': (walk or {}).get('seconds'), 't32_s': (t32 or {}).get('seconds'), 'rssanon_t32_mb': None if not t32 else max(num(t32['rssanon_own_peak_mb']) or 0, num(t32['rssanon_indep_peak_mb']) or 0),
                      'problems': '; '.join(problems), 'verdict': verdict})
        print(kind, n, verdict, 't64', fig, 'MB (bound+64', None if bound is None else round(bound + 64, 1), ') ', '; '.join(problems))
    if out:
        with open(out, 'w') as fh:
            cols = list(lines[0])
            fh.write('\t'.join(cols) + '\n')
            for l in lines:
                fh.write('\t'.join('' if l[c] is None else str(l[c]) for c in cols) + '\n')
    return 0 if all(l['verdict'] == 'MET' for l in lines) else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
