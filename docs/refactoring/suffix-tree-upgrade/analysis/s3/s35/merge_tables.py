#!/usr/bin/env python3
"""ST-S3 S3.5, row R9: merges the tables that run_s35_mutants.py wrote, in the order given: a later table supersedes an earlier one for the same mutant id (a survivor of a stage run again on a later stage, a
mutant rewritten because the analyzers rejected it); prints the verdict counts and writes the merged table with one line per run and the argument of an equivalent or argued mutant.
usage: merge_tables.py <out.tsv> <table.tsv> [<table.tsv> ...]"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mutants_s35 import ARGUED_SURVIVORS, EQUIVALENT, MUTANTS  # noqa: E402


def main(argv):
    out, tables = argv[0], argv[1:]
    order = [m[0] for m in MUTANTS]
    rows = {}
    for t in tables:
        for line in open(t, encoding='utf-8'):
            f = line.rstrip('\n').split('\t')
            if not f or f[0] not in order:
                continue
            rows.setdefault(f[0], []).append(f)
    counts = {}
    with open(out, 'w', encoding='utf-8') as o:
        o.write('id\twhat\tfile\tverdict\tstage\toracle\tfailing tests (first three)\tseconds\trun\targument\n')
        for mid in order:
            history = rows.get(mid, [])
            for i, f in enumerate(history, 1):
                f = (f + [''] * 8)[:8]
                last = i == len(history)
                verdict = f[3]
                if last and verdict == 'SURVIVED' and mid in EQUIVALENT:
                    f[3] = verdict = 'equivalent'
                elif last and verdict == 'SURVIVED' and mid in ARGUED_SURVIVORS:
                    f[3] = verdict = 'survived-argued'
                argument = (EQUIVALENT.get(mid) or ARGUED_SURVIVORS.get(mid, '')) if last and verdict in ('equivalent', 'survived-argued') else ''
                o.write('\t'.join(f[:8] + [str(i), argument]) + '\n')
                if last:
                    counts[verdict] = counts.get(verdict, 0) + 1
            if not history:
                counts['NOT RUN'] = counts.get('NOT RUN', 0) + 1
    judged = sum(v for k, v in counts.items() if k not in ('BUILD-FAIL', 'NOT RUN'))
    print(f'{len(order)} mutants in the list; verdicts of the last run of each: ' + ', '.join(f'{k} {v}' for k, v in sorted(counts.items())) + f'; judged: {judged}')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
