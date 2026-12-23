#!/usr/bin/env python3
"""ST-S3 S3.4, row R9: merges the tables that run_s34_mutants.py wrote (one per worker and one per rerun), in the order given: a later table supersedes an earlier one for the same mutant id (a mutant that survived, was
covered by a test or a cell and was run again keeps both rows: the earlier verdict is written as `attempt 1`, the later as `attempt 2`); prints the verdict counts and writes the merged table.
usage: merge_tables.py <out.tsv> <table.tsv> [<table.tsv> ...]"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mutants_s34 import ARGUED_SURVIVORS, EQUIVALENT, MUTANTS  # noqa: E402


def main(argv):
    out, tables = argv[0], argv[1:]
    order = [m[0] for m in MUTANTS]
    rows = {}
    for t in tables:
        for line in open(t, encoding='utf-8'):
            f = line.rstrip('\n').split('\t')
            if not f or f[0] in ('id', 'result') or f[0] not in order:
                continue
            rows.setdefault(f[0], []).append(f)
    with open(out, 'w', encoding='utf-8') as o:
        o.write('id\twhat\tfile\tverdict\tstage\toracle\tfailing tests (first three)\tseconds\tattempt\targument\n')
        counts = {}
        for mid in order:
            history = rows.get(mid, [])
            if not history:
                continue
            for i, f in enumerate(history, 1):
                f = (f + [''] * 8)[:8]
                last = i == len(history)
                verdict = f[3]
                if last and verdict == 'SURVIVED' and mid in ARGUED_SURVIVORS:
                    f[3] = verdict = 'survived-argued'
                elif last and verdict == 'SURVIVED' and mid in EQUIVALENT:
                    f[3] = verdict = 'equivalent-survived'
                arg = (EQUIVALENT.get(mid) or ARGUED_SURVIVORS.get(mid, '')) if last and verdict in ('equivalent-survived', 'survived-argued', 'SURVIVED') else ''
                o.write('\t'.join(f[:8] + [str(i), arg.replace('\t', ' ')]) + '\n')
                if last:
                    counts[verdict] = counts.get(verdict, 0) + 1
    judged = sum(v for k, v in counts.items() if k != 'BUILD-FAIL')
    print(f'{len(order)} mutants in the list; {len(rows)} run; verdicts of the last run of each: ' + ', '.join(f'{k} {v}' for k, v in sorted(counts.items())) + f'; judged (not BUILD-FAIL): {judged}')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
