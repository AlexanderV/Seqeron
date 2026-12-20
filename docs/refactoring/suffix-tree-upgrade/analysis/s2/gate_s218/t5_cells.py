#!/usr/bin/env python3
"""Rows T5 (c) and T6 of S2.18, the protocol as registered: for each cell (a Full container of dna or genome-like text at 10^8 or 5x10^8 symbols) 5 rounds of the arms A (the head's 32-bit Traverse), B (the change's), A' (the head again: the null) and T (the change's 64-bit
traversal), in an order rotated by one place a round, one fresh process of TraverseProbe each (arms_t32.py); a cell whose null A / A' lies outside 0.97 - 1.03 gets 5 more rounds, pooled; the cell with the lowest A / B (the one that decides) is extended to 12 rounds
(without the arm T: its ratio is read from the first rounds). Everything is appended to one TSV a cell, so that a restart goes on where it stopped; the summary of every cell is printed and written as JSON. Nothing else of mine runs while it does.
usage: python3 -I t5_cells.py --data DIR --probe-a DLL --probe-b DLL --out-dir DIR --cells dna:100m,genome:100m,dna:500m,genome:500m [--rounds 5] [--decide 12] [--t64 yes|no]
(--t64 no leaves the arm T out of the first rounds too: the second attempt of T5 measures the 32-bit arms only; the time of the 64-bit traversal is T6's, read in the first attempt.)
Stdlib only; sends nothing anywhere."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import arms_t32  # noqa: E402

SIZES = {'100m': 100_000_000, '500m': 500_000_000}


def rounds_done(path):
    return len({r['round'] for r in arms_t32.read(path)})


def main(argv):
    opt = dict(zip(argv[::2], argv[1::2]))
    for need in ('--data', '--probe-a', '--probe-b', '--out-dir', '--cells'):
        if need not in opt:
            print(__doc__)
            return 2
    first, decide = int(opt.get('--rounds', '5')), int(opt.get('--decide', '12'))
    os.makedirs(opt['--out-dir'], exist_ok=True)
    cells = []
    for cell in opt['--cells'].split(','):
        kind, size = cell.split(':')
        n = SIZES[size]
        cells.append((cell, os.path.join(opt['--data'], 'work', f'{kind}-n{n}', 'out.sesa'), os.path.join(opt['--out-dir'], f'arms_{kind}_{size}.tsv')))
    for cell, container, tsv in cells:
        if rounds_done(tsv) < first:
            arms_t32.run(container, opt['--probe-a'], opt['--probe-b'], tsv, first - rounds_done(tsv), opt.get('--t64', 'yes') == 'yes')
    for cell, container, tsv in cells:
        s = arms_t32.summary(tsv)
        if not s.get('null_in_band', False) and rounds_done(tsv) < 2 * first:
            print(f'{cell}: the null {s.get("null_A_over_Aprime")} is outside 0.97 - 1.03: {first} more rounds, pooled', flush=True)
            arms_t32.run(container, opt['--probe-a'], opt['--probe-b'], tsv, first, False)
    summaries = {cell: arms_t32.summary(tsv) for cell, _, tsv in cells}
    lowest = min(summaries, key=lambda c: summaries[c].get('A_over_B', 9))
    print(f'the cell that decides: {lowest} (A / B {summaries[lowest].get("A_over_B")})', flush=True)
    for cell, container, tsv in cells:
        if cell == lowest and rounds_done(tsv) < decide:
            arms_t32.run(container, opt['--probe-a'], opt['--probe-b'], tsv, decide - rounds_done(tsv), False)
    result = {'cells': {cell: arms_t32.summary(tsv) for cell, _, tsv in cells}, 'decides': lowest}
    with open(os.path.join(opt['--out-dir'], 'arms_summary.json'), 'w') as fh:
        json.dump(result, fh, indent=1)
    print(json.dumps(result, indent=1))
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
