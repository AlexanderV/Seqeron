#!/usr/bin/env python3
"""ST-S3 S3.4, rows R5 and R7 (c): the S34-MEM lines of memory_cells.tsv (one per container and fresh process; the logger prints each line twice, the duplicates are dropped) -> the table of the cells
(the median over the processes of every RssAnon figure, with min and max), the line through the cells of the regime that a large container is in (least squares of the peak against n), and the largest n at which the
line plus a margin of 10 percent of the gate (32 MB) stays at or below 320 MB, with what is measured and what is extrapolated. The wide form (POS_WIDTH 5, or 2^31 - 1 symbols and more) has a heap pyramid of 0.25 bytes per
symbol against 0.13 of the 32-bit form (WideLcpPyramid.cs, LcpPyramid.cs: 8 and 4 bytes per block of 32 entries); attempt 2 measures it over containers of 5-byte positions (the test encoder of S2.7 applied to the reference containers
of 10^7 and 10^8 symbols), two cells, no line is fitted through them. THE STATED n follows the registered rule of row R7 (c): the n at which the line plus a margin of 10 percent of the gate reaches 320 MB, rounded down to a round
number, NEVER ABOVE THE LARGEST MEASURED n THAT HOLDS (attempt 1 stated the rounded line, 10^9, above the largest measured cell of 5 x 10^8: not within the rule).
usage: memory_table.py <memory_cells.tsv> [<wide cells.tsv>]"""
import re
import statistics
import sys

GATE = 320.0
MARGIN = 32.0
INPLACE_FROM = 1 << 25   # EsaNavigationPack.InPlaceFrom: from this length a container reads PSI in place (no inverse suffix array on the heap)


def round_down(x):
    """A round number at or below x: 1, 2 or 5 times a power of ten."""
    best = 1
    p = 1
    while p <= x:
        for m in (1, 2, 5):
            if m * p <= x:
                best = m * p
        p *= 10
    return best


def read_cells(path):
    seen = set()
    cells = {}
    for line in open(path, encoding='utf-8', errors='replace'):
        m = re.search(r'S34-MEM (.*)', line)
        if not m or (line.split()[0], line.split()[1], m.group(1)) in seen:
            continue
        seen.add((line.split()[0], line.split()[1], m.group(1)))
        f = dict(kv.split('=') for kv in m.group(1).split() if '=' in kv)
        cells.setdefault(int(f['n']), []).append(f)
    return cells


def main(path, wide_path=None):
    cells = read_cells(path)
    keys = ['baselineMb', 'afterOpenMb', 'packBuildPeakMb', 'afterPackMb', 'beforeWalkMb', 'peakWalkMb']
    print('| n | rmq | processes | ' + ' | '.join(keys) + ' | peak overall (max of pack and walk) |')
    print('|' + '---|' * (len(keys) + 4))
    xs, ys, big = [], [], []
    for n in sorted(cells):
        rows = cells[n]
        med = {k: statistics.median(float(r[k]) for r in rows) for k in keys}
        peak = max(max(float(r['packBuildPeakMb']), float(r['peakWalkMb'])) for r in rows)
        cols = ' | '.join(f"{med[k]:.1f} [{min(float(r[k]) for r in rows):.1f} - {max(float(r[k]) for r in rows):.1f}]" for k in keys)
        print(f"| {n:,} | {rows[0]['rmq']} | {len(rows)} | {cols} | {peak:.1f} |")
        xs.append(n)
        ys.append(peak)
        if n >= INPLACE_FROM:
            big.append((n, peak))
    if len(big) >= 2:
        n0 = statistics.mean(n for n, _ in big)
        p0 = statistics.mean(p for _, p in big)
        slope = sum((n - n0) * (p - p0) for n, p in big) / sum((n - n0) ** 2 for n, _ in big)
        icpt = p0 - slope * n0
        print(f'\nline through the cells with n >= 2^25 ({len(big)} cells, PSI in place, heap pyramid): peak(n) = {icpt:.1f} MB + {slope * 1e6:.4f} B/symbol x n   (the slope is {slope * 1e6:.3f} bytes per symbol)')
        for n, p in big:
            print(f'  cell n = {n:,}: measured {p:.1f}, line {icpt + slope * n:.1f}, difference {p - (icpt + slope * n):+.1f} MB')
        limit = (GATE - MARGIN - icpt) / slope
        holds = [n for n, p in big if p + MARGIN <= GATE]
        measured = max(holds)
        print(f'  the n at which line + {MARGIN:.0f} MB reaches {GATE:.0f} MB: {limit:,.0f} (extrapolated above the largest measured cell, {max(n for n, _ in big):,}); rounded down to a round number: {round_down(limit):,}')
        print(f'  the largest MEASURED n that holds (peak + {MARGIN:.0f} MB <= {GATE:.0f} MB): {measured:,}')
        print(f'  STATED n (the registered rule: the rounded line, never above the largest measured n that holds): {min(round_down(limit), measured):,}')
        print(f'  the line at 10^9 symbols: {icpt + slope * 1e9:.1f} MB (extrapolated, reported); at 3 x 10^9: {icpt + slope * 3e9:.1f} MB')
    if wide_path:
        wide = read_cells(wide_path)
        print('\nthe wide form (containers of 5-byte positions: the reference containers re-encoded by the test encoder of S2.7), heap pyramid of 0.25 bytes per symbol:')
        print('| n | rmq | processes | ' + ' | '.join(keys) + ' | peak overall |')
        print('|' + '---|' * (len(keys) + 4))
        best = 0
        for n in sorted(wide):
            rows = wide[n]
            med = {k: statistics.median(float(r[k]) for r in rows) for k in keys}
            peak = max(max(float(r['packBuildPeakMb']), float(r['peakWalkMb'])) for r in rows)
            cols = ' | '.join(f"{med[k]:.1f} [{min(float(r[k]) for r in rows):.1f} - {max(float(r[k]) for r in rows):.1f}]" for k in keys)
            print(f"| {n:,} | {rows[0]['rmq']} | {len(rows)} | {cols} | {peak:.1f} |")
            if peak + MARGIN <= GATE:
                best = max(best, n)
        print(f'  the largest MEASURED n of the wide form that holds (peak + {MARGIN:.0f} MB <= {GATE:.0f} MB): {best:,}; STATED n of the wide form: {best:,} (no line is fitted through two cells; the measured cell is the limit)')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None))
