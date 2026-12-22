#!/usr/bin/env python3
"""ST-S3 S3.4, rows R5 and R7 (c): the S34-MEM lines of memory_cells.tsv (one per container and fresh process; the logger prints each line twice, the duplicates are dropped) -> the table of the cells
(the median over the processes of every RssAnon figure, with min and max), the line through the cells of the regime that a large container is in (least squares of the peak against n), and the largest n at which the
line plus a margin of 10 percent of the gate (32 MB) stays at or below 320 MB, with what is measured and what is extrapolated. The wide form (POS_WIDTH 5, or 2^31 - 1 symbols and more) has a heap pyramid of 0.25 bytes per
symbol against 0.13 of the 32-bit form (WideLcpPyramid.cs, LcpPyramid.cs: 8 and 4 bytes per block of 32 entries): its line has the slope of the 32-bit line plus 0.12 bytes per symbol, which is arithmetic and is NOT measured here
(no container of that form exists on this machine).
usage: memory_table.py <memory_cells.tsv>"""
import re
import statistics
import sys

GATE = 320.0
MARGIN = 32.0
INPLACE_FROM = 1 << 25   # EsaNavigationPack.InPlaceFrom: from this length a container reads PSI in place (no inverse suffix array on the heap)


def main(path):
    seen = set()
    cells = {}
    for line in open(path, encoding='utf-8', errors='replace'):
        m = re.search(r'S34-MEM (.*)', line)
        if not m or (line.split()[0], line.split()[1], m.group(1)) in seen:
            continue
        seen.add((line.split()[0], line.split()[1], m.group(1)))
        f = dict(kv.split('=') for kv in m.group(1).split() if '=' in kv)
        cells.setdefault(int(f['n']), []).append(f)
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
        print(f'  largest n at which line + {MARGIN:.0f} MB <= {GATE:.0f} MB: {limit:,.0f} (measured cells reach {max(n for n, _ in big):,}; the rest is extrapolated)')
        wide_slope = slope + 0.12e-6
        print(f'  wide form: slope {wide_slope * 1e6:.3f} B/symbol (the 32-bit slope + 0.12), largest n {(GATE - MARGIN - icpt) / wide_slope:,.0f} (extrapolated: not measured)')
        ten = icpt + slope * 1e9
        print(f'  the line at 10^9 symbols: {ten:.1f} MB; at 3 x 10^9: {icpt + slope * 3e9:.1f} MB')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1]))
