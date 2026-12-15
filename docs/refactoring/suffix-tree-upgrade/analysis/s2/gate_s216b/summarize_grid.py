#!/usr/bin/env python3
"""S2.16b measurement script (rows B3, B4, B7), outside src/ and apps/: reads the table that grid.sh wrote (one row per build: head A or change B, kind, n, profile, resume, tag, the two samplers' peaks, the phase peaks, the container's
SHA-256) and prints, for every cell (kind, n, profile, resume, env), the figures of A and of B side by side: the number of runs, the figure of the cell = the WORST run of the larger of the two samplers (the registered reading), the median, the
spread (max - min), the phase that makes the peak of the worst run, the margin to the 320 MB gate and whether the registered number (<= 295.0 MB, a margin of 25 MB) is met; and whether the containers of A and B are the same bytes where both were hashed.
usage: summarize_grid.py TABLE.tsv [--tsv OUT] [--limit 295.0] [--gate 320]
"""
import statistics
import sys


def main(argv):
    path = argv[0]
    limit = float(argv[argv.index('--limit') + 1]) if '--limit' in argv else 295.0
    gate = float(argv[argv.index('--gate') + 1]) if '--gate' in argv else 320.0
    out = argv[argv.index('--tsv') + 1] if '--tsv' in argv else None
    rows = [r.rstrip('\n').split('\t') for r in open(path)]
    head, data = rows[0], rows[1:]
    ix = {k: i for i, k in enumerate(head)}
    cells = {}
    for r in data:
        if r[ix['rc']] != '0':
            continue
        key = (r[ix['kind']], int(r[ix['n']]), r[ix['profile']], r[ix['resume']], r[ix['env']])
        cells.setdefault(key, {}).setdefault(r[ix['head']], []).append(r)

    def figure(r):
        own = float(r[ix['own_peak_mb']]) if r[ix['own_peak_mb']] else 0.0
        ind = float(r[ix['independent_peak_mb']]) if r[ix['independent_peak_mb']] else 0.0
        return max(own, ind)

    def phase(r):
        best, name = -1.0, ''
        for k in ('ph0_mb', 'ph1_mb', 'ph23_mb', 'ph45_mb', 'ph6_mb', 'seal_mb'):
            if r[ix[k]] and float(r[ix[k]]) > best:
                best, name = float(r[ix[k]]), k[:-3]
        return name

    lines = ['kind\tn\tprofile\tresume\tenv\thead\truns\tworst_mb\tmedian_mb\tspread_mb\tpeak_phase\tmargin_mb\tmet_295\tcontainer_sha256_prefix']
    for key in sorted(cells):
        for h in sorted(cells[key]):
            rs = cells[key][h]
            figs = [figure(r) for r in rs]
            worst = max(figs)
            wr = rs[figs.index(worst)]
            shas = sorted({r[ix['container_sha256']][:8] for r in rs if r[ix['container_sha256']]})
            lines.append('\t'.join([key[0], str(key[1]), key[2], key[3], key[4], h, str(len(rs)), f'{worst:.1f}', f'{statistics.median(figs):.1f}', f'{max(figs) - min(figs):.1f}', phase(wr),
                                    f'{gate - worst:.1f}', 'yes' if worst <= limit else 'NO', ','.join(shas)]))
        if 'A' in cells[key] and 'B' in cells[key]:
            sa = {r[ix['container_sha256']] for r in cells[key]['A'] if r[ix['container_sha256']]}
            sb = {r[ix['container_sha256']] for r in cells[key]['B'] if r[ix['container_sha256']]}
            if sa and sb:
                lines.append('\t'.join([key[0], str(key[1]), key[2], key[3], key[4], 'A==B', '', '', '', '', '', '', '', 'EQUAL' if sa == sb and len(sa) == 1 else 'DIFFER ' + ','.join(sorted(x[:8] for x in sa | sb))]))
    text = '\n'.join(lines) + '\n'
    print(text)
    if out:
        open(out, 'w').write(text)
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
