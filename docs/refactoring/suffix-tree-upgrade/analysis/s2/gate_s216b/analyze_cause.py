#!/usr/bin/env python3
"""S2.16b measurement script (row B1), outside src/ and apps/: reads the files that probe_run.sh wrote into a run directory and prints, for every interval between two markers of the build (the Bench's `M` lines with
the wall clock of the moment they were printed), what the process held:
  secs        length of the interval
  own_mb      the largest RssAnon of the in-process driver's rows in the interval (50 ms; the build's own 10 ms sampler gives the phase figures of the Bench: rssanon_ph*_mb, printed at the end)
  out_mb      the largest RssAnon of the outside sampler's rows in the interval (100 ms, /proc/<pid>/status read by smaps_sampler.py)
  gc / heap / arena / other   at the outside sampler's row with the largest RssAnon of the interval: the anonymous resident MB of the managed heap (the GC reservation), of [heap] (brk), of the thread arenas and of the rest
  tot_mem     GC.GetTotalMemory(false) at the in-process row with the largest RssAnon of the interval (the managed bytes the collector thinks are in use, garbage included), MB
  alloc_mb    managed bytes allocated in the interval (GC.GetTotalAllocatedBytes delta), MB
  gc0 gc1 gc2 collections in the interval; pause_ms the collector's pause in it; forced the collections that GarbageBound forced in it
and, after the table, the whole-build peaks of the three samplers and the Bench's rows (the phase peaks of the build's own sampler, arena_peak, total_s).
usage: analyze_cause.py RUN_DIR [RUN_DIR ...] [--tsv OUT]     (OUT: one row per run and interval, for the result files)
"""
import json
import os
import sys


def read_tsv(path):
    rows = []
    if not os.path.exists(path):
        return rows
    with open(path) as fh:
        head = fh.readline().rstrip('\n').split('\t')
        for line in fh:
            parts = line.rstrip('\n').split('\t')
            if len(parts) != len(head):
                continue
            rows.append(dict(zip(head, parts)))
    return rows


def markers(path):
    out = []
    with open(path) as fh:
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if len(p) >= 4 and p[1] == 'M':
                out.append((int(p[0]), p[2], float(p[3])))
    return out


def bench_rows(path):
    rows = {}
    with open(path, errors='replace') as fh:
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if len(p) >= 5 and p[0] == 'R':
                rows[p[2]] = p[3]
    return rows


def analyze(run):
    mk = markers(os.path.join(run, 'gcprobe.series.markers'))
    own = read_tsv(os.path.join(run, 'gcprobe.series'))
    out = read_tsv(os.path.join(run, 'smaps.series'))
    if not mk or not own:
        return [], {}
    t_end = int(own[-1]['t_unix_ms'])
    edges = [(m[0], m[1]) for m in mk] + [(t_end + 1, 'end')]
    table = []
    for k in range(len(edges) - 1):
        a, name = edges[k]
        b = edges[k + 1][0]
        o = [r for r in own if a <= int(r['t_unix_ms']) < b]
        s = [r for r in out if a <= int(r['t_unix_ms']) < b]
        if not o:
            continue
        po = max(o, key=lambda r: int(r['rssanon_kb']))
        ps = max(s, key=lambda r: int(r['rssanon_kb'])) if s else None
        first, last = o[0], o[-1]
        d = lambda key: int(last[key]) - int(first[key])
        table.append({
            'interval': name, 'secs': round((b - a) / 1000.0, 1),
            'own_mb': round(int(po['rssanon_kb']) * 1024 / 1e6, 1),
            'out_mb': round(int(ps['rssanon_kb']) * 1024 / 1e6, 1) if ps else None,
            'gc': round(int(ps['gc_kb']) * 1024 / 1e6, 1) if ps else None,
            'heap': round(int(ps['heap_kb']) * 1024 / 1e6, 1) if ps else None,
            'arena': round(int(ps['arena_kb']) * 1024 / 1e6, 1) if ps else None,
            'other': round(int(ps['other_kb']) * 1024 / 1e6, 1) if ps else None,
            'tot_mem': round(int(po['total_memory']) / 1e6, 1),
            'alloc_mb': round((int(last['allocated']) - int(first['allocated'])) / 1e6, 1),
            'gc0': d('gc0'), 'gc1': d('gc1'), 'gc2': d('gc2'), 'pause_ms': d('pause_ms'),
            'forced': (int(last['forced_by_bound']) - int(first['forced_by_bound'])) if int(last['forced_by_bound']) >= 0 else -1,
        })
    summary = {}
    summary['own_peak_mb'] = round(max(int(r['rssanon_kb']) for r in own) * 1024 / 1e6, 1)
    if out:
        summary['outside_peak_mb'] = round(max(int(r['rssanon_kb']) for r in out) * 1024 / 1e6, 1)
    jp = os.path.join(run, 'independent.json')
    if os.path.exists(jp):
        summary['independent_peak_mb'] = round(json.load(open(jp))['rssanon_peak_mb'], 1)
    b = bench_rows(os.path.join(run, 'bench.out'))
    for key in ('total_s', 'arena_peak', 'rssanon_ph0_mb', 'rssanon_ph1_mb', 'rssanon_ph23_mb', 'rssanon_ph45_mb', 'rssanon_ph6_mb', 'rssanon_seal_mb', 'rssanon_peak_mb'):
        if key in b:
            summary[key] = round(float(b[key]), 1)
    summary['gc_total'] = (int(own[-1]['gc0']), int(own[-1]['gc1']), int(own[-1]['gc2']))
    summary['pause_ms_total'] = int(own[-1]['pause_ms'])
    summary['allocated_mb_total'] = round(int(own[-1]['allocated']) / 1e6, 1)
    summary['forced_total'] = int(own[-1]['forced_by_bound'])
    return table, summary


def main():
    args = sys.argv[1:]
    tsv = None
    if '--tsv' in args:
        k = args.index('--tsv')
        tsv = args[k + 1]
        del args[k:k + 2]
    cols = ['interval', 'secs', 'own_mb', 'out_mb', 'gc', 'heap', 'arena', 'other', 'tot_mem', 'alloc_mb', 'gc0', 'gc1', 'gc2', 'pause_ms', 'forced']
    sink = open(tsv, 'w') if tsv else None
    if sink:
        sink.write('run\t' + '\t'.join(cols) + '\n')
    for run in args:
        table, summary = analyze(run)
        label = os.path.basename(run.rstrip('/'))
        print(f'== {label}')
        print('  '.join(f'{c:>12}' for c in cols))
        for r in table:
            print('  '.join(f'{str(r[c]):>12}' for c in cols))
            if sink:
                sink.write(label + '\t' + '\t'.join(str(r[c]) for c in cols) + '\n')
        print('  ' + '  '.join(f'{k}={v}' for k, v in summary.items()))
    if sink:
        sink.close()


if __name__ == '__main__':
    main()
