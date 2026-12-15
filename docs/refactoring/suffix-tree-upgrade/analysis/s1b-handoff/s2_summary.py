#!/usr/bin/env python3
"""The table of a data directory of the S2 package (work package S2.16): one line per run with what the steps measured, read from form.json (s2.sh form writes it): seconds of the build (inside / wall), the container's bytes per symbol and
its SHA-256, the RssAnon of the build by both samplers, the seconds of the sections hash (the sampler's wall of verify.run is the verifier's), of e8-verify, of the Structure level with its scratch and its RssAnon, of the queries and of the
engine step with its walk, the peak of the disk that the samplers saw (text, container, scratch) against the plan of the pre-flight. The numbers are what the runbook and the hand-off quote; nothing here is computed from anything but the form.
usage: s2_summary.py <form.json> [--tsv]      (a table for a human; --tsv: tab-separated with a header)"""
import json
import sys

COLUMNS = ['run', 'kind', 'n', 'profile', 'resume', 'build_s', 'build_wall_s', 'container_bytes', 'bytes_per_symbol', 'container_sha256', 'rssanon_build_mb', 'rssanon_build_independent_mb', 'verify_s', 'structure_s',
           'structure_rssanon_mb', 'structure_scratch_bytes', 'engine_s', 'engine_rssanon_mb', 'engine_checks', 'walk_mode', 'walk_nodes', 'queries', 'disk_measured_bytes', 'disk_plan_bytes']


def row(label, run):
    b, rss, cont = run.get('build') or {}, run.get('rss') or {}, run.get('container') or {}
    st, eng, q, w = run.get('structure') or {}, run.get('engine') or {}, run.get('queries') or {}, run.get('work') or {}
    n = run.get('n') or 0
    cb = b.get('container_bytes')
    return {'run': label, 'kind': run.get('kind'), 'n': n, 'profile': run.get('profile'), 'resume': 'on' if run.get('resume') else 'off', 'build_s': b.get('total_s_sum'), 'build_wall_s': b.get('wall_s_sum'),
            'container_bytes': cb, 'bytes_per_symbol': round(cb / n, 3) if cb and n else None, 'container_sha256': cont.get('sha256'), 'rssanon_build_mb': rss.get('in_process_peak_mb'),
            'rssanon_build_independent_mb': rss.get('external_peak_mb'), 'verify_s': (run.get('verify') or {}).get('seconds'), 'structure_s': st.get('seconds'),
            'structure_rssanon_mb': (st.get('independent') or {}).get('rssanon_peak_mb') or st.get('rssanon_peak_mb'), 'structure_scratch_bytes': st.get('scratch_peak_bytes'), 'engine_s': eng.get('seconds'),
            'engine_rssanon_mb': (eng.get('independent') or {}).get('rssanon_peak_mb'), 'engine_checks': eng.get('checks_total'), 'walk_mode': (eng.get('walk') or {}).get('mode'), 'walk_nodes': (eng.get('walk') or {}).get('nodes'),
            'queries': q.get('total'), 'disk_measured_bytes': w.get('measured_peak_bytes'), 'disk_plan_bytes': (w.get('plan') or {}).get('peak_bytes')}


def cell(v):
    if v is None:
        return '-'
    if isinstance(v, float):
        return f'{v:.1f}' if abs(v) >= 10 else f'{v:.3f}'
    return str(v)


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    try:
        with open(argv[0]) as fh:
            form = json.load(fh)
    except (OSError, ValueError) as e:
        print(f's2_summary: {e}')
        return 2
    rows = [row(label, run) for label, run in sorted((form.get('runs') or {}).items(), key=lambda kv: (kv[1].get('kind') or '', kv[1].get('n') or 0, kv[0])) if isinstance(run, dict)]
    if '--tsv' in argv:
        print('\t'.join(COLUMNS))
        for r in rows:
            print('\t'.join(cell(r[c]) for c in COLUMNS))
        return 0
    for r in rows:
        print(f"{r['run']}: n {r['n']:,} {r['profile']} resume {r['resume']}: build {cell(r['build_s'])} s (wall {cell(r['build_wall_s'])}), {cell(r['bytes_per_symbol'])} B/symbol, RssAnon {cell(r['rssanon_build_mb'])} / {cell(r['rssanon_build_independent_mb'])} MB; "
              f"e8-verify {cell(r['verify_s'])} s; Structure {cell(r['structure_s'])} s, RssAnon {cell(r['structure_rssanon_mb'])} MB, scratch {cell(r['structure_scratch_bytes'])} bytes; engine {cell(r['engine_s'])} s "
              f"({cell(r['engine_checks'])} checks, walk {cell(r['walk_mode'])} {cell(r['walk_nodes'])} nodes, RssAnon {cell(r['engine_rssanon_mb'])} MB); disk {cell(r['disk_measured_bytes'])} of plan {cell(r['disk_plan_bytes'])} bytes")
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
